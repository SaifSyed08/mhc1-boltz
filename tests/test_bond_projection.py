#!/usr/bin/env python3
"""Properties of the covalent-bond projection, each named for the bug it catches,
plus mutants that must each be caught. Needs numpy and torch.

The reference is a plain-Python loop over bonds, written independently of the
vectorised implementation, so agreement is not the module agreeing with itself.

Run:  python3 -I tests/test_bond_projection.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import bond_projection as bp  # noqa: E402

CN = bp.BANDS["cn"]


def encode(name, width=4):
    codes = [ord(c) - 32 for c in name]
    return codes + [0] * (width - len(codes))


def build_world(seed=0, perturb=0.0, n_samples=3):
    """A 6-residue chain 0 (residue 4 has extra 'phosphate' atoms), a chain 1 with a
    residue-index GAP (1,2,4,5), and 3 padded slots. Atom order is shuffled.

    Spacing 4.31 along x places every bond at its ideal length, so perturb=0 is a
    fully valid structure."""
    rng = np.random.default_rng(seed)            # perturbation noise ONLY
    atoms = []  # (asym, resi, name, xyz)

    def residue(ch, r, base_x, extra=()):
        atoms.append((ch, r, "N", (base_x, 0.0, 0.0)))
        atoms.append((ch, r, "CA", (base_x + 1.46, 0.0, 0.0)))
        atoms.append((ch, r, "C", (base_x + 2.98, 0.0, 0.0)))
        atoms.append((ch, r, "O", (base_x + 2.98, 1.2, 0.0)))
        for k, nm in enumerate(extra):
            atoms.append((ch, r, nm, (base_x + 1.46, 1.5 + k, 1.0)))

    for r in range(1, 7):
        residue(0, r, 4.31 * r, extra=("P", "O1P") if r == 4 else ())
    for r in (1, 2, 4, 5):                       # gap: residue 3 absent
        residue(1, r, 4.31 * r + 100.0)
    n_real = len(atoms)
    # The atom ORDER is fixed and independent of `seed`: structures built with different
    # seeds must index the same atoms, or a bond list from one means nothing for another.
    order = np.random.default_rng(12345).permutation(n_real)
    atoms = [atoms[i] for i in order]
    pad = 3
    # ADVERSARIAL padding: two padded slots that look like a C and an N in adjacent
    # residues of an unused chain, 2 A apart (a violated "bond"). An implementation that
    # ignores the real-atom mask would bond and move them; real Boltz padding is blank,
    # which is easier, so passing this is the stronger statement.
    asym = np.array([a[0] for a in atoms] + [5, 5, 0])
    resi = np.array([a[1] for a in atoms] + [1, 2, 0])
    names = np.array([a[2] for a in atoms] + ["C", "N", ""], dtype=object)
    real = np.array([True] * n_real + [False] * pad)
    xyz = np.array([a[3] for a in atoms] + [(50.0, 0.0, 0.0), (52.0, 0.0, 0.0), (0.0, 0.0, 0.0)], dtype=np.float64)
    x = np.stack([xyz + perturb * rng.normal(size=xyz.shape) for _ in range(n_samples)])
    return asym, resi, names, real, torch.tensor(x, dtype=torch.float32)


def ref_project_cn(x, asym, resi, names, real):
    """Independent plain-Python reference for the cn class."""
    x = x.double().clone().numpy()
    idx = {}
    for a in range(len(names)):
        if real[a]:
            idx[(int(asym[a]), int(resi[a]), names[a])] = a
    lo, hi = CN
    for (ch, r, nm), a in idx.items():
        if nm != "C":
            continue
        b = idx.get((ch, r + 1, "N"))
        if b is None:
            continue
        for s in range(x.shape[0]):
            d = x[s, b] - x[s, a]
            r_ = np.linalg.norm(d)
            t = min(max(r_, lo), hi)
            c = 0.5 * (r_ - t) / r_ * d
            x[s, a] += c
            x[s, b] -= c
    return x


def lengths_cn(x, bonds):
    i, j = bonds["cn"]
    return (x[:, j] - x[:, i]).norm(dim=-1)


def properties(impl):
    """impl: object with build_bonds, project. Returns {name: ok}."""
    out = {}
    asym, resi, names, real, x0 = build_world(0, 0.0)
    bonds = impl.build_bonds(asym, resi, names, real, ("cn",), "t")
    n_cn = bonds["cn"][0].size

    # B1: pairs found, none across the chain-1 residue gap, none across chains
    expected = 5 + 1 + 1                       # chain0: 1-2..5-6 ; chain1: 1-2 and 4-5
    out["B1 finds exactly the real C(i)-N(i+1) pairs (gap and chain break respected)"] = n_cn == expected

    # B2: decode round trip
    out["B2 name decode inverts the encoding"] = list(bp.decode_names(np.array([encode("CA"), encode("O1P"), encode("")]))) == ["CA", "O1P", ""]

    # B3: valid input is returned bit-identical
    y, _ = impl.project(x0, bonds, ("cn",), 1)
    out["B3 an already-valid structure is returned bit-identical"] = bool(torch.equal(y, x0))

    # B4: violated input lands inside the band, and equals the independent reference
    _, _, _, _, xp = build_world(1, 0.25)
    y, _ = impl.project(xp, bonds, ("cn",), 1)
    L = lengths_cn(y, bonds)
    out["B4 every cn bond ends inside its band"] = bool(((L > CN[0] - 1e-4) & (L < CN[1] + 1e-4)).all())
    ref = ref_project_cn(xp, asym, resi, names, real)
    out["B5 matches the independent plain-Python reference"] = bool(np.allclose(y.double().numpy(), ref, atol=2e-5))

    # B6: atoms in no cn bond are untouched, bit-exact (O, phosphate, pad, all of chain-1 residue 2/4 ends...)
    in_bond = np.zeros(len(names), bool)
    in_bond[bonds["cn"][0]] = True
    in_bond[bonds["cn"][1]] = True
    out["B6 atoms in no bond are bit-identical"] = bool(torch.equal(y[:, ~in_bond], xp[:, ~in_bond]))

    # B7: the midpoint of every bonded pair is preserved (no net translation)
    i, j = bonds["cn"]
    mid0 = (xp[:, i] + xp[:, j]) / 2
    mid1 = (y[:, i] + y[:, j]) / 2
    out["B7 pair midpoints are preserved"] = bool(torch.allclose(mid0, mid1, atol=1e-5))

    # B8: samples are independent (batch == one at a time)
    ys = torch.cat([impl.project(xp[s:s + 1], bonds, ("cn",), 1)[0] for s in range(xp.shape[0])])
    out["B8 each sample is projected independently"] = bool(torch.allclose(y, ys, atol=1e-6))

    # B9: idempotent
    y2, _ = impl.project(y, bonds, ("cn",), 1)
    out["B9 projecting twice changes nothing"] = bool(torch.allclose(y, y2, atol=1e-5))

    # B10: padded slots are never bonded even when their coordinates would violate
    pad_idx = np.flatnonzero(~real)
    out["B10 padded atoms appear in no bond"] = not (np.isin(bonds["cn"][0], pad_idx).any() or np.isin(bonds["cn"][1], pad_idx).any())

    # B11: backbone mode brings all three classes near their bands and cn inside the gate
    bb = impl.build_bonds(asym, resi, names, real, bp.ORDER_BB, "t")
    _, _, _, _, xq = build_world(2, 0.15)
    yq, _ = impl.project(xq, bb, bp.ORDER_BB, 10)
    Lc = lengths_cn(yq, bb)
    out["B11 backbone mode leaves every cn bond inside the 1.20-1.45 gate"] = bool(((Lc > 1.20) & (Lc < 1.45)).all())

    # B12: a strongly broken bond (the 2.04 A and 0.64 A seen at w=4) is repaired
    xb = x0.clone()
    a_, b_ = int(bonds["cn"][0][0]), int(bonds["cn"][1][0])
    xb[0, b_] = xb[0, a_] + torch.tensor([2.04, 0.0, 0.0])
    xb[1, b_] = xb[1, a_] + torch.tensor([0.64, 0.0, 0.0])
    yb, _ = impl.project(xb, bonds, ("cn",), 1)
    Lb = lengths_cn(yb, bonds)[:2, 0]
    out["B12 a 2.04 A and a 0.64 A bond are both repaired into the band"] = bool(((Lb > CN[0] - 1e-4) & (Lb < CN[1] + 1e-4)).all())
    return out


def refusals():
    out = {}
    asym, resi, names, real, _ = build_world(0, 0.0)

    def refuses(fn):
        try:
            fn()
        except ValueError:
            return True
        return False

    dup_names = names.copy()
    j = int(np.flatnonzero((names == "CA") & (asym == 0) & (resi == 2))[0])
    k = int(np.flatnonzero((names == "O") & (asym == 0) & (resi == 2))[0])
    dup_names[k] = "CA"
    out["R1 refuses two atoms with one identity"] = refuses(lambda: bp.build_bonds(asym, resi, dup_names, real, ("cn",), "t"))
    nm2 = np.array(["X" if n in ("N", "C") else n for n in names], dtype=object)
    out["R2 refuses when no C(i)-N(i+1) pair exists (decoding wrong or no peptide)"] = refuses(lambda: bp.build_bonds(asym, resi, nm2, real, ("cn",), "t"))
    out["R3 refuses an unknown bond class"] = refuses(lambda: bp.build_bonds(asym, resi, names, real, ("zz",), "t"))
    import os
    old = {k: os.environ.pop(k, None) for k in ("BOLTZ_BOND_PROJECT", "BOLTZ_BOND_SIGMA_MAX")}
    try:
        out["R4 projection is off when unset"] = bp.config_from_env() is None
        os.environ["BOLTZ_BOND_PROJECT"] = "cn"
        out["R5 refuses to run without an explicit sigma window"] = refuses(bp.config_from_env)
        os.environ["BOLTZ_BOND_SIGMA_MAX"] = "30"
        cfg = bp.config_from_env()
        out["R6 cn mode is one exact pass over cn only"] = cfg["classes"] == ("cn",) and cfg["iters"] == 1
        os.environ["BOLTZ_BOND_PROJECT"] = "bogus"
        out["R7 refuses an unknown mode"] = refuses(bp.config_from_env)
    finally:
        for k, v in old.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v
    return out


# ---------------------------------------------------------------- mutants
class Impl:
    build_bonds = staticmethod(bp.build_bonds)
    project = staticmethod(bp.project)


def _mutant_project(kind):
    def project(x, bonds, classes=bp.ORDER_CN, iters=1):
        x = x.clone()
        for _ in range(int(iters)):
            for c in classes:
                i, j = bonds[c]
                ii, jj = torch.as_tensor(i), torch.as_tensor(j)
                lo, hi = bp.BANDS[c]
                if kind == "hard_target":
                    lo = hi = 1.329                                  # moves valid bonds too
                if kind == "wrong_band":
                    lo, hi = 1.5, 1.6
                d = x[:, jj] - x[:, ii]
                r = d.norm(dim=-1, keepdim=True).clamp_min(1e-8)
                t = r.clamp(lo, hi)
                corr = 0.5 * (r - t) / r * d
                if kind == "sign":
                    corr = -corr
                if kind == "one_sided":
                    x[:, ii] = x[:, ii] + 2 * corr                   # moves only atom i, full distance
                    continue
                if kind == "skip_last" and ii.numel():
                    ii, jj, corr = ii[:-1], jj[:-1], corr[:, :-1]
                if kind == "touch_all":
                    x = x + 1e-3                                     # perturbs atoms in no bond
                x[:, ii] = x[:, ii] + corr
                x[:, jj] = x[:, jj] - corr
        return x, {}
    return project


def _mutant_build(kind):
    def build(asym, resi, names, real, classes=bp.ORDER_CN, context=""):
        asym = np.asarray(asym); resi = np.asarray(resi); names = np.asarray(names, dtype=object)
        real_eff = np.ones_like(real) if kind == "pad_included" else np.asarray(real)
        where = {(int(asym[a]), int(resi[a]), str(names[a])): int(a) for a in np.flatnonzero(real_eff) if names[a] != ""}
        ii, jj = [], []
        step = 2 if kind == "plus_two" else 1
        for (ch, r, nm), a in where.items():
            if nm == "C":
                b = where.get((ch, r + step, "N"))
                if b is None and kind == "ignore_gap":
                    for k2 in (r + 1, r + 2):
                        b = where.get((ch, k2, "N")) or b
                if b is not None:
                    ii.append(a); jj.append(b)
        empty = (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64))
        out = {c: empty for c in classes}
        out["cn"] = (np.array(ii, dtype=np.int64), np.array(jj, dtype=np.int64))
        return out
    return build


def main():
    failed = 0
    base = properties(Impl)
    print("properties on the real module:")
    for name, ok in base.items():
        print(f"  {'ok  ' if ok else 'FAIL'} {name}")
        failed += (not ok)
    for name, ok in refusals().items():
        print(f"  {'ok  ' if ok else 'FAIL'} {name}")
        failed += (not ok)

    print("\nmutants (each must break at least one property):")
    muts = [
        ("project: correction sign flipped", "project", "sign"),
        ("project: moves only atom i, by the full distance", "project", "one_sided"),
        ("project: hard target (also moves valid bonds)", "project", "hard_target"),
        ("project: band wrong (1.5-1.6)", "project", "wrong_band"),
        ("project: last bond skipped", "project", "skip_last"),
        ("project: perturbs atoms in no bond", "project", "touch_all"),
        ("build: pairs C(i) with N(i+2)", "build", "plus_two"),
        ("build: ignores the residue-index gap", "build", "ignore_gap"),
        ("build: includes padded slots", "build", "pad_included"),
    ]
    for label, which, kind in muts:
        class M(Impl):
            pass
        if which == "project":
            M.project = staticmethod(_mutant_project(kind))
        else:
            M.build_bonds = staticmethod(_mutant_build(kind))
        try:
            res = properties(M)
            caught_by = [n.split()[0] for n, ok in res.items() if not ok]
        except Exception as e:  # a crash is a catch, but say so
            caught_by = [f"crash:{type(e).__name__}"]
        print(f"  mutant: {label:<52} {'caught by ' + ', '.join(caught_by[:4]) if caught_by else 'NOT CAUGHT  <-- the tests have a hole'}")
        failed += (not caught_by)
    print("FAILED" if failed else "all properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
