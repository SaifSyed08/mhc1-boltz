#!/usr/bin/env python3
"""Properties of the whole-residue (1-2 and 1-3) projection, each named for the bug it catches,
plus mutants that must each be caught.

The central claim under test is TORSIONAL FREEDOM: the projection must constrain bond lengths and
bond angles and nothing else, so a side chain rotated to any other rotamer -- a different chi1,
chi2 or chi3 from the reference conformer's -- must come back BIT-IDENTICAL. Several properties
below exist only to pin that down, because a projection that quietly pulled chi1 towards the
input conformer would be inventing side-chain conformation rather than enforcing chemistry.

A phospho-serine-like residue is built here by internal coordinates (NeRF), independently of
anything in the module, and every geometric check re-derives distances and torsions from the
coordinates with code written separately from the implementation.

Run:  python3 -I tests/test_residue_projection.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import bond_projection as bp  # noqa: E402

# ideal phospho-serine internal coordinates (A, deg)
PROD_ITERS = 4 * 60      # the production budget: BOLTZ_BOND_ITERS outer rounds x PAIR_ITERS inner

GEOM = dict(N_CA=1.458, CA_C=1.525, C_O=1.231, CA_CB=1.530, CB_OG=1.420, OG_P=1.600, P_O=1.500,
            a_N_CA_C=111.0, a_CA_C_O=120.8, a_N_CA_CB=110.5, a_CA_CB_OG=111.0, a_CB_OG_P=119.0,
            a_OG_P_O=105.0, a_CA_C_N=116.2, a_C_N_CA=121.7, a_O_C_N=123.7)


def nerf(a, b, c, length, angle_deg, dihedral_deg):
    th, ph = np.radians(angle_deg), np.radians(dihedral_deg)
    bc = (c - b) / np.linalg.norm(c - b)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    d = np.array([-length * np.cos(th), length * np.sin(th) * np.cos(ph), length * np.sin(th) * np.sin(ph)])
    return c + d[0] * bc + d[1] * m + d[2] * n


def torsion(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


NAMES = ("N", "CA", "C", "O", "CB", "OG", "P", "O1P", "O2P", "O3P")


def sep_sidechain(N, CA, C, chi1, chi2, chi3):
    """O, CB, OG, P and the three phosphate oxygens, from one residue's N, CA, C."""
    g = GEOM
    O = nerf(N, CA, C, g["C_O"], g["a_CA_C_O"], 150.0)
    CB = nerf(C, N, CA, g["CA_CB"], g["a_N_CA_CB"], 122.0)
    OG = nerf(C, CA, CB, g["CB_OG"], g["a_CA_CB_OG"], chi1)
    P = nerf(CA, CB, OG, g["OG_P"], g["a_CB_OG_P"], chi2)
    O1 = nerf(CB, OG, P, g["P_O"], g["a_OG_P_O"], chi3)
    O2 = nerf(CB, OG, P, g["P_O"], g["a_OG_P_O"], chi3 + 120.0)
    O3 = nerf(CB, OG, P, g["P_O"], g["a_OG_P_O"], chi3 - 120.0)
    return O, CB, OG, P, O1, O2, O3


def sep_residue(chi1=-65.0, chi2=180.0, chi3=60.0, origin=(0.0, 0.0, 0.0)):
    """One ideal phospho-serine on its own, for use as a reference conformer."""
    g = GEOM
    N = np.array(origin, float)
    CA = N + np.array([g["N_CA"], 0.0, 0.0])
    C = nerf(np.array([0.0, 1.0, 0.0]) + N, N, CA, g["CA_C"], g["a_N_CA_C"], 55.0)
    return list(NAMES), np.stack((N, CA, C) + sep_sidechain(N, CA, C, chi1, chi2, chi3))


def sep_chain(n_res, chi, origin=(0.0, 0.0, 0.0), omega=180.0, phi=-60.0, psi=140.0):
    """A REAL peptide chain of phospho-serines: residues joined by C(i)-N(i+1) at 1.329 A.

    The toy must be properly linked. With residues merely placed side by side (C...N at 2.45 A) the
    rigid plane has to drag each residue bodily onto its neighbour, which breaks the residue bands,
    which push back -- the two stages then never settle, and the test would be measuring that
    artefact rather than the projection.
    """
    g = GEOM
    N = [np.array(origin, float)]
    CA = [N[0] + np.array([g["N_CA"], 0.0, 0.0])]
    C = [nerf(np.array([0.0, 1.0, 0.0]) + N[0], N[0], CA[0], g["CA_C"], g["a_N_CA_C"], 55.0)]
    for i in range(n_res - 1):
        N.append(nerf(N[i], CA[i], C[i], g["a_CA_C_N"] * 0 + 1.329, g["a_CA_C_N"], psi))
        CA.append(nerf(CA[i], C[i], N[i + 1], g["N_CA"], g["a_C_N_CA"], omega))
        C.append(nerf(C[i], N[i + 1], CA[i + 1], g["CA_C"], g["a_N_CA_C"], phi))
    rows = []
    for i in range(n_res):
        side = sep_sidechain(N[i], CA[i], C[i], *chi)[1:]     # drop the out-of-plane O
        # the carbonyl O lies IN the peptide plane, anti to CA(i+1): place it from the next
        # residue when there is one, or by mirroring psi at the C-terminus
        if i + 1 < n_res:
            # O is cis to CA(i+1) across C-N when omega is trans (CA(i) anti to CA(i+1))
            O = nerf(CA[i + 1], N[i + 1], C[i], g["C_O"], g["a_O_C_N"], 0.0)
        else:
            O = nerf(N[i], CA[i], C[i], g["C_O"], g["a_CA_C_O"], psi - 180.0)
        atoms = (N[i], CA[i], C[i], O) + side
        rows.append(list(zip(NAMES, atoms)))
    return rows


def world(n_res=3, chi=(-65.0, 180.0, 60.0), ref_chi=None, n_samples=2, with_long=False,
          with_pad=True, rotate_ref=True, seed=0):
    """Build (ref_pos, uid, asym, resi, real, names, x). Residue 2 of chain 0 is the phospho one.

    ref_pos holds each residue's conformer in ITS OWN frame (randomly rotated and translated, as
    Boltz's reference conformers are), so only distances can be read from it.
    """
    rng = np.random.default_rng(seed)
    ref_chi = chi if ref_chi is None else ref_chi
    rows = []       # (asym, resi, name, xyz, ref_xyz, uid)
    uid = 0
    chains = ((0, n_res),) + (((1, 35),) if with_long else ())
    for ch, nres in chains:
        built = sep_chain(nres, chi, origin=(0.0, 30.0 * ch, 0.0))
        for r in range(1, nres + 1):
            nm = [a[0] for a in built[r - 1]]
            X = np.stack([a[1] for a in built[r - 1]])
            _nm, Xr = sep_residue(*ref_chi, origin=(0.0, 0.0, 0.0))
            if rotate_ref:                      # the reference conformer lives in its own frame
                q = rng.normal(size=(3, 3))
                Q, _ = np.linalg.qr(q)
                if np.linalg.det(Q) < 0:
                    Q[:, 0] = -Q[:, 0]
                Xr = Xr @ Q.T + rng.normal(size=3) * 10.0
            for k, n in enumerate(nm):
                rows.append((ch, r, n, X[k], Xr[k], uid))
            uid += 1
    order = np.random.default_rng(999).permutation(len(rows))
    rows = [rows[i] for i in order]
    asym = [r[0] for r in rows]; resi = [r[1] for r in rows]; names = [r[2] for r in rows]
    X = [r[3] for r in rows]; R = [r[4] for r in rows]; U = [r[5] for r in rows]
    real = [True] * len(rows)
    if with_pad:                                # padded slots carrying a plausible fake residue
        nm, Xp = sep_residue(origin=(500.0, 0.0, 0.0))
        for k, n in enumerate(nm):
            asym.append(7); resi.append(1); names.append(n); X.append(Xp[k]); R.append(Xp[k] * 0.0)
            U.append(10 ** 4); real.append(False)
    x = torch.tensor(np.stack([np.array(X)] * n_samples), dtype=torch.float32)
    return (np.array(R), np.array(U), np.array(asym), np.array(resi), np.array(real, bool),
            np.array(names, dtype=object), x)


def at(names, asym, resi, ch, r, nm):
    return int(np.flatnonzero((asym == ch) & (resi == r) & (names == nm))[0])


def build(impl, w, **kw):
    ref, uid, asym, resi, real, names, x = w
    return impl.build_residue_pairs(ref, uid, asym, resi, real, context="t", **kw)


def properties(impl):
    out = {}
    w = world()
    ref, uid, asym, resi, real, names, x = w
    ii, jj, lo, hi, is13 = build(impl, w)

    # 10 atoms, 9 bonds (N-CA, CA-C, C-O, CA-CB, CB-OG, OG-P, P-O1P/O2P/O3P) and 12 angle pairs
    # (3 at CA, 1 at C, 1 at CB, 1 at OG, 6 at P), counted by hand
    n12, n13 = int((~is13).sum()), int(is13.sum())
    out["V0 one residue gives 9 bonds and 12 angle pairs (x3 residues)"] = (n12 == 27 and n13 == 36)

    pairs = {(min(a, b), max(a, b)) for a, b in zip(ii, jj)}
    i_n = at(names, asym, resi, 0, 2, "N"); i_og = at(names, asym, resi, 0, 2, "OG")
    i_p = at(names, asym, resi, 0, 2, "P"); i_cb = at(names, asym, resi, 0, 2, "CB")
    i_ca = at(names, asym, resi, 0, 2, "CA"); i_o1 = at(names, asym, resi, 0, 2, "O1P")
    out["V7 no 1-4 pair is constrained (N-OG, CA-P, CB-O1P are absent)"] = not any(
        (min(a, b), max(a, b)) in pairs for a, b in ((i_n, i_og), (i_ca, i_p), (i_cb, i_o1)))
    out["V7b the 1-2 and 1-3 pairs that should exist are present (CA-CB, CB-OG, OG-P, CA-OG, CB-P)"] = all(
        (min(a, b), max(a, b)) in pairs
        for a, b in ((i_ca, i_cb), (i_cb, i_og), (i_og, i_p), (i_ca, i_og), (i_cb, i_p)))

    y, _ = impl.project_pairs(x, ii, jj, lo, hi, iters=6)
    out["V1 a structure matching the reference conformer is bit-identical"] = bool(torch.equal(y, x))

    # THE CLAIM: a different rotamer is left alone. ref chi1 -65, structure chi1 +180 / chi2 -60.
    w2 = world(chi=(180.0, -60.0, 0.0), ref_chi=(-65.0, 180.0, 60.0), seed=3)
    ii2, jj2, lo2, hi2, _ = build(impl, w2)
    y2, _ = impl.project_pairs(w2[6], ii2, jj2, lo2, hi2, iters=6)
    out["V3 TORSIONAL FREEDOM: a different rotamer (chi1 180 vs ref -65) is bit-identical"] = bool(
        torch.equal(y2, w2[6]))
    r2, u2, a2, s2, re2, n2, x2 = w2
    before = torsion(x2[0, at(n2, a2, s2, 0, 2, "N")].numpy(), x2[0, at(n2, a2, s2, 0, 2, "CA")].numpy(),
                     x2[0, at(n2, a2, s2, 0, 2, "CB")].numpy(), x2[0, at(n2, a2, s2, 0, 2, "OG")].numpy())
    after = torsion(y2[0, at(n2, a2, s2, 0, 2, "N")].numpy(), y2[0, at(n2, a2, s2, 0, 2, "CA")].numpy(),
                    y2[0, at(n2, a2, s2, 0, 2, "CB")].numpy(), y2[0, at(n2, a2, s2, 0, 2, "OG")].numpy())
    out["V3b ... and chi1 is unmoved (not pulled towards the reference's rotamer)"] = abs(before - after) < 1e-3

    # natural-sized noise
    w3 = world(seed=5)
    rng = np.random.default_rng(11)
    xn = w3[6] + torch.tensor(rng.normal(scale=0.02, size=w3[6].shape), dtype=torch.float32)
    ii3, jj3, lo3, hi3, _ = build(impl, w3)
    yn, _ = impl.project_pairs(xn, ii3, jj3, lo3, hi3, iters=6)
    out["V2 noise of 0.02 A (inside measured crystal variation) is bit-identical"] = bool(torch.equal(yn, xn))

    def geom(y, nm, a, s, ch=0, r=2):
        A = {k: y[0, at(nm, a, s, ch, r, k)].numpy().astype(np.float64)
             for k in ("N", "CA", "C", "O", "CB", "OG", "P", "O1P", "O2P", "O3P")}
        return A

    # a stretched side chain comes back
    xs = x.clone()
    for k, far in (("CB", 2.6), ("OG", 3.4), ("P", 5.0)):
        xs[:, at(names, asym, resi, 0, 2, k)] = xs[:, i_ca] + torch.tensor(
            [far, 0.0, 0.0], dtype=xs.dtype)
    ys, _ = impl.project_pairs(xs, ii, jj, lo, hi, iters=PROD_ITERS)
    A = geom(ys, names, asym, resi)
    d = lambda p, q: float(np.linalg.norm(A[p] - A[q]))
    out["V4 a stretched CA-CB / CB-OG / OG-P comes back inside 0.12 A of ideal"] = bool(
        abs(d("CA", "CB") - GEOM["CA_CB"]) < 0.12 and abs(d("CB", "OG") - GEOM["CB_OG"]) < 0.12
        and abs(d("OG", "P") - GEOM["OG_P"]) < 0.12)

    # the carry failure mode: the whole phosphate 30 A away
    xf = x.clone()
    for k in ("P", "O1P", "O2P", "O3P"):
        xf[:, at(names, asym, resi, 0, 2, k)] += torch.tensor([30.0, 0.0, 0.0], dtype=xf.dtype)
    yf, _ = impl.project_pairs(xf, ii, jj, lo, hi, iters=PROD_ITERS)
    B = geom(yf, names, asym, resi)
    e = lambda p, q: float(np.linalg.norm(B[p] - B[q]))
    out["V10 a phosphate flung 30 A (the carry failure) is pulled back to a valid residue"] = bool(
        abs(e("OG", "P") - GEOM["OG_P"]) < 0.12 and all(abs(e("P", o) - GEOM["P_O"]) < 0.12
                                                        for o in ("O1P", "O2P", "O3P")))

    # a broken ANGLE with every bond length correct
    xa = x.clone()
    v = (x[0, i_p] - x[0, i_og]) / torch.linalg.norm(x[0, i_p] - x[0, i_og])
    u = (x[0, i_cb] - x[0, i_og]) / torch.linalg.norm(x[0, i_cb] - x[0, i_og])
    xa[:, i_p] = x[:, i_og] + (-u) * float(torch.linalg.norm(x[0, i_p] - x[0, i_og]))  # CB-OG-P -> 180
    ya, _ = impl.project_pairs(xa, ii, jj, lo, hi, iters=PROD_ITERS)
    C = geom(ya, names, asym, resi)
    ang = np.degrees(np.arccos(np.clip(
        (C["CB"] - C["OG"]) @ (C["P"] - C["OG"])
        / (np.linalg.norm(C["CB"] - C["OG"]) * np.linalg.norm(C["P"] - C["OG"])), -1, 1)))
    out["V5 a straightened CB-OG-P angle (180 deg) is restored towards 119 deg"] = bool(
        abs(ang - GEOM["a_CB_OG_P"]) < 12.0)

    # the production budget must actually satisfy the bands, not merely improve them
    worst = []
    for xc in (xs, xf):
        yc, _ = impl.project_pairs(xc, ii, jj, lo, hi, iters=PROD_ITERS)
        d = (yc[:, jj] - yc[:, ii]).norm(dim=-1)
        L = torch.as_tensor(lo, dtype=d.dtype)[None]
        H = torch.as_tensor(hi, dtype=d.dtype)[None]
        worst.append(float(torch.maximum(L - d, d - H).clamp_min(0).max()))
    out["V12 the production iteration budget leaves every band satisfied to 0.05 A"] = max(worst) < 0.05

    touched = np.unique(np.concatenate([ii, jj]))
    rest = ~np.isin(np.arange(len(names)), touched)
    out["V6 atoms in no pair, padded slots included, are bit-identical"] = bool(
        torch.equal(ys[:, rest], xs[:, rest]) and not real[touched].min() == False)

    w4 = world(with_long=True, seed=7)
    ii4, jj4, *_ = build(impl, w4)
    long_atoms = np.flatnonzero(w4[2] == 1)
    out["V8 a 35-residue chain is never constrained (peptides only)"] = bool(
        not np.isin(np.concatenate([ii4, jj4]), long_atoms).any())

    ysep = torch.cat([impl.project_pairs(xs[k:k + 1], ii, jj, lo, hi, iters=PROD_ITERS)[0]
                      for k in range(xs.shape[0])])
    out["V9 each sample is projected independently"] = bool(torch.allclose(ys, ysep, atol=1e-5))

    # the reference frame must not matter: only distances are read from ref_pos
    wa = world(seed=13, rotate_ref=False)
    wb = (wa[0].copy(), *wa[1:])
    Q = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    for u_ in np.unique(wb[1][wb[4]]):
        g = np.flatnonzero(wb[4] & (wb[1] == u_))
        wb[0][g] = wb[0][g] @ Q.T + 3.0
    la = build(impl, wa)[2]
    lb = build(impl, wb)[2]
    out["V11 rotating/translating a reference conformer leaves the bands unchanged"] = bool(
        np.allclose(la, lb, atol=1e-9))
    return out


def feats_path():
    """The REAL entry point: bonds_from_feats -> project with mode resid, on a feature dict of the
    same shape Boltz passes. The audit noted bonds_from_feats was never exercised by any test."""
    import os
    out = {}
    ref, uid, asym, resi, real, names, x = world(n_res=4, seed=21)
    n = len(names)
    tok = np.zeros((n, n), dtype=np.float32)
    tok[np.arange(n), np.arange(n)] = 1.0            # one token per atom: the modified-residue case
    chars = np.zeros((n, 4), dtype=np.int64)
    for i, nm in enumerate(names):
        for j, c in enumerate(str(nm)[:4]):
            chars[i, j] = ord(c) - 32
    feats = {
        "atom_to_token": torch.tensor(tok)[None],
        "asym_id": torch.tensor(asym)[None],
        "residue_index": torch.tensor(resi)[None],
        "ref_atom_name_chars": torch.tensor(chars)[None],
        "atom_pad_mask": torch.tensor(real)[None],
        "ref_pos": torch.tensor(ref, dtype=torch.float32)[None],
        "ref_space_uid": torch.tensor(uid)[None],
    }
    keep = {k: os.environ.get(k) for k in ("BOLTZ_BOND_PROJECT", "BOLTZ_BOND_SIGMA_MAX")}
    try:
        os.environ["BOLTZ_BOND_PROJECT"] = "resid"
        os.environ["BOLTZ_BOND_SIGMA_MAX"] = "30"
        cfg = bp.config_from_env()
        bonds = bp.bonds_from_feats(feats, cfg["classes"], context="feats")
        out["T1 bonds_from_feats builds resid, plane and cn for a one-token-per-atom record"] = (
            set(bonds) == {"resid", "plane", "cn"} and bonds["resid"][0].size > 0
            and bonds["plane"][0].shape[1] == 5 and bonds["cn"][0].size == 3)
        # NOTE: this toy world places each residue independently, so its C(i)-N(i+1) is 2.45 A and
        # the plane stage rightly rewrites every unit -- bit-identity is not the property to ask of
        # it here (V1 covers that for the residue bands). What must hold is that one pass REACHES a
        # fixed point: the bands are satisfied and a second pass does nothing.
        y, st = bp.project(x, bonds, cfg["classes"], cfg["iters"])
        y2, st2 = bp.project(y, bonds, cfg["classes"], cfg["iters"])
        ri, rj, rlo, rhi, _ = bonds["resid"]
        d = (y[:, rj] - y[:, ri]).norm(dim=-1)
        L = torch.as_tensor(rlo, dtype=d.dtype)[None]
        H = torch.as_tensor(rhi, dtype=d.dtype)[None]
        worst_band = float(torch.maximum(L - d, d - H).clamp_min(0).max())
        ci, cj = bonds["cn"]
        cnl = (y[:, cj] - y[:, ci]).norm(dim=-1)
        out["T2 one pass of resid+plane+cn satisfies every band and is a fixed point"] = bool(
            worst_band < 0.05 and float(cnl.min()) >= 1.29 and float(cnl.max()) <= 1.37
            and st2["max_disp"] < 0.01)
        xb = x.clone()
        i_p = at(names, asym, resi, 0, 2, "P")
        xb[:, i_p] += torch.tensor([9.0, 0.0, 0.0], dtype=xb.dtype)
        yb, stb = bp.project(xb, bonds, cfg["classes"], cfg["iters"])
        dp = float(torch.linalg.norm(yb[0, i_p] - yb[0, at(names, asym, resi, 0, 2, "OG")]))
        out["T3 ... and a 9 A phosphate displacement is brought back to a 1.6 A O-P bond"] = abs(dp - GEOM["OG_P"]) < 0.12
        out["T4 project reports a non-zero max_disp when it moved something"] = stb["max_disp"] > 1.0
        lens = bp.lengths(y, bonds)
        out["T5 lengths() covers resid and cn and skips the plane entry"] = (
            set(lens) == {"resid", "cn"} and lens["resid"].shape[-1] == bonds["resid"][0].size)
        out["T6 violations() still reads the cn class through the same bonds dict"] = int(
            bp.violations(y, bonds).max()) == 0

        # A reference conformer whose BACKBONE disagrees with the rigid plane's template is the
        # case the ownership split exists for: the plane wants N-CA at 1.458 and the conformer
        # says 1.60. Whoever owns the distance, the loop must still settle.
        ref2 = ref.copy()
        for u in np.unique(uid[real]):
            g = np.flatnonzero(real & (uid == u))
            nm = {str(names[a]): a for a in g}
            for a, b_, scale in (("N", "CA", 1.10), ("CA", "C", 1.10)):
                v = ref2[nm[b_]] - ref2[nm[a]]
                ref2[nm[b_]] = ref2[nm[a]] + v * scale
        feats2 = dict(feats, ref_pos=torch.tensor(ref2, dtype=torch.float32)[None])
        bonds2 = bp.bonds_from_feats(feats2, cfg["classes"], context="feats2")
        z1, _ = bp.project(x, bonds2, cfg["classes"], cfg["iters"])
        z2, zst = bp.project(z1, bonds2, cfg["classes"], cfg["iters"])
        zi, zj = bonds2["cn"]
        zl = (z1[:, zj] - z1[:, zi]).norm(dim=-1)
        out["T7 a reference backbone disagreeing with the plane template still settles"] = bool(
            zst["max_disp"] < 0.02 and float(zl.min()) >= 1.29 and float(zl.max()) <= 1.37)
        out["T8 ... and C-N lands on the plane's own target, not a compromise with the bands"] = bool(
            abs(float(zl.min()) - 1.329) < 0.005 and abs(float(zl.max()) - 1.329) < 0.005)
    finally:
        for k, v in keep.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v
    return out


def trace_path():
    """The trace must be OFF by default (production bit-identity) and must not change the result."""
    import io
    import os
    from contextlib import redirect_stdout
    out = {}
    ref, uid, asym, resi, real, names, x = world(n_res=4, seed=31)
    cls = bp.atom_classes(asym, resi, names, real)
    out["X1 atom_classes labels backbone, side chain and phosphate of a peptide chain"] = bool(
        cls[at(names, asym, resi, 0, 2, "CA")] == 1 and cls[at(names, asym, resi, 0, 2, "OG")] == 2
        and cls[at(names, asym, resi, 0, 2, "P")] == 3 and cls[at(names, asym, resi, 0, 2, "O1P")] == 3)
    long_ref, long_uid, long_asym, long_resi, long_real, long_names, _ = world(with_long=True, seed=32)
    lc = bp.atom_classes(long_asym, long_resi, long_names, long_real)
    out["X2 a 35-residue chain is class 0 (receptor), never peptide"] = bool(
        (lc[long_asym == 1] == 0).all())
    n = len(names)
    tok = np.zeros((n, n), dtype=np.float32)
    tok[np.arange(n), np.arange(n)] = 1.0
    chars = np.zeros((n, 4), dtype=np.int64)
    for i, nm in enumerate(names):
        for j, c in enumerate(str(nm)[:4]):
            chars[i, j] = ord(c) - 32
    feats = {
        "atom_to_token": torch.tensor(tok)[None], "asym_id": torch.tensor(asym)[None],
        "residue_index": torch.tensor(resi)[None], "ref_atom_name_chars": torch.tensor(chars)[None],
        "atom_pad_mask": torch.tensor(real)[None],
        "ref_pos": torch.tensor(ref, dtype=torch.float32)[None],
        "ref_space_uid": torch.tensor(uid)[None],
    }
    keep = {k: os.environ.get(k) for k in ("BOLTZ_BOND_PROJECT", "BOLTZ_BOND_SIGMA_MAX", "BOLTZ_BOND_TRACE")}
    try:
        os.environ["BOLTZ_BOND_PROJECT"] = "resid"
        os.environ["BOLTZ_BOND_SIGMA_MAX"] = "30"
        os.environ.pop("BOLTZ_BOND_TRACE", None)
        cfg = bp.config_from_env()
        b_off = bp.bonds_from_feats(feats, cfg["classes"], context="off")
        buf = io.StringIO()
        with redirect_stdout(buf):
            y_off, _ = bp.project(x, b_off, cfg["classes"], cfg["iters"])
        out["X3 the trace is off by default: no _meta key and nothing printed"] = (
            "_meta" not in b_off and "bondtrace" not in buf.getvalue())
        os.environ["BOLTZ_BOND_TRACE"] = "1"
        b_on = bp.bonds_from_feats(feats, cfg["classes"], context="on")
        buf2 = io.StringIO()
        with redirect_stdout(buf2):
            y_on, _ = bp.project(x, b_on, cfg["classes"], cfg["iters"])
        out["X4 the trace prints one line and does NOT change the coordinates"] = bool(
            torch.equal(y_on, y_off) and buf2.getvalue().count("[bondtrace]") == 1)
        out["X5 ... and reports sigma as nan rather than guessing when the caller has none"] = (
            "sigma=nan" in buf2.getvalue())
        out["X6 lengths() ignores the _meta entry"] = set(bp.lengths(y_on, b_on)) == {"resid", "cn"}
    finally:
        for k, v in keep.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v
    return out


def refusals():
    out = {}

    def refuses(f):
        try:
            f()
        except ValueError:
            return True
        return False

    w = world()
    ref, uid, asym, resi, real, names, x = w
    out["R1 refuses when no chain is short enough"] = refuses(
        lambda: bp.build_residue_pairs(ref, uid, asym, resi, real, max_residues=0, context="t"))
    zero = ref.copy()
    zero[np.flatnonzero(uid == 0)] = 0.0
    out["R2 refuses a degenerate (all-identical) reference conformer"] = refuses(
        lambda: bp.build_residue_pairs(zero, uid, asym, resi, real, context="t"))
    nan = ref.copy()
    nan[int(np.flatnonzero(uid == 1)[0])] = np.nan
    out["R3 refuses a non-finite reference conformer"] = refuses(
        lambda: bp.build_residue_pairs(nan, uid, asym, resi, real, context="t"))
    bad = uid.copy()
    bad[np.flatnonzero(resi == 2)] = 0          # one uid spanning two residues
    out["R4 refuses a ref_space_uid spanning two residues"] = refuses(
        lambda: bp.build_residue_pairs(ref, bad, asym, resi, real, context="t"))
    out["R5 refuses when the arrays disagree in length"] = refuses(
        lambda: bp.build_residue_pairs(ref[:-1], uid, asym, resi, real, context="t"))
    far = ref.copy() * 100.0                    # no atom within the covalent cutoff -> no pair
    out["R6 refuses when no 1-2 or 1-3 pair is found"] = refuses(
        lambda: bp.build_residue_pairs(far, uid, asym, resi, real, context="t"))
    import os
    keep = {k: os.environ.get(k) for k in ("BOLTZ_BOND_PROJECT", "BOLTZ_BOND_SIGMA_MAX")}
    try:
        os.environ["BOLTZ_BOND_PROJECT"] = "resid"
        os.environ["BOLTZ_BOND_SIGMA_MAX"] = "30"
        cfg = bp.config_from_env()
        out["R7 resid mode selects resid + plane + cn"] = cfg["classes"] == ("resid", "plane", "cn")
    finally:
        for k, v in keep.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v
    return out


class Impl:
    build_residue_pairs = staticmethod(bp.build_residue_pairs)
    project_pairs = staticmethod(bp.project_pairs)


def main():
    failed = 0
    print("properties on the real module:")
    for k, ok in {**properties(Impl), **feats_path(), **trace_path(), **refusals()}.items():
        print(f"  {'ok  ' if ok else 'FAIL'} {k}")
        failed += (not ok)

    print("\nmutants (each must break at least one property):")
    real_build, real_proj = bp.build_residue_pairs, bp.project_pairs

    def run(label, impl):
        nonlocal failed
        try:
            res = properties(impl)
            caught = [k.split()[0] for k, ok in res.items() if not ok]
        except Exception as e:
            caught = [f"crash:{type(e).__name__}"]
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught[:5]) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += (not caught)

    class WideCut(Impl):
        build_residue_pairs = staticmethod(
            lambda *a, **k: real_build(*a, **{**k, "bond_max": 2.6}))

    class WideTol(Impl):
        build_residue_pairs = staticmethod(
            lambda *a, **k: real_build(*a, **{**k, "tol12": 1.0, "tol13": 1.5}))

    class ZeroTol(Impl):
        build_residue_pairs = staticmethod(
            lambda *a, **k: real_build(*a, **{**k, "tol12": 0.0, "tol13": 0.0}))

    class No13(Impl):
        @staticmethod
        def build_residue_pairs(*a, **k):
            ii, jj, lo, hi, t = real_build(*a, **k)
            m = ~t
            return ii[m], jj[m], lo[m], hi[m], t[m]

    class AllPairs(Impl):
        """every pair inside the residue, 1-4 included: torsions frozen"""
        @staticmethod
        def build_residue_pairs(ref_pos, space_uid, asym_id, residue_index, real, **k):
            ref = np.asarray(ref_pos, float); uid = np.asarray(space_uid).ravel()
            realm = np.asarray(real, bool)
            ii, jj, lo, hi, t = [], [], [], [], []
            for u in np.unique(uid[realm]):
                g = np.flatnonzero(realm & (uid == u))
                if g.size < 3 or int(np.asarray(asym_id)[g[0]]) == 1:
                    continue
                D = np.linalg.norm(ref[g][:, None] - ref[g][None], axis=-1)
                a, b = np.where(np.triu(D > 0.1, 1))
                for p, q in zip(a, b):
                    ii.append(int(g[p])); jj.append(int(g[q]))
                    lo.append(D[p, q] - 0.22); hi.append(D[p, q] + 0.22); t.append(True)
            return (np.array(ii, dtype=np.int64), np.array(jj, dtype=np.int64),
                    np.array(lo), np.array(hi), np.array(t, bool))

    class PadIncluded(Impl):
        build_residue_pairs = staticmethod(
            lambda ref, uid, asym, resi, real, **k: real_build(ref, uid, asym, resi,
                                                               np.ones_like(np.asarray(real, bool)), **k))

    class PositionsNotIndices(Impl):
        """uses the position within the group instead of the atom index"""
        @staticmethod
        def build_residue_pairs(ref_pos, space_uid, asym_id, residue_index, real, **k):
            ii, jj, lo, hi, t = real_build(ref_pos, space_uid, asym_id, residue_index, real, **k)
            return np.arange(len(ii)) % 10, (np.arange(len(jj)) + 1) % 10, lo, hi, t

    class NoWeight(Impl):
        @staticmethod
        def project_pairs(x, ii, jj, lo, hi, iters=6):
            import torch
            xx = x.clone()
            I, J = torch.as_tensor(ii), torch.as_tensor(jj)
            L = torch.as_tensor(np.asarray(lo), dtype=x.dtype)
            H = torch.as_tensor(np.asarray(hi), dtype=x.dtype)
            for _ in range(int(iters)):
                d = xx[:, J] - xx[:, I]
                r = d.norm(dim=-1, keepdim=True).clamp_min(1e-8)
                tgt = torch.maximum(torch.minimum(r, H[None, :, None]), L[None, :, None])
                corr = 0.5 * (r - tgt) / r * d
                acc = torch.zeros_like(xx)
                acc.index_add_(1, I, corr)
                acc.index_add_(1, J, -corr)
                xx = xx + acc
            return xx, 0.0

    class OneIter(Impl):
        project_pairs = staticmethod(lambda x, ii, jj, lo, hi, iters=6: real_proj(x, ii, jj, lo, hi, iters=1))

    run("covalent cutoff 2.6 A (1-3 pairs read as bonds)", WideCut)
    run("tolerance 1.0 / 1.5 A (gross breakage left alone)", WideTol)
    run("zero tolerance (valid geometry rewritten)", ZeroTol)
    run("1-3 pairs dropped (angles unconstrained)", No13)
    run("ALL intra-residue pairs, 1-4 included (torsions frozen)", AllPairs)
    run("padded slots treated as real", PadIncluded)
    run("group position used as the atom index", PositionsNotIndices)
    run("no division by the per-atom pair count (overshoot)", NoWeight)
    run("a single pair iteration", OneIter)

    # the ownership split (plane-owned pairs removed from the residue bands) is what makes the
    # combined path converge; without it the two stages fight. Only the feats path can see that.
    real_drop = bp.drop_pairs_in_units
    try:
        bp.drop_pairs_in_units = lambda ii, jj, lo, hi, t, units, context="": (ii, jj, lo, hi, t)
        res = feats_path()
        caught = [k.split()[0] for k, ok in res.items() if not ok]
    except Exception as e:
        caught = [f"crash:{type(e).__name__}"]
    finally:
        bp.drop_pairs_in_units = real_drop
    print(f"  mutant: {'plane-owned pairs left in the residue bands':<58} "
          f"{'caught by ' + ', '.join(caught[:5]) if caught else 'NOT CAUGHT  <-- hole'}")
    failed += (not caught)
    print("FAILED" if failed else "all properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
