#!/usr/bin/env python3
"""Properties of the rigid peptide-plane projection, each named for the bug it catches, plus
mutants that must each be caught. Needs numpy and torch.

The test chains are built by NeRF internal-coordinate placement (independent of the module's
template construction), and every check uses separately written dihedral / distance code with
the ideal numbers typed out again here, so agreement means the projection reaches the right
geometry, not that it agrees with itself.

Run:  python3 -I tests/test_peptide_plane.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import bond_projection as bp  # noqa: E402

CN, CO, CAC, NCA = 1.329, 1.231, 1.525, 1.458
A_CACN, A_OCN, A_CNCA, A_NCAC = 116.2, 123.7, 121.7, 111.0


def nerf(a, b, c, length, angle_deg, dihedral_deg):
    th, ph = np.radians(angle_deg), np.radians(dihedral_deg)
    bc = (c - b) / np.linalg.norm(c - b)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    d = np.array([-length * np.cos(th), length * np.sin(th) * np.cos(ph), length * np.sin(th) * np.sin(ph)])
    return c + d[0] * bc + d[1] * m + d[2] * n


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


def ang(a, b, c):
    u, v = a - b, c - b
    return np.degrees(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)))


def chain(n_res, omegas, asym=0, start=1, origin=(0.0, 0.0, 0.0), skip=()):
    """Backbone N, CA, C, O (+CB) per residue. omegas[i] is the omega of junction i -> i+1."""
    N = [np.array(origin, float)]
    CA = [N[0] + np.array([NCA, 0.0, 0.0])]
    C = [CA[0] + CAC * np.array([np.cos(np.radians(180 - A_NCAC)), np.sin(np.radians(180 - A_NCAC)), 0.0])]
    for i in range(n_res - 1):
        N.append(nerf(N[i], CA[i], C[i], CN, A_CACN, 140.0))
        CA.append(nerf(CA[i], C[i], N[i + 1], NCA, A_CNCA, omegas[i]))
        C.append(nerf(C[i], N[i + 1], CA[i + 1], CAC, A_NCAC, -120.0))
    rows = []
    for i in range(n_res):
        r = start + i + sum(1 for s in skip if s <= i)
        nxt = N[i + 1] if i + 1 < n_res else N[i] + np.array([1.0, 1.0, 1.0])
        u = (nxt - C[i]) / np.linalg.norm(nxt - C[i])
        v = (CA[i] - C[i]) / np.linalg.norm(CA[i] - C[i])
        nrm = np.cross(u, v)
        nrm /= np.linalg.norm(nrm)
        perp = np.cross(nrm, u)
        O = C[i] + CO * (np.cos(np.radians(A_OCN)) * u - np.sin(np.radians(A_OCN)) * perp)
        CB = CA[i] + np.array([0.0, 0.0, 1.5])
        for nm, xyz in (("N", N[i]), ("CA", CA[i]), ("C", C[i]), ("O", O), ("CB", CB)):
            rows.append((asym, r, nm, xyz))
    return rows


def world(seed=0, noise=0.0, n_samples=3, omegas=(180.0,) * 5, with_long=False, with_pad=True):
    rng = np.random.default_rng(seed)
    rows = chain(6, omegas)
    if with_long:                                 # a 35-residue "receptor" chain, twisted, far away
        rows += chain(35, [100.0] * 34, asym=1, origin=(60.0, 0.0, 0.0))
    n_real = len(rows)
    order = np.random.default_rng(777).permutation(n_real)          # fixed, independent of `seed`
    rows = [rows[i] for i in order]
    asym = [r[0] for r in rows]; resi = [r[1] for r in rows]; names = [r[2] for r in rows]
    xyz = [r[3] for r in rows]
    real = [True] * n_real
    if with_pad:                                  # a fake unit in padded slots, 5 atoms far away
        for nm, rr, x in (("CA", 1, 0.0), ("C", 1, 1.5), ("O", 1, 2.0), ("N", 2, 2.9), ("CA", 2, 4.0)):
            asym.append(9); resi.append(rr); names.append(nm); xyz.append(np.array([200.0 + x, 0.0, 0.0]))
            real.append(False)
    X = np.stack([np.array(xyz) + noise * rng.normal(size=(len(xyz), 3)) for _ in range(n_samples)])
    return np.array(asym), np.array(resi), np.array(names, dtype=object), np.array(real), torch.tensor(X, dtype=torch.float32)


def junction_geometry(x, names, asym, resi, chain_id=0, n=6):
    """omega, C-N, CA-CA, CA-C-N for every junction of one sample, from separately written code."""
    def at(r, nm):
        return x[np.flatnonzero((asym == chain_id) & (resi == r) & (names == nm))[0]]
    out = []
    for r in range(1, n):
        out.append((dihedral(at(r, "CA"), at(r, "C"), at(r + 1, "N"), at(r + 1, "CA")),
                    np.linalg.norm(at(r, "C") - at(r + 1, "N")),
                    np.linalg.norm(at(r, "CA") - at(r + 1, "CA")),
                    ang(at(r, "CA"), at(r, "C"), at(r + 1, "N"))))
    return out


def properties(impl):
    out = {}
    asym, resi, names, real, x0 = world(0)
    units, parity = impl.build_units(asym, resi, names, real, 30, "t")
    bonds_ok = units.shape == (5, 5)
    out["U0 finds the 5 peptide units of a 6-residue chain (and none in the padded fake)"] = bool(bonds_ok)

    y, _ = impl.project_planes(x0, units, parity, tol=0.08, iters=4)
    out["U1 an ideal trans chain is returned bit-identical"] = bool(torch.equal(y, x0))

    _, _, _, _, xn = world(0, noise=0.02)
    yn, _ = impl.project_planes(xn, units, parity, tol=0.08, iters=4)
    out["U3 natural-sized noise (0.02 A) is left bit-identical (no flattening of valid variation)"] = bool(torch.equal(yn, xn))

    a2, r2, n2, re2, xt = world(1, omegas=(180.0, 120.0, 180.0, 90.0, 180.0))
    u2, p2 = impl.build_units(a2, r2, n2, re2, 30, "t")
    yt, st = impl.project_planes(xt, u2, p2, tol=0.08, iters=6)
    worst = {"omega": 0.0, "cn": 0.0, "caca": 0.0, "angle": 0.0}
    for s in range(yt.shape[0]):
        for om, cn, caca, a in junction_geometry(yt[s].numpy().astype(np.float64), n2, a2, r2):
            worst["omega"] = max(worst["omega"], 180.0 - abs(om))
            worst["cn"] = max(worst["cn"], abs(cn - CN))
            worst["caca"] = max(worst["caca"], abs(caca - 3.80))
            worst["angle"] = max(worst["angle"], abs(a - A_CACN))
    out["U2 twisted junctions (omega 120 and 90) come back to trans within 6 deg"] = worst["omega"] < 6.0
    out["U2b ... with C-N within 0.02 A, CA-CA within 0.25 A and CA-C-N within 4 deg of ideal"] = bool(
        worst["cn"] < 0.02 and worst["caca"] < 0.25 and worst["angle"] < 4.0)

    touched = ~np.isin(np.arange(len(names)), np.unique(u2))
    out["U4 atoms in no unit (side chains, chain ends, padded slots) are bit-identical"] = bool(torch.equal(yt[:, touched], xt[:, touched]))

    # a long twisted chain is not a peptide: never projected
    a3, r3, n3, re3, xl = world(2, omegas=(180.0, 120.0, 180.0, 90.0, 180.0), with_long=True)
    u3, p3 = impl.build_units(a3, r3, n3, re3, 30, "t")
    yl, _ = impl.project_planes(xl, u3, p3, tol=0.08, iters=4)
    long_atoms = np.flatnonzero(a3 == 1)
    out["U9 a 35-residue chain is never projected (peptides only)"] = bool(torch.equal(yl[:, long_atoms], xl[:, long_atoms]) and not np.isin(u3, long_atoms).any())

    # batch independence
    ys = torch.cat([impl.project_planes(xt[s:s + 1], u2, p2, tol=0.08, iters=6)[0] for s in range(xt.shape[0])])
    out["U6 each sample is projected independently"] = bool(torch.allclose(yt, ys, atol=1e-5))

    # a single isolated unit: centroid preserved, and a second application changes nothing
    rows = chain(2, (110.0,))
    a4 = np.array([r[0] for r in rows]); r4 = np.array([r[1] for r in rows]); n4 = np.array([r[2] for r in rows], dtype=object)
    x4 = torch.tensor(np.stack([np.array([r[3] for r in rows])]), dtype=torch.float32)
    re4 = np.ones(len(rows), bool)
    u4, p4 = impl.build_units(a4, r4, n4, re4, 30, "t")
    y4, _ = impl.project_planes(x4, u4, p4, tol=0.08, iters=1)
    c0, c1 = x4[0, u4[0]].mean(0), y4[0, u4[0]].mean(0)
    out["U5 an isolated unit keeps its centroid"] = bool(torch.allclose(c0, c1, atol=1e-4))
    y4b, _ = impl.project_planes(y4, u4, p4, tol=0.08, iters=1)
    out["U8 projecting an isolated unit twice changes nothing"] = bool(torch.equal(y4, y4b))

    # a residue-number gap breaks the unit (no unit spans a missing residue)
    rows = chain(5, (180.0,) * 4, skip=(2,))       # residues 1,2,4,5,6
    a5 = np.array([r[0] for r in rows]); r5 = np.array([r[1] for r in rows]); n5 = np.array([r[2] for r in rows], dtype=object)
    u5, _p5 = impl.build_units(a5, r5, n5, np.ones(len(rows), bool), 30, "t")
    out["U7 no unit spans a residue-number gap (3 units from residues 1,2,4,5,6)"] = u5.shape[0] == 3
    return out


def refusals():
    out = {}
    asym, resi, names, real, _ = world(0)

    def refuses(f):
        try:
            f()
        except ValueError:
            return True
        return False

    out["R1 refuses when no chain is short enough to hold a unit"] = refuses(lambda: bp.build_units(asym, resi, names, real, 3, "t"))
    dup = names.copy()
    k = int(np.flatnonzero((names == "CB") & (asym == 0) & (resi == 2))[0])
    dup[k] = "CA"
    out["R2 refuses two real atoms with one identity"] = refuses(lambda: bp.build_units(asym, resi, dup, real, 30, "t"))
    import os
    keep = os.environ.pop("BOLTZ_BOND_PROJECT", None), os.environ.pop("BOLTZ_BOND_SIGMA_MAX", None)
    try:
        os.environ["BOLTZ_BOND_PROJECT"] = "plane"
        os.environ["BOLTZ_BOND_SIGMA_MAX"] = "30"
        cfg = bp.config_from_env()
        out["R3 plane mode is recognised and uses the plane class"] = cfg["classes"] == ("plane",) and cfg["iters"] == 4
    finally:
        for k2, v in zip(("BOLTZ_BOND_PROJECT", "BOLTZ_BOND_SIGMA_MAX"), keep):
            os.environ.pop(k2, None)
            if v is not None:
                os.environ[k2] = v
    return out


class Impl:
    build_units = staticmethod(bp.build_units)
    project_planes = staticmethod(bp.project_planes)


def main():
    failed = 0
    print("properties on the real module:")
    for k, ok in {**properties(Impl), **refusals()}.items():
        print(f"  {'ok  ' if ok else 'FAIL'} {k}")
        failed += (not ok)

    print("\nmutants (each must break at least one property):")
    real_tpl, real_fit, real_bu, real_pp = bp.PLANE_TEMPLATE.copy(), bp._fit_template, bp.build_units, bp.project_planes

    def run(label, setup, impl=Impl):
        nonlocal failed
        try:
            setup()
            res = properties(impl)
            caught = [k.split()[0] for k, ok in res.items() if not ok]
        except Exception as e:
            caught = [f"crash:{type(e).__name__}"]
        finally:
            bp.PLANE_TEMPLATE = real_tpl.copy(); bp._fit_template = real_fit
            bp.build_units = real_bu; bp.project_planes = real_pp
        print(f"  mutant: {label:<56} {'caught by ' + ', '.join(caught[:5]) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += (not caught)

    def cis():
        t = bp.PLANE_TEMPLATE.copy(); t[4, 1] = -t[4, 1]; bp.PLANE_TEMPLATE = t

    def short_cn():
        t = bp.PLANE_TEMPLATE.copy(); t[3, 0] = 1.55; bp.PLANE_TEMPLATE = t

    class NoTol(Impl):
        project_planes = staticmethod(lambda x, u, p, tol=0.08, iters=4: real_pp(x, u, p, tol=-1.0, iters=iters))

    class OneParity(Impl):
        project_planes = staticmethod(lambda x, u, p, tol=0.08, iters=4: real_pp(x, u, np.zeros_like(p), tol=tol, iters=iters))

    class OneIter(Impl):
        project_planes = staticmethod(lambda x, u, p, tol=0.08, iters=4: real_pp(x, u, p, tol=tol, iters=1))

    class AllChains(Impl):
        build_units = staticmethod(lambda a, r, n, re, m, c: real_bu(a, r, n, re, 10**6, c))

    class PadIncluded(Impl):
        build_units = staticmethod(lambda a, r, n, re, m, c: real_bu(a, r, n, np.ones_like(re), m, c))

    class SkipEven(Impl):
        project_planes = staticmethod(lambda x, u, p, tol=0.08, iters=4: real_pp(x, u[p == 1], p[p == 1], tol=tol, iters=iters))

    def no_centroid():
        orig = real_fit

        def fit(P):
            f, r = orig(P)
            return f - P.double().mean(1, keepdim=True).to(f.dtype) * 0 - f.mean(1, keepdim=True) + 0.0, r   # centroid moved to origin
        bp._fit_template = fit

    run("template: CA(i+1) on the CIS side", cis)
    run("template: C-N bond 1.55 A instead of 1.329", short_cn)
    run("no tolerance: every unit is always rewritten", lambda: None, NoTol)
    run("only one parity of units is projected", lambda: None, OneParity)
    run("odd units never projected (only parity 1)", lambda: None, SkipEven)
    run("a single iteration (shared CAs unresolved)", lambda: None, OneIter)
    run("receptor-length chains are projected too", lambda: None, AllChains)
    run("padded slots treated as real atoms", lambda: None, PadIncluded)
    run("fitted unit's centroid moved to the origin", no_centroid)
    print("FAILED" if failed else "all properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
