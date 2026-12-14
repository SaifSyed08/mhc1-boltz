#!/usr/bin/env python3
"""Properties of rigid-motion removal and phosphate carry in contrast guidance, with mutants.

Independent check for rigid removal: for a = Q (b + e) + t with SMALL non-rigid e, the delta
must be -(the non-rigid part of e), where the rigid part of e is found here by a separate
least-squares fit of a small rotation vector and translation (omega x r + t), NOT by Kabsch.
The two derivations agree only if the SVD code is right, including the sign.

Run:  python3 -I tests/test_contrast_rigid_carry.py     (numpy and torch)
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import contrast_guidance as cg  # noqa: E402


def rot(seed, angle_deg):
    rng = np.random.default_rng(seed)
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    th = np.radians(angle_deg)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * (K @ K)


def world(seed=0, n=40, m=2, e_scale=0.0, angle=25.0):
    rng = np.random.default_rng(seed)
    b = rng.normal(size=(m, n, 3)) * 8.0
    e = rng.normal(size=(m, n, 3)) * e_scale
    a = np.stack([(b[k] + e[k]) @ rot(seed + k, angle).T + rng.normal(size=3) * 3.0 for k in range(m)])
    return b, a, e


def to(backend, x):
    return torch.tensor(x, dtype=torch.float64) if backend == "torch" else np.asarray(x, dtype=np.float64)


def arr(x):
    return x.detach().numpy() if hasattr(x, "detach") else np.asarray(x)


def nonrigid_part(b, e):
    """e minus its best small rigid motion (t + omega x r), by an independent least squares."""
    out = []
    for k in range(b.shape[0]):
        r = b[k] - b[k].mean(0)
        n = r.shape[0]
        A = np.zeros((3 * n, 6))
        for i in range(n):
            A[3 * i:3 * i + 3, :3] = np.eye(3)
            A[3 * i:3 * i + 3, 3:] = -np.array([[0, -r[i, 2], r[i, 1]], [r[i, 2], 0, -r[i, 0]], [-r[i, 1], r[i, 0], 0]])
        sol, *_ = np.linalg.lstsq(A, e[k].reshape(-1), rcond=None)
        out.append(e[k] - (A @ sol).reshape(n, 3))
    return np.stack(out)


def rigid_properties(backend):
    out = {}
    idx = np.arange(40)
    # K1: a pure rigid motion of b leaves nothing (rotation + translation both removed)
    b, a, _ = world(0, e_scale=0.0, angle=140.0)
    d = arr(cg.contrast_delta(to(backend, b), to(backend, a), idx, idx, remove_rigid=True))
    out["K1 a pure rigid motion (140 deg + translation) leaves a zero delta"] = bool(np.abs(d).max() < 1e-9)
    # K2: a known non-rigid perturbation comes back as -(its non-rigid part)
    b, a, e = world(1, e_scale=0.02, angle=60.0)
    d = arr(cg.contrast_delta(to(backend, b), to(backend, a), idx, idx, remove_rigid=True))
    out["K2 delta equals minus the independently derived non-rigid part"] = bool(np.abs(d + nonrigid_part(b, e)).max() < 5e-3)
    # K3: the default path is the original formula, bit for bit
    b, a, _ = world(2, e_scale=0.3)
    B, A = to(backend, b), to(backend, a)
    old = (B - A) - (B - A).mean(1, keepdim=True) if backend == "torch" else (B - A) - (B - A).mean(1, keepdims=True)
    out["K3 default (no rigid removal) is unchanged"] = bool(np.array_equal(arr(cg.contrast_delta(B, A, idx, idx)), arr(old)))
    # K4: a MIRROR IMAGE is not undone (proper rotations only)
    b, _, _ = world(3, e_scale=0.0)
    mir = b * np.array([1.0, 1.0, -1.0])
    d = arr(cg.contrast_delta(to(backend, b), to(backend, mir), idx, idx, remove_rigid=True))
    out["K4 a mirror image is not fitted away (no reflections)"] = bool(np.abs(d).max() > 1.0)
    # K5: indices are honoured (shared subset, partner order differs)
    b, a, _ = world(4, e_scale=0.0, angle=30.0)
    perm = np.random.default_rng(9).permutation(40)
    ia = np.argsort(perm)                     # a_perm[perm[i]] = a[i]
    a_perm = a[:, ia][:, np.argsort(ia)] if False else a[:, np.argsort(perm)]
    d = arr(cg.contrast_delta(to(backend, b), to(backend, a_perm), idx, perm, remove_rigid=True))
    out["K5 the index mapping is respected (shuffled partner, pure rigid -> zero)"] = bool(np.abs(d).max() < 1e-9)
    return out


def carry_world(backend, seed=0):
    """B: 6 real atoms (idx 0-4 shared with A, 5 = a 'phosphate' atom with no counterpart,
    attached to atom 2) + 2 pad atoms. Atom 5 is nearest, in the REFERENCE conformer, to atom 2
    (same residue 0); atom 4 sits in residue 1 and is nearer in index/space to atom 5 than atom 2
    is in a naive ordering."""
    rng = np.random.default_rng(seed)
    ref = np.array([[0, 0, 0], [1.5, 0, 0], [3.0, 0, 0], [4.5, 0, 0], [3.2, 1.4, 0], [3.0, 1.6, 0], [9, 9, 9], [8, 9, 9]], float)
    # residues: atoms 0-2 and 5 in residue 0; atoms 3-4 in residue 1; pad atoms 6,7 elsewhere
    uid = np.array([0, 0, 0, 1, 1, 0, 9, 9])
    real = np.array([True] * 6 + [False] * 2)
    idx_b = np.array([0, 1, 2, 3, 4])
    return ref, uid, real, idx_b


def carry_properties(backend):
    out = {}
    ref, uid, real, idx_b = carry_world(backend)
    u, par = cg.carry_map(ref, uid, real, idx_b)
    out["G1 the unshared atom is mapped, once, and the pad atoms are not"] = bool(list(u) == [5])
    # atom 5 (residue 0): nearest shared in residue 0 is atom 2 (1.6 A... check): distance to 2 is 1.6, to 1 is ~2.2
    out["G2 the parent is the nearest shared atom IN ITS OWN RESIDUE (not the nearer atom 4 of another residue)"] = bool(idx_b[par[0]] == 2)

    rng = np.random.default_rng(5)
    M, N = 3, 8
    den_b = to(backend, rng.normal(size=(M, N, 3)) * 5)
    delta_src = to(backend, rng.normal(size=(M, 5, 3)))
    class FakeA:  # denoiser for A returns den_b[shared] - delta_src, so delta == delta_src (no mean removal)
        pass
    idx_a = idx_b
    def denoise_a(x_a):
        full = den_b.clone() if backend == "torch" else den_b.copy()
        full[:, idx_b] = den_b[:, idx_b] - delta_src
        return full
    xb = den_b
    out_g, delta = cg.guide(xb, den_b, denoise_a, idx_b, idx_a, N, 2.0, remove_mean=False, carry=(u, par))
    ob, db = arr(out_g), arr(den_b)
    ds = arr(delta_src)
    shared_ok = np.allclose(ob[:, idx_b] - db[:, idx_b], 2.0 * ds, atol=1e-9)
    carried_ok = np.allclose(ob[:, 5] - db[:, 5], 2.0 * ds[:, par[0]], atol=1e-9)
    rest_ok = np.array_equal(ob[:, 6:], db[:, 6:])
    out["G3 shared atoms move by w*delta"] = bool(shared_ok)
    out["G4 the carried atom moves by exactly w * its parent's delta"] = bool(carried_ok)
    out["G5 pad atoms are bit-identical"] = bool(rest_ok)
    # the covalent bond to the parent is preserved by the carry: |x5 - x2| unchanged
    before = np.linalg.norm(db[:, 5] - db[:, 2], axis=-1)
    after = np.linalg.norm(ob[:, 5] - ob[:, 2], axis=-1)
    out["G6 the carried atom's bond to its parent is not stretched"] = bool(np.allclose(before, after, atol=1e-9))
    # without the carry the bond IS stretched (so G6 is not vacuous)
    out_n, _ = cg.guide(xb, den_b, denoise_a, idx_b, idx_a, N, 2.0, remove_mean=False)
    after_n = np.linalg.norm(arr(out_n)[:, 5] - arr(out_n)[:, 2], axis=-1)
    out["G7 without the carry the same bond is stretched (G6 is not vacuous)"] = bool(np.abs(after_n - before).max() > 0.5)
    o0, _ = cg.guide(xb, den_b, denoise_a, idx_b, idx_a, N, 0.0, remove_mean=False, carry=(u, par))
    out["G8 w = 0 returns the unguided prediction bit for bit, carry or not"] = bool(np.array_equal(arr(o0), db))
    return out


def refusals():
    out = {}
    ref, uid, real, idx_b = carry_world("numpy")
    uid2 = uid.copy()
    uid2[5] = 77                                        # the unshared atom's residue has no shared atom
    try:
        cg.carry_map(ref, uid2, real, idx_b)
        out["R1 refuses an unshared atom with no shared atom in its residue"] = False
    except ValueError:
        out["R1 refuses an unshared atom with no shared atom in its residue"] = True
    import os
    keep = {k: os.environ.pop(k, None) for k in ("BOLTZ_CONTRAST_REMOVE_RIGID", "BOLTZ_CONTRAST_CARRY")}
    try:
        e = cg.extras_from_env({}, idx_b)
        out["R2 both options are off unless named"] = e == {"rigid": False, "carry": None}
        os.environ["BOLTZ_CONTRAST_REMOVE_RIGID"] = "1"
        out["R3 rigid removal turns on from the environment"] = cg.extras_from_env({}, idx_b)["rigid"] is True
    finally:
        for k, v in keep.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v
    return out


ALL = lambda: {**{f"numpy: {k}": v for k, v in rigid_properties("numpy").items()},
               **{f"torch: {k}": v for k, v in rigid_properties("torch").items()},
               **{f"numpy: {k}": v for k, v in carry_properties("numpy").items()},
               **{f"torch: {k}": v for k, v in carry_properties("torch").items()}}


# ------------------------------------------------------------------- mutants
def run_mutant(label, patch):
    saved = {n: getattr(cg, n) for n in ("_kabsch_fit", "carry_map", "guide")}
    try:
        patch()
        try:
            res = ALL()
            caught = sorted({k.split(": ")[1].split()[0] for k, ok in res.items() if not ok})
        except Exception as e:
            caught = [f"crash:{type(e).__name__}"]
    finally:
        for n, f in saved.items():
            setattr(cg, n, f)
    print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught[:5]) if caught else 'NOT CAUGHT  <-- hole'}")
    return not caught


def main():
    failed = 0
    print("properties on the real module:")
    for k, ok in {**ALL(), **refusals()}.items():
        print(f"  {'ok  ' if ok else 'FAIL'} {k}")
        failed += (not ok)
    print("\nmutants:")
    real_fit, real_cm, real_guide = cg._kabsch_fit, cg.carry_map, cg.guide

    def m_translation_only():
        cg._kabsch_fit = lambda a, b: a - a.mean(1, keepdim=True) + b.mean(1, keepdim=True) if hasattr(a, "detach") else a - a.mean(1, keepdims=True) + b.mean(1, keepdims=True)

    def m_reflection_allowed():
        def fit(a, b):
            ca, cb = a.mean(1, keepdim=True) if hasattr(a, "detach") else a.mean(1, keepdims=True), b.mean(1, keepdim=True) if hasattr(b, "detach") else b.mean(1, keepdims=True)
            A, B = arr(a - ca), arr(b - cb)
            out = []
            for k in range(A.shape[0]):
                U, _S, Vh = np.linalg.svd(A[k].T @ B[k])
                R = Vh.T @ U.T                                # no determinant correction
                out.append(A[k] @ R.T + arr(cb)[k])
            r = np.stack(out)
            return torch.tensor(r, dtype=a.dtype) if hasattr(a, "detach") else r.astype(a.dtype)
        cg._kabsch_fit = fit

    def m_sign_flipped():
        orig = real_fit
        cg._kabsch_fit = lambda a, b: 2 * b - orig(a, b)      # delta becomes the opposite sign

    def m_carry_wrong_sign():
        def g(x, den_b, den_a_fn, idx_b, idx_a, n_a, w, remove_mean=True, remove_rigid=False, carry=None):
            o, d = real_guide(x, den_b, den_a_fn, idx_b, idx_a, n_a, w, remove_mean, remove_rigid, None)
            if carry is not None and w != 0:
                u, p = carry
                iu, ip = cg._as_index(u, o), cg._as_index(p, o)
                o[:, iu] = o[:, iu] - w * d[:, ip]
            return o, d
        cg.guide = g

    def m_carry_parent_zero():
        cg.carry_map = lambda ref, uid, real, idx_b: (lambda r: (r[0], np.zeros_like(r[1])))(real_cm(ref, uid, real, idx_b))

    def m_carry_cross_residue():
        cg.carry_map = lambda ref, uid, real, idx_b: real_cm(ref, np.zeros_like(uid), real, idx_b)

    def m_carry_pad_too():
        def cm(ref, uid, real, idx_b):
            return real_cm(ref, uid, np.ones_like(real), idx_b)
        cg.carry_map = cm

    def m_carry_only_when_big_w():
        def g(x, den_b, den_a_fn, idx_b, idx_a, n_a, w, remove_mean=True, remove_rigid=False, carry=None):
            return real_guide(x, den_b, den_a_fn, idx_b, idx_a, n_a, w, remove_mean, remove_rigid, None)
        cg.guide = g

    for label, fn in [
        ("rigid: translation removed but rotation kept", m_translation_only),
        ("rigid: reflections allowed (no determinant fix)", m_reflection_allowed),
        ("rigid: delta has the opposite sign", m_sign_flipped),
        ("carry: displacement applied with the wrong sign", m_carry_wrong_sign),
        ("carry: every unshared atom assigned parent 0", m_carry_parent_zero),
        ("carry: parent searched across residues", m_carry_cross_residue),
        ("carry: padded atoms treated as real", m_carry_pad_too),
        ("carry: silently never applied", m_carry_only_when_big_w),
    ]:
        failed += run_mutant(label, fn)
    print("FAILED" if failed else "all properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
