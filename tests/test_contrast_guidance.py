#!/usr/bin/env python3
"""Properties of contrast guidance, each named for the bug it catches, plus
mutants that must each be caught. Runs on numpy and on torch tensors.

A toy denoiser stands in for Boltz: D(x | c) = tanh(x) + c, per atom. It is
deliberately NONLINEAR in x. With a linear denoiser the offset c would cancel
out of any difference and a partner fed the wrong coordinates would produce the
same delta -- the test could not distinguish "same x_t" from "different x_t",
which is the one thing this module exists to guarantee.

Run:  python3 -I tests/test_contrast_guidance.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import contrast_guidance as cg  # noqa: E402

M = 3                      # samples (multiplicity)
NB_REAL, NA_REAL = 10, 7   # B has 3 extra atoms (the "phosphate")
PAD = 2


def build(backend, delta_scale=1.0, seed=0, a_extra_key=False):
    """Two records. B: 10 real + 2 pad. A: 7 real (a permuted subset of B) + 2 pad."""
    rng = np.random.default_rng(seed)
    keys_b = rng.integers(1, 2**62, size=NB_REAL, dtype=np.uint64)
    keys_b = np.concatenate([keys_b, (np.arange(PAD, dtype=np.uint64) + np.uint64(2**63))])
    real_b = np.array([True] * NB_REAL + [False] * PAD)
    sel = rng.permutation(NB_REAL - 3)[: NA_REAL]           # A shares 7 of B's first 7..
    sel = rng.permutation(7)                                  # all of B's first 7, permuted
    keys_a = np.concatenate([keys_b[sel], (np.arange(PAD, dtype=np.uint64) + np.uint64(2**63 + 100))])
    if a_extra_key:
        keys_a[0] = np.uint64(12345)   # an A atom that B does not have
    real_a = np.array([True] * NA_REAL + [False] * PAD)

    c_b = rng.normal(size=(NB_REAL + PAD, 3))
    # A's offsets: equal to B's at shared atoms MINUS a known conditioning effect.
    true_effect = delta_scale * rng.normal(size=(7, 3))
    c_a = np.zeros((NA_REAL + PAD, 3))
    for i, s in enumerate(sel):
        c_a[i] = c_b[s] - true_effect[s]
    x_b = rng.normal(size=(M, NB_REAL + PAD, 3))

    def conv(a):
        if backend == "torch":
            import torch
            return torch.as_tensor(np.asarray(a), dtype=torch.float64)
        return np.asarray(a, dtype=np.float64)

    def tanh(v):
        if backend == "torch":
            import torch
            return torch.tanh(v)
        return np.tanh(v)

    cb, ca, xb = conv(c_b), conv(c_a), conv(x_b)
    seen = {}

    def den_b_fn(x):
        return tanh(x) + cb

    def den_a_fn(x):
        seen["x_a"] = x.clone() if backend == "torch" else x.copy()
        return tanh(x) + ca

    return dict(keys_b=keys_b, real_b=real_b, keys_a=keys_a, real_a=real_a, sel=sel,
                xb=xb, den_b_fn=den_b_fn, den_a_fn=den_a_fn, seen=seen,
                true_effect=true_effect, conv=conv, backend=backend, c_b=c_b, c_a=c_a)


def to_np(x):
    return x.detach().cpu().numpy() if hasattr(x, "detach") else np.asarray(x)


def reference(sc, w, remove_mean=True):
    """Independent re-derivation by KEY, with explicit loops, sharing no code with
    contrast_guidance. If both agree the pairing and arithmetic are right."""
    xb = to_np(sc["xb"])
    den_b = np.tanh(xb) + sc["c_b"]
    key_to_b = {int(k): i for i, k in enumerate(sc["keys_b"]) if sc["real_b"][i]}
    n_a = sc["keys_a"].shape[0]
    x_a = np.zeros((M, n_a, 3))
    pairs = []
    for ia, k in enumerate(sc["keys_a"]):
        if sc["real_a"][ia]:
            ib = key_to_b[int(k)]
            x_a[:, ia] = xb[:, ib]
            pairs.append((ib, ia))
    den_a = np.tanh(x_a) + sc["c_a"]
    delta = np.zeros((M, len(pairs), 3))
    for j, (ib, ia) in enumerate(pairs):
        delta[:, j] = den_b[:, ib] - den_a[:, ia]
    if remove_mean:
        delta = delta - delta.mean(axis=1, keepdims=True)
    out = den_b.copy()
    for j, (ib, _) in enumerate(pairs):
        out[:, ib] += w * delta[:, j]
    return out, delta, pairs


def run_guide(sc, w, remove_mean=True):
    idx_b, idx_a = cg.shared_index(sc["keys_b"], sc["real_b"], sc["keys_a"], sc["real_a"], "toy")
    den_b = sc["den_b_fn"](sc["xb"])
    g, d = cg.guide(sc["xb"], den_b, sc["den_a_fn"], idx_b, idx_a,
                    sc["keys_a"].shape[0], w, remove_mean=remove_mean)
    return den_b, g, d, idx_b, idx_a


def close(a, b, tol=1e-9):
    # `<=` and not `<`: C4 and C5 demand EXACT equality (tol=0.0), and a strict
    # inequality against zero can never be satisfied. The first version of this
    # test failed both on correct code for exactly that reason, which also made
    # every mutant look "caught" by them -- a property that fails on clean code
    # catches everything and therefore tells you nothing.
    return float(np.max(np.abs(to_np(a) - to_np(b)))) <= tol


def properties(backend):
    """Return {name: bool}. Each entry names the bug a failure would mean."""
    res = {}
    sc = build(backend)

    den_b, g, d, ib, ia = run_guide(sc, 0.0)
    res["C1 w=0 returns D_B bit-for-bit  (guidance applied when off)"] = bool(
        np.array_equal(to_np(g), to_np(den_b)))

    sc0 = build(backend, delta_scale=0.0)
    _, g0, d0, _, _ = run_guide(sc0, 3.0)
    res["C2 null: identical conditioning => zero delta, output unchanged  (guidance invents a signal)"] = bool(
        close(d0, np.zeros_like(to_np(d0))) and close(g0, sc0["den_b_fn"](sc0["xb"])))

    for w in (1.0, 2.5):
        _, gw, dw, _, _ = run_guide(sc, w)
        ref_out, ref_delta, _ = reference(sc, w)
        res[f"C3 matches an independent by-key reference, w={w}  (wrong pairing / arithmetic)"] = bool(
            close(gw, ref_out) and close(dw, ref_delta))

    _, g1, _, ib, ia = run_guide(sc, 1.0)
    shared = set(int(i) for i in ib)
    untouched = [i for i in range(NB_REAL + PAD) if i not in shared]
    res["C4 non-shared atoms (phosphate, padding) are untouched  (guidance leaks beyond shared atoms)"] = bool(
        close(to_np(g1)[:, untouched], to_np(den_b)[:, untouched], tol=0.0))

    sc2 = build(backend)
    run_guide(sc2, 1.0)
    x_a = to_np(sc2["seen"]["x_a"])
    ib2, ia2 = cg.shared_index(sc2["keys_b"], sc2["real_b"], sc2["keys_a"], sc2["real_a"], "toy")
    ok = close(x_a[:, ia2], to_np(sc2["xb"])[:, ib2], tol=0.0)
    pad_a = np.flatnonzero(~sc2["real_a"])
    ok = ok and bool(np.all(x_a[:, pad_a] == 0.0))
    res["C5 partner is evaluated on B's OWN noisy coordinates, padding zero  (diverging trajectories)"] = bool(ok)

    _, ga, _, _, _ = run_guide(sc, 1.0)
    _, gb2, _, _, _ = run_guide(sc, 2.0)
    lhs = to_np(gb2) - to_np(den_b)
    rhs = 2.0 * (to_np(ga) - to_np(den_b))
    res["C6 linear in w: guided(2w)-D_B = 2*(guided(w)-D_B)  (non-linear or saturating use of w)"] = bool(
        close(lhs, rhs))

    try:
        cg.shared_index(*(lambda s: (s["keys_b"], s["real_b"], s["keys_a"], s["real_a"], "toy"))(
            build(backend, a_extra_key=True)))
        refused = False
    except ValueError:
        refused = True
    res["C7 refuses a partner atom with no counterpart  (invented coordinates)"] = refused

    _, _, dm, _, _ = run_guide(sc, 1.0, remove_mean=True)
    _, _, dn, _, _ = run_guide(sc, 1.0, remove_mean=False)
    res["C8 remove_mean zeroes the mean translation, and only when asked  (rigid drift / silent no-op)"] = bool(
        np.max(np.abs(to_np(dm).mean(axis=1))) < 1e-9 and np.max(np.abs(to_np(dn).mean(axis=1))) > 1e-3)

    res["C9 sigma window: w inside, 0 outside, edges inclusive  (window ignored)"] = bool(
        cg.window_weight(5.0, 2.0, 1.0, 10.0) == 2.0
        and cg.window_weight(0.5, 2.0, 1.0, 10.0) == 0.0
        and cg.window_weight(11.0, 2.0, 1.0, 10.0) == 0.0
        and cg.window_weight(1.0, 2.0, 1.0, 10.0) == 2.0)

    # per-sample independence: sample 1's output must not depend on sample 0's x
    scp = build(backend)
    _, gp, _, _, _ = run_guide(scp, 1.0)
    scq = build(backend)
    xq = to_np(scq["xb"]).copy()
    xq[0] += 5.0
    scq["xb"] = scq["conv"](xq)
    _, gq, _, _, _ = run_guide(scq, 1.0)
    res["C10 samples are independent  (cross-sample contamination)"] = bool(
        close(to_np(gp)[1:], to_np(gq)[1:]))

    cfg_ok = True
    try:
        cg.parse_pairs("7cir:7ciq,7cir:7dyn")
        cfg_ok = False
    except ValueError:
        pass
    try:
        cg.parse_pairs("7cir:7cir")
        cfg_ok = False
    except ValueError:
        pass
    cfg_ok = cfg_ok and cg.parse_pairs("7cir:7ciq, 7dyn:7ciq") == {"7cir": "7ciq", "7dyn": "7ciq"}
    res["C11 pair parsing refuses duplicate guided ids and self-pairs  (ambiguous arm)"] = bool(cfg_ok)
    return res


# ---------------------------------------------------------------------------
# mutants: each breaks the module on purpose and must be caught
# ---------------------------------------------------------------------------
class Patch:
    def __init__(self, **kw):
        self.kw, self.old = kw, {}

    def __enter__(self):
        for k, v in self.kw.items():
            self.old[k] = getattr(cg, k)
            setattr(cg, k, v)

    def __exit__(self, *a):
        for k, v in self.old.items():
            setattr(cg, k, v)


def _guide_sign_flipped(x, den_b, den_a_fn, ib, ia, n_a, w, remove_mean=True):
    out, d = _orig_guide(x, den_b, den_a_fn, ib, ia, n_a, -w, remove_mean)
    return out, d


def _guide_all_atoms(x, den_b, den_a_fn, ib, ia, n_a, w, remove_mean=True):
    x_a = cg.partner_input(x, ib, ia, n_a)
    den_a = den_a_fn(x_a)
    d = cg.contrast_delta(den_b, den_a, ib, ia, remove_mean)
    out = cg._copy(den_b)
    out = out + w * (out * 0 + 0.1)          # leaks a bias onto every atom, shared or not
    out[:, cg._as_index(ib, out)] = out[:, cg._as_index(ib, out)] + w * d
    return out, d


def _partner_input_own_trajectory(x_b, idx_b, idx_a, n_a):
    return _orig_partner_input(x_b + 0.1, idx_b, idx_a, n_a)     # a drifted x_t


def _shared_index_bad_pairing(keys_b, real_b, keys_a, real_a, context=""):
    ib, ia = _orig_shared_index(keys_b, real_b, keys_a, real_a, context)
    return ib[::-1].copy(), ia                                     # reversed pairing


def _contrast_delta_no_mean(den_b, den_a, ib, ia, remove_mean=True):
    return _orig_contrast_delta(den_b, den_a, ib, ia, False)


def _guide_ignores_zero_w(x, den_b, den_a_fn, ib, ia, n_a, w, remove_mean=True):
    return _orig_guide(x, den_b, den_a_fn, ib, ia, n_a, w if w != 0 else 1.0, remove_mean)


def _shared_index_drops_missing(keys_b, real_b, keys_a, real_a, context=""):
    try:
        return _orig_shared_index(keys_b, real_b, keys_a, real_a, context)
    except ValueError:
        kb = {int(k): i for i, k in enumerate(keys_b) if real_b[i]}
        pairs = [(kb[int(k)], i) for i, k in enumerate(keys_a) if real_a[i] and int(k) in kb]
        return (np.array([p[0] for p in pairs], dtype=np.int64),
                np.array([p[1] for p in pairs], dtype=np.int64))


_orig_guide = cg.guide
_orig_partner_input = cg.partner_input
_orig_shared_index = cg.shared_index
_orig_contrast_delta = cg.contrast_delta

MUTANTS = [
    ("sign of the guidance flipped", dict(guide=_guide_sign_flipped)),
    ("guidance leaks onto every atom", dict(guide=_guide_all_atoms)),
    ("partner fed a drifted x_t (diverging trajectory)", dict(partner_input=_partner_input_own_trajectory)),
    ("atom pairing reversed", dict(shared_index=_shared_index_bad_pairing)),
    ("mean translation not removed", dict(contrast_delta=_contrast_delta_no_mean)),
    ("w=0 silently becomes w=1", dict(guide=_guide_ignores_zero_w)),
    ("missing partner atoms dropped instead of refused", dict(shared_index=_shared_index_drops_missing)),
]


def main():
    backends = ["numpy"]
    try:
        import torch  # noqa: F401
        backends.append("torch")
    except Exception:
        print("  (torch unavailable: numpy only)")
    failed = False
    for be in backends:
        print(f"[{be}]")
        res = properties(be)
        for name, ok in res.items():
            print(f"  {'ok  ' if ok else 'FAIL'} {name}")
            failed |= not ok
    print()
    print("mutation tests (each must be caught by at least one property):")
    for label, kw in MUTANTS:
        caught_by = []
        for be in backends:
            with Patch(**kw):
                try:
                    res = properties(be)
                except Exception as exc:                       # noqa: BLE001
                    caught_by.append(f"{be}: raised {type(exc).__name__}")
                    continue
            caught_by += [f"{be}: {n.split()[0]}" for n, ok in res.items() if not ok]
        print(f"  mutant: {label:<52} {'caught by ' + ', '.join(sorted(set(caught_by))[:4]) if caught_by else 'NOT CAUGHT  <-- the tests have a hole'}")
        failed |= not caught_by
    print()
    print("FAILED" if failed else "all properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
