#!/usr/bin/env python3
"""Properties of state_restraint, each named for the bug it would let through,
plus mutants that must each be caught. Mirrors tests/test_clash_guidance.py's
convention deliberately.

Run: python3 -I tests/test_state_restraint.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import state_restraint as sr  # noqa: E402


# ---------------------------------------------------------------------------
# flat_bottom_violation properties
# ---------------------------------------------------------------------------
def test_violation_zero_at_target():
    d = torch.tensor([3.321, 5.308, 7.729])
    v = sr.flat_bottom_violation(d, target=5.308)
    return abs(float(v[1])) < 1e-9 and float(v[0]) > 0 and float(v[2]) > 0


def test_violation_is_symmetric_around_target():
    d_below = torch.tensor(5.308 - 1.0)
    d_above = torch.tensor(5.308 + 1.0)
    v_below = float(sr.flat_bottom_violation(d_below, target=5.308))
    v_above = float(sr.flat_bottom_violation(d_above, target=5.308))
    return abs(v_below - v_above) < 1e-9 and abs(v_below - 1.0) < 1e-9


def test_half_width_creates_a_dead_zone():
    d_inside = torch.tensor(5.0)   # within [4.5, 5.5]
    d_edge = torch.tensor(5.5)
    d_outside = torch.tensor(6.0)
    v_in = float(sr.flat_bottom_violation(d_inside, target=5.0, half_width=0.5))
    v_edge = float(sr.flat_bottom_violation(d_edge, target=5.0, half_width=0.5))
    v_out = float(sr.flat_bottom_violation(d_outside, target=5.0, half_width=0.5))
    return v_in == 0.0 and abs(v_edge) < 1e-9 and abs(v_out - 0.5) < 1e-9


# ---------------------------------------------------------------------------
# pair_distance_restraint_term properties
# ---------------------------------------------------------------------------
def test_descent_pulls_distance_toward_target_when_too_far():
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    a = torch.tensor([[10.0, 0.0, 0.0]], dtype=torch.float64)  # d=10, target=5
    grad, viol = sr.pair_distance_restraint_term(q, a, target=5.0)
    before = float((q - a).norm())
    after = float((q - 0.01 * grad - a).norm())
    return after < before and float(viol) > 0  # descent step shrinks the gap


def test_descent_pushes_distance_toward_target_when_too_close():
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    a = torch.tensor([[1.0, 0.0, 0.0]], dtype=torch.float64)  # d=1, target=5
    grad, viol = sr.pair_distance_restraint_term(q, a, target=5.0)
    before = float((q - a).norm())
    after = float((q - 0.01 * grad - a).norm())
    return after > before and float(viol) > 0  # descent step widens the gap


def test_zero_gradient_inside_the_flat_bottom():
    q = torch.tensor([[5.1, 0.0, 0.0]], dtype=torch.float64)
    a = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)  # d=5.1, target=5, hw=0.3
    grad, viol = sr.pair_distance_restraint_term(q, a, target=5.0, half_width=0.3)
    return float(grad.norm()) < 1e-9 and float(viol) == 0.0


def test_gradient_magnitude_grows_linearly_with_violation():
    """Harmonic restraint (energy = 0.5*viol^2): the restoring gradient magnitude
    scales with the violation itself, not a constant force. Catches an
    'energy = viol' (constant-force) mutant, which a pure direction check would
    miss."""
    a = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    q_near = torch.tensor([[6.0, 0.0, 0.0]], dtype=torch.float64)   # viol = 1
    q_far = torch.tensor([[7.0, 0.0, 0.0]], dtype=torch.float64)    # viol = 2
    g_near, v_near = sr.pair_distance_restraint_term(q_near, a, target=5.0)
    g_far, v_far = sr.pair_distance_restraint_term(q_far, a, target=5.0)
    ratio = float(g_far.norm()) / float(g_near.norm())
    return abs(float(v_far) - 2.0) < 1e-9 and abs(float(v_near) - 1.0) < 1e-9 and 1.8 < ratio < 2.2


def test_works_under_ambient_no_grad():
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    a = torch.tensor([[10.0, 0.0, 0.0]], dtype=torch.float64)
    with torch.no_grad():
        grad, viol = sr.pair_distance_restraint_term(q, a, target=5.0)
    return float(grad.norm()) > 0 and torch.isfinite(viol).all()


def test_works_under_ambient_inference_mode():
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    a = torch.tensor([[10.0, 0.0, 0.0]], dtype=torch.float64)
    with torch.inference_mode():
        qi, ai = q.clone(), a.clone()
        grad, viol = sr.pair_distance_restraint_term(qi, ai, target=5.0)
    return float(grad.norm()) > 0 and torch.isfinite(viol).all()


def test_batched_matches_per_row_separate_calls():
    rng = np.random.default_rng(3)
    M = 6
    q = torch.tensor(rng.normal(size=(M, 3)), dtype=torch.float64)
    a = torch.tensor(rng.normal(size=(M, 3)) + 5.0, dtype=torch.float64)
    grad_b, viol_b = sr.pair_distance_restraint_term(q, a, target=5.0, half_width=0.2)
    ok = True
    for m in range(M):
        grad_m, viol_m = sr.pair_distance_restraint_term(q[m], a[m], target=5.0, half_width=0.2)
        ok &= bool(torch.allclose(grad_b[m], grad_m, atol=1e-10))
        ok &= bool(torch.allclose(viol_b[m], viol_m, atol=1e-10))
    return ok


def test_numpy_input_refused_for_gradient():
    q = np.array([[0.0, 0.0, 0.0]])
    a = np.array([[5.0, 0.0, 0.0]])
    try:
        sr.pair_distance_restraint_term(q, a, target=5.0)
        return False
    except TypeError:
        return True


# ---------------------------------------------------------------------------
# config_from_env properties
# ---------------------------------------------------------------------------
class _EnvGuard:
    KEYS = ("BOLTZ_RESTRAINT_P4P5_TARGET", "BOLTZ_RESTRAINT_P4P5_HALFWIDTH",
            "BOLTZ_RESTRAINT_P4P5_SIGMA_MIN", "BOLTZ_RESTRAINT_P4P5_SIGMA_MAX",
            "BOLTZ_RESTRAINT_P4P7_TARGET")

    def __enter__(self):
        import os
        self.saved = {k: os.environ.pop(k, None) for k in self.KEYS}
        return self

    def __exit__(self, *a):
        import os
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def test_config_off_by_default():
    with _EnvGuard():
        return sr.config_from_env("BOLTZ_RESTRAINT_P4P5") == {"on": False}


def test_config_parses_when_set():
    import os
    with _EnvGuard():
        os.environ["BOLTZ_RESTRAINT_P4P5_TARGET"] = "3.321"
        os.environ["BOLTZ_RESTRAINT_P4P5_HALFWIDTH"] = "0.1"
        cfg = sr.config_from_env("BOLTZ_RESTRAINT_P4P5")
        return (cfg["on"] and abs(cfg["target"] - 3.321) < 1e-9
                and abs(cfg["half_width"] - 0.1) < 1e-9)


def test_two_prefixes_do_not_cross_talk():
    import os
    with _EnvGuard():
        os.environ["BOLTZ_RESTRAINT_P4P5_TARGET"] = "3.321"
        cfg_p4p5 = sr.config_from_env("BOLTZ_RESTRAINT_P4P5")
        cfg_p4p7 = sr.config_from_env("BOLTZ_RESTRAINT_P4P7")
        return cfg_p4p5["on"] and not cfg_p4p7["on"]


# ---------------------------------------------------------------------------
# mutants: each must break at least one property above
# ---------------------------------------------------------------------------
def _mutant_violation(kind):
    def fn(distance, target, half_width=0.0):
        lib = __import__("torch") if sr._is_torch(distance) else np
        gap = distance - target
        absgap = gap.abs() if sr._is_torch(distance) else lib.abs(gap)
        if kind == "ignore_half_width":
            return absgap
        if kind == "sign_flip":
            return -sr._relu(absgap - half_width, lib)
        if kind == "no_abs":
            return sr._relu(gap - half_width, lib)  # only penalizes "too far", not "too close"
        raise ValueError(kind)
    return fn


def _mutant_restraint_term(kind):
    def fn(query_coords, anchor_coords, target, half_width=0.0):
        import torch as _t
        if kind == "constant_force":
            with _t.inference_mode(False), _t.enable_grad():
                q = query_coords.detach().clone().requires_grad_(True)
                a = anchor_coords.detach()
                d = (q - a).norm(dim=-1)
                viol = sr.flat_bottom_violation(d, target, half_width)
                energy = viol  # linear, not 0.5*viol**2 -- constant-magnitude force
                (grad,) = _t.autograd.grad(energy.sum(), q)
            return grad, viol.detach()
        if kind == "no_context_managers":
            q = query_coords.detach().clone().requires_grad_(True)
            a = anchor_coords.detach()
            d = (q - a).norm(dim=-1)
            viol = sr.flat_bottom_violation(d, target, half_width)
            energy = 0.5 * (viol ** 2)
            (grad,) = _t.autograd.grad(energy.sum(), q)
            return grad, viol.detach()
        raise ValueError(kind)
    return fn


def main():
    tests = {
        "violation is zero at target": test_violation_zero_at_target,
        "violation is symmetric around target": test_violation_is_symmetric_around_target,
        "half-width creates a dead zone": test_half_width_creates_a_dead_zone,
        "descent pulls distance toward target (too far)": test_descent_pulls_distance_toward_target_when_too_far,
        "descent pushes distance toward target (too close)": test_descent_pushes_distance_toward_target_when_too_close,
        "zero gradient inside the flat bottom": test_zero_gradient_inside_the_flat_bottom,
        "gradient magnitude grows linearly with violation": test_gradient_magnitude_grows_linearly_with_violation,
        "works under ambient torch.no_grad()": test_works_under_ambient_no_grad,
        "works under ambient torch.inference_mode()": test_works_under_ambient_inference_mode,
        "batched call matches per-row separate calls": test_batched_matches_per_row_separate_calls,
        "numpy input refused for gradient": test_numpy_input_refused_for_gradient,
        "config off by default": test_config_off_by_default,
        "config parses TARGET/HALFWIDTH": test_config_parses_when_set,
        "two prefixes do not cross-talk": test_two_prefixes_do_not_cross_talk,
    }
    failed = 0
    for name, fn in tests.items():
        try:
            ok = fn()
        except Exception as e:
            ok = False
            print(f"  FAIL (raised {type(e).__name__}: {e})  {name}")
            failed += 1
            continue
        print(f"  {'ok  ' if ok else 'FAIL'} {name}")
        failed += not ok

    print("\nmutants (each must break at least one property):")
    muts_v = [("flat_bottom_violation: half_width ignored", "ignore_half_width"),
              ("flat_bottom_violation: sign flipped", "sign_flip"),
              ("flat_bottom_violation: no abs (one-sided)", "no_abs")]
    for label, kind in muts_v:
        orig = sr.flat_bottom_violation
        sr.flat_bottom_violation = _mutant_violation(kind)
        try:
            caught = []
            for name, fn in (("zero_at_target", test_violation_zero_at_target),
                              ("symmetric", test_violation_is_symmetric_around_target),
                              ("dead_zone", test_half_width_creates_a_dead_zone),
                              ("too_close", test_descent_pushes_distance_toward_target_when_too_close)):
                try:
                    if not fn():
                        caught.append(name)
                except Exception:
                    caught.append(f"crash:{name}")
        finally:
            sr.flat_bottom_violation = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    muts_t = [("pair_distance_restraint_term: constant-force energy (not harmonic)", "constant_force"),
              ("pair_distance_restraint_term: dropped both context managers", "no_context_managers")]
    for label, kind in muts_t:
        orig = sr.pair_distance_restraint_term
        sr.pair_distance_restraint_term = _mutant_restraint_term(kind)
        try:
            caught = []
            for name, fn in (("linear_growth", test_gradient_magnitude_grows_linearly_with_violation),
                              ("no_grad", test_works_under_ambient_no_grad),
                              ("inference_mode", test_works_under_ambient_inference_mode)):
                try:
                    if not fn():
                        caught.append(name)
                except Exception:
                    caught.append(f"crash:{name}")
        finally:
            sr.pair_distance_restraint_term = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    print("FAILED" if failed else "\nall properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
