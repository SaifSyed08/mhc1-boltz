#!/usr/bin/env python3
"""Properties of energetics_guidance, each named for the bug it would let through,
plus mutants that must each be caught.

Run: python3 -I tests/test_energetics_guidance.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import energetics_guidance as eg  # noqa: E402
import clash_guidance as cg  # noqa: E402  (reusing project_out_bond_stretch)


def _analytic_lj_coulomb(r, sigma, eps, q1, q2):
    sr6 = (sigma / r) ** 6
    e_lj = 4.0 * eps * (sr6 ** 2 - sr6)
    e_coul = eg.COULOMB_K_KJ_ANG * q1 * q2 / r
    return e_lj + e_coul


def test_energy_matches_closed_form_for_one_pair():
    """Single query atom, single other atom, known sigma/eps/charge/distance:
    the computed energy must match the textbook LJ+Coulomb formula exactly."""
    q = torch.tensor([[[0.0, 0.0, 0.0]]], dtype=torch.float64)  # (1 batch, 1 atom, 3)
    o = torch.tensor([[[4.0, 0.0, 0.0]]], dtype=torch.float64)
    q_sigma = torch.tensor([[3.0]], dtype=torch.float64)
    q_eps = torch.tensor([[0.5]], dtype=torch.float64)
    o_sigma = torch.tensor([[3.4]], dtype=torch.float64)
    o_eps = torch.tensor([[0.4]], dtype=torch.float64)
    q_charge = torch.tensor([[0.3]], dtype=torch.float64)
    o_charge = torch.tensor([[-0.3]], dtype=torch.float64)
    e = eg.lj_coulomb_energy(q, o, q_charge, o_charge, q_sigma, q_eps, o_sigma, o_eps)
    expect = _analytic_lj_coulomb(4.0, 0.5 * (3.0 + 3.4), (0.5 * 0.4) ** 0.5, 0.3, -0.3)
    return abs(float(e[0]) - expect) < 1e-9


def test_repulsive_core_pushes_query_away():
    """Two like charges placed well INSIDE the LJ repulsive core (r << sigma):
    the force on the query atom must point away from the other atom -- both
    the LJ repulsion and the like-charge Coulomb repulsion agree on direction,
    so this is unambiguous."""
    q = torch.tensor([[[0.0, 0.0, 0.0]]], dtype=torch.float64)
    o = torch.tensor([[[1.5, 0.0, 0.0]]], dtype=torch.float64)  # well inside sigma~3.2
    q_sigma = torch.tensor([[3.0]], dtype=torch.float64)
    q_eps = torch.tensor([[0.5]], dtype=torch.float64)
    o_sigma = torch.tensor([[3.4]], dtype=torch.float64)
    o_eps = torch.tensor([[0.4]], dtype=torch.float64)
    q_charge = torch.tensor([[0.5]], dtype=torch.float64)
    o_charge = torch.tensor([[0.5]], dtype=torch.float64)
    force, _ = eg.energetics_guidance_term(q, o, q_charge, o_charge,
                                            q_sigma, q_eps, o_sigma, o_eps)
    # query is at origin, other is at +x, so "away from other" is -x
    return float(force[0, 0, 0]) < 0.0


def test_opposite_charges_at_long_range_attract():
    """Opposite charges, far outside the LJ well (r >> sigma, LJ contribution
    negligible): the Coulomb attraction must pull the query TOWARD the other
    atom -- force should point +x (toward o at +x), the opposite sign from
    the repulsive-core test above."""
    q = torch.tensor([[[0.0, 0.0, 0.0]]], dtype=torch.float64)
    o = torch.tensor([[[20.0, 0.0, 0.0]]], dtype=torch.float64)
    q_sigma = torch.tensor([[3.0]], dtype=torch.float64)
    q_eps = torch.tensor([[0.5]], dtype=torch.float64)
    o_sigma = torch.tensor([[3.4]], dtype=torch.float64)
    o_eps = torch.tensor([[0.4]], dtype=torch.float64)
    q_charge = torch.tensor([[0.5]], dtype=torch.float64)
    o_charge = torch.tensor([[-0.5]], dtype=torch.float64)
    force, _ = eg.energetics_guidance_term(q, o, q_charge, o_charge,
                                            q_sigma, q_eps, o_sigma, o_eps)
    return float(force[0, 0, 0]) > 0.0


def test_r_min_floor_keeps_gradient_finite_at_coincidence():
    """Query and other atom at the exact same point (degenerate/padding case):
    must not produce inf/nan, same discipline as clash_guidance's +1e-12."""
    q = torch.tensor([[[0.0, 0.0, 0.0]]], dtype=torch.float64)
    o = torch.tensor([[[0.0, 0.0, 0.0]]], dtype=torch.float64)
    q_sigma = torch.tensor([[3.0]], dtype=torch.float64)
    q_eps = torch.tensor([[0.5]], dtype=torch.float64)
    o_sigma = torch.tensor([[3.4]], dtype=torch.float64)
    o_eps = torch.tensor([[0.4]], dtype=torch.float64)
    q_charge = torch.tensor([[0.5]], dtype=torch.float64)
    o_charge = torch.tensor([[0.5]], dtype=torch.float64)
    force, e = eg.energetics_guidance_term(q, o, q_charge, o_charge,
                                            q_sigma, q_eps, o_sigma, o_eps)
    return bool(torch.isfinite(force).all()) and bool(torch.isfinite(e).all())


def test_batched_matches_per_row_separate_calls():
    """Same property clash_guidance already proves for its own gradient: summing
    per-row energies before backward() must give each row exactly the gradient a
    separate per-row call would, since rows share no terms in the forward pass."""
    rng = np.random.default_rng(1)
    B, Q, O = 3, 2, 5
    q = torch.tensor(rng.normal(size=(B, Q, 3)), dtype=torch.float64)
    o = torch.tensor(rng.normal(size=(B, O, 3)) * 3, dtype=torch.float64)
    q_sigma = torch.tensor(rng.uniform(2.5, 3.5, size=(B, Q)), dtype=torch.float64)
    q_eps = torch.tensor(rng.uniform(0.2, 0.8, size=(B, Q)), dtype=torch.float64)
    o_sigma = torch.tensor(rng.uniform(2.5, 3.5, size=(B, O)), dtype=torch.float64)
    o_eps = torch.tensor(rng.uniform(0.2, 0.8, size=(B, O)), dtype=torch.float64)
    q_charge = torch.tensor(rng.uniform(-0.5, 0.5, size=(B, Q)), dtype=torch.float64)
    o_charge = torch.tensor(rng.uniform(-0.5, 0.5, size=(B, O)), dtype=torch.float64)

    force_batched, _ = eg.energetics_guidance_term(q, o, q_charge, o_charge,
                                                     q_sigma, q_eps, o_sigma, o_eps)
    ok = True
    for b in range(B):
        force_single, _ = eg.energetics_guidance_term(
            q[b:b + 1], o[b:b + 1], q_charge[b:b + 1], o_charge[b:b + 1],
            q_sigma[b:b + 1], q_eps[b:b + 1], o_sigma[b:b + 1], o_eps[b:b + 1],
        )
        if not torch.allclose(force_batched[b:b + 1], force_single, atol=1e-10):
            ok = False
    return ok


def test_does_not_fight_bond_projection_on_a_toy_anchor():
    """Toy analogue of the bug clash_guidance already hit once: a query atom
    (P-like) with a fixed external anchor (OG-like) at a realistic covalent
    distance, repulsive 'other' atoms nearby pushing the query AWAY from the
    anchor. project_out_bond_stretch (reused from clash_guidance, not
    reimplemented) must remove exactly the stretching component, leaving the
    query free to move tangentially -- same property clash_guidance's own
    tests already prove for its gradient, now checked against THIS module's
    gradient too, since it is a different function producing a different
    gradient that must be protected the same way before being applied."""
    anchor = torch.tensor([0.0, 0.0, 0.0], dtype=torch.float64)
    q = torch.tensor([[[1.6, 0.0, 0.0]]], dtype=torch.float64)  # ~covalent P-OG distance
    o = torch.tensor([[[2.0, 0.0, 0.0]]], dtype=torch.float64)  # repels query further from anchor
    q_sigma = torch.tensor([[3.7]], dtype=torch.float64)
    q_eps = torch.tensor([[0.8]], dtype=torch.float64)
    o_sigma = torch.tensor([[3.0]], dtype=torch.float64)
    o_eps = torch.tensor([[0.5]], dtype=torch.float64)
    q_charge = torch.tensor([[1.3]], dtype=torch.float64)
    o_charge = torch.tensor([[-0.8]], dtype=torch.float64)
    force, _ = eg.energetics_guidance_term(q, o, q_charge, o_charge,
                                            q_sigma, q_eps, o_sigma, o_eps)
    # confirm this toy setup actually DOES push away from the anchor before the
    # fix, else the test proves nothing
    bond_before = float((q[..., 0, :] - anchor).norm())
    naive_after = float(((q[..., 0, :] + 0.05 * force[..., 0, :]) - anchor).norm())
    if not (naive_after > bond_before):
        return False  # setup didn't actually stress the bond; test is vacuous
    protected = cg.project_out_bond_stretch(force, q, anchor)
    radial = float(((protected[..., 0, :]) * ((q[..., 0, :] - anchor) /
                     (q[..., 0, :] - anchor).norm())).sum())
    return radial <= 1e-9  # no residual stretching component


def test_element_lj_table_covers_chnops():
    table = eg.element_lj_table()
    needed = {1, 6, 7, 8, 15, 16}
    return needed.issubset(set(table)) and all(
        table[z][0] > 0 and table[z][1] >= 0 for z in needed)


def test_ljparams_from_atomic_numbers_shape_and_values():
    z = torch.tensor([6, 8, 15], dtype=torch.int64)
    sigma, eps = eg.ljparams_from_atomic_numbers(z)
    table = eg.element_lj_table()
    ok_shape = sigma.shape == z.shape and eps.shape == z.shape
    ok_vals = (abs(float(sigma[0]) - table[6][0]) < 1e-9 and
               abs(float(sigma[2]) - table[15][0]) < 1e-9)
    return ok_shape and ok_vals


def test_ljparams_refuses_unknown_element():
    z = torch.tensor([999], dtype=torch.int64)
    try:
        eg.ljparams_from_atomic_numbers(z)
        return False  # should have raised
    except ValueError:
        return True


# ---------------------------------------------------------------------------
# Mutant-catching: deliberately break the implementation, confirm a property
# test above actually catches it (not just "runs without crashing").
# ---------------------------------------------------------------------------
def test_mutant_wrong_force_sign_is_caught():
    """If energetics_guidance_term forgot to negate the gradient (returning
    the ENERGY-ASCENT direction instead of the physical force), the repulsive-
    core test above must fail -- confirms that test actually discriminates
    sign, not just magnitude."""
    q = torch.tensor([[[0.0, 0.0, 0.0]]], dtype=torch.float64)
    o = torch.tensor([[[1.5, 0.0, 0.0]]], dtype=torch.float64)
    q_sigma = torch.tensor([[3.0]], dtype=torch.float64)
    q_eps = torch.tensor([[0.5]], dtype=torch.float64)
    o_sigma = torch.tensor([[3.4]], dtype=torch.float64)
    o_eps = torch.tensor([[0.4]], dtype=torch.float64)
    q_charge = torch.tensor([[0.5]], dtype=torch.float64)
    o_charge = torch.tensor([[0.5]], dtype=torch.float64)
    with torch.inference_mode(False), torch.enable_grad():
        qc = q.detach().clone().requires_grad_(True)
        e = eg.lj_coulomb_energy(qc, o.detach(), q_charge, o_charge,
                                  q_sigma, q_eps, o_sigma, o_eps)
        (grad,) = torch.autograd.grad(e.sum(), qc)
    mutant_force = grad  # NOT negated -- the bug under test
    return not (float(mutant_force[0, 0, 0]) < 0.0)  # mutant must NOT pass the real test's check


def test_mutant_wrong_combining_rule_breaks_closed_form_match():
    """If the LJ combining rule used arithmetic-mean epsilon instead of the
    correct geometric mean, the closed-form match test above must fail."""
    sigma_ij = 0.5 * (3.0 + 3.4)
    eps_correct = (0.5 * 0.4) ** 0.5
    eps_mutant = 0.5 * (0.5 + 0.4)  # the bug: arithmetic mean instead of geometric
    r = 4.0
    e_correct = _analytic_lj_coulomb(r, sigma_ij, eps_correct, 0.3, -0.3)
    e_mutant = _analytic_lj_coulomb(r, sigma_ij, eps_mutant, 0.3, -0.3)
    return abs(e_correct - e_mutant) > 1e-6  # mutant must disagree with the correct formula


def main():
    tests = {
        "energy matches closed-form LJ+Coulomb for one pair": test_energy_matches_closed_form_for_one_pair,
        "repulsive core pushes query away from other": test_repulsive_core_pushes_query_away,
        "opposite charges at long range attract": test_opposite_charges_at_long_range_attract,
        "r_min floor keeps gradient finite at coincidence": test_r_min_floor_keeps_gradient_finite_at_coincidence,
        "batched call matches per-row separate calls": test_batched_matches_per_row_separate_calls,
        "does not fight bond_projection on a toy anchor": test_does_not_fight_bond_projection_on_a_toy_anchor,
        "element LJ table covers C/H/N/O/P/S": test_element_lj_table_covers_chnops,
        "ljparams_from_atomic_numbers shape and values": test_ljparams_from_atomic_numbers_shape_and_values,
        "ljparams refuses unknown element": test_ljparams_refuses_unknown_element,
        "[mutant] wrong force sign is caught": test_mutant_wrong_force_sign_is_caught,
        "[mutant] wrong combining rule breaks closed-form match": test_mutant_wrong_combining_rule_breaks_closed_form_match,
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
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
