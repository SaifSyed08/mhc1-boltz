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


def test_gradient_finite_at_exact_query_anchor_coincidence():
    """Preventive, not a response to a found bug here: independent audit,
    2026-12-27, found clash_guidance.soft_clearance had a 0/0 gradient at
    exact coincidence (its manual `(diff**2).sum(-1) ** 0.5`), while this
    function's `.norm(dim=-1)` does not -- confirmed torch's norm gives a
    clean zero gradient at the origin where the manual formula gives nan.
    That was accidental, not a deliberate design choice in either module's
    docstring, so this test exists to make it a deliberate, checked one here:
    a future "more efficient" rewrite of this function toward a manual
    distance formula should not silently reintroduce the same failure."""
    q = torch.zeros((1, 3), dtype=torch.float64)
    a = torch.zeros((1, 3), dtype=torch.float64)  # same coordinates as q
    grad, viol = sr.pair_distance_restraint_term(q, a, target=5.0)
    return bool(torch.isfinite(grad).all()) and bool(torch.isfinite(viol).all())


# ---------------------------------------------------------------------------
# config_from_env properties
# ---------------------------------------------------------------------------
class _EnvGuard:
    KEYS = ("BOLTZ_RESTRAINT_P4P5_TARGET", "BOLTZ_RESTRAINT_P4P5_W",
            "BOLTZ_RESTRAINT_P4P5_HALFWIDTH",
            "BOLTZ_RESTRAINT_P4P5_SIGMA_MIN", "BOLTZ_RESTRAINT_P4P5_SIGMA_MAX",
            "BOLTZ_RESTRAINT_P4P7_TARGET", "BOLTZ_RESTRAINT_P4P7_W")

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
        os.environ["BOLTZ_RESTRAINT_P4P5_W"] = "1.0"
        os.environ["BOLTZ_RESTRAINT_P4P5_HALFWIDTH"] = "0.1"
        cfg = sr.config_from_env("BOLTZ_RESTRAINT_P4P5")
        return (cfg["on"] and abs(cfg["target"] - 3.321) < 1e-9
                and abs(cfg["w"] - 1.0) < 1e-9
                and abs(cfg["half_width"] - 0.1) < 1e-9)


def test_config_refuses_target_without_weight():
    import os
    with _EnvGuard():
        os.environ["BOLTZ_RESTRAINT_P4P5_TARGET"] = "3.321"
        try:
            sr.config_from_env("BOLTZ_RESTRAINT_P4P5")
            return False
        except ValueError:
            return True


def test_two_prefixes_do_not_cross_talk():
    import os
    with _EnvGuard():
        os.environ["BOLTZ_RESTRAINT_P4P5_TARGET"] = "3.321"
        os.environ["BOLTZ_RESTRAINT_P4P5_W"] = "1.0"
        cfg_p4p5 = sr.config_from_env("BOLTZ_RESTRAINT_P4P5")
        cfg_p4p7 = sr.config_from_env("BOLTZ_RESTRAINT_P4P7")
        return cfg_p4p5["on"] and not cfg_p4p7["on"]


# ---------------------------------------------------------------------------
# feats-wiring properties, on a synthetic 10-mer peptide (P4/P5/P7 present)
# ---------------------------------------------------------------------------
def encode(name, width=4):
    codes = [ord(c) - 32 for c in name]
    return codes + [0] * (width - len(codes))


def build_peptide_feats(seed=0, phosphorylated=True, second_chain=False,
                         p4_variant="O3P", residue_numbers=None):
    """10-residue peptide chain (asym=0). Position 4 (P4) is SEP
    (OG+P+O1P+O2P+<p4_variant>) if phosphorylated, else plain SER (OG only).
    Position 5 (P5) is Arg (adds NE among other side-chain atoms). Position 7
    (P7) is a plain residue (backbone CA only, like every other position).
    residue_numbers, if given, overrides the 10 positions' residue_index
    values (default 1..10) -- used to test rank-based lookup against a
    gapped/offset numbering, same way a deposited structure can be missing a
    residue. Optional second chain (asym=1), 8 plain residues, to test that
    chain scoping actually excludes it. 3 padded slots. Atom order shuffled,
    same convention as test_clash_guidance.build_feats."""
    rng = np.random.default_rng(seed)
    atoms = []

    def residue(ch, r, base_x, extra=()):
        atoms.append((ch, r, "N", (base_x, 0.0, 0.0)))
        atoms.append((ch, r, "CA", (base_x + 1.46, 0.0, 0.0)))
        atoms.append((ch, r, "C", (base_x + 2.98, 0.0, 0.0)))
        atoms.append((ch, r, "O", (base_x + 2.98, 1.2, 0.0)))
        atoms.append((ch, r, "CB", (base_x + 1.46, -1.5, 0.0)))
        for k, nm in enumerate(extra):
            atoms.append((ch, r, nm, (base_x + 1.46, 1.5 + k, 1.0)))

    if phosphorylated:
        p4_extra = ("OG", "P", "O1P", "O2P", p4_variant)
    else:
        p4_extra = ("OG",)
    arg_extra = ("CG", "CD", "NE", "CZ", "NH1", "NH2")

    numbers = residue_numbers if residue_numbers is not None else list(range(1, 11))
    assert len(numbers) == 10
    for pos, resi_val in enumerate(numbers, start=1):
        if pos == 4:
            extra = p4_extra
        elif pos == 5:
            extra = arg_extra
        else:
            extra = ()
        residue(0, resi_val, 4.31 * pos, extra=extra)

    if second_chain:
        for r in range(1, 9):
            residue(1, r, 4.31 * r + 200.0)

    n_real = len(atoms)
    order = rng.permutation(n_real)
    atoms = [atoms[i] for i in order]
    pad = 3
    asym = np.array([a[0] for a in atoms] + [9, 9, 9])
    resi = np.array([a[1] for a in atoms] + [1, 1, 1])
    names_list = [a[2] for a in atoms] + ["", "", ""]
    real = np.array([True] * n_real + [False] * pad)

    n_tok = n_real + pad
    atom_to_token = np.eye(n_tok, dtype=np.float32)
    name_chars = np.array([encode(n) for n in names_list], dtype=np.int64)

    return {
        "atom_to_token": torch.tensor(atom_to_token)[None],
        "asym_id": torch.tensor(asym, dtype=torch.int64)[None],
        "residue_index": torch.tensor(resi, dtype=torch.int64)[None],
        "ref_atom_name_chars": torch.tensor(name_chars)[None],
        "atom_pad_mask": torch.tensor(real)[None],
    }


def test_finds_p4_p5_p7_at_correct_ranks():
    feats = build_peptide_feats(seed=0)
    _, names4, info4 = sr.peptide_residue_atoms_from_feats(feats, 4, pep_asym_hint=0)
    _, names5, info5 = sr.peptide_residue_atoms_from_feats(feats, 5, pep_asym_hint=0)
    _, names7, info7 = sr.peptide_residue_atoms_from_feats(feats, 7, pep_asym_hint=0)
    return (info4["residue"] == 4 and info5["residue"] == 5 and info7["residue"] == 7
            and "O3P" in names4 and "NE" in names5 and "CA" in names7
            and "O3P" not in names7)


def test_p4_p5_picks_o3p_when_phosphorylated():
    feats = build_peptide_feats(seed=1, phosphorylated=True)
    p4_atom, p5_atom, info = sr.p4_p5_restraint_atoms_from_feats(feats, pep_asym_hint=0)
    _, names4, _ = sr.peptide_residue_atoms_from_feats(feats, 4, pep_asym_hint=0)
    names = sr.decode_names(feats["ref_atom_name_chars"][0].numpy())
    return (info["p4_chemistry"] == "SEP" and info["p4_atom_name"] == "O3P"
            and names[p4_atom] == "O3P" and names[p5_atom] == "NE")


def test_p4_p5_picks_og_when_unphosphorylated():
    feats = build_peptide_feats(seed=2, phosphorylated=False)
    p4_atom, p5_atom, info = sr.p4_p5_restraint_atoms_from_feats(feats, pep_asym_hint=0)
    names = sr.decode_names(feats["ref_atom_name_chars"][0].numpy())
    return (info["p4_chemistry"] == "SER" and info["p4_atom_name"] == "OG"
            and names[p4_atom] == "OG" and names[p5_atom] == "NE")


def test_p4_p5_tolerates_op3_naming_variant():
    feats = build_peptide_feats(seed=3, phosphorylated=True, p4_variant="OP3")
    _, _, info = sr.p4_p5_restraint_atoms_from_feats(feats, pep_asym_hint=0)
    return info["p4_chemistry"] == "SEP" and info["p4_atom_name"] == "OP3"


def test_p4_p7_returns_ca_atoms():
    feats = build_peptide_feats(seed=4)
    p4_ca, p7_ca, info = sr.p4_p7_restraint_atoms_from_feats(feats, pep_asym_hint=0)
    names = sr.decode_names(feats["ref_atom_name_chars"][0].numpy())
    return (names[p4_ca] == "CA" and names[p7_ca] == "CA"
            and info["residue"] == 4 and info["p7_residue"] == 7)


def test_refuses_without_asym_hint():
    feats = build_peptide_feats(seed=5)
    try:
        sr.peptide_residue_atoms_from_feats(feats, 4, pep_asym_hint=None)
        return False
    except ValueError:
        return True


def test_refuses_p_number_out_of_range():
    feats = build_peptide_feats(seed=6)
    try:
        sr.peptide_residue_atoms_from_feats(feats, 11, pep_asym_hint=0)
        return False
    except ValueError:
        return True


def test_refuses_p_number_less_than_one():
    feats = build_peptide_feats(seed=7)
    try:
        sr.peptide_residue_atoms_from_feats(feats, 0, pep_asym_hint=0)
        return False
    except ValueError:
        return True


def test_second_chain_does_not_leak_into_peptide_lookup():
    feats = build_peptide_feats(seed=8, second_chain=True)
    idx4, _, info4 = sr.peptide_residue_atoms_from_feats(feats, 4, pep_asym_hint=0)
    asym_all = feats["asym_id"][0].numpy()
    return info4["chain"] == 0 and bool((asym_all[idx4] == 0).all())


def test_rank_not_raw_value():
    gapped = [101, 102, 103, 105, 106, 107, 108, 109, 110, 111]  # P4 missing, renumbered
    feats = build_peptide_feats(seed=9, residue_numbers=gapped)
    _, _, info = sr.peptide_residue_atoms_from_feats(feats, 4, pep_asym_hint=0)
    return info["residue"] == 105  # 4th DISTINCT value in ascending order, not literal 104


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


def _mutant_peptide_residue_atoms(kind):
    def fn(feats, p_number, pep_asym_hint, batch_index=0, context=""):
        import torch as _t

        def _np(x):
            return x.detach().cpu().numpy() if isinstance(x, _t.Tensor) else np.asarray(x)

        tok = _np(feats["atom_to_token"][batch_index]).argmax(axis=-1)
        asym = _np(feats["asym_id"][batch_index]).astype(np.int64)[tok]
        resi = _np(feats["residue_index"][batch_index]).astype(np.int64)[tok]
        chars = _np(feats["ref_atom_name_chars"][batch_index])
        names = sr.decode_names(chars.astype(np.int64))
        real = _np(feats["atom_pad_mask"][batch_index]).astype(bool).ravel()
        if kind == "no_asym_filter":
            on_chain = real  # BUG: forgot "& (asym == pep_asym_hint)"
        else:
            on_chain = real & (asym == pep_asym_hint)
        if kind == "value_not_rank":
            pos_mask = on_chain & (resi == p_number)  # BUG: raw value, not rank
            atom_idx = np.where(pos_mask)[0]
            return atom_idx, names[atom_idx], dict(chain=int(pep_asym_hint), residue=int(p_number))
        chain_residues = sorted(np.unique(resi[on_chain]).tolist())
        target_resi = chain_residues[p_number - 1]
        pos_mask = on_chain & (resi == target_resi)
        atom_idx = np.where(pos_mask)[0]
        return atom_idx, names[atom_idx], dict(chain=int(pep_asym_hint), residue=int(target_resi))
    return fn


def _mutant_p4_p5(kind):
    def fn(feats, pep_asym_hint, batch_index=0, context=""):
        p4_idx, p4_names, p4_info = sr.peptide_residue_atoms_from_feats(
            feats, 4, pep_asym_hint, batch_index, context)
        p5_idx, p5_names, p5_info = sr.peptide_residue_atoms_from_feats(
            feats, 5, pep_asym_hint, batch_index, context)
        if kind == "always_og":
            p4_atom, p4_atom_name = sr._first_named_atom(p4_idx, p4_names, ("OG",), context)  # BUG
        else:
            has_p = bool(np.isin(p4_names, list(sr.PHOSPHATE_ATOMS)).any())
            cand = ("O3P", "OP3") if has_p else ("OG",)
            p4_atom, p4_atom_name = sr._first_named_atom(p4_idx, p4_names, cand, context)
        p5_atom, p5_atom_name = sr._first_named_atom(p5_idx, p5_names, ("NE",), context)
        info = dict(p4_info)
        info["p4_atom_name"] = p4_atom_name
        info["p4_chemistry"] = "SEP" if p4_atom_name in ("O3P", "OP3") else "SER"
        info["p5_atom_name"] = p5_atom_name
        return p4_atom, p5_atom, info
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
        "gradient finite at exact query/anchor coincidence":
            test_gradient_finite_at_exact_query_anchor_coincidence,
        "config off by default": test_config_off_by_default,
        "config parses TARGET/W/HALFWIDTH": test_config_parses_when_set,
        "config refuses TARGET without W": test_config_refuses_target_without_weight,
        "two prefixes do not cross-talk": test_two_prefixes_do_not_cross_talk,
        "finds P4/P5/P7 at correct ranks": test_finds_p4_p5_p7_at_correct_ranks,
        "P4-P5 picks O3P when phosphorylated": test_p4_p5_picks_o3p_when_phosphorylated,
        "P4-P5 picks OG when unphosphorylated": test_p4_p5_picks_og_when_unphosphorylated,
        "P4-P5 tolerates OP3 naming variant": test_p4_p5_tolerates_op3_naming_variant,
        "P4-P7 returns CA atoms": test_p4_p7_returns_ca_atoms,
        "refuses without asym hint": test_refuses_without_asym_hint,
        "refuses p_number out of range": test_refuses_p_number_out_of_range,
        "refuses p_number < 1": test_refuses_p_number_less_than_one,
        "second chain does not leak into lookup": test_second_chain_does_not_leak_into_peptide_lookup,
        "position found by rank, not raw residue_index": test_rank_not_raw_value,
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

    muts_f = [("peptide_residue_atoms_from_feats: raw residue_index, not rank", "value_not_rank"),
              ("peptide_residue_atoms_from_feats: forgot asym_id filter", "no_asym_filter")]
    for label, kind in muts_f:
        orig = sr.peptide_residue_atoms_from_feats
        sr.peptide_residue_atoms_from_feats = _mutant_peptide_residue_atoms(kind)
        try:
            caught = []
            for name, fn in (("correct_ranks", test_finds_p4_p5_p7_at_correct_ranks),
                              ("second_chain_leak", test_second_chain_does_not_leak_into_peptide_lookup),
                              ("rank_not_value", test_rank_not_raw_value)):
                try:
                    if not fn():
                        caught.append(name)
                except Exception:
                    caught.append(f"crash:{name}")
        finally:
            sr.peptide_residue_atoms_from_feats = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    muts_p = [("p4_p5_restraint_atoms_from_feats: always picks OG, ignores SEP", "always_og")]
    for label, kind in muts_p:
        orig = sr.p4_p5_restraint_atoms_from_feats
        sr.p4_p5_restraint_atoms_from_feats = _mutant_p4_p5(kind)
        try:
            caught = []
            for name, fn in (("picks_o3p", test_p4_p5_picks_o3p_when_phosphorylated),
                              ("picks_og", test_p4_p5_picks_og_when_unphosphorylated)):
                try:
                    if not fn():
                        caught.append(name)
                except Exception:
                    caught.append(f"crash:{name}")
        finally:
            sr.p4_p5_restraint_atoms_from_feats = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    print("FAILED" if failed else "\nall properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
