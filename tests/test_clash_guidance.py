#!/usr/bin/env python3
"""Properties of clash_guidance, each named for the bug it would let through, plus
mutants that must each be caught.

Run: python3 -I tests/test_clash_guidance.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import clash_guidance as cg  # noqa: E402


def encode(name, width=4):
    codes = [ord(c) - 32 for c in name]
    return codes + [0] * (width - len(codes))


# ---------------------------------------------------------------------------
# soft_clearance / clash_guidance_term properties
# ---------------------------------------------------------------------------
def test_soft_clearance_converges_to_true_min():
    rng = np.random.default_rng(0)
    q = torch.tensor(rng.normal(size=(4, 3)), dtype=torch.float64)
    o = torch.tensor(rng.normal(size=(30, 3)), dtype=torch.float64)
    true_min = float(torch.cdist(q, o).min())
    vals = [float(cg.soft_clearance(q, o, tau)) for tau in (1.0, 0.1, 0.01, 0.001)]
    # soft-min is a LOWER bound on the true min, monotonically tightening as tau -> 0
    ok_bound = all(v <= true_min + 1e-6 for v in vals)
    ok_converge = abs(vals[-1] - true_min) < 0.05
    ok_monotone = all(vals[i] <= vals[i + 1] + 1e-9 for i in range(len(vals) - 1))
    return ok_bound and ok_converge and ok_monotone


def test_gradient_points_away_from_nearest_atom():
    """The single closest pair should dominate the gradient direction: pushing the
    query atom along +grad should increase its distance to that nearest atom."""
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    o = torch.tensor([[1.0, 0.0, 0.0], [10.0, 10.0, 10.0]], dtype=torch.float64)
    grad, val = cg.clash_guidance_term(q, o, tau=0.2)
    before = float(torch.cdist(q, o[:1]))
    after = float(torch.cdist(q + 0.01 * grad, o[:1]))
    return after > before  # moved away from the nearest atom


def test_gradient_dominated_by_the_actually_closest_pair():
    """With one close atom and one very far one, the far one must not swing the
    gradient direction -- it should still point away from the close one."""
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    close = torch.tensor([1.0, 0.0, 0.0], dtype=torch.float64)
    far = torch.tensor([0.0, 1000.0, 0.0], dtype=torch.float64)
    o = torch.stack([close, far])
    grad, _ = cg.clash_guidance_term(q, o, tau=0.2)
    direction_away_from_close = -close / close.norm()
    cos_sim = float((grad / grad.norm()) @ direction_away_from_close)
    return cos_sim > 0.99


def test_works_under_ambient_no_grad():
    """The real caller is AtomDiffusion.sample(), which runs under torch.no_grad().
    Job 3704493 crashed here: 'element 0 of tensors does not require grad and
    does not have a grad_fn', because autograd mode is a global context flag,
    not a per-tensor property, so requires_grad_(True) alone is not enough."""
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    o = torch.tensor([[1.0, 0.0, 0.0], [10.0, 10.0, 10.0]], dtype=torch.float64)
    with torch.no_grad():
        grad, val = cg.clash_guidance_term(q, o, tau=0.2)
    return float(grad.norm()) > 0 and torch.isfinite(val).all()


def test_works_under_ambient_inference_mode():
    """Lightning's validation loop (the REAL caller's caller) runs under
    torch.inference_mode(), a stronger flag than no_grad(): enable_grad() alone
    does not undo it -- an inference tensor stays one through enable_grad(),
    detach() and clone() alike. Job 3704536 crashed with the IDENTICAL error as
    3704493 even after adding enable_grad(), which is what caught this: only
    torch.inference_mode(False) actually lifts it. Reproduced locally (this
    test) before the third LS6 attempt, which then worked first try."""
    q = torch.tensor([[0.0, 0.0, 0.0]], dtype=torch.float64)
    o = torch.tensor([[1.0, 0.0, 0.0], [10.0, 10.0, 10.0]], dtype=torch.float64)
    with torch.inference_mode():
        qi, oi = q.clone(), o.clone()
        grad, val = cg.clash_guidance_term(qi, oi, tau=0.2)
    return float(grad.norm()) > 0 and torch.isfinite(val).all()


def test_batched_matches_per_row_separate_calls():
    """A multiplicity-batched call must give EACH row exactly the gradient and
    value a separate unbatched call on that row alone would give -- the property
    that makes summing per-row values before backward() correct."""
    rng = np.random.default_rng(7)
    M, Q, O = 5, 4, 12
    q = torch.tensor(rng.normal(size=(M, Q, 3)), dtype=torch.float64)
    o = torch.tensor(rng.normal(size=(M, O, 3)), dtype=torch.float64)
    grad_batched, val_batched = cg.clash_guidance_term(q, o, tau=0.3)
    ok = True
    for m in range(M):
        grad_m, val_m = cg.clash_guidance_term(q[m], o[m], tau=0.3)
        ok &= bool(torch.allclose(grad_batched[m], grad_m, atol=1e-10))
        ok &= bool(torch.allclose(val_batched[m], val_m, atol=1e-10))
    return ok


def test_numpy_input_refused_for_gradient():
    q = np.zeros((1, 3))
    o = np.ones((2, 3))
    try:
        cg.clash_guidance_term(q, o, tau=0.2)
        return False
    except TypeError:
        return True


# ---------------------------------------------------------------------------
# clash_atoms_from_feats properties, on a synthetic doubly-phosphorylated peptide
# ---------------------------------------------------------------------------
def build_feats(seed=0, double_phospho=True, second_chain_phospho=False,
                 phospho_oxygen_names=("O1P", "O2P", "O3P")):
    """Peptide chain (asym=0): 6 residues, SEP at residue 2 and (if double_phospho)
    residue 4. MHC chain (asym=1): 8 plain residues. 3 padded slots. Atom order
    shuffled, independent of which atoms are 'real'. phospho_oxygen_names lets a
    caller build the OP1/OP2/OP3 naming variant instead of the default O1P/O2P/O3P
    (both are real PDB/CCD conventions for the same three atoms)."""
    rng = np.random.default_rng(seed)
    atoms = []  # (asym, resi, name, xyz)

    def residue(ch, r, base_x, extra=()):
        atoms.append((ch, r, "N", (base_x, 0.0, 0.0)))
        atoms.append((ch, r, "CA", (base_x + 1.46, 0.0, 0.0)))
        atoms.append((ch, r, "C", (base_x + 2.98, 0.0, 0.0)))
        atoms.append((ch, r, "O", (base_x + 2.98, 1.2, 0.0)))
        atoms.append((ch, r, "CB", (base_x + 1.46, -1.5, 0.0)))
        for k, nm in enumerate(extra):
            atoms.append((ch, r, nm, (base_x + 1.46, 1.5 + k, 1.0)))

    sep_atoms = ("OG", "P") + tuple(phospho_oxygen_names)
    for r in range(1, 7):
        extra = sep_atoms if r == 2 else ()
        if double_phospho and r == 4:
            extra = sep_atoms
        residue(0, r, 4.31 * r, extra=extra)
    chain2 = 2 if second_chain_phospho else 1
    for r in range(1, 9):
        extra = sep_atoms if (second_chain_phospho and r == 3) else ()
        residue(chain2, r, 4.31 * r + 100.0, extra=extra)

    n_real = len(atoms)
    order = rng.permutation(n_real)
    atoms = [atoms[i] for i in order]
    pad = 3
    asym = np.array([a[0] for a in atoms] + [9, 9, 9])
    resi = np.array([a[1] for a in atoms] + [1, 1, 1])
    names_list = [a[2] for a in atoms] + ["", "", ""]
    real = np.array([True] * n_real + [False] * pad)
    coords = np.array([a[3] for a in atoms] + [[0, 0, 0]] * pad, dtype=np.float64)

    n_tok = n_real + pad
    atom_to_token = np.eye(n_tok, dtype=np.float32)  # one atom per token, simplest valid case
    name_chars = np.array([encode(n) for n in names_list], dtype=np.int64)

    feats = {
        "atom_to_token": torch.tensor(atom_to_token)[None],
        "asym_id": torch.tensor(asym, dtype=torch.int64)[None],
        "residue_index": torch.tensor(resi, dtype=torch.int64)[None],
        "ref_atom_name_chars": torch.tensor(name_chars)[None],
        "atom_pad_mask": torch.tensor(real)[None],
    }
    return feats, coords


def test_finds_p4_and_p6_in_residue_order_not_discovery_order():
    feats, _ = build_feats(seed=0, double_phospho=True)
    idx0, other0, meta0 = cg.clash_atoms_from_feats(feats, site_ordinal=0)
    idx1, other1, meta1 = cg.clash_atoms_from_feats(feats, site_ordinal=1)
    return meta0["residue"] == 2 and meta1["residue"] == 4 and len(idx0) == 4 and len(idx1) == 4


def test_phospho_and_other_are_disjoint_and_exclude_padding():
    feats, _ = build_feats(seed=1, double_phospho=True)
    idx, other, _ = cg.clash_atoms_from_feats(feats, site_ordinal=0)
    real = feats["atom_pad_mask"][0].numpy()
    overlap = len(set(idx.tolist()) & set(other.tolist())) == 0
    no_pad_in_other = real[other].all()
    no_pad_in_phospho = real[idx].all()
    return overlap and no_pad_in_other and no_pad_in_phospho


def test_refuses_out_of_range_site_ordinal():
    feats, _ = build_feats(seed=2, double_phospho=False)
    try:
        cg.clash_atoms_from_feats(feats, site_ordinal=1)  # only 1 site exists
        return False
    except ValueError:
        return True


def test_refuses_no_phosphate_at_all():
    feats, _ = build_feats(seed=3, double_phospho=False)
    # strip the single phosphosite's phosphate atoms by renaming them
    names = cg.decode_names(feats["ref_atom_name_chars"][0].numpy())
    mask = np.isin(names, list(cg.PHOSPHATE_ATOMS))
    chars = feats["ref_atom_name_chars"][0].clone()
    chars[torch.tensor(mask)] = torch.tensor(encode(""))
    feats2 = dict(feats)
    feats2["ref_atom_name_chars"] = chars[None]
    try:
        cg.clash_atoms_from_feats(feats2, site_ordinal=0)
        return False
    except ValueError:
        return True


def test_refuses_ambiguous_chain_without_hint():
    feats, _ = build_feats(seed=4, double_phospho=True, second_chain_phospho=True)
    try:
        cg.clash_atoms_from_feats(feats, site_ordinal=0)
        return False
    except ValueError:
        return True


def test_asym_hint_disambiguates():
    feats, _ = build_feats(seed=5, double_phospho=True, second_chain_phospho=True)
    idx, other, meta = cg.clash_atoms_from_feats(feats, site_ordinal=0, pep_asym_hint=0)
    return meta["chain"] == 0


def test_other_excludes_whole_phospho_residue_not_just_its_phosphate_atoms():
    """Independent audit, 2026-12-27: 'other' used to be real & ~phospho_mask, which
    only subtracted the 4 phosphate-named atoms, leaving the SAME residue's own
    backbone/OG (including the covalent P-OG bond partner) inside 'other' --
    measured on data/7cir.cif to make the soft-min dominated by that ~1.6 A
    covalent bond rather than a real clash. 'other' must exclude the whole
    residue, matching combined_cluster_clash.py's own definition."""
    feats, _ = build_feats(seed=20, double_phospho=False)
    idx, other, meta = cg.clash_atoms_from_feats(feats, site_ordinal=0)
    tok = feats["atom_to_token"][0].numpy().argmax(axis=-1)
    asym = feats["asym_id"][0].numpy()[tok]
    resi = feats["residue_index"][0].numpy()[tok]
    same_residue_in_other = bool(
        ((asym[other] == meta["chain"]) & (resi[other] == meta["residue"])).any())
    return len(idx) == 4 and not same_residue_in_other


def test_tolerates_op1_op2_op3_naming():
    feats, _ = build_feats(seed=21, double_phospho=False,
                            phospho_oxygen_names=("OP1", "OP2", "OP3"))
    idx, other, meta = cg.clash_atoms_from_feats(feats, site_ordinal=0)
    return len(idx) == 4


def test_anchor_idx_points_at_the_correct_og():
    """meta['anchor_idx'] must be the one atom the phospho_idx group is
    covalently esterified to -- the fix in project_out_bond_stretch is
    worthless if this points at the wrong atom or the wrong residue."""
    feats, _ = build_feats(seed=30, double_phospho=True)
    idx, other, meta = cg.clash_atoms_from_feats(feats, site_ordinal=1)  # P6
    tok = feats["atom_to_token"][0].numpy().argmax(axis=-1)
    asym = feats["asym_id"][0].numpy()[tok]
    resi = feats["residue_index"][0].numpy()[tok]
    names = cg.decode_names(feats["ref_atom_name_chars"][0].numpy())[tok]
    a = meta["anchor_idx"]
    right_residue = asym[a] == meta["chain"] and resi[a] == meta["residue"]
    right_name = names[a] == "OG"
    not_in_query = a not in set(idx.tolist())
    return right_residue and right_name and not_in_query


def test_phospho_idx_is_ordered_p_first():
    """project_out_bond_stretch assumes row 0 of the query set is P (the atom
    actually bonded to the anchor) -- clash_atoms_from_feats must guarantee
    that ordering, not just return the right 4 atoms in whatever order
    np.where happened to find them."""
    feats, _ = build_feats(seed=31, double_phospho=False)
    idx, other, meta = cg.clash_atoms_from_feats(feats, site_ordinal=0)
    return meta["names"][0] == "P"


def test_project_out_bond_stretch_removes_pure_stretch():
    """A gradient pointing straight away from the anchor (pure stretch) must
    be zeroed entirely on row 0 after projection."""
    anchor = torch.tensor([0.0, 0.0, 0.0], dtype=torch.float64)
    q = torch.tensor([[1.6, 0.0, 0.0], [5.0, 5.0, 5.0], [6.0, 6.0, 6.0], [7.0, 7.0, 7.0]],
                      dtype=torch.float64)
    grad = torch.zeros_like(q)
    grad[0] = torch.tensor([1.0, 0.0, 0.0])  # straight away from anchor along +x
    out = cg.project_out_bond_stretch(grad, q, anchor)
    return float(out[0].norm()) < 1e-9


def test_project_out_bond_stretch_preserves_pure_tangential():
    """A gradient perpendicular to the bond (pure tangential motion, clears a
    clash without touching bond length) must pass through unchanged."""
    anchor = torch.tensor([0.0, 0.0, 0.0], dtype=torch.float64)
    q = torch.tensor([[1.6, 0.0, 0.0], [5.0, 5.0, 5.0], [6.0, 6.0, 6.0], [7.0, 7.0, 7.0]],
                      dtype=torch.float64)
    grad = torch.zeros_like(q)
    grad[0] = torch.tensor([0.0, 1.0, 0.0])  # perpendicular to the P-anchor bond (x-axis)
    out = cg.project_out_bond_stretch(grad, q, anchor)
    return bool(torch.allclose(out[0], grad[0], atol=1e-9))


def test_project_out_bond_stretch_is_one_sided():
    """A gradient pointing TOWARD the anchor (would shorten/compress the bond)
    must be preserved, not zeroed -- only stretching is forbidden, matching
    bond_projection's own two-sided band (compression is its problem to fix,
    not clash_guidance's problem to pre-empt)."""
    anchor = torch.tensor([0.0, 0.0, 0.0], dtype=torch.float64)
    q = torch.tensor([[1.6, 0.0, 0.0], [5.0, 5.0, 5.0], [6.0, 6.0, 6.0], [7.0, 7.0, 7.0]],
                      dtype=torch.float64)
    grad = torch.zeros_like(q)
    grad[0] = torch.tensor([-1.0, 0.0, 0.0])  # toward the anchor (compressing)
    out = cg.project_out_bond_stretch(grad, q, anchor)
    return bool(torch.allclose(out[0], grad[0], atol=1e-9))


def test_project_out_bond_stretch_only_touches_row_zero():
    """Rows 1-3 (the terminal phosphate oxygens) are not bonded to the
    anchor -- their gradient must be untouched regardless of direction."""
    anchor = torch.tensor([0.0, 0.0, 0.0], dtype=torch.float64)
    q = torch.tensor([[1.6, 0.0, 0.0], [5.0, 5.0, 5.0], [6.0, 6.0, 6.0], [7.0, 7.0, 7.0]],
                      dtype=torch.float64)
    grad = torch.tensor([[1.0, 0.0, 0.0], [0.3, -0.1, 0.9], [-0.2, 0.4, 0.1], [0.0, 0.0, -1.0]],
                         dtype=torch.float64)
    out = cg.project_out_bond_stretch(grad, q, anchor)
    return bool(torch.allclose(out[1:], grad[1:], atol=1e-9))


def test_project_out_bond_stretch_batched():
    """Must work over leading batch dims (the real caller passes a
    multiplicity-batched tensor), matching clash_guidance_term's own
    batching convention."""
    rng = np.random.default_rng(11)
    M = 5
    anchor = torch.tensor(rng.normal(size=(M, 3)), dtype=torch.float64)
    q = torch.tensor(rng.normal(size=(M, 4, 3)), dtype=torch.float64)
    grad = torch.tensor(rng.normal(size=(M, 4, 3)), dtype=torch.float64)
    out = cg.project_out_bond_stretch(grad, q, anchor)
    ok = True
    for m in range(M):
        out_m = cg.project_out_bond_stretch(grad[m], q[m], anchor[m])
        ok &= bool(torch.allclose(out[m], out_m, atol=1e-9))
    return ok


def test_project_out_bond_stretch_never_increases_distance_after_a_small_step():
    """The property that actually matters, stated correctly: the FIRST-ORDER
    (directional-derivative) effect of the projected gradient on the P-anchor
    distance must be <= 0 for every random direction -- not that a finite
    step never increases the realized distance, which is mathematically
    impossible to guarantee for a nonzero tangential component (moving
    tangentially away from a point in 3D always increases the straight-line
    distance at O(step^2); no projection changes that, it is curvature, not
    a bug). Confirmed empirically 2026-12-30: the finite-step version of this
    test scales as step^2 -- 4.65e-4 at step=0.01 down to 4.4e-16 at
    step=1e-8 -- i.e. a curvature artifact, not a real violation. Checked
    directly here using the gradient of the distance itself (the unit radial
    vector) rather than a finite step."""
    rng = np.random.default_rng(42)
    anchor = torch.tensor([0.0, 0.0, 0.0], dtype=torch.float64)
    bad = 0
    for _ in range(200):
        p_dir = rng.normal(size=3); p_dir /= np.linalg.norm(p_dir)
        p = torch.tensor(1.6 * p_dir, dtype=torch.float64)
        q = torch.stack([p, p + 3.0, p + 4.0, p + 5.0])
        g = torch.tensor(rng.normal(size=(4, 3)), dtype=torch.float64)
        out = cg.project_out_bond_stretch(g, q, anchor)
        bond_dir = (q[0] - anchor) / (q[0] - anchor).norm()
        directional_derivative = float((out[0] * bond_dir).sum())
        if directional_derivative > 1e-9:
            bad += 1
    return bad == 0


def test_gradient_finite_at_exact_coincidence():
    """Independent audit, 2026-12-27: a query atom and an 'other' atom at the
    EXACT same coordinates (padding placeholders at the origin, or unresolved-
    density atoms sharing a position) used to give clash_guidance_term a 0/0
    gradient -- confirmed via torch.zeros(3, requires_grad=True).pow(2).sum()
    .pow(0.5).backward() -> nan, reproduced through this real call path."""
    q = torch.zeros((1, 3), dtype=torch.float64)
    o = torch.zeros((1, 3), dtype=torch.float64)
    grad, val = cg.clash_guidance_term(q, o, tau=0.5)
    return bool(torch.isfinite(grad).all()) and bool(torch.isfinite(val).all())


class _EnvGuard:
    """Context manager: clear the clash-guidance env vars before/after."""
    KEYS = ("BOLTZ_CLASH_GUIDANCE_W", "BOLTZ_CLASH_GUIDANCE_SITE",
            "BOLTZ_CLASH_GUIDANCE_TAU", "BOLTZ_CLASH_GUIDANCE_ASYM")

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


# ---------------------------------------------------------------------------
# mutants: each must break at least one property above
# ---------------------------------------------------------------------------
def _mutant_soft_clearance(kind):
    def fn(query_coords, other_coords, tau):
        lib = __import__("torch") if cg._is_torch(query_coords) else np
        diff = query_coords[:, None, :] - other_coords[None, :, :]
        d = (diff ** 2).sum(-1) ** 0.5
        flat = d.reshape(-1)
        if kind == "sign_flip":
            return tau * cg._logsumexp(-flat / tau, axis=0, lib=lib)  # dropped the minus
        if kind == "no_tau_scale":
            return -cg._logsumexp(-flat / tau, axis=0, lib=lib)
        if kind == "mean_not_min":
            return -flat.mean() if lib is np else -flat.mean()
        if kind == "no_epsilon":
            # Correct formula, but operating on this mutant's own `d` (defined
            # above, deliberately without the +1e-12 epsilon the real fix adds)
            # -- reproduces the pre-fix 0/0 gradient at exact coincidence.
            return -tau * cg._logsumexp(-flat / tau, axis=0, lib=lib)
        raise ValueError(kind)
    return fn


def _mutant_clash_atoms(kind):
    def fn(feats, site_ordinal, batch_index=0, pep_asym_hint=None, context=""):
        import torch as _t

        def _np(x):
            return x.detach().cpu().numpy() if isinstance(x, _t.Tensor) else np.asarray(x)

        tok = _np(feats["atom_to_token"][batch_index]).argmax(axis=-1)
        asym = _np(feats["asym_id"][batch_index]).astype(np.int64)[tok]
        resi = _np(feats["residue_index"][batch_index]).astype(np.int64)[tok]
        chars = _np(feats["ref_atom_name_chars"][batch_index])
        names = cg.decode_names(chars.astype(np.int64))
        real = _np(feats["atom_pad_mask"][batch_index]).astype(bool).ravel()
        if kind == "ignore_padding":
            real = np.ones_like(real)
        is_phos = real & np.isin(names, list(cg.PHOSPHATE_ATOMS))
        chain = np.unique(asym[is_phos])[0]
        on_chain = is_phos & (asym == chain)
        phos_residues = sorted(np.unique(resi[on_chain]).tolist())
        if kind == "descending_order":
            phos_residues = phos_residues[::-1]
        target = phos_residues[site_ordinal]
        phospho_mask = on_chain & (resi == target)
        phospho_idx = np.where(phospho_mask)[0]
        if kind == "strict_o1p_naming":
            # Pre-fix check: only O1P/O2P/O3P accepted, not the OP1/OP2/OP3 variant.
            missing = [a for a in ("P", "O1P", "O2P", "O3P") if a not in set(names[phospho_idx])]
            if missing:
                raise ValueError(f"missing {missing}")
        if kind == "own_residue_leak":
            # Pre-fix bug: excludes only the 4 phosphate atoms from "other", not
            # the whole residue (backbone/OG stay in "other").
            other_idx = np.where(real & ~phospho_mask)[0]
        else:
            own_residue_mask = real & (asym == chain) & (resi == target)
            other_idx = np.where(real & ~own_residue_mask)[0]
        return phospho_idx, other_idx, dict(chain=int(chain), residue=int(target))
    return fn


def main():
    tests = {
        "soft_clearance converges to true min": test_soft_clearance_converges_to_true_min,
        "gradient points away from nearest atom": test_gradient_points_away_from_nearest_atom,
        "gradient dominated by the closest pair": test_gradient_dominated_by_the_actually_closest_pair,
        "batched call matches per-row separate calls": test_batched_matches_per_row_separate_calls,
        "works under ambient torch.no_grad()": test_works_under_ambient_no_grad,
        "works under ambient torch.inference_mode()": test_works_under_ambient_inference_mode,
        "numpy input refused for gradient": test_numpy_input_refused_for_gradient,
        "finds P4/P6 by residue order not discovery order": test_finds_p4_and_p6_in_residue_order_not_discovery_order,
        "phospho/other disjoint, padding excluded": test_phospho_and_other_are_disjoint_and_exclude_padding,
        "refuses out-of-range site_ordinal": test_refuses_out_of_range_site_ordinal,
        "refuses zero phosphate atoms": test_refuses_no_phosphate_at_all,
        "refuses ambiguous chain without hint": test_refuses_ambiguous_chain_without_hint,
        "asym hint disambiguates": test_asym_hint_disambiguates,
        "other excludes whole phospho residue, not just its phosphate atoms":
            test_other_excludes_whole_phospho_residue_not_just_its_phosphate_atoms,
        "tolerates OP1/OP2/OP3 naming": test_tolerates_op1_op2_op3_naming,
        "gradient finite at exact coincidence": test_gradient_finite_at_exact_coincidence,
        "anchor_idx points at the correct OG": test_anchor_idx_points_at_the_correct_og,
        "phospho_idx is ordered P first": test_phospho_idx_is_ordered_p_first,
        "project_out_bond_stretch removes pure stretch": test_project_out_bond_stretch_removes_pure_stretch,
        "project_out_bond_stretch preserves pure tangential": test_project_out_bond_stretch_preserves_pure_tangential,
        "project_out_bond_stretch is one-sided (compression untouched)": test_project_out_bond_stretch_is_one_sided,
        "project_out_bond_stretch only touches row 0": test_project_out_bond_stretch_only_touches_row_zero,
        "project_out_bond_stretch works batched": test_project_out_bond_stretch_batched,
        "project_out_bond_stretch never increases P-anchor distance": test_project_out_bond_stretch_never_increases_distance_after_a_small_step,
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

    with _EnvGuard():
        import os
        ok = cg.config_from_env() == {"on": False}
        print(f"  {'ok  ' if ok else 'FAIL'} config off by default")
        failed += not ok
    with _EnvGuard():
        import os
        os.environ["BOLTZ_CLASH_GUIDANCE_W"] = "1.0"
        try:
            cg.config_from_env()
            ok = False
        except ValueError:
            ok = True
        print(f"  {'ok  ' if ok else 'FAIL'} config refuses W without SITE")
        failed += not ok

    print("\nmutants (each must break at least one property):")
    muts_sc = [("soft_clearance: sign flipped (ascent becomes descent)", "sign_flip"),
               ("soft_clearance: tau not used to scale the LSE", "no_tau_scale"),
               ("soft_clearance: mean distance, not min", "mean_not_min"),
               ("soft_clearance: no epsilon (0/0 grad at exact coincidence)", "no_epsilon")]
    for label, kind in muts_sc:
        orig = cg.soft_clearance
        cg.soft_clearance = _mutant_soft_clearance(kind)
        try:
            caught = []
            for name, fn in (("converge", test_soft_clearance_converges_to_true_min),
                              ("gradient_away", test_gradient_points_away_from_nearest_atom),
                              ("gradient_dominated", test_gradient_dominated_by_the_actually_closest_pair),
                              ("finite_at_coincidence", test_gradient_finite_at_exact_coincidence)):
                try:
                    if not fn():
                        caught.append(name)
                except Exception:
                    caught.append(f"crash:{name}")
        finally:
            cg.soft_clearance = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    muts_ca = [("clash_atoms: padding not excluded", "ignore_padding"),
               ("clash_atoms: phospho residues read in descending order", "descending_order"),
               ("clash_atoms: 'other' leaks the rest of the phospho residue", "own_residue_leak"),
               ("clash_atoms: strict O1P/O2P/O3P naming only", "strict_o1p_naming")]
    for label, kind in muts_ca:
        orig = cg.clash_atoms_from_feats
        cg.clash_atoms_from_feats = _mutant_clash_atoms(kind)
        try:
            caught = []
            try:
                if not test_finds_p4_and_p6_in_residue_order_not_discovery_order():
                    caught.append("residue_order")
            except Exception:
                caught.append("crash:residue_order")
            try:
                if not test_phospho_and_other_are_disjoint_and_exclude_padding():
                    caught.append("disjoint_padding")
            except Exception:
                caught.append("crash:disjoint_padding")
            try:
                if not test_other_excludes_whole_phospho_residue_not_just_its_phosphate_atoms():
                    caught.append("own_residue_excluded")
            except Exception:
                caught.append("crash:own_residue_excluded")
            try:
                if not test_tolerates_op1_op2_op3_naming():
                    caught.append("op_naming")
            except Exception:
                caught.append("crash:op_naming")
        finally:
            cg.clash_atoms_from_feats = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    def _mutant_no_context_managers(query_coords, other_coords, tau):
        q = query_coords.detach().clone().requires_grad_(True)
        val = cg.soft_clearance(q, other_coords.detach(), tau)
        (grad,) = torch.autograd.grad(val.sum(), q)
        return grad, val.detach()

    def _mutant_enable_grad_only(query_coords, other_coords, tau):
        import torch as _t
        with _t.enable_grad():
            q = query_coords.detach().clone().requires_grad_(True)
            val = cg.soft_clearance(q, other_coords.detach(), tau)
            (grad,) = _t.autograd.grad(val.sum(), q)
        return grad, val.detach()

    grad_mutants = [
        ("clash_guidance_term: dropped both context managers (job 3704493's bug)",
         _mutant_no_context_managers),
        ("clash_guidance_term: enable_grad() but no inference_mode(False) (job 3704536's bug)",
         _mutant_enable_grad_only),
    ]
    for label, mutant_fn in grad_mutants:
        orig = cg.clash_guidance_term
        cg.clash_guidance_term = mutant_fn
        try:
            caught = []
            for name, fn in (("no_grad", test_works_under_ambient_no_grad),
                              ("inference_mode", test_works_under_ambient_inference_mode)):
                try:
                    if not fn():
                        caught.append(name)
                except Exception:
                    caught.append(f"crash:{name}")
        finally:
            cg.clash_guidance_term = orig
        print(f"  mutant: {label:<58} {'caught by ' + ', '.join(caught) if caught else 'NOT CAUGHT  <-- hole'}")
        failed += not caught

    print("FAILED" if failed else "\nall properties hold and every mutant was caught")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
