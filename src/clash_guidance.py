"""Clash-clearance guidance: nudge the denoiser's own prediction toward a known
phosphosite having room, instead of only selecting for it after the fact.

THE IDEA. `combined_cluster_clash.py` found that a sample's P6 phosphate-to-rest-of-
structure minimum distance ("clearance") separates good samples from bad ones in the
already-generated pool (0.751 A mean rmsd in the high-clearance cluster vs 1.194 A in the
low one, p=2.7e-16). That is free but it only re-sorts a fixed batch. This pushes the SAME
signal into the sampler itself: at each denoising step, nudge the predicted coordinates in
the direction that increases clearance, the same way `contrast_guidance.py` adds an
additive term to the denoised prediction before the next step.

WHY A SOFT-MIN. The real clearance is `min` over every (phosphate atom, other atom) pair --
zero gradient almost everywhere, discontinuous at the argmin, useless for ascent. This
module's `soft_clearance` replaces BOTH levels of that min (across the 4 phosphate atoms,
and across every other atom) with one soft-min (negative-tau times log-sum-exp(-d/tau)) over
the full flattened pairwise distance matrix. This is an approximation, not the real
clearance recomputed smoothly, and callers that need the real number (scoring, reporting)
must use the hard min elsewhere -- this module never reports a number as if it were that.

COMPOSITION, not reinvention. `bond_projection.py` already exists to clean up covalent
geometry that guidance damages, and its own docstring says it acts "after guidance and
before the update". This module's job stops at producing the nudge; it does not touch bond
lengths, and the patch that uses it must run bond_projection afterward in the same step
(see reports/PLAN_clash_guidance_pilot.md for why this is required, not optional, in THIS
codebase specifically -- contrast guidance already broke backbone geometry that bond
projection alone did not fully fix).

Pure array code, numpy AND torch, so unit tests run with no GPU and the same functions run
in the sampler.
"""
from __future__ import annotations

import os

import numpy as np

PHOSPHATE_ATOMS = frozenset({"P", "O1P", "O2P", "O3P", "OP1", "OP2", "OP3"})

# The single atom each modified residue's phosphate is covalently esterified to --
# NOT in PHOSPHATE_ATOMS (clash_atoms_from_feats already excludes it from both the
# guidance's query set and its clash-partner pool), but it is the fixed point the
# P-anchor bond is measured against. One name per residue type; no ambiguity.
ANCHOR_ATOMS = frozenset({"OG", "OG1", "OH"})  # SEP, TPO, PTR respectively


def _is_torch(x) -> bool:
    return hasattr(x, "clone") and hasattr(x, "detach")


def _logsumexp(x, axis, lib):
    if lib is np:
        m = np.max(x, axis=axis, keepdims=True)
        return (m + np.log(np.sum(np.exp(x - m), axis=axis, keepdims=True))).squeeze(axis)
    import torch

    return torch.logsumexp(x, dim=axis)


def soft_clearance(query_coords, other_coords, tau: float):
    """Soft-min of every pairwise distance between query and other atoms, batched
    over any number of leading dimensions.

    query_coords: (..., Q, 3). other_coords: (..., O, 3), SAME leading dims (e.g.
    a `multiplicity` sampling batch: each row has its own coordinates for the
    SAME atom indices). No leading dims at all (plain (Q,3)/(O,3)) also works.
    Both numpy or both torch, same backend. Returns shape (...,) -- one soft-min
    per leading-dim row, NOT reduced to a single scalar, so a caller that needs
    one number per batch row (e.g. to report per-sample clearance) gets it
    directly; sum it before `.backward()` for the batched gradient (see
    `clash_guidance_term`), since rows don't interact in the forward pass.

    tau > 0; smaller tau tracks the true min more closely but the gradient gets
    peakier (more like the useless true-min gradient) as tau -> 0.

    `-tau * logsumexp(-d / tau)` is a smooth lower bound on `min(d)` that converges
    to it as tau -> 0, standard soft-min. Differentiable everywhere, including at
    distance ties, unlike `min` itself.

    The `+ 1e-12` below (negligible at Angstrom scale: shifts every distance by
    <1e-6 A) keeps the gradient finite if a query and an other atom ever land at
    EXACTLY the same coordinates (padding placeholders at the origin, or an
    unresolved-density atom) -- `(diff**2).sum(-1) ** 0.5` alone has a 0/0
    gradient at that single point (independent audit, 2026-12-27: confirmed via
    `torch.zeros(3, requires_grad=True).pow(2).sum().pow(0.5)`.backward() ->
    nan, reproduced through this function's real call path). Not the same
    thing the "differentiable... at distance ties" sentence above already
    covers (two DIFFERENT distances happening to be equal) -- this is the
    one DISTANCE itself being exactly zero.
    """
    lib = __import__("torch") if _is_torch(query_coords) else np
    diff = query_coords[..., :, None, :] - other_coords[..., None, :, :]
    d = ((diff ** 2).sum(-1) + 1e-12) ** 0.5  # (..., Q, O)
    batch_shape = d.shape[:-2]
    flat = d.reshape(batch_shape + (-1,))
    return -tau * _logsumexp(-flat / tau, axis=-1, lib=lib)


def clash_guidance_term(query_coords, other_coords, tau: float):
    """Gradient of soft_clearance w.r.t. query_coords, i.e. the ASCENT direction
    (more clearance), batched over any leading dims exactly like soft_clearance.
    Torch only (needs autograd); numpy inputs raise.

    Returns (grad_query, soft_clearance_value): grad_query same shape as
    query_coords, soft_clearance_value shape (...,) (one per batch row, unreduced).
    The caller decides the step size (w); this returns a unit-scale gradient, not
    a pre-scaled update.

    Batching correctness: each batch row's forward value depends only on that
    row's own query/other coordinates (no cross-row terms), so summing the
    per-row values before backward() gives each row exactly the gradient a
    separate per-row call would -- standard elementwise-batch autograd, checked
    directly by the per-row-vs-batched-call property test in
    tests/test_clash_guidance.py.

    The real caller is inside AtomDiffusion.sample(), called from Lightning's
    validation loop, which runs under torch.inference_mode() (Lightning's
    default), a STRONGER, SEPARATE flag from grad-mode: torch.enable_grad()
    alone does not undo it (confirmed the hard way twice: job 3704493 failed
    with plain torch.no_grad() unhandled; job 3704536, after adding
    torch.enable_grad(), failed again with the IDENTICAL error --
    "element 0 of tensors does not require grad and does not have a grad_fn"
    -- because an inference tensor stays an inference tensor through
    enable_grad(), detach() and clone() alike; only torch.inference_mode(False)
    lifts that. Reproduced locally both ways before touching LS6 a third time.
    This function therefore lifts BOTH: inference_mode(False) first, then
    enable_grad(), regardless of the caller's ambient mode.
    """
    import torch

    if not _is_torch(query_coords):
        raise TypeError("clash_guidance_term needs torch tensors (it differentiates)")
    with torch.inference_mode(False), torch.enable_grad():
        q = query_coords.detach().clone().requires_grad_(True)
        val = soft_clearance(q, other_coords.detach(), tau)
        (grad,) = torch.autograd.grad(val.sum(), q)
    return grad, val.detach()



def project_out_bond_stretch(grad, query_coords, anchor_coords):
    """Remove the component of `grad` that would stretch the query atom's
    covalent bond to a FIXED external anchor not itself in the query set.

    WHY THIS EXISTS. clash_guidance's query atoms are the phosphate group
    (P, O1P, O2P, O3P); their serine/threonine/tyrosine oxygen anchor is
    deliberately excluded from both the query set and the clash-partner pool
    (clash_atoms_from_feats already does this -- including it as a clash
    partner was found 2026-12-27 to falsely dominate the soft-min with its
    own ~1.6 A covalent bond). But excluding the anchor from everything means
    nothing in THIS module stops the ascent gradient from pushing P straight
    away from it every step. bond_projection.py is supposed to pull it back
    afterward, and its own target band for this exact pair ([ref-0.10,
    ref+0.10] around the ~1.6-1.7 A reference conformer) is comfortably
    inside the 1.35-1.75 A validity gate -- so in principle nothing should
    ever detach. Empirically, every clashguid_pilot_*/clashguid_wext_* P6 arm
    detaches the phosphoester anyway (found 2026-12-30, scripts/
    check_chem_validity.py gated against the same arms' pep_rmsd: w=1.0 is
    0/20 intact). The per-step nudge is outrunning the per-step projection.
    This is the fix at the source rather than a bigger projection budget:
    stop the nudge from working against its own cleanup step in the first
    place.

    query_coords: (..., Q, 3), the SAME tensor clash_guidance_term was given
    as its query (here Q=4: P, O1P, O2P, O3P -- but this function does not
    assume which row is P; only `anchor_coords` need correspond to query row
    0 by convention of the caller. See `anchor_row` below for the general
    case.)
    anchor_coords: (..., 3), the FIXED anchor position (e.g. OG). Not a
    query atom -- no gradient exists for it, so none is redistributed onto
    it; it only defines the direction to protect.
    grad: same shape as query_coords (the ascent gradient to be filtered).

    Only ROW 0 of query_coords/grad is assumed bonded to the anchor (that is
    P's position in clash_atoms_from_feats' ordering: P, O1P, O2P, O3P --
    the three terminal oxygens are not themselves bonded to the anchor).
    Only the STRETCHING component is removed (one-sided): the nudge can
    still move P tangentially (clearing the clash) or even shorten the bond
    back toward its reference length; only the component that would lengthen
    it past where it already is gets zeroed. This keeps the fix minimal --
    it does not forbid clash guidance from working, only from cannibalizing
    the one bond nothing else is protecting.
    """
    out = grad.clone()
    bond_vec = query_coords[..., 0, :] - anchor_coords
    bond_len = bond_vec.norm(dim=-1, keepdim=True).clamp_min(1e-8)
    bond_dir = bond_vec / bond_len
    g0 = out[..., 0, :]
    radial = (g0 * bond_dir).sum(dim=-1, keepdim=True)
    stretching = radial.clamp_min(0.0)
    out[..., 0, :] = g0 - stretching * bond_dir
    return out


def decode_names(name_chars) -> np.ndarray:
    """(N, C) int character codes (ord(c) - 32, 0 = blank) -> (N,) str. Same
    convention as bond_projection.decode_names; duplicated here (not imported) so
    this module has no import-time dependency on the bond-projection module."""
    chars = np.asarray(name_chars, dtype=np.int64)
    if chars.ndim != 2:
        raise ValueError(f"name_chars must be (N, C), got {chars.shape}")
    out = []
    for row in chars:
        out.append("".join(chr(int(c) + 32) for c in row).strip())
    return np.asarray(out, dtype=object)


def clash_atoms_from_feats(feats, site_ordinal: int, batch_index: int = 0,
                           pep_asym_hint=None, context: str = ""):
    """Find (phospho_atom_idx, other_atom_idx) -- padded-tensor indices straight
    into feats' own atom axis (NOT a dump index; no translation needed, since the
    sampler's atom_coords_denoised uses this exact same ordering).

    site_ordinal: 0-indexed rank, in ASCENDING residue_index order WITHIN the
    peptide chain, of which phosphorylated residue to target -- for a doubly
    phosphorylated peptide like 7DYN (SEP at both P4 and P6), site_ordinal=0 is
    the earlier one (P4), site_ordinal=1 is the later one (P6). This sidesteps
    ever needing the raw PDB residue number: peptide position order is all that
    is needed, and it is unambiguous for a linear peptide.

    pep_asym_hint: if given, restrict to this asym_id (use when more than one
    chain could carry a phosphate and the peptide chain's asym_id is already
    known for this record; if None, use whichever chain has the phosphorylated
    residues -- refuses if more than one chain does, rather than guess).

    REFUSES (raises) rather than guess: on zero or ambiguous phosphorylated
    residues, on a missing standard phosphate atom, or if site_ordinal is out
    of range for what was actually found. Fail loudly, this project's own rule.
    """
    import torch  # local: the pure functions above must import without it

    def _np(x):
        return x.detach().cpu().numpy() if isinstance(x, torch.Tensor) else np.asarray(x)

    tok = _np(feats["atom_to_token"][batch_index])
    if tok.ndim != 2:
        raise ValueError(f"atom_to_token must be one-hot (N_atoms, N_tokens), got {tok.shape}")
    tok = tok.argmax(axis=-1)
    asym = _np(feats["asym_id"][batch_index]).astype(np.int64)[tok]
    resi = _np(feats["residue_index"][batch_index]).astype(np.int64)[tok]
    chars = _np(feats["ref_atom_name_chars"][batch_index])
    if chars.ndim == 3:
        chars = chars.argmax(axis=-1)
    names = decode_names(chars.astype(np.int64))
    real = _np(feats["atom_pad_mask"][batch_index]).astype(bool).ravel()

    if not (len(tok) == len(asym) == len(resi) == len(names) == len(real)):
        raise ValueError(
            f"{context}: length mismatch tok={len(tok)} asym={len(asym)} resi={len(resi)} "
            f"names={len(names)} real={len(real)}"
        )

    is_phos = real & np.isin(names, list(PHOSPHATE_ATOMS))
    if not is_phos.any():
        raise ValueError(f"{context}: no phosphate atoms found at all (names {PHOSPHATE_ATOMS})")

    phos_asym = np.unique(asym[is_phos])
    if pep_asym_hint is not None:
        phos_asym = phos_asym[phos_asym == pep_asym_hint]
        if len(phos_asym) == 0:
            raise ValueError(f"{context}: no phosphate atoms on asym_id {pep_asym_hint}")
    if len(phos_asym) != 1:
        raise ValueError(
            f"{context}: phosphate atoms span {len(phos_asym)} chains ({phos_asym}); "
            "give pep_asym_hint to disambiguate"
        )
    chain = phos_asym[0]
    on_chain = is_phos & (asym == chain)
    phos_residues = sorted(np.unique(resi[on_chain]).tolist())
    if site_ordinal < 0 or site_ordinal >= len(phos_residues):
        raise ValueError(
            f"{context}: site_ordinal={site_ordinal} out of range, found "
            f"{len(phos_residues)} phosphorylated residues on chain {chain}: {phos_residues}"
        )
    target_resi = phos_residues[site_ordinal]
    phospho_mask = on_chain & (resi == target_resi)
    phospho_idx = np.where(phospho_mask)[0]
    present = set(names[phospho_idx])
    required_variants = (("P",), ("O1P", "OP1"), ("O2P", "OP2"), ("O3P", "OP3"))
    missing = [variants[0] for variants in required_variants
               if not any(v in present for v in variants)]
    if missing:
        raise ValueError(
            f"{context}: residue {target_resi} on chain {chain} is missing atoms {missing} "
            f"(found {sorted(present)})"
        )
    # "Other" must exclude the WHOLE phosphorylated residue (backbone + OG), not just
    # its 4 phosphate-named atoms -- phospho_mask alone leaves the covalent P-OG bond
    # (~1.6 A) in the "other" pool, which dominates soft_clearance's soft-min over any
    # real steric clash (independent audit, 2026-12-27: measured 1.610 A P-OG vs 2.190 A
    # true nearest-clash on data/7cir.cif chain C residue 4 -- ~75% of the soft-min
    # weight at tau=0.5 was coming from this module's own covalent bond, not a real
    # clash, before this fix). Matches combined_cluster_clash.py's own "other" definition
    # (excludes the whole residue by number, not by atom name).
    own_residue_mask = real & (asym == chain) & (resi == target_resi)
    other_idx = np.where(real & ~own_residue_mask)[0]
    if len(other_idx) < 10:
        raise ValueError(f"{context}: only {len(other_idx)} other real atoms, suspiciously few")
    anchor_mask = own_residue_mask & np.isin(names, list(ANCHOR_ATOMS))
    anchor_candidates = np.where(anchor_mask)[0]
    if len(anchor_candidates) != 1:
        raise ValueError(
            f"{context}: residue {target_resi} on chain {chain} has "
            f"{len(anchor_candidates)} anchor atoms (expected exactly 1 of "
            f"{sorted(ANCHOR_ATOMS)}); found names {sorted(set(names[own_residue_mask]))}"
        )
    anchor_idx = int(anchor_candidates[0])

    # phospho_idx is returned in a FIXED order (P, then the three oxygens in the
    # order required_variants lists them) so project_out_bond_stretch's "row 0
    # is P" convention holds for every caller -- do not re-sort phospho_idx
    # elsewhere without updating that convention too.
    ordered = []
    for variants in required_variants:
        for v in variants:
            hit = phospho_idx[names[phospho_idx] == v]
            if len(hit):
                ordered.append(int(hit[0]))
                break
    phospho_idx = np.asarray(ordered, dtype=phospho_idx.dtype)

    return phospho_idx, other_idx, dict(chain=int(chain), residue=int(target_resi),
                                        names=names[phospho_idx].tolist(),
                                        anchor_idx=anchor_idx)


def config_from_env() -> dict:
    """Read the clash-guidance configuration. Absent BOLTZ_CLASH_GUIDANCE_W means OFF."""
    w_txt = os.environ.get("BOLTZ_CLASH_GUIDANCE_W")
    if w_txt is None or float(w_txt) == 0.0:
        return {"on": False}
    site_txt = os.environ.get("BOLTZ_CLASH_GUIDANCE_SITE")
    if site_txt is None:
        raise ValueError(
            "BOLTZ_CLASH_GUIDANCE_W is set but BOLTZ_CLASH_GUIDANCE_SITE is not. Refusing "
            "to default which phosphosite this targets."
        )
    return {
        "on": True,
        "w": float(w_txt),
        "tau": float(os.environ.get("BOLTZ_CLASH_GUIDANCE_TAU", "0.5")),
        "site_ordinal": int(site_txt),
        "pep_asym_hint": (lambda v: int(v) if v != "" else None)(
            os.environ.get("BOLTZ_CLASH_GUIDANCE_ASYM", "")),
        "sigma_min": float(os.environ.get("BOLTZ_CLASH_GUIDANCE_SIGMA_MIN", "0")),
        "sigma_max": float(os.environ.get("BOLTZ_CLASH_GUIDANCE_SIGMA_MAX", "1e9")),
    }
