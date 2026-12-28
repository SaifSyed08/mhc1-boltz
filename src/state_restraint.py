"""State-defining distance restraints: nudge a denoised prediction toward the
two intramolecular distances measured from REAL crystal coordinates this
session (reports/PLAN_state_defining_distance_restraint.md), not a generic
physical defect (clash, bond length) and not an amplified model-output
difference (contrast guidance). Mirrors src/clash_guidance.py's conventions
deliberately -- same composition-not-reinvention relationship to
bond_projection.py, same pure-array-numpy-and-torch design so unit tests run
with no GPU, same detach-one-side convention (only the "query" atom moves;
the "anchor" atom is treated as fixed, exactly like clash guidance only moves
the phosphate and never `other_coords`).

THE TWO TARGETS, read directly off ~/work/structures/7ciq.cif / 7cir.cif this
session, not inferred from a report:
  - P4-P5 salt bridge: P4's phosphate O (O3P for SEP; OG for SER, which has no
    real contact) to P5 Arg's NE. 5.308 A (7CIQ, SER) vs 3.321 A (7CIR, SEP).
  - P4-P7 backbone span: CA-CA. 9.334 A (7CIQ) vs 7.729 A (7CIR). Validated
    across the full 100-sample Boltz pool this session (t=3.42, p=9.2e-4).

FEATS-WIRING. `peptide_residue_atoms_from_feats` / `p4_p5_restraint_atoms_from_feats`
/ `p4_p7_restraint_atoms_from_feats` below find the actual atom indices --
same direct-into-feats'-atom-axis guarantee as `clash_atoms_from_feats`, same
fail-loudly refusals, same ascending-residue-order ranking idea -- but keyed
by 1-indexed peptide POSITION (p_number=4 means P4) rather than
`clash_atoms_from_feats`'s 0-indexed site_ordinal over phosphorylated sites
only, because position (not "which phospho site") is what these two
restraints need, and position has to be found even on the UNphosphorylated
arm (A/B of PLAN_state_defining_distance_restraint.md), where there is no
phosphate to key off at all -- the one signal `clash_atoms_from_feats` uses
to find the peptide chain in the first place. That is also why
`pep_asym_hint` is REQUIRED here, never inferred.

What is still NOT built: the sampler patch itself (the per-step injection +
`bond_projection` composition, mirroring `patches/clash_guidance_patch.py`)
and its SLURM driver. This module now owns the restraint math AND the atom
lookup; wiring both into `AtomDiffusion.sample()` is the next, separate step.
"""
from __future__ import annotations

import os

import numpy as np

PHOSPHATE_ATOMS = frozenset({"P", "O1P", "O2P", "O3P", "OP1", "OP2", "OP3"})


def _is_torch(x) -> bool:
    return hasattr(x, "clone") and hasattr(x, "detach")


def _relu(x, lib):
    if lib.__name__ == "numpy":
        return lib.maximum(x, 0.0)
    return lib.relu(x)


def flat_bottom_violation(distance, target: float, half_width: float = 0.0):
    """|distance - target|, clipped to 0 inside the flat-bottom band
    [target - half_width, target + half_width]. distance: any shape, numpy or
    torch. half_width=0 (the default used by the pilot) means a plain harmonic
    restraint with no dead zone -- every distance away from `target` is
    penalized, which is the right choice for a target this specific (a single
    measured crystal distance, not a tolerance band); half_width > 0 is
    supported for a future, less rigid version of the same restraint."""
    lib = __import__("torch") if _is_torch(distance) else __import__("numpy")
    gap = distance - target
    absgap = gap.abs() if _is_torch(distance) else lib.abs(gap)
    return _relu(absgap - half_width, lib)


def pair_distance_restraint_term(query_coords, anchor_coords, target: float,
                                  half_width: float = 0.0):
    """Gradient of a flat-bottom harmonic restraint (0.5 * violation^2) on the
    distance between query_coords and anchor_coords, w.r.t. query_coords only
    -- anchor_coords is detached, exactly mirroring
    clash_guidance.clash_guidance_term's one-sided convention (there: only the
    phosphate moves; here: only the "query" atom named by the caller moves,
    letting the caller decide which end of the restraint is allowed to drift).

    query_coords, anchor_coords: (..., 3), same leading (batch) dims as
    clash_guidance's query/other convention (e.g. a diffusion `multiplicity`
    axis). Torch only (needs autograd); numpy inputs raise, same as
    clash_guidance_term, for the same reason (this returns a DESCENT direction
    on the restraint energy, i.e. subtract w * grad from query_coords to pull
    the distance toward target -- the caller applies the sign and the step
    size, this returns a unit-scale gradient, not a pre-scaled update).

    Returns (grad_query, violation): grad_query same shape as query_coords,
    violation shape (...,) (one per batch row, unreduced, in Angstrom units
    consistent with the input coordinates -- the caller's job to know which
    units those are, same as every other geometry function in this project).
    """
    import torch

    if not _is_torch(query_coords):
        raise TypeError(
            "pair_distance_restraint_term needs torch tensors (it differentiates)")
    with torch.inference_mode(False), torch.enable_grad():
        q = query_coords.detach().clone().requires_grad_(True)
        a = anchor_coords.detach()
        d = (q - a).norm(dim=-1)
        viol = flat_bottom_violation(d, target, half_width)
        energy = 0.5 * (viol ** 2)
        (grad,) = torch.autograd.grad(energy.sum(), q)
    return grad, viol.detach()


def config_from_env(prefix: str) -> dict:
    """Read a state-restraint configuration from env vars named
    `{prefix}_TARGET`, `{prefix}_W`, `{prefix}_HALFWIDTH`,
    `{prefix}_SIGMA_MIN/MAX`, so two independent restraints (P4-P5 and P4-P7)
    can be configured side by side under two different prefixes, e.g.
    BOLTZ_RESTRAINT_P4P5_* and BOLTZ_RESTRAINT_P4P7_*, without a shared
    namespace -- a lesson this project already paid for once with
    BOLTZ_CLASH_GUIDANCE_* colliding conceptually with contrast guidance's env
    vars until they were kept namespaced apart. Absent `{prefix}_TARGET` means
    OFF, matching clash_guidance.config_from_env's "absent W means off"
    convention -- but once a restraint IS on, `{prefix}_W` is REQUIRED, not
    defaulted: this project's own history (clash_guidance's docstring: "contrast
    guidance already broke backbone geometry... at w=2-4") is that restraint
    weight is a consequential, sensitive choice, not safe to default silently,
    same reasoning clash_guidance.config_from_env uses to refuse defaulting
    SITE."""
    target_txt = os.environ.get(f"{prefix}_TARGET")
    if target_txt is None:
        return {"on": False}
    w_txt = os.environ.get(f"{prefix}_W")
    if w_txt is None:
        raise ValueError(
            f"{prefix}_TARGET is set but {prefix}_W is not. Refusing to default "
            "the restraint weight."
        )
    return {
        "on": True,
        "target": float(target_txt),
        "w": float(w_txt),
        "half_width": float(os.environ.get(f"{prefix}_HALFWIDTH", "0.0")),
        "sigma_min": float(os.environ.get(f"{prefix}_SIGMA_MIN", "0")),
        "sigma_max": float(os.environ.get(f"{prefix}_SIGMA_MAX", "1e9")),
    }


def decode_names(name_chars) -> np.ndarray:
    """(N, C) int character codes (ord(c) - 32, 0 = blank) -> (N,) str. Same
    convention as clash_guidance.decode_names / bond_projection.decode_names;
    duplicated here (not imported) so this module has no import-time
    dependency on either -- the same reason clash_guidance's own copy gives,
    and the same thing that lets a sampler patch load this module by path on
    its own, exactly like `patches/clash_guidance_patch.py` loads
    clash_guidance.py."""
    chars = np.asarray(name_chars, dtype=np.int64)
    if chars.ndim != 2:
        raise ValueError(f"name_chars must be (N, C), got {chars.shape}")
    out = []
    for row in chars:
        out.append("".join(chr(int(c) + 32) for c in row).strip())
    return np.asarray(out, dtype=object)


def peptide_residue_atoms_from_feats(feats, p_number: int, pep_asym_hint,
                                      batch_index: int = 0, context: str = ""):
    """Every REAL atom's (index, name) for the peptide residue at 1-indexed
    position p_number -- P4 means p_number=4, directly, the project's own
    peptide-position convention -- rather than `clash_atoms_from_feats`'s
    0-indexed site_ordinal (that function's docstring spells out a worked
    example precisely because that convention invites an off-by-one; this
    one is built so no call site ever has to do that translation).

    pep_asym_hint is REQUIRED, unlike `clash_atoms_from_feats`'s optional
    hint: that function infers the peptide chain FROM its phosphate atoms,
    which is exactly the signal unavailable on an unphosphorylated arm (A/B
    of PLAN_state_defining_distance_restraint.md has no SEP at all). The
    caller already knows the peptide chain's asym_id -- it had to, to build
    the record -- and this function never guesses it from residue count or
    any other heuristic.

    Position is resolved by RANK within the chain's own sorted, DISTINCT
    residue_index values (ascending), not by the raw residue_index value and
    not by an assumed fixed peptide length, since this project uses 9-mer,
    10-mer and 11-mer peptides alike -- the same ascending-rank idea
    `clash_atoms_from_feats` uses for site_ordinal, applied to every peptide
    residue instead of only the phosphorylated ones.

    Returns (atom_idx, names, info): atom_idx is the (K,) array of
    padded-tensor atom indices (straight into feats' own atom axis, same
    direct-index guarantee `clash_atoms_from_feats` makes -- no dump-index
    translation needed), names is the matching (K,) array of decoded atom
    names, info is {chain, residue, p_number, n_peptide_residues}.

    REFUSES (raises ValueError) on: p_number < 1; pep_asym_hint is None;
    zero real atoms on that chain at all; p_number beyond how many residues
    that chain actually has; zero real atoms at the resolved position
    (should be unreachable for a well-formed record, checked anyway per this
    project's fail-loudly rule).
    """
    import torch

    def _np(x):
        return x.detach().cpu().numpy() if isinstance(x, torch.Tensor) else np.asarray(x)

    if p_number < 1:
        raise ValueError(
            f"{context}: p_number must be >= 1 (1-indexed peptide position), got {p_number}")
    if pep_asym_hint is None:
        raise ValueError(
            f"{context}: pep_asym_hint is required (this function never guesses "
            "the peptide chain)")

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

    on_chain = real & (asym == pep_asym_hint)
    if not on_chain.any():
        raise ValueError(f"{context}: no real atoms found on asym_id {pep_asym_hint}")
    chain_residues = sorted(np.unique(resi[on_chain]).tolist())
    if p_number > len(chain_residues):
        raise ValueError(
            f"{context}: p_number={p_number} out of range, chain {pep_asym_hint} has only "
            f"{len(chain_residues)} residues: {chain_residues}"
        )
    target_resi = chain_residues[p_number - 1]
    pos_mask = on_chain & (resi == target_resi)
    atom_idx = np.where(pos_mask)[0]
    if len(atom_idx) == 0:
        raise ValueError(f"{context}: zero real atoms at P{p_number} (residue {target_resi})")
    return atom_idx, names[atom_idx], dict(
        chain=int(pep_asym_hint), residue=int(target_resi), p_number=int(p_number),
        n_peptide_residues=len(chain_residues),
    )


def _first_named_atom(atom_idx, names, candidate_names, context: str):
    """The single atom index named by the first of candidate_names actually
    present among (atom_idx, names). Different PDB/CCD naming eras write the
    same phosphate oxygen as 'O3P' or 'OP3' (PHOSPHATE_ATOMS above already
    tolerates both spellings generically); this tries each candidate in
    order and REFUSES outright if a candidate matches more than once, rather
    than silently falling through to the next one, since more than one match
    means something is wrong with the record, not with the naming guess."""
    for name in candidate_names:
        matches = atom_idx[names == name]
        if len(matches) > 1:
            raise ValueError(f"{context}: {len(matches)} atoms named {name!r}, expected at most one")
        if len(matches) == 1:
            return int(matches[0]), name
    raise ValueError(
        f"{context}: none of {list(candidate_names)} found "
        f"(available: {sorted(set(names.tolist()))})"
    )


def p4_p5_restraint_atoms_from_feats(feats, pep_asym_hint, batch_index: int = 0,
                                      context: str = ""):
    """The two atom indices for the P4-P5 salt-bridge restraint: P4's
    phosphate O (O3P/OP3) if this record's P4 is actually phosphorylated
    (SEP), else P4's Ser OG -- decided from the atoms PRESENT at P4, never
    from a residue-type tensor, the same phosphate-presence signal
    `clash_atoms_from_feats` already uses to tell SEP from SER -- paired with
    P5's Arg NE.

    Returns (p4_idx, p5_idx, info); info is P4's own info dict plus
    `p4_chemistry` ("SEP"/"SER"), `p4_atom_name`, `p5_residue`,
    `p5_atom_name`.

    REFUSES if P5 has no NE atom (this restraint assumes P5 is Arg, true by
    construction for this project's peptides; a record where it is not must
    fail loudly here, not silently restrain the wrong atom)."""
    p4_idx, p4_names, p4_info = peptide_residue_atoms_from_feats(
        feats, 4, pep_asym_hint, batch_index, context)
    p5_idx, p5_names, p5_info = peptide_residue_atoms_from_feats(
        feats, 5, pep_asym_hint, batch_index, context)

    p4_has_phosphate = bool(np.isin(p4_names, list(PHOSPHATE_ATOMS)).any())
    p4_candidates = ("O3P", "OP3") if p4_has_phosphate else ("OG",)
    p4_atom, p4_atom_name = _first_named_atom(p4_idx, p4_names, p4_candidates, f"{context} P4")
    p5_atom, p5_atom_name = _first_named_atom(p5_idx, p5_names, ("NE",), f"{context} P5")

    info = dict(p4_info)
    info["p4_chemistry"] = "SEP" if p4_has_phosphate else "SER"
    info["p4_atom_name"] = p4_atom_name
    info["p5_residue"] = p5_info["residue"]
    info["p5_atom_name"] = p5_atom_name
    return p4_atom, p5_atom, info


def p4_p7_restraint_atoms_from_feats(feats, pep_asym_hint, batch_index: int = 0,
                                      context: str = ""):
    """The two CA atom indices for the P4-P7 backbone-span restraint.
    Returns (p4_ca_idx, p7_ca_idx, info); info is P4's own info dict plus
    `p7_residue`. Chemistry-independent (CA is present regardless of
    phosphorylation), unlike p4_p5_restraint_atoms_from_feats."""
    p4_idx, p4_names, p4_info = peptide_residue_atoms_from_feats(
        feats, 4, pep_asym_hint, batch_index, context)
    p7_idx, p7_names, p7_info = peptide_residue_atoms_from_feats(
        feats, 7, pep_asym_hint, batch_index, context)
    p4_ca, _ = _first_named_atom(p4_idx, p4_names, ("CA",), f"{context} P4")
    p7_ca, _ = _first_named_atom(p7_idx, p7_names, ("CA",), f"{context} P7")
    info = dict(p4_info)
    info["p7_residue"] = p7_info["residue"]
    return p4_ca, p7_ca, info
