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

WHAT THIS MODULE DOES NOT DO. Finding which atom indices in a given record's
`feats` correspond to "P4's phosphate oxygen" or "P7's CA" -- handling the
SER-vs-SEP atom-name difference, the peptide-position convention, and the
fail-loudly refusals `clash_atoms_from_feats` already does for the phosphate
site -- is NOT built here. That needs its own careful pass (reuse or extend
`clash_atoms_from_feats`'s site_ordinal convention) and its own tests before
this module is wired into a sampler patch. This module only provides the
restraint math once the right atom indices are known, exactly the same split
PLAN_clash_guidance_pilot.md used (mechanism first, feats-wiring second).
"""
from __future__ import annotations

import os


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
    `{prefix}_TARGET`, `{prefix}_HALFWIDTH`, `{prefix}_SIGMA_MIN/MAX`, so two
    independent restraints (P4-P5 and P4-P7) can be configured side by side
    under two different prefixes, e.g. BOLTZ_RESTRAINT_P4P5_* and
    BOLTZ_RESTRAINT_P4P7_*, without a shared namespace -- a lesson this
    project already paid for once with BOLTZ_CLASH_GUIDANCE_* colliding
    conceptually with contrast guidance's env vars until they were kept
    namespaced apart. Absent `{prefix}_TARGET` means OFF, matching
    clash_guidance.config_from_env's "absent W means off" convention."""
    target_txt = os.environ.get(f"{prefix}_TARGET")
    if target_txt is None:
        return {"on": False}
    return {
        "on": True,
        "target": float(target_txt),
        "half_width": float(os.environ.get(f"{prefix}_HALFWIDTH", "0.0")),
        "sigma_min": float(os.environ.get(f"{prefix}_SIGMA_MIN", "0")),
        "sigma_max": float(os.environ.get(f"{prefix}_SIGMA_MAX", "1e9")),
    }
