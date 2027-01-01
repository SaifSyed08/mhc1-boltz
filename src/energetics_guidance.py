"""Energetics guidance: a real LJ+Coulomb nudge, not a geometric surrogate.

WHY THIS EXISTS. clash_guidance.py's soft_clearance only knows "how far is the
nearest other atom" -- no electrostatics, no real nonbonded energetics, just
geometry. This module computes the actual pairwise Lennard-Jones + Coulomb
energy between the phosphate query atoms and every other real atom, using the
SAME per-atom reference partial charges Boltz's own feature pipeline already
computes (feats["ref_charge"], from boltz/data/feature/featurizer.py -- these
come from the model's own reference-conformer chemistry, not re-derived here)
for Coulomb, and a per-ELEMENT Lennard-Jones table built directly from this
project's own AMBER force-field files (forcefields/ff14SB_bare.xml,
forcefields/phosaa14SB.xml) for the LJ term.

SCOPE DECISION, stated honestly rather than silently assumed: resolving full
AMBER atom TYPES (not just elements) for the "other" pool would need each
other atom's residue name, which clash_atoms_from_feats and bond_projection.py
both deliberately avoid needing (they identify atoms by name + residue
adjacency, per bond_projection.py's own docstring: "mol_type is NOT used...
Pairs are instead found by name and residue adjacency"). feats exposes
ref_element (one-hot by atomic number, const.num_elements=128) for every atom
unconditionally, so a per-element LJ table is the right-scoped choice here: it
needs nothing beyond what's already resolved for every atom, or atom, and it
is still real force-field data (grouped from the actual XML parameter files),
not an invented placeholder. Per-atom partial charge for Coulomb needs no such
compromise -- ref_charge is already exactly that, per atom, already in the
same indexing clash_atoms_from_feats uses.

UNITS. Internally: Angstrom for length, kJ/mol for energy (native XML units,
with sigma converted nm->Angstrom by x10, and the Coulomb constant converted
to kJ*Angstrom/(mol*e^2) to match -- so no coordinate rescaling is needed
anywhere a caller passes Angstrom-scale coordinates, which is this sampler's
native scale, confirmed by bond_projection.BANDS being ~1.3-1.6 (peptide bond
lengths in Angstrom, not nm).

FORCE DIRECTION. Returns -dE/d(query_coords), i.e. the physical force: moving
along it LOWERS total energy, the same convention as any energy minimizer and
the natural counterpart to clash_guidance's clearance-ASCENT (which also
moves away from steric overlap -- the two signals point the same qualitative
way on a true clash, but this one also captures attractive electrostatics
clash_guidance cannot see at all).

Pure torch (needs autograd for the gradient; the energy function itself is
plain arithmetic and would run under numpy too, but no caller needs that here,
so torch only, unlike clash_guidance.py which supports both).
"""
from __future__ import annotations

import os
import re
import xml.etree.ElementTree as ET

import numpy as np

ANCHOR_ATOMS = frozenset({"OG", "OG1", "OH"})  # re-stated here; see clash_guidance.py

_SYMBOL_TO_Z = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15, "S": 16}

# Coulomb constant in kJ*Angstrom / (mol * e^2): OpenMM's ONE_4PI_EPS0 is
# 138.935458 kJ*nm/(mol*e^2); x10 for nm->Angstrom since E = k*q1*q2/r and r
# is 10x smaller in Angstrom than nm for the same physical distance, so k must
# be 10x larger to give the same energy. 138.935458 * 10 = 1389.35458.
COULOMB_K_KJ_ANG = 138.935458 * 10.0


def _repo_root() -> str:
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.abspath(os.path.join(here, ".."))


def _parse_ff_element_lj(xml_path: str) -> dict:
    """type name -> element symbol (from <AtomTypes>), and
    type/class name -> (sigma_nm, epsilon_kjmol) (from <NonbondedForce>).
    Returns {element_symbol: [(sigma_nm, epsilon_kjmol), ...]} -- every class
    of that element found in this one file, NOT yet reduced to one number.
    """
    tree = ET.parse(xml_path)
    root = tree.getroot()
    type_to_elem = {}
    atom_types = root.find("AtomTypes")
    if atom_types is not None:
        for t in atom_types.findall("Type"):
            elem = t.get("element")
            name = t.get("name")
            if elem is not None and name is not None:
                type_to_elem[name] = elem
    out = {}
    nb = root.find("NonbondedForce")
    if nb is not None:
        for a in nb.findall("Atom"):
            cls = a.get("class")
            sigma = a.get("sigma")
            eps = a.get("epsilon")
            if cls is None or sigma is None or eps is None:
                continue
            elem = type_to_elem.get(cls)
            if elem is None:
                continue  # class name here happens to equal a type name in this schema
            out.setdefault(elem, []).append((float(sigma), float(eps)))
    return out


def build_element_lj_table(root: str | None = None) -> dict:
    """{atomic_number: (sigma_angstrom, epsilon_kjmol)}, median over every AMBER
    atom class of that element found across both force-field files actually used
    by this project (forcefields/ff14SB_bare.xml, forcefields/phosaa14SB.xml).
    Computed from the files themselves every time (not hardcoded), so it can
    never silently drift from what openmm_minimize.py actually loads.
    """
    root = root or _repo_root()
    paths = [
        os.path.join(root, "forcefields", "ff14SB_bare.xml"),
        os.path.join(root, "forcefields", "phosaa14SB.xml"),
    ]
    per_elem = {}
    for p in paths:
        if not os.path.exists(p):
            raise FileNotFoundError(f"energetics guidance needs {p}, which is missing")
        found = _parse_ff_element_lj(p)
        for elem, vals in found.items():
            per_elem.setdefault(elem, []).extend(vals)
    table = {}
    for elem, vals in per_elem.items():
        z = _SYMBOL_TO_Z.get(elem)
        if z is None:
            continue  # element not relevant to protein/phosphate chemistry, skip
        sigmas = sorted(v[0] for v in vals)
        epsilons = sorted(v[1] for v in vals)
        n = len(sigmas)
        med_sigma_nm = sigmas[n // 2]
        med_eps = epsilons[n // 2]
        table[z] = (med_sigma_nm * 10.0, med_eps)  # nm -> Angstrom
    missing = [s for s, z in _SYMBOL_TO_Z.items() if z not in table]
    if missing:
        raise ValueError(
            f"build_element_lj_table: no LJ parameters found for elements {missing} "
            "in either force-field file -- protein/phosphate chemistry needs all of "
            f"{sorted(_SYMBOL_TO_Z)}, refusing to silently proceed without them"
        )
    return table


_ELEMENT_LJ_TABLE = None


def element_lj_table() -> dict:
    global _ELEMENT_LJ_TABLE
    if _ELEMENT_LJ_TABLE is None:
        _ELEMENT_LJ_TABLE = build_element_lj_table()
    return _ELEMENT_LJ_TABLE


def ljparams_from_atomic_numbers(z, table=None):
    """z: (...,) int array/tensor of atomic numbers -> (sigma_ang, epsilon_kjmol),
    each (...,) same leading shape. torch in, torch out; numpy in, numpy out."""
    table = table or element_lj_table()
    is_torch = hasattr(z, "clone") and hasattr(z, "detach")
    if is_torch:
        import torch

        zl = z.detach().cpu().numpy().tolist()
    else:
        zl = np.asarray(z).tolist()
    sig, eps = [], []
    for zi in (zl if isinstance(zl, list) else [zl]):
        if int(zi) not in table:
            raise ValueError(f"ljparams_from_atomic_numbers: no LJ entry for Z={zi}")
        s, e = table[int(zi)]
        sig.append(s)
        eps.append(e)
    if is_torch:
        import torch

        dev = z.device
        shape = z.shape
        return (torch.tensor(sig, dtype=torch.float64, device=dev).reshape(shape),
                torch.tensor(eps, dtype=torch.float64, device=dev).reshape(shape))
    shape = np.asarray(z).shape
    return np.asarray(sig).reshape(shape), np.asarray(eps).reshape(shape)


def lj_coulomb_energy(query_coords, other_coords, q_charge, o_charge,
                       q_sigma, q_eps, o_sigma, o_eps, r_min=0.3):
    """Total pairwise LJ+Coulomb energy between every query atom and every
    other atom, batched over leading dims exactly like clash_guidance.soft_clearance.

    query_coords: (..., Q, 3). other_coords: (..., O, 3). q_charge/q_sigma/q_eps:
    (..., Q) or (Q,) (broadcastable). o_charge/o_sigma/o_eps: (..., O) or (O,).
    r_min: hard floor (Angstrom) on pairwise distance before it enters 1/r terms,
    so a degenerate near-zero distance (padding, unresolved density) cannot
    produce an inf/nan gradient -- same purpose as soft_clearance's +1e-12, just
    a floor appropriate to a 1/r^12 term rather than a sqrt.

    Returns energy, shape (...,) -- one scalar per batch row, unreduced (sum
    before .backward() for a batched gradient, same convention as
    clash_guidance.clash_guidance_term).
    """
    import torch

    diff = query_coords[..., :, None, :] - other_coords[..., None, :, :]  # (..., Q, O, 3)
    r = (diff ** 2).sum(-1).clamp_min(r_min ** 2).sqrt()  # (..., Q, O)

    sigma_ij = 0.5 * (q_sigma[..., :, None] + o_sigma[..., None, :])
    eps_ij = (q_eps[..., :, None] * o_eps[..., None, :]).clamp_min(0.0).sqrt()
    sr6 = (sigma_ij / r) ** 6
    e_lj = 4.0 * eps_ij * (sr6 ** 2 - sr6)

    e_coul = COULOMB_K_KJ_ANG * (q_charge[..., :, None] * o_charge[..., None, :]) / r

    total = (e_lj + e_coul).sum(dim=(-1, -2))
    return total


def energetics_guidance_term(query_coords, other_coords, q_charge, o_charge,
                              q_sigma, q_eps, o_sigma, o_eps, r_min=0.3):
    """Gradient of lj_coulomb_energy w.r.t. query_coords, NEGATED (i.e. the
    physical force / descent direction -- moving this way LOWERS energy).
    Same inference_mode/enable_grad lift as clash_guidance.clash_guidance_term,
    for the same reason (the real caller runs inside Lightning's
    torch.inference_mode() validation loop).

    Returns (force_query, energy_value): force_query same shape as
    query_coords, energy_value shape (...,) (one per batch row, unreduced).
    """
    import torch

    with torch.inference_mode(False), torch.enable_grad():
        q = query_coords.detach().clone().requires_grad_(True)
        e = lj_coulomb_energy(q, other_coords.detach(), q_charge, o_charge,
                               q_sigma, q_eps, o_sigma, o_eps, r_min=r_min)
        (grad,) = torch.autograd.grad(e.sum(), q)
    return -grad, e.detach()


def energetics_params_from_indices(feats, phospho_idx, other_idx, batch_index: int = 0,
                                    context: str = ""):
    """Per-atom charge/sigma/epsilon for an ALREADY-RESOLVED (phospho_idx,
    other_idx) pair -- deliberately takes indices as input rather than
    re-deriving them from feats itself, so this module has no import-time
    dependency on clash_guidance.py (matching that module's own stated
    convention of duplicating small shared pieces rather than cross-importing
    sibling guidance modules, see its decode_names docstring). The caller
    (diffusion.py) already calls clash_guidance.clash_atoms_from_feats once
    per step-setup for the SAME site_ordinal; reuse that result here instead
    of resolving it twice.

    Pulled from feats["ref_charge"] (real, per-atom, already the model's own
    reference partial charge -- not re-derived here) and feats["ref_element"]
    (one-hot by atomic number) via the element-LJ table above.
    """
    import torch

    def _np(x):
        return x.detach().cpu().numpy() if isinstance(x, torch.Tensor) else np.asarray(x)

    charge_all = _np(feats["ref_charge"][batch_index]).astype(np.float64)
    elem_onehot = _np(feats["ref_element"][batch_index])
    z_all = elem_onehot.argmax(axis=-1).astype(np.int64)

    table = element_lj_table()
    q_z = z_all[phospho_idx]
    o_z = z_all[other_idx]
    for name, zarr in (("query", q_z), ("other", o_z)):
        bad = sorted(set(int(z) for z in zarr if int(z) not in table))
        if bad:
            raise ValueError(
                f"{context}: {name} pool has atomic numbers {bad} with no LJ "
                f"parameters (table covers {sorted(table)}) -- refusing to guess"
            )
    q_sigma_np, q_eps_np = ljparams_from_atomic_numbers(q_z, table)
    o_sigma_np, o_eps_np = ljparams_from_atomic_numbers(o_z, table)
    q_charge_np = charge_all[phospho_idx]
    o_charge_np = charge_all[other_idx]

    ref = feats["ref_charge"]
    dev = ref.device if isinstance(ref, torch.Tensor) else "cpu"
    dt = ref.dtype if isinstance(ref, torch.Tensor) else torch.float32

    def _t(x):
        return torch.as_tensor(x, dtype=dt, device=dev)

    return dict(
        q_charge=_t(q_charge_np), o_charge=_t(o_charge_np),
        q_sigma=_t(q_sigma_np), q_eps=_t(q_eps_np),
        o_sigma=_t(o_sigma_np), o_eps=_t(o_eps_np),
        q_charge_sum=float(q_charge_np.sum()),  # sanity-reportable, not used downstream
    )


def config_from_env() -> dict:
    """Mirrors clash_guidance.config_from_env's shape exactly, with its own
    env var prefix so the two guidance mechanisms can be independently on/off
    and independently weighted (e.g. to A/B them, or stack both)."""
    w_txt = os.environ.get("BOLTZ_ENERGETICS_GUIDANCE_W")
    if w_txt is None or float(w_txt) == 0.0:
        return {"on": False}
    site_txt = os.environ.get("BOLTZ_ENERGETICS_GUIDANCE_SITE")
    if site_txt is None:
        raise ValueError(
            "BOLTZ_ENERGETICS_GUIDANCE_W is set but BOLTZ_ENERGETICS_GUIDANCE_SITE is "
            "not. Refusing to default which phosphosite this targets."
        )
    return {
        "on": True,
        "w": float(w_txt),
        "site_ordinal": int(site_txt),
        "pep_asym_hint": (lambda v: int(v) if v != "" else None)(
            os.environ.get("BOLTZ_ENERGETICS_GUIDANCE_ASYM", "")),
        "sigma_min": float(os.environ.get("BOLTZ_ENERGETICS_GUIDANCE_SIGMA_MIN", "0")),
        "sigma_max": float(os.environ.get("BOLTZ_ENERGETICS_GUIDANCE_SIGMA_MAX", "1e9")),
        "r_min": float(os.environ.get("BOLTZ_ENERGETICS_GUIDANCE_RMIN", "0.3")),
    }
