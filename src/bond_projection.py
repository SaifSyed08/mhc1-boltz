"""Explicit covalent-bond projection for the diffusion sampler.

WHY THIS EXISTS
---------------
Contrast guidance amplified the phospho-induced displacement (post-cutoff recovery
roughly tripled) and broke covalent geometry as it did so: chemically intact
samples fell from 36% (w=0) to 14/8/6% (w=1/2/4), with peptide C-N bonds at 0.64
and 2.04 A (reports/RESULT_contrast_amplification_moves_the_peptide_and_breaks_the_bonds.md).
Boltz's own potentials do not address that: PoseBusters acts within a residue and
Connections acts on declared connections, and the ledger records potentials-ON
rescuing the phosphoester but not the backbone (9/10 severe).

So this module enforces the bonds the model's own steering does not: the
INTER-residue peptide bond C(i)-N(i+1), optionally with the two intra-residue
backbone bonds N-CA and CA-C so that moving C and N to fix one bond does not
stretch its neighbours.

THE OPERATION
-------------
A flat-bottom pairwise distance projection (SHAKE with equal masses). For a bond
(i, j) with band [lo, hi]:

    r = |x_j - x_i|;   r* = clip(r, lo, hi);   x_i += (r - r*)/2 * u;  x_j -= (r - r*)/2 * u

with u the unit vector i -> j. Properties that matter, each asserted in
tests/test_bond_projection.py:
  * a bond already inside its band is left BIT-IDENTICAL (so valid structures and
    the unguided w=0 path are not perturbed);
  * the pair's midpoint is preserved (no net translation);
  * atoms in no bond are never touched;
  * bonds of one class are disjoint (each atom in at most one bond of the class),
    so a single pass satisfies the class exactly; the classes interact only
    through shared atoms and are iterated.

WHERE IT ACTS: on the model's denoised prediction at each sampling step with
sigma <= sigma_max, after guidance and before the update, so later steps see (and
can only refine) geometrically valid coordinates. It acts on the prediction, not on
the loss, and changes no weight.

IDENTITY. Atoms are found by (asym_id, residue_index, atom name), the same
identity used by src/keyed_noise.py. `mol_type` is NOT used to select protein
chains: a modified residue is tokenised one token per atom and its token type is
not guaranteed to read as protein, so filtering on it could silently drop exactly
the bonds this exists to enforce. Pairs are instead found by name and residue
adjacency, and the builder REFUSES when it finds none.
"""
from __future__ import annotations

import os

import numpy as np

# Flat-bottom bands (A). The gate's own window is 1.20-1.45 for C-N; these are
# tighter so the projection acts well before the gate would fail.
BANDS = {
    "cn": (1.30, 1.36),    # peptide bond, ideal 1.329
    "nca": (1.42, 1.50),   # ideal 1.458
    "cac": (1.48, 1.57),   # ideal 1.525
}
ORDER_CN = ("cn",)
ORDER_BB = ("cn", "nca", "cac")


def decode_names(name_chars: np.ndarray) -> np.ndarray:
    """(N, C) int character codes (ord(c) - 32, 0 = blank) -> (N,) str."""
    chars = np.asarray(name_chars, dtype=np.int64)
    if chars.ndim != 2:
        raise ValueError(f"name_chars must be (N, C), got {chars.shape}")
    out = []
    for row in chars:
        out.append("".join(chr(int(c) + 32) for c in row).strip())
    return np.asarray(out, dtype=object)


def build_bonds(asym_id, residue_index, names, real, classes=ORDER_CN, context=""):
    """Return {class: (idx_i, idx_j)} int64 arrays of atom indices.

    cn  : C of residue r  -> N of residue r+1, same chain, consecutive indices only
    nca : N -> CA inside one residue
    cac : CA -> C inside one residue
    REFUSES on duplicate atom identities (two atoms with the same chain, residue and
    name), on an unknown class, and when no cn bond exists at all.
    """
    asym = np.asarray(asym_id, dtype=np.int64)
    resi = np.asarray(residue_index, dtype=np.int64)
    names = np.asarray(names, dtype=object)
    real = np.asarray(real, dtype=bool)
    if not (asym.shape == resi.shape == names.shape == real.shape) or asym.ndim != 1:
        raise ValueError(f"{context}: per-atom arrays must be 1-D and the same length")
    for c in classes:
        if c not in BANDS:
            raise ValueError(f"{context}: unknown bond class {c!r}")

    where = {}
    for a in np.flatnonzero(real):
        if names[a] == "":
            continue
        key = (int(asym[a]), int(resi[a]), str(names[a]))
        if key in where:
            raise ValueError(f"{context}: two real atoms share identity {key}; refusing")
        where[key] = int(a)

    pairs = {c: ([], []) for c in classes}
    for (ch, r, nm), a in where.items():
        if "cn" in pairs and nm == "C":
            b = where.get((ch, r + 1, "N"))
            if b is not None:
                pairs["cn"][0].append(a)
                pairs["cn"][1].append(b)
        if "nca" in pairs and nm == "N":
            b = where.get((ch, r, "CA"))
            if b is not None:
                pairs["nca"][0].append(a)
                pairs["nca"][1].append(b)
        if "cac" in pairs and nm == "CA":
            b = where.get((ch, r, "C"))
            if b is not None:
                pairs["cac"][0].append(a)
                pairs["cac"][1].append(b)

    out = {}
    for c, (ii, jj) in pairs.items():
        ii = np.asarray(ii, dtype=np.int64)
        jj = np.asarray(jj, dtype=np.int64)
        both = np.concatenate([ii, jj])
        if both.size != np.unique(both).size:  # disjointness is what makes one pass exact
            raise ValueError(f"{context}: class {c!r} is not disjoint; cannot project exactly")
        out[c] = (ii, jj)
    if "cn" in out and out["cn"][0].size == 0:
        raise ValueError(
            f"{context}: found no C(i)-N(i+1) pair. Either the atom-name decoding is wrong "
            "or the record has no peptide chain; refusing rather than running a no-op."
        )
    return out


# ---------------------------------------------------------------------------------------------
# RIGID PEPTIDE PLANE. Added after the C-N projection passed the validity gate while amplified
# guidance still twisted the peptide plane (omega < 150 deg in 58% of samples, CA-CA out of range
# in 87%): bond LENGTHS were held and the planarity and trans geometry were not. A peptide unit
# {CA(i), C(i), O(i), N(i+1), CA(i+1)} is planar and trans with fixed internal geometry, so its
# five atoms are projected onto the ideal unit by a least-squares rigid fit (Kabsch). That fixes
# bond lengths, angles, planarity and omega TOGETHER, in one exact step per unit.
#
# A unit whose fit RMSD is below `tol` is left bit-identical, so natural variation in valid
# structures is preserved. MEASURED (7 records, 59 crystal units): fit RMSD median 0.040, p90 0.072,
# max 0.145 A; unguided samples median 0.062, p90 0.111; w=2 guided p90 0.277. Default tol 0.08 A
# touches ~8% of crystal-like units; tol 0.12 leaves residual omega error up to ~8 deg because units
# that sit just under tol freeze (checked on a twisted toy chain).
# Consecutive units share a CA, so units are processed in two parities and iterated.
# Ideal geometry: Engh & Huber (C-N 1.329, C=O 1.231, CA-C 1.525, N-CA 1.458 A;
# CA-C-N 116.2, O-C-N 123.7, C-N-CA 121.7 deg), trans.
# ---------------------------------------------------------------------------------------------
def _plane_template():
    cn, co, cac, nca = 1.329, 1.231, 1.525, 1.458
    a_cacn, a_ocn, a_cnca = np.radians(116.2), np.radians(123.7), np.radians(121.7)
    C = np.zeros(3)
    N = np.array([cn, 0.0, 0.0])
    CA_i = cac * np.array([np.cos(a_cacn), np.sin(a_cacn), 0.0])
    O = co * np.array([np.cos(a_ocn), -np.sin(a_ocn), 0.0])
    d = np.radians(180.0 + 121.7)          # N->C points at 180 deg; trans puts CA(i+1) on the other side
    CA_n = N + nca * np.array([np.cos(d), np.sin(d), 0.0])
    return np.stack([CA_i, C, O, N, CA_n])  # order: CA(i), C(i), O(i), N(i+1), CA(i+1)


PLANE_TEMPLATE = _plane_template()
PLANE_ATOMS = ("CA", "C", "O", "N", "CA")      # the second CA and N belong to residue i+1


def build_units(asym_id, residue_index, names, real, max_residues=30, context=""):
    """(U, 5) atom indices of peptide units, and (U,) parity of the unit's first residue.

    Only chains with at most `max_residues` residues are used (peptides): the receptor is never
    projected, which keeps the cost and the blast radius small. Refuses when no unit exists.
    """
    asym = np.asarray(asym_id, dtype=np.int64)
    resi = np.asarray(residue_index, dtype=np.int64)
    names = np.asarray(names, dtype=object)
    real = np.asarray(real, dtype=bool)
    where, per_chain = {}, {}
    for a in np.flatnonzero(real):
        if names[a] == "":
            continue
        key = (int(asym[a]), int(resi[a]), str(names[a]))
        if key in where:
            raise ValueError(f"{context}: two real atoms share identity {key}; refusing")
        where[key] = int(a)
        per_chain.setdefault(int(asym[a]), set()).add(int(resi[a]))
    units, parity = [], []
    for ch, rs in per_chain.items():
        if len(rs) > max_residues:
            continue
        for r in sorted(rs):
            ids = [where.get((ch, r, "CA")), where.get((ch, r, "C")), where.get((ch, r, "O")),
                   where.get((ch, r + 1, "N")), where.get((ch, r + 1, "CA"))]
            if any(i is None for i in ids):
                continue
            units.append(ids)
            parity.append(r % 2)
    if not units:
        raise ValueError(f"{context}: found no peptide unit in a chain of <= {max_residues} residues; refusing")
    return np.asarray(units, dtype=np.int64), np.asarray(parity, dtype=np.int64)


def _fit_template(P):
    """Least-squares rigid placement of the ideal unit onto P (B, 5, 3); returns (fitted, rmsd)."""
    import torch

    T = torch.as_tensor(PLANE_TEMPLATE, dtype=torch.float64, device=P.device)
    Tc = T - T.mean(0, keepdim=True)
    Pd = P.double()
    cP = Pd.mean(1, keepdim=True)
    Pc = Pd - cP
    H = torch.einsum("ka,bkc->bac", Tc, Pc)
    U, _S, Vh = torch.linalg.svd(H)
    d = torch.sign(torch.linalg.det(Vh.transpose(1, 2) @ U.transpose(1, 2)))
    d = torch.where(d == 0, torch.ones_like(d), d)
    D = torch.diag_embed(torch.stack([torch.ones_like(d), torch.ones_like(d), d], dim=-1))
    R = Vh.transpose(1, 2) @ D @ U.transpose(1, 2)
    fitted = torch.einsum("bij,kj->bki", R, Tc) + cP
    rmsd = ((fitted - Pd) ** 2).sum(-1).mean(-1).sqrt()
    return fitted.to(P.dtype), rmsd.to(P.dtype)


def project_planes(x, units, parity, tol=0.08, iters=4):
    """Project peptide units of x (S, N, 3) onto the ideal planar-trans unit; returns (x_new, stats)."""
    import torch

    x0 = x
    x = x.clone()
    S = x.shape[0]
    first_changed = None
    for it in range(int(iters)):
        for par in (0, 1):
            sel = np.flatnonzero(parity == par)
            if sel.size == 0:
                continue
            idx = torch.as_tensor(units[sel], device=x.device)          # (u, 5)
            P = x[:, idx]                                               # (S, u, 5, 3)
            fitted, rmsd = _fit_template(P.reshape(-1, 5, 3))
            fitted = fitted.reshape(P.shape)
            rmsd = rmsd.reshape(S, -1)
            move = (rmsd > tol)[..., None, None]
            x[:, idx] = torch.where(move, fitted, P)
            if first_changed is None:
                first_changed = float(move.float().mean())
    return x, {"max_disp": float((x - x0).abs().max()), "units_changed": first_changed or 0.0}


def bonds_from_feats(feats, classes=ORDER_CN, batch_index=0, context=""):
    """Bond index arrays for one record from a Boltz feature dict."""
    import torch  # local: the pure functions above must import without it

    def _np(x):
        return x.detach().cpu().numpy() if isinstance(x, torch.Tensor) else np.asarray(x)

    tok = _np(feats["atom_to_token"][batch_index]).argmax(axis=-1)
    asym = _np(feats["asym_id"][batch_index]).astype(np.int64)[tok]
    resi = _np(feats["residue_index"][batch_index]).astype(np.int64)[tok]
    chars = _np(feats["ref_atom_name_chars"][batch_index])
    if chars.ndim == 3:
        chars = chars.argmax(axis=-1)
    real = _np(feats["atom_pad_mask"][batch_index]).astype(bool).ravel()
    names = decode_names(chars)
    pair_classes = tuple(dict.fromkeys(("cn",) + tuple(c for c in classes if c != "plane")))
    out = build_bonds(asym, resi, names, real, pair_classes, context)
    if "plane" in classes:
        # stored as a tuple whose first element is the (U, 5) index array, so that anything that
        # prints `v[0].size` for every entry keeps working
        units, parity = build_units(
            asym, resi, names, real,
            max_residues=int(os.environ.get("BOLTZ_BOND_PLANE_MAXRES", "30")), context=context,
        )
        out["plane"] = (units, parity, np.asarray([float(os.environ.get("BOLTZ_BOND_PLANE_TOL", "0.08"))]))
    return out


def lengths(x, bonds):
    """{class: (S, n_bonds) distances} for x of shape (S, N, 3)."""
    return {c: (x[:, j] - x[:, i]).norm(dim=-1) for c, (i, j) in bonds.items() if c != "plane"}


def violations(x, bonds, gate=(1.20, 1.45), cls="cn"):
    """Count of cn bonds outside the validity gate, per sample (S,)."""
    i, j = bonds[cls]
    r = (x[:, j] - x[:, i]).norm(dim=-1)
    return ((r < gate[0]) | (r > gate[1])).sum(dim=-1)


def project(x, bonds, classes=ORDER_CN, iters=1):
    """Project coordinates x (S, N, 3), IN PLACE-FREE (returns a new tensor), onto the bands.

    Returns (x_new, stats). A bond inside its band contributes a zero correction, so a
    fully valid input is returned bit-identical.
    """
    import torch

    x0 = x
    x = x.clone()
    if "plane" in classes:
        units, parity, tol = bonds["plane"]
        x, pst = project_planes(x, units, parity, tol=float(tol[0]), iters=iters)
        classes = tuple(c for c in classes if c != "plane")
        if not classes:
            return x, {"max_disp": float((x - x0).abs().max()), "units_changed": pst["units_changed"]}
    for _ in range(int(iters)):
        for c in classes:
            i, j = bonds[c]
            if i.size == 0:
                continue
            ii = torch.as_tensor(i, device=x.device)
            jj = torch.as_tensor(j, device=x.device)
            lo, hi = BANDS[c]
            d = x[:, jj] - x[:, ii]
            r = d.norm(dim=-1, keepdim=True).clamp_min(1e-8)
            target = r.clamp(lo, hi)
            corr = 0.5 * (r - target) / r * d          # zero exactly when r is in the band
            x[:, ii] = x[:, ii] + corr
            x[:, jj] = x[:, jj] - corr
    stats = {"max_disp": float((x - x0).abs().max())}
    return x, stats


def config_from_env():
    """BOLTZ_BOND_PROJECT = 'cn' | 'bb' (unset/0/off = disabled). Returns None when off."""
    mode = os.environ.get("BOLTZ_BOND_PROJECT", "").strip().lower()
    if mode in ("", "0", "off", "none"):
        return None
    if mode not in ("cn", "bb", "plane"):
        raise ValueError(f"BOLTZ_BOND_PROJECT must be cn, bb, plane or off, got {mode!r}")
    sig = os.environ.get("BOLTZ_BOND_SIGMA_MAX")
    if sig is None:
        raise ValueError(
            "BOLTZ_BOND_SIGMA_MAX is required when BOLTZ_BOND_PROJECT is on: the window is "
            "a decision, not a default"
        )
    return {
        "mode": mode,
        "classes": {"cn": ORDER_CN, "bb": ORDER_BB, "plane": ("plane",)}[mode],
        "iters": 1 if mode == "cn" else int(os.environ.get("BOLTZ_BOND_ITERS", "4" if mode == "plane" else "10")),
        "sigma_max": float(sig),
    }
