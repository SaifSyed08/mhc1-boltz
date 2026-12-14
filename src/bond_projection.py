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
SPECIAL = frozenset({"plane", "resid"})   # classes that are not a single (idx_i, idx_j) band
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


# ---------------------------------------------------------------------------------------------
# WHOLE MODIFIED-RESIDUE GEOMETRY, WITH TORSIONS LEFT FREE.
#
# The plane projection fixed the backbone and the adversarial audit then showed the SIDE CHAIN
# still broken: at w=2 + plane, CA-CB is outside 1.30-1.80 A in 58% of samples and CB-OG in 12%,
# and the C-N / O-P gate never looked at them. So constrain, inside each residue of a peptide
# chain, every 1-2 pair (a covalent bond) and every 1-3 pair (two bonds from a shared atom, i.e.
# a bond ANGLE) -- and nothing else. 1-4 and beyond are left completely free, so every rotatable
# torsion (chi1, chi2, chi3 of a phospho-serine; the phosphate's own rotation) keeps its full
# freedom and the projection cannot push a side chain towards any particular rotamer.
#
# THE TARGET IS THE MODEL'S OWN INPUT. Which pairs are 1-2 and which are 1-3, and the distance
# each is held near, are read from `ref_pos` -- the reference conformer that Boltz is already
# given as an input feature for every residue, modified ones included. Nothing here comes from a
# crystal structure, nothing is typed in per residue type, and no bond table is hard-coded: a
# residue type never seen before gets the same treatment, and the pair list is exactly as good as
# the conformer the model was handed.
#
# BAND WIDTH, measured rather than chosen (scripts/xtal_bond_spread.py, 104 residues of chains
# <= 30 residues across 11 deposited structures): the deviation of an intra-residue distance from
# its own median over occurrences has p95 0.028 A and p99 0.092 A for 1-2 pairs, p95 0.063 A and
# p99 0.139 A (max 0.235) for 1-3 pairs, the widest being the SEP phosphate's O-P-O angles. The
# defaults below (0.10 / 0.22 A) therefore sit at or beyond the p99 of real variation, so valid
# geometry is left BIT-IDENTICAL, while the failures being fixed are 0.5-30 A out.
#
# CONVERGENCE, measured on the toy residue (worst remaining band violation, A, after n passes):
#   collapsed side chain   6: 0.531  30: 0.040  60: 0.038  120: 0.028  400: 0.001
#   phosphate 30 A out     6: 8.617  30: 0.902  60: 0.122  120: 0.028  400: 0.004
#   noise 0.5 A            6: 0.428  30: 0.097  60: 0.035  120: 0.007  400: 0.000
# Pairs share atoms, so each pass is damped by the per-atom pair count and convergence is
# geometric rather than exact; the default is 60 inner passes per outer round (4 rounds).
#
# BECAUSE THE BAND PINS A DISTANCE, ANY CHECK OF THAT SAME DISTANCE PASSES BY CONSTRUCTION. The
# residue-wide bond check is therefore NOT evidence for this projection. What stays independent:
# omega / CA-CA / clashes (geometry the pairwise bands do not set), the chi torsions (left free),
# RMSD to the crystal, and the recovery metrics.
# ---------------------------------------------------------------------------------------------
BOND_MAX = 1.95        # heavy-atom covalent cutoff in the reference conformer (C-S is 1.81)


def build_residue_pairs(ref_pos, space_uid, asym_id, residue_index, real, max_residues=30,
                        tol12=0.10, tol13=0.22, bond_max=BOND_MAX, context=""):
    """1-2 and 1-3 pairs inside each residue of a peptide chain, with bands from `ref_pos`.

    Returns (ii, jj, lo, hi, is13) -- atom indices, per-pair band, and which pairs are 1-3.
    REFUSES when a conformer group is degenerate (so a missing/zero ref_pos cannot silently
    produce bands around 0), when no group qualifies, and when no pair is found.
    """
    ref = np.asarray(ref_pos, dtype=np.float64)
    uid = np.asarray(space_uid).astype(np.int64).ravel()
    asym = np.asarray(asym_id, dtype=np.int64)
    resi = np.asarray(residue_index, dtype=np.int64)
    real = np.asarray(real, dtype=bool).ravel()
    if ref.ndim != 2 or ref.shape[1] != 3 or not (ref.shape[0] == uid.size == asym.size == resi.size == real.size):
        raise ValueError(f"{context}: ref_pos must be (N, 3) and all per-atom arrays length N")

    n_res = {}
    for a in np.flatnonzero(real):
        n_res.setdefault(int(asym[a]), set()).add(int(resi[a]))
    short = {c for c, rs in n_res.items() if len(rs) <= max_residues}
    if not short:
        raise ValueError(f"{context}: no chain of <= {max_residues} residues; refusing")

    ii, jj, lo, hi, is13 = [], [], [], [], []
    groups = 0
    for u in np.unique(uid[real]):
        g = np.flatnonzero(real & (uid == u))
        if g.size < 3 or int(asym[g[0]]) not in short:
            continue
        if len({int(asym[a]) for a in g}) != 1 or len({int(resi[a]) for a in g}) != 1:
            raise ValueError(
                f"{context}: ref_space_uid {int(u)} spans more than one residue or chain; "
                "the conformer grouping cannot be trusted, refusing"
            )
        P = ref[g]
        if not np.isfinite(P).all() or float(np.abs(P - P.mean(0)).max()) < 1e-6:
            raise ValueError(f"{context}: reference conformer for uid {int(u)} is degenerate; refusing")
        D = np.linalg.norm(P[:, None] - P[None], axis=-1)
        A = (D <= bond_max) & (D > 0.1)
        two = A.astype(np.int64)
        T = ((two @ two) > 0) & (~A) & (D > 0.1)      # 1-3: two bonds apart, not bonded
        groups += 1
        for M, t13 in ((A, False), (T, True)):
            a, b = np.where(np.triu(M, 1))
            for p, q in zip(a, b):
                d = float(D[p, q])
                t = tol13 if t13 else tol12
                ii.append(int(g[p])); jj.append(int(g[q]))
                lo.append(d - t); hi.append(d + t); is13.append(t13)
    if groups == 0:
        raise ValueError(f"{context}: no reference-conformer group in a peptide chain; refusing")
    if not ii:
        raise ValueError(
            f"{context}: found no 1-2 or 1-3 pair in any residue. Either ref_pos is not a real "
            "conformer or the grouping is wrong; refusing rather than running a no-op."
        )
    return (np.asarray(ii, dtype=np.int64), np.asarray(jj, dtype=np.int64),
            np.asarray(lo), np.asarray(hi), np.asarray(is13, dtype=bool))


def drop_pairs_in_units(ii, jj, lo, hi, is13, units, context=""):
    """Remove residue pairs whose BOTH atoms sit in one peptide unit.

    WHY. The rigid plane places CA(i), C(i), O(i), N(i+1), CA(i+1) on an ideal template (Engh &
    Huber), which fixes N-CA, CA-C, C-O and the 1-3 CA...O. The residue bands would hold those same
    distances at the REFERENCE CONFORMER's values instead. MEASURED consequence when the two
    targets differ (toy chain, reference backbone stretched 10%): both stages still settle, but
    without this split the peptide bond ends at 1.312 A -- a compromise between the two targets --
    instead of the plane's 1.329 (tests/test_residue_projection.py T7/T8). Giving every distance
    exactly one owner removes the tug-of-war, and the plane is the right owner because it also
    fixes planarity and omega, which no pairwise band can express.
    """
    if units is None or len(units) == 0:
        return ii, jj, lo, hi, is13
    owned = set()
    for u in np.asarray(units):
        for a in range(len(u)):
            for b in range(a + 1, len(u)):
                owned.add((min(int(u[a]), int(u[b])), max(int(u[a]), int(u[b]))))
    keep = np.array([(min(int(a), int(b)), max(int(a), int(b))) not in owned
                     for a, b in zip(ii, jj)], dtype=bool)
    if not keep.any():
        raise ValueError(f"{context}: the peptide units own every residue pair; refusing")
    return ii[keep], jj[keep], lo[keep], hi[keep], is13[keep]


def project_pairs(x, ii, jj, lo, hi, iters=6):
    """Flat-bottom projection of x (S, N, 3) onto per-pair bands. Pairs may share atoms, so this
    is iterated (Gauss-Seidel over the whole set at once); a pair inside its band contributes
    exactly zero, so valid input is returned bit-identical."""
    import torch

    if ii.size == 0:
        return x, 0.0
    x0 = x
    x = x.clone()
    I = torch.as_tensor(ii, device=x.device)
    J = torch.as_tensor(jj, device=x.device)
    L = torch.as_tensor(np.asarray(lo), device=x.device, dtype=x.dtype)
    H = torch.as_tensor(np.asarray(hi), device=x.device, dtype=x.dtype)
    # an atom in k pairs receives k corrections per pass; divide by k so one pass cannot overshoot
    cnt = torch.zeros(x.shape[1], device=x.device, dtype=x.dtype)
    cnt.index_add_(0, I, torch.ones_like(L))
    cnt.index_add_(0, J, torch.ones_like(L))
    w = (1.0 / cnt.clamp_min(1.0))[None, :, None]
    for _ in range(int(iters)):
        d = x[:, J] - x[:, I]
        r = d.norm(dim=-1, keepdim=True).clamp_min(1e-8)
        target = torch.maximum(torch.minimum(r, H[None, :, None]), L[None, :, None])
        corr = 0.5 * (r - target) / r * d                  # exactly zero inside the band
        acc = torch.zeros_like(x)
        acc.index_add_(1, I, corr)
        acc.index_add_(1, J, -corr)
        x = x + acc * w
    return x, float((x - x0).abs().max())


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
    pair_classes = tuple(dict.fromkeys(("cn",) + tuple(c for c in classes if c not in SPECIAL)))
    out = build_bonds(asym, resi, names, real, pair_classes, context)
    if "plane" in classes:
        # stored as a tuple whose first element is the (U, 5) index array, so that anything that
        # prints `v[0].size` for every entry keeps working
        units, parity = build_units(
            asym, resi, names, real,
            max_residues=int(os.environ.get("BOLTZ_BOND_PLANE_MAXRES", "30")), context=context,
        )
        out["plane"] = (units, parity, np.asarray([float(os.environ.get("BOLTZ_BOND_PLANE_TOL", "0.08"))]))
    if "resid" in classes:
        ri, rj, rlo, rhi, r13 = build_residue_pairs(
            _np(feats["ref_pos"][batch_index]), _np(feats["ref_space_uid"][batch_index]),
            asym, resi, real,
            max_residues=int(os.environ.get("BOLTZ_BOND_PLANE_MAXRES", "30")),
            tol12=float(os.environ.get("BOLTZ_BOND_TOL12", "0.10")),
            tol13=float(os.environ.get("BOLTZ_BOND_TOL13", "0.22")),
            context=context,
        )
        if "plane" in out:
            ri, rj, rlo, rhi, r13 = drop_pairs_in_units(
                ri, rj, rlo, rhi, r13, out["plane"][0], context=context)
        out["resid"] = (ri, rj, rlo, rhi, r13)
    if os.environ.get("BOLTZ_BOND_TRACE", "").strip() in ("1", "true", "yes"):
        out["_meta"] = (atom_classes(asym, resi, names, real,
                                     int(os.environ.get("BOLTZ_BOND_PLANE_MAXRES", "30"))), real)
    return out


# ---------------------------------------------------------------------------------------------
# TRACE (diagnostic only, off unless BOLTZ_BOND_TRACE=1). Prints, for every projected step, how
# large the correction is -- split by sigma, by atom class, and normalised against the model's own
# denoising step at that sigma. The question it answers: is the projection repairing damage spread
# over the whole trajectory, or concentrated where the noise is large and the coordinates barely
# mean anything yet? That decides whether a sigma-dependent guidance schedule is worth building.
#
# Sigma and the pre-denoising coordinates are read from the CALLING frame (the patched sampler's
# `t_hat` and `atom_coords`), so that turning the trace on needs no change to the applied patch and
# the production path stays bit-identical. If either name is absent the trace says so rather than
# labelling the row with a guess.
# ---------------------------------------------------------------------------------------------
CLASS_NAMES = ("receptor", "pep_backbone", "pep_sidechain", "phosphate")
BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})
PHOSPHATE_ATOMS = frozenset({"P", "O1P", "O2P", "O3P", "OP1", "OP2", "OP3"})


def atom_classes(asym_id, residue_index, names, real, max_residues=30):
    """0 receptor / 1 peptide backbone / 2 peptide side chain / 3 phosphate, per atom."""
    asym = np.asarray(asym_id, dtype=np.int64)
    resi = np.asarray(residue_index, dtype=np.int64)
    names = np.asarray(names, dtype=object)
    real = np.asarray(real, dtype=bool).ravel()
    per = {}
    for a in np.flatnonzero(real):
        per.setdefault(int(asym[a]), set()).add(int(resi[a]))
    short = {c for c, rs in per.items() if len(rs) <= max_residues}
    out = np.zeros(asym.shape[0], dtype=np.int64)
    for a in range(asym.shape[0]):
        if not real[a] or int(asym[a]) not in short:
            continue
        nm = str(names[a])
        out[a] = 3 if nm in PHOSPHATE_ATOMS else (1 if nm in BACKBONE_ATOMS else 2)
    return out


def _trace(x_before, x_after, bonds):
    """One line per projected step. Returns nothing; prints."""
    import sys as _sys

    import torch

    meta = bonds.get("_meta")
    if meta is None:
        return
    cls, real = meta[0], meta[1]
    f = _sys._getframe(2)
    sigma = f.f_locals.get("t_hat", None)
    noisy = f.f_locals.get("atom_coords", None)
    sigma = float(sigma) if sigma is not None else float("nan")
    d = (x_after - x_before).norm(dim=-1)                     # (S, N) correction per atom
    step = float("nan")
    if noisy is not None and getattr(noisy, "shape", None) == x_before.shape:
        step = float((x_before - noisy).norm(dim=-1)[:, real].mean())
    parts = []
    for c, nm in enumerate(CLASS_NAMES):
        m = (cls == c) & real
        if not m.any():
            parts.append(f"{nm}=.")
            continue
        v = d[:, m]
        parts.append(f"{nm}={float(v.mean()):.4f}/{float(v.max()):.3f}")
    print(f"[bondtrace] sigma={sigma:.4g} denoise_step={step:.4g} corr_mean/max_per_class "
          + " ".join(parts), flush=True)


def lengths(x, bonds):
    """{class: (S, n_bonds) distances} for x of shape (S, N, 3)."""
    return {c: (x[:, v[1]] - x[:, v[0]]).norm(dim=-1)
            for c, v in bonds.items() if c != "plane" and not c.startswith("_")}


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
    changed = None
    # One outer round = residue bands, then the rigid peptide plane, then the scalar-band classes.
    # They share atoms, so the round is repeated; the plane is exact and the bands are flat-bottom,
    # so a structure satisfying all of them is a fixed point and is returned bit-identical.
    # "plane" alone ran ONE rigid round (internally iterated) in the arms already scored, so its
    # behaviour is pinned here; only the new resid mode repeats the whole round.
    outer = 1 if (tuple(classes) == ("plane",)) else int(iters)
    inner = int(os.environ.get("BOLTZ_BOND_PAIR_ITERS", "60"))
    scalar = tuple(c for c in classes if c not in SPECIAL)
    for _ in range(outer):
        if "resid" in classes:
            ri, rj, rlo, rhi, _r13 = bonds["resid"]
            x, _ = project_pairs(x, ri, rj, rlo, rhi, iters=inner)
        if "plane" in classes:
            units, parity, tol = bonds["plane"]
            x, pst = project_planes(x, units, parity, tol=float(tol[0]), iters=iters)
            changed = pst["units_changed"] if changed is None else changed
        for c in scalar:
            i, j = bonds[c][0], bonds[c][1]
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
    if "_meta" in bonds:
        _trace(x0, x, bonds)
    stats = {"max_disp": float((x - x0).abs().max())}
    if changed is not None:
        stats["units_changed"] = changed
    return x, stats


def config_from_env():
    """BOLTZ_BOND_PROJECT = 'cn' | 'bb' (unset/0/off = disabled). Returns None when off."""
    mode = os.environ.get("BOLTZ_BOND_PROJECT", "").strip().lower()
    if mode in ("", "0", "off", "none"):
        return None
    if mode not in ("cn", "bb", "plane", "resid"):
        raise ValueError(f"BOLTZ_BOND_PROJECT must be cn, bb, plane, resid or off, got {mode!r}")
    sig = os.environ.get("BOLTZ_BOND_SIGMA_MAX")
    if sig is None:
        raise ValueError(
            "BOLTZ_BOND_SIGMA_MAX is required when BOLTZ_BOND_PROJECT is on: the window is "
            "a decision, not a default"
        )
    return {
        "mode": mode,
        "classes": {"cn": ORDER_CN, "bb": ORDER_BB, "plane": ("plane",),
                    "resid": ("resid", "plane", "cn")}[mode],
        "iters": 1 if mode == "cn" else int(os.environ.get(
            "BOLTZ_BOND_ITERS", {"plane": "4", "resid": "4"}.get(mode, "10"))),
        "sigma_max": float(sig),
    }
