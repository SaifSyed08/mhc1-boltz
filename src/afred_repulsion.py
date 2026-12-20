"""AF3-ReD-style repulsive guidance, ported to Boltz-1 and adapted for a peptide.

THE METHOD, as published. Ohnuki & Okazaki (JACS Au 2026, doi 10.1021/jacsau.6c00596)
add a repulsive bias to AF3's diffusion update so that each new structure is pushed away
from structures already generated. The collective variable is Calpha RMSD to each previous
structure, Kabsch-superposed onto the current one during denoising; the bias enters the
coordinate update alongside the score and never touches the token conditioning.

THREE DELIBERATE DEVIATIONS, each measured or forced, not stylistic.

1. n_smooth. The paper averages the force over a sequence window of +-10 Calpha because
   "the denoising process lacks constraints between adjacent atoms, such as covalent bonds,
   [so] raw repulsive forces are not effective at facilitating concerted motions". Their
   targets are 300-900 residues. On a 9-12mer that window spans the whole chain, and
   reports/RESULT_afred_smoothing_sizing.md measures what follows: with a peptide-only
   collective variable the surviving force is EXACTLY zero (Kabsch optimality forces
   sum_i d_i = 0, so a full-chain mean is 0), and with a complex-wide one it keeps the
   11.6-28.7% that is rigid peptide translation and discards the 71-88% that is the
   deformation we are trying to drive. Default here is n_smooth = 2, which keeps 29-44%.
   The published 10 is still reachable and SHOULD reproduce the zero -- that is the
   sanity arm.

2. Reference set. The paper generates sequentially, each run repelled by the completed
   output of earlier runs. Our sampler draws all N samples in one batched call, so
   "previously completed" does not exist inside it. Instead the reference set is read from
   a FINISHED dump on disk -- e.g. the 200-sample basin run. That is faithful to the
   paper's structure (previous runs, not sibling particles; the paper explicitly contrasts
   itself with Metadiffusion's parallel trajectories) and it is strictly better
   statistically: a fixed external reference leaves the N samples mutually independent, so
   Jeffreys intervals and best-of-N resampling without replacement stay valid, which they
   do not under sequential generation.

3. Collective variable over the whole complex, not the peptide. Same measurement: the
   peptide is 2.4-2.6% of the Calpha but carries 26-61% of the squared displacement
   between our matched crystal pairs, because the MHC does not move. A complex-wide CV is
   therefore already peptide-targeted on this system, and it avoids deviation 1's exact
   cancellation. It would NOT be peptide-targeted across different alleles.

WHY THIS CANNOT USE fk_steering, and does not need to. Feynman-Kac resampling permutes
trajectory rows (diffusion.py `atom_coords = atom_coords[resample_indices]`), which destroys
the atom-identity-keyed noise pairing; the sampler refuses the combination outright. This
potential rides the `guidance_update` channel instead, which is a per-sample additive
gradient with no cross-sample coupling, so it is keyed-noise safe. That is the main reason
to prefer AF3-ReD over ConforMix here: ConforMix's distinctive component is the one our
sampler refuses.

Pure array code where possible so the maths is testable without a GPU.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# configuration
# ---------------------------------------------------------------------------
def config_from_env():
    """None unless BOLTZ_RED_REF names a reference dump. Inert by default."""
    ref = os.environ.get("BOLTZ_RED_REF", "").strip()
    if not ref:
        return None
    cfg = dict(
        ref=ref,
        sigma=float(os.environ.get("BOLTZ_RED_SIGMA", "1.0")),       # A, Gaussian width
        weight=float(os.environ.get("BOLTZ_RED_WEIGHT", "0.05")),
        n_smooth=int(os.environ.get("BOLTZ_RED_NSMOOTH", "2")),
        r_cut=float(os.environ.get("BOLTZ_RED_RCUT", "0.5")),        # A, membership filter
        t_lim=float(os.environ.get("BOLTZ_RED_TLIM", "2.0")),        # off in the final stage
        max_refs=int(os.environ.get("BOLTZ_RED_MAXREFS", "64")),
        scope=os.environ.get("BOLTZ_RED_SCOPE", "groove"),   # groove | peptide | complex
        structures_dir=os.environ.get("BOLTZ_RED_STRUCTDIR",
                                      "data/processed/structures"),
    )
    if cfg["scope"] not in ("groove", "peptide", "complex"):
        raise ValueError(
            f"BOLTZ_RED_SCOPE must be groove, peptide or complex, got {cfg['scope']!r}")
    if cfg["n_smooth"] < 0:
        raise ValueError("BOLTZ_RED_NSMOOTH must be >= 0")
    if cfg["sigma"] <= 0:
        raise ValueError("BOLTZ_RED_SIGMA must be > 0")
    return cfg


# ---------------------------------------------------------------------------
# reference set
# ---------------------------------------------------------------------------
def _name_of(v) -> str:
    """Atom names are int8[4] offset by 32 (see scripts/score_phosbench.py:69)."""
    return "".join(chr(int(c) + 32) for c in v if int(c) != 0).strip()


def load_reference(path, max_refs, r_cut, structures_dir="data/processed/structures",
                   scope="groove"):
    """Read a finished structure dump and return the Calpha reference set.

    Returns (refs, ca_atom_idx, res_chain) where
      refs        (M, L, 3) float64  -- Calpha of up to max_refs previous structures
      ca_atom_idx (L,)      int64    -- UNPADDED atom index of each Calpha
      res_chain   (L,)      int64    -- chain id per Calpha, so smoothing cannot cross chains

    The membership filter is the paper's: a previous structure joins the set only if it is
    within r_cut of the first structure, i.e. we repel from ONE basin rather than from
    everything the model can do. Repelling from every sample, including the rare ones in the
    target basin, would push mass out of the basin we are trying to reach.
    """
    # SEVERAL DUMPS, because our 200-sample reference is not one run. The basin run was
    # four seed blocks of 50 (BOLTZ_SEED 20261216..19), each written to its own arm
    # directory, so the reference set is a comma-separated list of them. Concatenating is
    # legitimate here in a way it would not be for a scored endpoint: the repulsion only
    # needs "structures the model has already produced", and samples from different keyed
    # noise seeds are exactly that.
    parts = [s.strip() for s in str(path).split(",") if s.strip()]
    if not parts:
        raise ValueError("BOLTZ_RED_REF is empty")
    preds, z = [], None
    for part in parts:
        p = Path(part)
        fp = p / "coords.npz" if p.is_dir() else p
        if not fp.exists():
            raise FileNotFoundError(f"AF3-ReD reference dump not found: {fp}")
        zz = np.load(fp, allow_pickle=False)
        if "pred" not in zz:
            raise KeyError(f"{fp} has no 'pred': not a structure dump")
        pp = np.asarray(zz["pred"], dtype=np.float64)
        if preds and pp.shape[1] != preds[0].shape[1]:
            raise ValueError(
                f"{fp} has {pp.shape[1]} atoms but the first reference has "
                f"{preds[0].shape[1]}: these are different records, refusing to mix them"
            )
        preds.append(pp)
        # metadata is taken from the FIRST dump that carries any; they are the same record
        if z is None or ("res_atom_center" not in z and "res_atom_center" in zz):
            z, f, p = zz, fp, p
    pred = np.concatenate(preds, axis=0)                     # (sum N, n_atoms, 3)

    # WHERE THE RESIDUE METADATA COMES FROM, and why there are two routes.
    # structure_dump.py writes a MINIMAL coords.npz first and only rewrites it with
    # residue metadata if Structure.load(...).remove_invalid_chains() succeeds. That call
    # raises KeyError for any record carrying a connection whose residue or chain was
    # dropped -- i.e. for every record with a non-standard residue. 7CIQ has none and gets
    # metadata; 7CIR, 7CIS and 7DYN do NOT, and those are exactly the records this work is
    # about. Requiring the metadata would therefore fail on every phosphorylated target.
    # structure_dump.py's own comment gives the way out: atom order is the tokenizer's walk
    # over unmasked chains, residues and atoms, so it is reconstructible from
    # data/processed/structures/<id>.npz. The atom-count equality below is the guard that
    # the reconstruction lines up, and it is a hard assertion, not a warning.
    if "res_atom_center" in z and "chain_res_idx" in z:
        ca = np.asarray(z["res_atom_center"], dtype=np.int64)
        chain_res_idx = np.asarray(z["chain_res_idx"])
        chain_res_num = np.asarray(z["chain_res_num"])
        source = "dump metadata"
    else:
        sid = str(z["record_id"]) if "record_id" in z else p.name
        sp = Path(structures_dir) / f"{sid}.npz"
        if not sp.exists():
            raise FileNotFoundError(
                f"{f} carries no residue metadata (its Structure failed to load, which is "
                f"normal for records with a non-standard residue) and the fallback "
                f"{sp} does not exist either"
            )
        s = np.load(sp, allow_pickle=False)
        if len(s["atoms"]) != pred.shape[1]:
            raise ValueError(
                f"{sp} has {len(s['atoms'])} atoms but {f} has {pred.shape[1]}: the "
                f"processed structure and the dump are not the same atom walk, so the "
                f"Calpha indices would be wrong. Refusing."
            )
        ca = np.asarray(s["residues"]["atom_center"], dtype=np.int64)
        chain_res_idx = np.asarray(s["chains"]["res_idx"])
        chain_res_num = np.asarray(s["chains"]["res_num"])
        source = f"reconstructed from {sp.name}"
    if pred.ndim != 3 or pred.shape[2] != 3:
        raise ValueError(f"{f}: pred has shape {pred.shape}, expected (N, n_atoms, 3)")
    if ca.max() >= pred.shape[1]:
        raise ValueError(
            f"{f}: res_atom_center max {ca.max()} exceeds {pred.shape[1]} atoms; "
            f"the dump and its metadata disagree"
        )

    # residue -> chain, from the chain residue ranges
    nres = len(ca)
    res_chain = np.full(nres, -1, dtype=np.int64)
    for ci, (r0, rn) in enumerate(zip(chain_res_idx, chain_res_num)):
        res_chain[int(r0):int(r0) + int(rn)] = ci
    if (res_chain < 0).any():
        raise ValueError(f"{f}: {(res_chain < 0).sum()} residues outside every chain range")

    cas = pred[:, ca, :]                                     # (N, L, 3)

    # membership filter against the first structure
    keep = [0]
    for m in range(1, cas.shape[0]):
        if kabsch_rmsd(cas[0], cas[m]) <= r_cut:
            keep.append(m)
        if len(keep) >= max_refs:
            break
    # WHICH CALPHA ALIGN, AND WHICH ONE THE POTENTIAL IS MEASURED ON.
    # Measured on the real dumps, not assumed: with the whole complex in the collective
    # variable the peptide carries only 10-25% of the repulsive gradient and window
    # smoothing HALVES that again (7CIR 0.246 -> 0.135 at n_smooth=2), because the model's
    # sample-to-sample spread puts most of its variance in long-wavelength MHC motion that
    # smoothing preserves and short-chain peptide motion that smoothing attenuates. That is
    # the opposite of what this bias is for, and it is NOT what the crystal displacement
    # fields suggested (26-61% peptide) -- crystal-to-crystal motion and model sampling
    # spread are differently distributed, and only the second is what the bias acts on.
    #
    # So the default is neither of the paper's options: align on the GROOVE and measure on
    # the PEPTIDE. That puts 100% of the force on the peptide, it cannot cancel to zero
    # (peptide displacement in the MHC frame has a physical mean, unlike a self-aligned
    # peptide where Kabsch forces the mean to 0), and the collective variable becomes the
    # SAME quantity our scorers report -- peptide Calpha RMSD in a shared groove frame.
    # Aligning peptide-onto-peptide instead would let the model satisfy the repulsion by
    # sliding the peptide in the groove without changing its conformation at all.
    pep_chain = int(np.argmin(np.bincount(res_chain)))
    is_pep = res_chain == pep_chain
    if is_pep.sum() < 7 or is_pep.sum() > 20:
        raise ValueError(
            f"shortest chain has {int(is_pep.sum())} residues, which is not a class I "
            f"peptide; refusing to guess which chain to steer"
        )
    if scope == "groove":
        align_mask, score_mask = ~is_pep, is_pep
    elif scope == "peptide":
        align_mask, score_mask = is_pep, is_pep
    else:
        align_mask = score_mask = np.ones_like(is_pep)
    print(f"[af3red] reference metadata: {source}; {len(keep)} of {cas.shape[0]} "
          f"structures within r_cut={r_cut} A of the first; scope={scope} "
          f"align on {int(align_mask.sum())} Ca, measure on {int(score_mask.sum())} Ca",
          flush=True)
    return cas[keep], ca, res_chain, align_mask, score_mask


# ---------------------------------------------------------------------------
# geometry -- plain numpy, so it is testable
# ---------------------------------------------------------------------------
def kabsch_align(P, Q, apply_to=None):
    """Rigidly move Q onto P (both (L,3)). Returns Q aligned.

    `apply_to` lets the transform be FITTED on one atom set and APPLIED to another -- fit on
    the groove, move the whole complex -- which is what a groove-frame collective variable
    needs. The translation is derived from the fitted sets, never from apply_to.
    """
    pc, qc = P.mean(0), Q.mean(0)
    H = (Q - qc).T @ (P - pc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    X = Q if apply_to is None else apply_to
    return (X - qc) @ R.T + pc


def kabsch_rmsd(P, Q):
    d = P - kabsch_align(P, Q)
    return float(np.sqrt((d ** 2).sum(1).mean()))


def smooth_window(force, res_chain, n_smooth):
    """AF3-ReD Eq. 6, restricted so a window never crosses a chain boundary.

    The paper does not say whether its window respects chains. Letting it cross would pull
    MHC residues into a peptide residue's average purely because of atom ordering, which is
    not a physical neighbourhood, so it is forbidden here.
    """
    if n_smooth <= 0:
        return force
    out = np.zeros_like(force)
    L = force.shape[0]
    for i in range(L):
        c = res_chain[i]
        lo, hi = i, i
        while lo - 1 >= 0 and res_chain[lo - 1] == c and i - (lo - 1) <= n_smooth:
            lo -= 1
        while hi + 1 < L and res_chain[hi + 1] == c and (hi + 1) - i <= n_smooth:
            hi += 1
        out[i] = force[lo:hi + 1].mean(0)
    return out


def repulsion_gradient(ca_now, refs, sigma, n_smooth, res_chain,
                       align_mask=None, score_mask=None):
    """dV/dx on Calpha for V = sum_m exp(-rmsd_m^2 / 2 sigma^2), then window-smoothed.

    The Kabsch rotation's own derivative is dropped, which is exact at the optimum by the
    envelope theorem -- the alignment minimises the same squared distance the potential uses.

    With d_m = ca_now - aligned(ref_m) and rmsd_m^2 = mean_i |d_m,i|^2,
        dV/dx_i = -(1/(L sigma^2)) * sum_m exp(-rmsd_m^2 / 2 sigma^2) * d_m,i
    The rmsd itself cancels, so the gradient stays finite as rmsd -> 0.
    """
    n = ca_now.shape[0]
    if align_mask is None:
        align_mask = np.ones(n, bool)
    if score_mask is None:
        score_mask = np.ones(n, bool)
    L = int(score_mask.sum())
    g = np.zeros_like(ca_now)
    for m in range(refs.shape[0]):
        # superpose the reference using the ALIGN set, then take the displacement on the
        # SCORE set only. With align != score the rotation is not stationary for the scored
        # atoms, so the envelope argument does not apply there; dropping the rotation
        # derivative is then an approximation, and a deliberate one -- the alternative is
        # differentiating an SVD inside the sampling loop for a term whose only job is to
        # point away from a basin.
        R_ref = kabsch_align(ca_now[align_mask], refs[m][align_mask],
                             apply_to=refs[m])
        d = (ca_now - R_ref)[score_mask]
        r2 = (d ** 2).sum(1).mean()
        g[score_mask] -= np.exp(-r2 / (2.0 * sigma ** 2)) * d / (L * sigma ** 2)
    return smooth_window(g, res_chain, n_smooth)


# ---------------------------------------------------------------------------
# the potential object the sampler consumes
# ---------------------------------------------------------------------------
class RepulsivePotential:
    """Duck-typed to the two methods diffusion.py actually calls on a potential.

    It deliberately does NOT subclass `Potential`. That base class is built around
    `compute_args` returning an index of atom tuples and a per-tuple scalar variable --
    distances, angles, dihedrals. An RMSD to an external reference is a global function of
    every coordinate with no tuple decomposition, so forcing it through that interface
    would mean lying about its shape.
    """

    def __init__(self, cfg, refs, ca_atom_idx, res_chain, n_steps,
                 align_mask=None, score_mask=None):
        self.cfg = cfg
        self.refs = refs
        self.ca = ca_atom_idx
        self.res_chain = res_chain
        self.align_mask = align_mask
        self.score_mask = score_mask
        self.n_steps = n_steps
        self.calls = 0

    def compute_parameters(self, t):
        # The paper anneals the Gaussian width and switches the bias off in the final
        # stage. `t` here is the sampler's steering_t, which runs 0 -> 1.
        off = float(t) > 1.0 - (self.cfg["t_lim"] / max(self.n_steps, 1))
        return {
            "guidance_weight": 0.0 if off else self.cfg["weight"],
            "guidance_interval": 1,
            "resampling_weight": 0.0,   # never used: fk_steering is refused with keyed noise
        }

    def compute_gradient(self, coords, feats, parameters):
        import torch

        pad = feats["atom_pad_mask"][0].bool()
        idx = torch.as_tensor(self.ca, device=coords.device, dtype=torch.long)
        # map UNPADDED reference atom indices onto padded sampler positions
        pos = torch.nonzero(pad, as_tuple=False).flatten()
        if int(pad.sum()) <= int(idx.max()):
            raise ValueError(
                f"AF3-ReD reference expects at least {int(idx.max()) + 1} unpadded atoms "
                f"but this record has {int(pad.sum())}: the dump is for a different record"
            )
        sel = pos[idx]

        flat = coords.reshape(-1, coords.shape[-2], 3)
        out = torch.zeros_like(flat)
        ca_np = flat[:, sel, :].detach().float().cpu().numpy().astype(np.float64)
        for b in range(ca_np.shape[0]):
            g = repulsion_gradient(ca_np[b], self.refs, self.cfg["sigma"],
                                   self.cfg["n_smooth"], self.res_chain,
                                   self.align_mask, self.score_mask)
            out[b, sel, :] = torch.as_tensor(g, device=coords.device, dtype=out.dtype)
        self.calls += 1
        return out.reshape(coords.shape)


def build(cfg, n_steps):
    refs, ca, res_chain, amask, smask = load_reference(
        cfg["ref"], cfg["max_refs"], cfg["r_cut"], cfg["structures_dir"], cfg["scope"])
    print(
        "[af3red] repulsion ON: %d reference structures, %d Ca, scope=%s "
        "sigma=%.2f w=%.3f n_smooth=%d r_cut=%.2f"
        % (refs.shape[0], refs.shape[1], cfg["scope"], cfg["sigma"], cfg["weight"],
           cfg["n_smooth"], cfg["r_cut"]),
        flush=True,
    )
    if cfg["scope"] == "peptide" and cfg["n_smooth"] >= int(smask.sum()):
        print(
            "[af3red] WARNING n_smooth=%d spans every residue in the longest chain; "
            "with a peptide-only scope the bias is mathematically zero "
            "(reports/RESULT_afred_smoothing_sizing.md). This is only correct as the "
            "sanity arm." % cfg["n_smooth"],
            flush=True,
        )
    return RepulsivePotential(cfg, refs, ca, res_chain, n_steps, amask, smask)
