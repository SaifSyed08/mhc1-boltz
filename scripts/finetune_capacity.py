#!/usr/bin/env python3
"""Capacity test: can a paired differential loss fit ONE family at all?

Runs on LS6 only (needs the vendored boltz-src and the checkpoint). Trains off the cached
feature files in $WORK/ct_feats, which already carry ground-truth `coords` and the MSA, so
this test needs no data pipeline -- which is what makes it cheap enough to run before any
of the dataset work in PLAN_finetune_track.md section 7.

WHAT IT IS FOR. The model's predicted differential is the right size where the truth is ~0
and far too small where the truth is a real rearrangement: the ratio |D_A - D_B|/|xa - xb|
is 0.13-0.16 on 7ciq/7dyn and 0.56-0.59 on 4nny/4nnx. If a fine-tune cannot move that ratio
on a SINGLE family that the base model has already seen, it will not generalise, and finding
that out costs one short job instead of a dataset build.

ARM `ordinary` IS THE ONE THAT CAN KILL THE IDEA. If plain structure loss on the same family
moves the ratio just as far, the differential loss is unnecessary machinery and the
differential was never the bottleneck. That arm is not a formality.

WHICH FAMILIES ARE ALLOWED. Pre-cutoff only (4nny/4nnx, 3fqt/3fqu): the base model has seen
them either way, so training on them creates no NEW leakage. The post-cutoff pairs are the
only post-cutoff evidence this project has, and deliberately overfitting one destroys it as
a test pair permanently -- so this script REFUSES them.
"""
from __future__ import annotations

import argparse
import hashlib
import json, math
import os
import sys
import time

import numpy as np
import torch

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))
import differential_loss as DL          # noqa: E402
import paired_training as PT            # noqa: E402
import phospho_mask as PM               # noqa: E402
from keyed_noise import canonicalize_chain_ids  # noqa: E402

ALLOWED_PAIRS = {("4nny", "4nnx"), ("3fqt", "3fqu")}
FORBIDDEN = {"7ciq", "7cir", "7dyn", "7rzd", "7rzj", "7s8f", "7s8a", "7s7e", "7s7f"}

# A 2x2 IN THE TWO FACTORS, so the mask and the paired loss are separable. An earlier
# version varied only the loss -- `both` meant structure+L_diff, not mask+L_diff -- and
# PhosphoConditioning was never attached to the model at all, so no arm varied the mask and
# its contribution was not estimable from any contrast.
#   factor A = phospho mask   (off / on)
#   factor B = differential loss (off / on)
ARM_SPEC = {
    "zeroshot": (False, False),   # null: no steps at all, measures only
    "ft":       (False, False),   # ordinary fine-tuning: the arm that can kill the idea
    "mask":     (True,  False),   # isolates the MASK     (vs ft)
    "diff":     (False, True),    # isolates the LOSS     (vs ft)
    "both":     (True,  True),    # interaction           (vs mask and vs diff)
    "sham":     (True,  True),    # specificity of the LOSS: permuted target differential
    "maskshift": (True, False),   # specificity of the MASK: flag moved two residues
}
ARMS = tuple(ARM_SPEC)


def die(msg: str) -> "NoReturn":
    print(f"!! {msg}", flush=True)
    raise SystemExit(2)


def load_feats(rid: str, feats_dir: str, device):
    p = os.path.join(feats_dir, f"{rid}.pt")
    if not os.path.exists(p):
        die(f"no cached features for {rid} at {p}")
    f = torch.load(p, map_location="cpu")
    return {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in f.items()}


def atom_identity(feats):
    """(N,) string keys 'chain:resi:name' and (N,) int64 hash keys, over PADDED atoms only.

    Chain and residue indices are CANONICALISED first. The raw `asym_id` carries deposition
    bookkeeping, not structure: 3fqt numbers its three kept chains 0/11/14 and 3fqu numbers
    the same three 0/10/13, so matching on the raw id silently keeps only the one chain
    whose number happens to coincide -- which is how a first run of this script found 2246
    "shared" atoms all in chain 0 and no receptor at all. canonicalize_chain_ids ranks the
    kept chains (heavy=0, b2m=1, peptide=2) and measures each residue from its own chain's
    start, which is a property of the construct rather than of the deposit.
    """
    pad = feats["atom_pad_mask"].bool()[0].cpu().numpy()
    a2t = feats["atom_to_token"]
    tok = (a2t.argmax(-1) if a2t.dim() == 3 else a2t)[0].cpu().numpy()
    tpad = feats["token_pad_mask"].bool()[0].cpu().numpy()
    asym_c, resi_c = canonicalize_chain_ids(
        feats["asym_id"][0].cpu().numpy()[tpad], feats["residue_index"][0].cpu().numpy()[tpad])
    full_a = np.full(tpad.shape, -1, dtype=np.int64); full_a[tpad] = asym_c
    full_r = np.full(tpad.shape, -1, dtype=np.int64); full_r[tpad] = resi_c
    asym = full_a[tok]
    resi = full_r[tok]
    names = PM.atom_names(feats)[0]
    skeys, ikeys, idx = [], [], []
    for i in range(len(pad)):
        if not pad[i]:
            continue
        s = f"{int(asym[i])}:{int(resi[i])}:{names[i]}"
        skeys.append(s)
        # STABLE hash, not Python's hash(): that is randomised per process by default, so
        # the keyed noise would differ between runs and the whole point of keying -- a
        # reproducible, identity-addressed noise draw -- would be lost. Within one process
        # it would still couple the two members correctly, which is exactly why this would
        # have passed every test and failed only on re-running the experiment.
        ikeys.append(np.int64(int.from_bytes(
            hashlib.blake2b(s.encode(), digest_size=8).digest(), "big") % (2 ** 62)))
        idx.append(i)
    return skeys, np.array(ikeys, dtype=np.int64), np.array(idx, dtype=np.int64)


def full_atom_keys(feats):
    """(N_atoms_PADDED,) identity keys, one per row of the coordinate tensor.

    `atom_identity` returns keys for the UNPADDED atoms only, because that is what atom
    correspondence needs. The noise, however, is generated per row of `atom_coords`, which is
    the full padded axis -- 3136 rows for 4nny against 3131 unpadded. Handing the shorter
    array to the coupling raised
        RuntimeError: expanded size of the tensor (3136) must match the existing size (3131)
    on the first real forward pass, which is precisely what the selftest is for.

    Padded rows get keys derived from their index, distinct from every real atom key and from
    each other, so they receive their own noise and can never collide with a real atom's. They
    are masked out downstream; what matters is only that they do not perturb the shared ones.
    """
    pad = feats["atom_pad_mask"].bool()[0].cpu().numpy()
    a2t = feats["atom_to_token"]
    tok = (a2t.argmax(-1) if a2t.dim() == 3 else a2t)[0].cpu().numpy()
    tpad = feats["token_pad_mask"].bool()[0].cpu().numpy()
    asym_c, resi_c = canonicalize_chain_ids(
        feats["asym_id"][0].cpu().numpy()[tpad], feats["residue_index"][0].cpu().numpy()[tpad])
    full_a = np.full(tpad.shape, -1, dtype=np.int64); full_a[tpad] = asym_c
    full_r = np.full(tpad.shape, -1, dtype=np.int64); full_r[tpad] = resi_c
    names = PM.atom_names(feats)[0]
    keys = np.empty(pad.shape[0], dtype=np.int64)
    for i in range(pad.shape[0]):
        if pad[i]:
            key = f"{int(full_a[tok[i]])}:{int(full_r[tok[i]])}:{names[i]}"
        else:
            key = f"PAD:{i}"          # distinct from any real atom and from any other pad row
        keys[i] = np.int64(int.from_bytes(
            hashlib.blake2b(key.encode(), digest_size=8).digest(), "big") % (2 ** 62))
    return keys


def shared_atoms(fa, fb):
    """Index arrays into each member's PADDED atom axis, over atoms present in both."""
    sa, _, ia = atom_identity(fa)
    sb, _, ib = atom_identity(fb)
    pos_a = {k: ia[n] for n, k in enumerate(sa)}
    pos_b = {k: ib[n] for n, k in enumerate(sb)}
    common = sorted(set(pos_a) & set(pos_b))
    if not common:
        die("the two members share no atoms by (asym, residue, name); check the records")
    return (np.array([pos_a[k] for k in common]),
            np.array([pos_b[k] for k in common]), common)


def peptide_subset(common, fa):
    """Boolean mask over `common`, true on the peptide chain (the shortest chain present)."""
    by_chain = {}
    for n, k in enumerate(common):
        by_chain.setdefault(k.split(":")[0], []).append(n)
    # the peptide is the chain with the fewest DISTINCT residues
    res_per_chain = {c: len({common[n].split(":")[1] for n in ns}) for c, ns in by_chain.items()}
    pep = min(res_per_chain, key=res_per_chain.get)
    # Cross-check: canonicalisation ranks the kept chains heavy=0, b2m=1, peptide=2, so the
    # shortest chain should be rank 2. If the two disagree, one of them is wrong and the
    # peptide mask -- which decides what the loss supervises -- cannot be trusted.
    if pep != "2":
        die(f"the shortest chain is {pep} but canonicalisation ranks the peptide as 2; "
            f"chains = {res_per_chain}. Refusing rather than guessing which is the peptide.")
    m = np.zeros(len(common), dtype=bool)
    m[by_chain[pep]] = True
    print(f"[setup] chains {res_per_chain}; peptide = chain {pep} "
          f"({res_per_chain[pep]} residues, {int(m.sum())} shared atoms)", flush=True)
    return m


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True, choices=ARMS)
    ap.add_argument("--pair", default="4nny,4nnx")
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--lr", type=float, default=1e-5)
    ap.add_argument("--diff-scale", type=float, default=1.0,
                    help="Multiply the differential term. Its ONLY intended use is matching "
                         "the `sham` arm's gradient magnitude to `diff`'s: with a permuted "
                         "target the term is ~728x larger at step 0, so sham takes much bigger "
                         "optimiser steps and its degradation cannot be told apart from "
                         "overshoot. Leave at 1.0 for every other arm.")
    ap.add_argument("--cond-lr", type=float, default=None,
                    help="learning rate for the phospho conditioning only; defaults to --lr. "
                         "At --lr the zero-initialised conditioning does not measurably move "
                         "in 200 steps (observed in job 3679328), so the mask factor is "
                         "untestable without this.")
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--sigma", default="sampled",
                    help="'sampled' (default) draws a noise level per step from the model's "
                         "own noise_distribution, as upstream training does; a float pins it "
                         "to one level, which is a DIAGNOSTIC and not a valid training "
                         "configuration -- see the note in the step loop")
    ap.add_argument("--feats", default=os.environ.get("WORK", "") + "/ct_feats")
    ap.add_argument("--ckpt", default="data/assets/boltz1_conf.ckpt")
    ap.add_argument("--config", default="configs/mhc1_eval_phosbench_sw2_s50.yaml",
                    help="the hydra config whose `model:` node defines construction; MUST be "
                         "the one the comparison arms used, or the five sampler parameters "
                         "diverge silently")
    ap.add_argument("--out", required=True)
    ap.add_argument("--freeze", default="",
                    help="comma-separated trunk components to hold fixed: "
                         "embed,msa,pairformer,recycle, or 'trunk' for all four. "
                         "The prefixes are imported from splice_trunk_parts so that a frozen "
                         "component and a spliced one mean exactly the same set of tensors.")
    ap.add_argument("--z-dim", type=int, default=None,
                    help="pair-representation width for the mask layers; inferred if omitted")
    ap.add_argument("--zeroshot-reps", type=int, default=20,
                    help="forward passes for the zeroshot (null) arm; no optimiser steps")
    ap.add_argument("--selftest", action="store_true",
                    help="run every gate and ONE step, then stop; no training, no checkpoint")
    a = ap.parse_args()

    ra, rb = [x.strip() for x in a.pair.split(",")]
    if ra in FORBIDDEN or rb in FORBIDDEN:
        die(f"refusing pair {ra}/{rb}: it contains a POST-CUTOFF record. Those five pairs "
            f"are the only post-cutoff evidence this project has, and deliberately "
            f"overfitting one destroys it as a test pair permanently. Allowed: "
            f"{sorted(ALLOWED_PAIRS)}")
    if (ra, rb) not in ALLOWED_PAIRS:
        die(f"refusing pair {ra}/{rb}: not in the allowed pre-cutoff list {sorted(ALLOWED_PAIRS)}")

    os.makedirs(a.out, exist_ok=True)
    torch.manual_seed(a.seed)
    np.random.seed(a.seed % (2 ** 31))
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    use_mask, use_diff = ARM_SPEC[a.arm]
    print(f"[arm] {a.arm}: phospho mask {'ON' if use_mask else 'off'}, "
          f"differential loss {'ON' if use_diff else 'off'}"
          + ("  (target differential PERMUTED -- loss specificity control)"
             if a.arm == "sham" else
             "  (mask SHIFTED two residues -- mask specificity control)"
             if a.arm == "maskshift" else ""), flush=True)
    print(f"[setup] arm={a.arm} pair={ra}/{rb} steps={a.steps} lr={a.lr} sigma={a.sigma} "
          f"seed={a.seed} device={dev}", flush=True)

    fa = load_feats(ra, a.feats, dev)
    fb = load_feats(rb, a.feats, dev)

    # Which member is phosphorylated? Derived, not assumed.
    na = float(PM.atom_phospho_mask(fa).sum())
    nb = float(PM.atom_phospho_mask(fb).sum())
    print(f"[setup] phospho atoms: {ra}={int(na)}  {rb}={int(nb)}", flush=True)
    if not (nb > 0 and na == 0):
        die(f"expected {rb} phosphorylated and {ra} not; got {int(na)}/{int(nb)}. "
            f"The pair order is (unmodified, phosphorylated).")

    idx_a, idx_b, common = shared_atoms(fa, fb)
    pep = peptide_subset(common, fa)
    print(f"[setup] {len(common)} shared atoms, {int(pep.sum())} on the peptide", flush=True)

    xa = fa["coords"][0, 0][idx_a]
    xb_raw = fb["coords"][0, 0][idx_b]

    # THE TWO DEPOSITS ARE IN DIFFERENT CRYSTAL FRAMES. Unaligned, |xa - xb| over the
    # shared atoms is ~35 A for 4nny/4nnx -- almost entirely a rigid mismatch between
    # depositions, not a conformational difference. Training on that would teach the model
    # to reproduce a crystallographic frame. So B is rigidly fitted onto A using the
    # RECEPTOR atoms only; fitting on the peptide would remove the very displacement this
    # loss exists to supervise (tests/test_differential_loss.py::M3).
    # THE FRAME IS THE GROOVE, NOT THE WHOLE RECEPTOR. Fitting on every shared receptor
    # atom gives a 2.572 A residual for 3fqt/3fqu, and the fit barely improves on the
    # unfitted structures -- so that residual is internal domain motion (alpha3 and b2m
    # hinge between deposits), not a frame difference, and no rigid fit can absorb it.
    # Every published number in this project uses the alpha1-alpha2 platform instead: CA
    # atoms of the first GROOVE=180 residues of the heavy chain (scripts/score_phosbench.py
    # :183). Using anything else here would put the training frame and the evaluation frame
    # in disagreement.
    GROOVE = 180
    rec = np.array([(k.split(":")[0] == "0" and int(k.split(":")[1]) < GROOVE
                     and k.split(":")[2] == "CA") for k in common])
    if int(rec.sum()) < 50:
        die(f"only {int(rec.sum())} groove CA atoms shared; too few to define a frame "
            f"(expected ~{GROOVE})")
    print(f"[setup] frame = {int(rec.sum())} groove CA atoms (heavy chain, residues "
          f"0-{GROOVE - 1}), matching the scorers' convention", flush=True)
    t_rec = torch.tensor(rec, device=xa.device)
    rmsd = lambda u, v: float(torch.sqrt(((u - v) ** 2).sum() / u.shape[0]))
    fit_to_a = DL._apply_fit(xb_raw[t_rec], xa[t_rec], xb_raw)
    # RMSD, not torch.linalg.norm: the norm over 3N components is sqrt(N) times larger and
    # reads like a catastrophic frame mismatch when the structures are in fact aligned.
    # A first run of this script printed 35.087 and was misread exactly that way.
    pre, xb = rmsd(xb_raw, xa), fit_to_a
    post = rmsd(xb, xa)
    # Judge the fit on the FRAME it optimises, not on all shared atoms: a groove fit can
    # leave the all-atom RMSD slightly worse while doing its job perfectly, because the
    # atoms outside the groove were never what it was minimising. An earlier version of
    # this guard compared all-atom RMSD and refused 3fqt/3fqu over a 0.001 A rise.
    gpre, gpost = rmsd(xb_raw[t_rec], xa[t_rec]), rmsd(xb[t_rec], xa[t_rec])
    print(f"[setup] groove-frame alignment of {rb} onto {ra}: groove RMSD "
          f"{gpre:.3f} -> {gpost:.3f} A; all shared atoms {pre:.3f} -> {post:.3f} A "
          f"over {len(common)} atoms", flush=True)
    if gpost > gpre + 1e-6:
        die(f"the fit made its OWN frame worse ({gpre:.3f} -> {gpost:.3f} A); "
            f"the Kabsch implementation is wrong")
    pep_t = torch.tensor(pep, device=xa.device)
    print(f"[setup] after alignment: peptide RMSD = {rmsd(xb[pep_t], xa[pep_t]):.3f} A over "
          f"{int(pep.sum())} atoms; groove RMSD = {rmsd(xb[t_rec], xa[t_rec]):.3f} A "
          f"(the groove should be well under 1 A, or the pair does not correspond)",
          flush=True)
    if rmsd(xb[t_rec], xa[t_rec]) > 1.0:
        die(f"groove RMSD after fitting is {rmsd(xb[t_rec], xa[t_rec]):.3f} A, above 1.0; "
            f"the two records do not correspond atom-for-atom and the differential would "
            f"be meaningless")

    if a.arm == "zeroshot":
        print(f"[arm] zeroshot: {a.zeroshot_reps} forward passes, NO optimiser steps. "
              f"This arm exists to print the NULL value of every criterion in the same "
              f"table as the trained arms, with a spread rather than a single number.",
              flush=True)

    # ---- model -------------------------------------------------------------------
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "boltz-src", "src"))
    try:
        from boltz.model.model import Boltz1
        from boltz.model.modules.diffusion import AtomDiffusion
    except Exception as e:
        die(f"cannot import boltz ({type(e).__name__}: {e}); this script runs on LS6 only")
    if not os.path.exists(a.ckpt):
        die(f"no checkpoint at {a.ckpt}")
    # CONSTRUCT THE MODEL THE WAY THE EVAL ARMS DO, from the same hydra config.
    # Hand-rolling the constructor args was wrong twice over: load_from_checkpoint needs
    # pairformer_args, msa_module_args, diffusion_process_args, steering_args and ema, none
    # of which an earlier version passed; and the `boltz predict` CLI and this hydra path
    # DISAGREE ON FIVE SAMPLER PARAMETERS (rho, gamma_0, gamma_min, noise_scale,
    # step_scale -- boltz-src/src/boltz/main.py:780). The project has already recorded that
    # matching step_scale alone is the trap, "because it looks like a fix". Every arm this
    # test is compared against came from the hydra path with EVAL_CONFIG, so the trained
    # checkpoint has to come from the same construction or the ensemble comparison is
    # meaningless. train.py:161 is the pattern copied here.
    try:
        import hydra
        import omegaconf
    except Exception as e:
        die(f"hydra/omegaconf unavailable ({e}); needed to build the model the way the "
            f"eval arms are built")
    if not os.path.exists(a.config):
        die(f"no hydra config at {a.config}; it defines the model construction that every "
            f"arm this test compares against used")
    raw = omegaconf.OmegaConf.load(a.config)
    if "model" not in raw:
        die(f"{a.config} has no `model:` node")
    skeleton = hydra.utils.instantiate(raw.model)
    print(f"[setup] model built from {a.config} "
          f"(diffusion_process_args: "
          f"{dict(raw.model.get('diffusion_process_args', {}))})", flush=True)
    model = type(skeleton).load_from_checkpoint(
        a.ckpt, map_location="cpu", strict=False, **(skeleton.hparams))
    del skeleton
    model.to(dev)
    model.train()

    # ---- the step-0 inertness gate ------------------------------------------------
    # Only meaningful once the conditioning layers are attached; until then it is vacuous
    # and says so, rather than printing a reassuring pass.
    if use_mask:
        # The maskshift arm is the mask's own specificity control: the flag is moved two
        # residues along the peptide, so the model receives a per-token input of the same
        # shape pointing at the WRONG residue. Without it, a gain from `mask` cannot be told
        # apart from a gain from handing the model any extra per-token feature at all.
        mf = ((lambda f: PM.shifted_token_mask(f, 2)) if a.arm == "maskshift" else None)
        PM.attach_phospho_conditioning(model, z_dim=a.z_dim, mask_fn=mf)
        n_new = sum(p.numel() for p in model.phospho_conditioning.parameters())
        print(f"[arm] attached PhosphoConditioning: {n_new} new parameters, all zero",
              flush=True)
        # ACTIVATION-LEVEL size of the intervention. The weight-norm ratio reported by
        # conditioning_norms.py compares layers that consume different inputs, so it cannot
        # say whether the conditioning is large enough to matter. This can.
        try:
            sys.path.insert(0, "scripts/analysis")
            from conditioning_activation import probe_activation
            # probe at the arm's OWN mask: for maskshift the flagged tokens are the shifted
            # ones, and probing the unshifted positions would measure the wrong place.
            probe_activation(model, fb, mf or PM.token_phospho_mask,
                             label=f"arm={a.arm} (P member)")
        except Exception as e:
            print(f"[act  ] !! probe failed: {type(e).__name__}: {e}", flush=True)

    cond = getattr(model, "phospho_conditioning", None)
    if cond is None:
        print("[gate] no PhosphoConditioning attached to this checkpoint: the step-0 "
              "inertness gate is VACUOUS for this arm, not passed. Arms that inject the "
              "mask must attach it and re-run this gate.", flush=True)
    else:
        # EVERY TENSOR IN THIS GATE IS SIZED FROM THE MASK. `s` was sized from fa's token
        # count and the mask taken from fb -- 382 against 391, because the two records do not
        # have the same number of tokens -- and the gate died broadcasting rather than
        # testing anything. Deriving all three from one source makes that unrepresentable.
        m_gate = PM.token_phospho_mask(fb)
        n_tok = m_gate.shape[1]
        s = torch.randn(1, n_tok, cond.w_s.out_features, device=dev)
        z = torch.randn(1, n_tok, n_tok, cond.w_zi.out_features, device=dev)
        cond.assert_inert(s, z, m_gate)
        print("[gate] step-0 inertness: PASS (the module is a no-op at initialisation)",
              flush=True)

    # NOISE LEVEL PER STEP. Upstream training draws sigma from a log-normal spanning the
    # whole sampling range; pinning it to one level would teach the model to denoise at that
    # level and leave the rest of the trajectory untrained -- and the proxy ratio, measured
    # at the SAME pinned level, would look excellent while the sampled ensemble was ruined.
    # That is the shape of error this project has caught repeatedly, so the default samples.
    if str(a.sigma) == "sampled":
        def step_sigma(step):
            torch.manual_seed(a.seed * 7919 + step)
            return float(model.structure_module.noise_distribution(1)[0])
        print("[setup] sigma: SAMPLED per step from the model's own noise_distribution "
              "(both members of a step share the draw)", flush=True)
        probe = [step_sigma(i) for i in range(200)]
        print(f"[setup]   over 200 steps that spans {min(probe):.3f} to {max(probe):.1f}, "
              f"median {sorted(probe)[100]:.3f}", flush=True)
    else:
        pinned = float(a.sigma)
        def step_sigma(step):
            return pinned
        print(f"[setup] sigma: PINNED at {pinned}. This is a DIAGNOSTIC configuration: it "
              f"trains one noise level and leaves the rest of the sampling trajectory "
              f"untrained, and the proxy ratio is measured at this same level, so a good "
              f"proxy here does NOT imply a good sampled ensemble.", flush=True)

    # THE CONDITIONING NEEDS ITS OWN LEARNING RATE, and the arithmetic says why. w_s is a
    # Linear(1, 455) initialised to EXACTLY zero. Its gradient is delta_s * m, and m flags
    # about 10 of ~390 tokens, so over 200 steps at lr=1e-5 the weights reach a norm of order
    # 1e-4 against an s_init.weight norm orders of magnitude larger. The arm then produces a
    # loss bit-identical to `ft` -- which was observed at steps 0, 10, 20 and 30 of job
    # 3679328 -- and "the mask does not help" and "the mask never trained" become
    # indistinguishable in the results table while meaning opposite things.
    #
    # --cond-lr defaults to --lr, so the default behaviour is unchanged and no past run is
    # retroactively reinterpreted. Pass a larger value to actually test the mask.
    # --- freeze requested trunk components -------------------------------------------
    # The splice localised fine-tuning's gain to the trunk (96.3% of the recall gain) and its
    # transfer damage to the trunk as well (124%), leaving the diffusion module as the only
    # component that transferred. Freezing the trunk tests the implication directly: keep the
    # part that transfers, train it alone.
    #
    # The prefixes come from splice_trunk_parts so "frozen pairformer" and "spliced
    # pairformer" cannot drift apart as two hand-maintained lists.
    frozen_snapshot = {}
    if a.freeze:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from splice_trunk_parts import PARTS
        want = [w.strip() for w in a.freeze.split(",") if w.strip()]
        if want == ["trunk"]:
            want = list(PARTS)
        bad = [w for w in want if w not in PARTS]
        if bad:
            sys.exit(f"!! unknown --freeze component(s) {bad}; choose from {sorted(PARTS)} "
                     f"or 'trunk'")
        prefixes = tuple(p_ for w in want for p_ in PARTS[w])
        n_frozen = 0
        for n_, p_ in model.named_parameters():
            if n_.split(".")[0] in prefixes:
                p_.requires_grad_(False)
                frozen_snapshot[n_] = p_.detach().clone()
                n_frozen += 1
        if n_frozen == 0:
            sys.exit(f"!! --freeze {a.freeze} matched 0 parameters. The prefixes "
                     f"{prefixes} do not occur in this model; refusing to run a 'frozen' "
                     f"arm that froze nothing.")
        n_train = sum(1 for _, p_ in model.named_parameters() if p_.requires_grad)
        print(f"[freeze] {a.freeze} -> {n_frozen} tensors held fixed, {n_train} trainable",
              flush=True)

    cond_params, base_params = [], []   # cond_params stays empty for non-mask arms
    for n_, p_ in model.named_parameters():
        if not p_.requires_grad:
            continue
        (cond_params if "phospho_conditioning" in n_ else base_params).append(p_)
    cond_lr = a.cond_lr if a.cond_lr is not None else a.lr
    groups = [dict(params=base_params, lr=a.lr)]
    if cond_params:
        groups.append(dict(params=cond_params, lr=cond_lr))
        print(f"[setup] optimiser: {len(base_params)} base tensors at lr={a.lr}, "
              f"{len(cond_params)} conditioning tensors at lr={cond_lr}"
              + ("  <-- SAME lr: at this rate the conditioning will not leave zero in "
                 f"{a.steps} steps, so a match with `ft` will NOT be evidence about the mask"
                 if cond_lr == a.lr else ""), flush=True)
    opt = torch.optim.AdamW(groups, lr=a.lr)
    def keys_fn_for(idx_map):
        return lambda feats: idx_map

    # Hoisted out of the step loop: atom_identity decodes 3200 atom names in Python, and
    # recomputing it twice per step cost 400 identical passes over a 200-step run.
    # FULL-LENGTH keys: one per row of the coordinate tensor, padding included.
    IDENT = {"NP": full_atom_keys(fa), "P": full_atom_keys(fb)}
    for tag, feats in (("NP", fa), ("P", fb)):
        n_k, n_c = len(IDENT[tag]), feats["coords"].shape[2]
        if n_k != n_c:
            die(f"{tag}: {n_k} atom keys for {n_c} coordinate rows; the noise would not "
                f"broadcast and the shared-atom coupling would be meaningless")
    print(f"[setup] atom keys: NP={len(IDENT['NP'])}, P={len(IDENT['P'])} "
          f"(full padded axis, verified against the coordinate tensors)", flush=True)
    w = torch.tensor(pep.astype(np.float64), device=dev)

    # ---- FIXED-SIGMA LADDER ----------------------------------------------------------
    # WHY THIS EXISTS. Training samples sigma per step from the model's own noise
    # distribution, which is correct for training and USELESS for comparing arms: the
    # endpoints were being measured at whatever sigma that step happened to draw. The very
    # first selftest step drew sigma=0.172 and reported disp_err=0.120 A against a 2.371 A
    # zero-motion baseline with ratio=0.979 and cos=+0.999 -- numbers that flatly contradict
    # the sampled ensemble's 0.94 A error and 0.56 ratio on this family. They are not a
    # better model; they are a near-noiseless input. At sigma=0.17 the denoiser is handed the
    # answer. Averaging that over 200 random draws would still leave arms differing by their
    # draws as much as by their weights.
    #
    # So the cross-arm endpoint is measured on a FIXED ladder with FIXED noise, run before
    # and after training. Every arm and every seed sees identical inputs; the only difference
    # between two arms' ladders is their weights. The per-step numbers stay in the log, but
    # they are a training trace, not a comparison.
    LADDER = (0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0)
    LADDER_SALT = 20261214   # FIXED, deliberately not seed-derived (see above)

    def ladder_eval(phase, sigmas=LADDER):
        rows = []
        for si, sg_ in enumerate(sigmas):
            c = PT.Coupling(sigma=float(sg_), salt=LADDER_SALT * 1000 + si)
            c.augmentation = None
            torch.manual_seed(LADDER_SALT * 1000 + si)
            with torch.no_grad():
                for tag, feats in (("NP", fa), ("P", fb)):
                    with PT.coupled(AtomDiffusion, c, tag, keys_fn_for(IDENT[tag])):
                        model(feats=feats, recycling_steps=0,
                              multiplicity_diffusion_train=1, diffusion_samples=1)
                c.assert_both_members_ran()
                rn = c.calls[0][1]["denoised_atom_coords"][0][idx_a]
                rp = c.calls[1][1]["denoised_atom_coords"][0][idx_b]
                dn = DL._apply_fit(rn[t_rec], xa[t_rec], rn)
                dp = DL._apply_fit(rp[t_rec], xa[t_rec], rp)
                rr = lambda v: float(torch.sqrt((v ** 2).sum() / v.shape[0]))
                de = rr((dp[pep_t] - dn[pep_t]) - (xb[pep_t] - xa[pep_t]))
                _, _, rt, co = DL.differential_ratio(dp[pep_t], dn[pep_t],
                                                     xb[pep_t], xa[pep_t])
                rows.append(dict(phase=phase, sigma=float(sg_), disp_err=de,
                                 rmsd_a=rr(dn[pep_t] - xa[pep_t]),
                                 rmsd_b=rr(dp[pep_t] - xb[pep_t]),
                                 ratio=float(rt), cos=float(co)))
            q = rows[-1]
            print(f"[ladder {phase}] sigma={sg_:6.2f} disp_err={q['disp_err']:.3f} "
                  f"(zero={float(torch.sqrt(((xb[pep_t]-xa[pep_t])**2).sum()/int(pep.sum()))):.3f}) "
                  f"rmsdA={q['rmsd_a']:.3f} rmsdB={q['rmsd_b']:.3f} "
                  f"ratio={q['ratio']:.3f} cos={q['cos']:+.3f}", flush=True)
        return rows

    ladder_rows = ladder_eval("start", LADDER[:2] if a.selftest else LADDER)

    log = []
    # The zeroshot arm MEASURES but does not STEP. Logging nothing would make it unable to
    # supply the null value the report is required to print beside every trained arm, which
    # is the whole reason the arm exists. It runs --zeroshot-reps forward passes at different
    # noise draws so the null carries a spread rather than a single number.
    # TWO steps in a selftest, not one. A one-step selftest ran exactly one forward through
    # each feats dict and so could not see that the patched forward left feats["coords"]
    # reshaped: every FIRST call worked and the second died reshaping 9408 elements into
    # [3136, 3, 3]. The gate passed a build that could not have reached step 1.
    n_steps = 2 if a.selftest else (a.zeroshot_reps if a.arm == "zeroshot" else a.steps)
    take_step = not (a.arm == "zeroshot")
    for step in range(n_steps):
        t0 = time.time()
        # A fresh coupling per step, so each step is a different noise draw. The two MEMBERS
        # still share that draw; it is across steps that it must vary, or 20 zeroshot reps
        # would be 20 identical copies and the "spread" would be zero by construction.
        # salt varies the noise draw across steps; the two MEMBERS of this step still share
        # it. Clearing the cache alone would NOT give a new draw (tests S5-S7).
        coup = PT.Coupling(sigma=step_sigma(step), salt=a.seed * 1000003 + step)
        torch.manual_seed(a.seed * 1000003 + step)
        # AUGMENTATION IS OFF, and that is a deliberate divergence from the config, which
        # sets coordinate_augmentation: true. Upstream applies a fresh random rotation and
        # translation inside every forward; two calls would then put the two members in two
        # different frames, and a rigid difference between frames is indistinguishable from
        # a large conformational one (trap 2). The alternative -- one shared augmentation per
        # step -- is supported by Coupling and is the right choice for a longer run, since
        # augmentation is also a regulariser. For a CAPACITY test, off is the honest setting:
        # the question is whether the loss can fit this family at all, so removing a
        # regulariser biases toward the optimistic answer, and an optimistic answer that still
        # fails is a stronger negative result.
        coup.augmentation = None

        for tag, feats in (("NP", fa), ("P", fb)):
            with PT.coupled(AtomDiffusion, coup, tag, keys_fn_for(IDENT[tag])):
                model(feats=feats, recycling_steps=0, multiplicity_diffusion_train=1,
                      diffusion_samples=1)
        coup.assert_both_members_ran()

        # BOTH predictions are superposed on crystal A's groove, by their OWN groove atoms.
        # This is what the scorers do (score_phosbench.py: kabsch(pred[G], ref)), and doing it
        # to one member only -- as a first version of this loop did, aligning P and leaving
        # NP raw -- makes the differential partly a frame difference between the two members'
        # predictions rather than a conformational one. The rotation is computed from
        # detached coordinates so it enters as a constant: the gradient flows through the
        # coordinates being rotated, not through the rotation itself.
        raw_np = coup.calls[0][1]["denoised_atom_coords"][0][idx_a]
        raw_p = coup.calls[1][1]["denoised_atom_coords"][0][idx_b]
        d_np = DL._apply_fit(raw_np[t_rec].detach(), xa[t_rec], raw_np)
        d_p = DL._apply_fit(raw_p[t_rec].detach(), xa[t_rec], raw_p)

        # BOLTZ'S OWN STRUCTURE LOSS, not a hand-rolled MSE. The `ordinary` arm is the one
        # that can kill this whole idea, so it has to be a FAIR representative of ordinary
        # fine-tuning: upstream's loss carries per-atom-type weighting, a resolved-atom mask
        # and a smooth-lDDT term that a plain mean-squared error does not, and beating a
        # weaker loss than the real one would prove nothing. compute_loss reads exactly the
        # keys the coupling already produces.
        l_struct = sum(
            model.structure_module.compute_loss(feats, coup.calls[i][1], multiplicity=1)["loss"]
            for i, feats in ((0, fa), (1, fb)))
        l_struct_simple = ((d_np - xa) ** 2).mean() + ((d_p - xb) ** 2).mean()
        sg = coup.sigma
        l_diff = DL.differential_loss(d_p, d_np, xb, xa, sigma_p=sg, sigma_np=sg, weights=w)
        if a.arm == "sham":
            # SPECIFICITY CONTROL. The target differential is PERMUTED across peptide atoms:
            # same set of displacement vectors, same magnitudes, assigned to the wrong atoms.
            # If `diff` and `sham` improve the ratio equally, the gain is from spending
            # gradient steps on these coordinates rather than from the paired supervision --
            # the failure mode the sham control caught for parent typing.
            #
            # Chosen over "swap in an unrelated partner record" for two reasons: an unrelated
            # record has a different shared-atom set, so the loss would not be comparable
            # term for term; and every unrelated record available post-cutoff is one of the
            # five held-out pairs, which must not receive gradients at all.
            # LIMITATION, stated: a permutation preserves the magnitude distribution but not
            # the spatial smoothness of a real displacement field, so it is a harder target
            # than a real wrong answer, not an easier one.
            perm = torch.randperm(int(pep.sum()), generator=torch.Generator().manual_seed(
                a.seed + step), device="cpu").to(dev)
            xb_sham = xb.clone()
            xb_sham[pep_t] = xa[pep_t] + (xb[pep_t] - xa[pep_t])[perm]
            loss = l_struct + a.diff_scale * DL.differential_loss(
                d_p, d_np, xb_sham, xa, sigma_p=sg, sigma_np=sg, weights=w)
        elif use_diff:
            # structure loss is ALWAYS present: a differential-only objective is free to
            # wreck both structures as long as their difference is right, and a run that
            # does that answers a question nobody asked.
            loss = l_struct + a.diff_scale * l_diff
        else:
            loss = l_struct

        if take_step:
            opt.zero_grad(set_to_none=True)
            loss.backward()
            # MEASURE the conditioning's own gradient, separately from the total. The total
            # |g| is dominated by the trunk and the structure module, and in job 3679328 it
            # was identical to 2dp between `ft` and `mask` at every step -- which cannot
            # distinguish "the conditioning receives no gradient" from "it receives a
            # gradient too small to shift a 2dp total". Those have different remedies:
            # the first is a broken path, the second is a learning rate. So report it.
            # The differential term's own gradient norm, isolated: needed to SET
            # --diff-scale from a measurement rather than by solving |g_total| algebraically,
            # which fails because g_struct and g_diff are vectors and their norms do not add.
            if a.diff_scale != 1.0 and step % 10 == 0:
                # l_diff is the TRUE-target differential, computed at line 575 for every arm.
                # On the `sham` arm the loss actually uses the PERMUTED target, so this value
                # is a reference reading and NOT the term being optimised -- reading it as
                # such would make a scaled sham look like a tiny-gradient arm. The optimised
                # magnitude is `loss - l_struct`, which is printed on the [step] line.
                print(f"[scale] step {step:4d} diff_scale={a.diff_scale:g} "
                      f"l_struct={float(l_struct):.4f} l_diff_TRUEtarget={float(l_diff):.4f} "
                      f"(arm={a.arm}; optimised term = loss - l_struct)",
                      flush=True)
            cg = None
            if cond_params:
                gs = [p_.grad for p_ in cond_params if p_.grad is not None]
                cg = float(torch.sqrt(sum((g_ ** 2).sum() for g_ in gs))) if gs else 0.0
            gn = torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0)
            opt.step()
            if cond_params and (step % 10 == 0 or step == n_steps - 1):
                wn = float(torch.sqrt(sum((p_ ** 2).sum() for p_ in cond_params)))
                print(f"[cond ] step {step:4d} |grad|={cg:.3e} |W|={wn:.3e} "
                      f"({'NO GRADIENT REACHES IT' if cg == 0.0 else 'gradient flows'})",
                      flush=True)
        else:
            gn = torch.tensor(float("nan"))

        # ---- ENDPOINTS -------------------------------------------------------------
        # PRIMARY: full-vector displacement error and per-state RMSD.
        # SECONDARY: the differential ratio.
        # The ratio is a ONE-AXIS summary, and a large ratio in the WRONG DIRECTION is worse
        # than no motion at all -- which is exactly how the guidance track produced 8-18%
        # "recovery" on 7ciq/7cir while its full-vector error was WORSE than predicting zero
        # motion (RESULT_displacement_vector_error.md). So the quantity that exposed that
        # failure is the one that decides this test, and the zero-motion baseline is printed
        # on every row rather than being something to look up afterwards.
        rms = lambda v: float(torch.sqrt((v ** 2).sum() / v.shape[0]))
        d_pred = d_p[pep_t] - d_np[pep_t]
        d_true = xb[pep_t] - xa[pep_t]
        disp_err = rms(d_pred - d_true)          # PRIMARY 1
        zero_motion = rms(d_true)                # the baseline it must beat
        rmsd_a = rms(d_np[pep_t] - xa[pep_t])    # PRIMARY 2a: unmodified state
        rmsd_b = rms(d_p[pep_t] - xb[pep_t])     # PRIMARY 2b: phosphorylated state
        _, _, ratio, cos = DL.differential_ratio(d_p[pep_t], d_np[pep_t], xb[pep_t], xa[pep_t])
        row = dict(step=step, sigma=round(coup.sigma, 4), loss=float(loss),
                   l_struct=float(l_struct), l_struct_mse=float(l_struct_simple),
                   l_diff=float(l_diff),
                   disp_err=disp_err, zero_motion=zero_motion,
                   beats_zero=bool(disp_err < zero_motion),
                   rmsd_a=rmsd_a, rmsd_b=rmsd_b,
                   ratio=float(ratio), cos=float(cos),
                   grad_norm=float(gn), secs=round(time.time() - t0, 1))
        log.append(row)
        if step % 10 == 0 or step == n_steps - 1 or a.selftest:
            print(f"[step {step:4d}] sig={row['sigma']:6.3f} loss={row['loss']:.4f} | "
                  f"PRIMARY disp_err={disp_err:.3f} (zero={zero_motion:.3f} "
                  f"{'BEATS' if row['beats_zero'] else 'WORSE'}) "
                  f"rmsdA={rmsd_a:.3f} rmsdB={rmsd_b:.3f} | "
                  f"ratio={row['ratio']:.3f} cos={row['cos']:+.3f} "
                  f"|g|={'n/a' if math.isnan(row['grad_norm']) else format(row['grad_norm'], '.2f')}"
                  f" {row['secs']}s", flush=True)

    ladder_rows += ladder_eval("end", LADDER[:2] if a.selftest else LADDER)

    with open(os.path.join(a.out, "trainlog.json"), "w") as fh:
        json.dump(dict(arm=a.arm, pair=[ra, rb], steps=n_steps, lr=a.lr, sigma=a.sigma,
                       seed=a.seed, sigma_mode=str(a.sigma), log=log,
                       ladder=ladder_rows, ladder_sigmas=list(LADDER),
                       ladder_salt=LADDER_SALT,
                       endpoint_note=("CROSS-ARM COMPARISONS USE `ladder`, NOT `log`. The "
                                      "per-step rows in `log` are measured at that step's "
                                      "randomly drawn sigma and are a training trace only.")),
                  fh, indent=1)

    if a.selftest:
        print("[selftest] one step completed; gates ran; nothing saved. "
              "The ratio above is a NOISY proxy computed from a single denoised step at "
              "that step's noise level, NOT the sampled-ensemble ratio the plan reports "
              "as the primary endpoint. Full evaluation goes through the normal sampling "
              "pipeline.", flush=True)
        return 0
    if n_steps:
        # Save a FULL Lightning checkpoint, not a bare state_dict: the eval path loads with
        # `type(m).load_from_checkpoint(..., **hparams)` and needs the checkpoint's own
        # structure. Start from the pretrained file and swap the weights, so hyper_parameters
        # and everything else carry over and the arm can be evaluated with
        # EVAL_CKPTS="<arm>:<path>" through exactly the pipeline that produced the baselines.
        base = torch.load(a.ckpt, map_location="cpu", weights_only=False)
        # A configured argument must be checked against the result. The conditioning arms
        # were reported as testing a pathway that had never left zero; a "frozen" arm whose
        # frozen weights moved would be the same class of error, so verify rather than trust.
        if frozen_snapshot:
            moved = [k for k, v in frozen_snapshot.items()
                     if not torch.equal(v, dict(model.named_parameters())[k].detach())]
            if moved:
                sys.exit(f"!! --freeze did not hold: {len(moved)} frozen tensors changed, "
                         f"e.g. {moved[:3]}. Refusing to write a checkpoint labelled frozen.")
            print(f"[freeze] verified: all {len(frozen_snapshot)} frozen tensors unchanged",
                  flush=True)
        base["state_dict"] = {k: v.cpu() for k, v in model.state_dict().items()}
        base["mhc1_capacity_test"] = dict(arm=a.arm, pair=[ra, rb], steps=n_steps,
                                          lr=a.lr, seed=a.seed, config=a.config)
        torch.save(base, os.path.join(a.out, "final.ckpt"))
        print(f"[done] wrote {a.out}/final.ckpt", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
