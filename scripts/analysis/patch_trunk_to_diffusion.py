"""Causal activation patching across Boltz-1's trunk-to-diffusion boundary.

THE BOUNDARY, READ OFF THE CODE RATHER THAN THE LITERATURE. In
boltz-src/src/boltz/model/model.py the trunk ends at

    line 320:  s, z = pairformer_module(s, z, mask=mask, pair_mask=pair_mask)

and the diffusion module is entered at

    line 344:  self.structure_module.sample(s_inputs=s_inputs, s_trunk=s, z_trunk=z, feats=...)

so THREE tensors cross, not two:

    s_inputs  input_embedder output -- BYPASSES the Pairformer entirely
    s_trunk   the Pairformer's single representation
    z_trunk   the Pairformer's pair representation

The published probing/steering work on this boundary edits s_trunk only and states that
z steering and trunk-to-diffusion patching are future work. s_inputs is a third route and
is the one a per-residue chemical change would most directly travel, because the input
embedder is where atom-level features enter. Separating the three is the point of this
script.

WHAT IS PATCHED, AND WHY IT IS A CAUSAL TEST. Record A is the unmodified state, record B
the phosphorylated one. We run B, capture the three boundary tensors, then run A with
selected token positions of selected tensors replaced by B's values, and let the diffusion
module run unchanged. If the A prediction then moves toward B's crystal conformation, the
patched tensor and positions CARRY the phosphorylation information that changes structure.
Everything downstream of the patch is the model's own computation, which is what makes the
effect causal rather than correlational.

CORRESPONDENCE. A and B do not have the same tokens: phosphorylation ATOM-TOKENISES the
modified residue, so 4nny has 382 tokens and 4nnx 391, with the SER token at chain#2
residue 3 becoming ten SEP atom tokens. 381 tokens correspond one-to-one; the phosphosite
does not. token_correspondence.py supplies the map and refuses to invent a pooling rule for
the unmatched token, so this script patches only 1:1 positions unless --site-pool is passed,
and then says which rule it used.

NOISE. Baseline and patched runs are on the SAME record with the SAME atom set, so a shared
seed already gives them bit-identical noise; BOLTZ_KEYED_NOISE=1 is still required so that
the capture run on B and any cross-state comparison are keyed on atom identity. The patched
and baseline predictions therefore differ ONLY by the patch.

CONTROLS, all mandatory and all reported:
  random    a matched-norm random direction in place of the real difference. Without it, any
            effect is indistinguishable from the effect of perturbing the tensor at all.
  groove    the same number of positions patched on the MHC groove instead of the peptide.
            Localises the effect to the peptide rather than to patch count.
  floor     the control patch's own damage. The literature reports that inside the diffusion
            module a control edit ALONE moved structures 7.9-10.8 A, so an effect smaller
            than the control's damage is not an effect.
  dose      1, 2, 4, 8, all peptide positions: a real pathway should respond monotonically.
"""
import os, sys, argparse, math
import numpy as np
import torch

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")

BOUNDARY_KEYS = ("s_inputs", "s_trunk", "z_trunk")


class _StopAfterCapture(Exception):
    """Raised to abort the forward pass once the boundary tensors are in hand."""


class Boundary:
    """Intercepts structure_module.sample to capture and/or rewrite the boundary tensors."""

    def __init__(self, module):
        self.module = module
        self._real = module.sample
        self.captured = None
        self.patch_fn = None
        self.capture_only = False

    def __enter__(self):
        def wrapper(*args, **kw):
            missing = [k for k in BOUNDARY_KEYS if k not in kw]
            if missing:
                raise RuntimeError(
                    f"structure_module.sample was called without {missing}; the boundary "
                    f"is not what this script assumes. Re-read model.py around the "
                    f"structure_module.sample call before trusting any patch.")
            self.captured = {k: kw[k].detach().clone() for k in BOUNDARY_KEYS}
            if self.capture_only:
                raise _StopAfterCapture
            if self.patch_fn is not None:
                kw = self.patch_fn(dict(kw))
            return self._real(*args, **kw)
        self.module.sample = wrapper
        return self

    def __exit__(self, *exc):
        self.module.sample = self._real
        return False


def capture(model, feats, boundary):
    """Run the trunk only, and return the three boundary tensors."""
    boundary.capture_only = True
    boundary.patch_fn = None
    try:
        with torch.no_grad():
            model(feats)
    except _StopAfterCapture:
        pass
    finally:
        boundary.capture_only = False
    if boundary.captured is None:
        raise RuntimeError("structure_module.sample was never reached: nothing captured")
    return boundary.captured


def make_patch(donor, pairs, positions, tensors, scale=1.0, mode="real", rng=None):
    """Build a patch function.

    donor     : captured boundary tensors from state B
    pairs     : [(i_a, i_b)] one-to-one token correspondence
    positions : the subset of i_a to overwrite
    tensors   : which of BOUNDARY_KEYS to touch
    mode      : 'real'   -> write B's value at the corresponding token
                'random' -> write a random direction of the SAME per-token norm as the
                            real difference, so magnitude is held fixed and only the
                            direction is destroyed
    """
    a2b = dict(pairs)
    pos = sorted(set(positions))
    missing = [p for p in pos if p not in a2b]
    if missing:
        raise ValueError(f"positions without a 1:1 partner: {missing[:8]}. The phosphosite "
                         f"has no partner by construction; pool it explicitly or drop it.")
    idx_a = torch.tensor(pos, dtype=torch.long)
    idx_b = torch.tensor([a2b[p] for p in pos], dtype=torch.long)

    def fn(kw):
        for key in tensors:
            if key not in tensors:
                continue
            cur = kw[key]
            src = donor[key]
            if key == "z_trunk":
                # pair tensor: patch the full rows AND columns of the chosen tokens, so the
                # patched token's relationship to every other token comes from the donor.
                new = cur.clone()
                ia, ib = idx_a.to(cur.device), idx_b.to(cur.device)
                blk = src.index_select(1, ib).index_select(2, ib)
                if mode == "random":
                    blk = _matched_random(cur.index_select(1, ia).index_select(2, ia), blk, rng)
                # rows/cols against the UNPATCHED remainder are left alone: patching them
                # would import the donor's whole pair map and stop being a local test.
                tmp = new.index_select(1, ia)
                tmp.index_copy_(2, ia, blk)
                new.index_copy_(1, ia, tmp)
                kw[key] = new
            else:
                new = cur.clone()
                ia, ib = idx_a.to(cur.device), idx_b.to(cur.device)
                blk = src.index_select(1, ib)
                if mode == "random":
                    blk = _matched_random(cur.index_select(1, ia), blk, rng)
                if scale != 1.0:
                    base = cur.index_select(1, ia)
                    blk = base + scale * (blk - base)
                new.index_copy_(1, ia, blk)
                kw[key] = new
        return kw
    return fn


def _matched_random(base, target, rng):
    """A random tensor whose per-token difference from `base` has the same norm as
    `target - base`. Destroys direction, preserves magnitude."""
    delta = target - base
    g = torch.randn(delta.shape, generator=rng, device=delta.device, dtype=delta.dtype)
    dims = tuple(range(1, delta.dim()))
    n_d = delta.flatten(1).norm(dim=-1).view(-1, *([1] * (delta.dim() - 1)))
    n_g = g.flatten(1).norm(dim=-1).view(-1, *([1] * (delta.dim() - 1))).clamp_min(1e-12)
    return base + g * (n_d / n_g)


def peptide_positions(feats):
    """Token indices of the LAST chain, which is the peptide in every record here."""
    asym = feats["asym_id"][0].tolist()
    last = asym[-1]
    # use the pad mask so padding is never mistaken for peptide
    pad = feats["token_pad_mask"][0].tolist()
    return [i for i, (a, m) in enumerate(zip(asym, pad)) if a == last and m]


def groove_positions(feats, n):
    """The first n tokens of the heavy chain: the control set, same size, wrong place."""
    asym = feats["asym_id"][0].tolist()
    first = asym[0]
    pad = feats["token_pad_mask"][0].tolist()
    g = [i for i, (a, m) in enumerate(zip(asym, pad)) if a == first and m]
    return g[:n]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair", default="4nny:4nnx")
    ap.add_argument("--ckpt", default="data/assets/boltz1_conf.ckpt")
    ap.add_argument("--config", default="configs/mhc1_eval_phosbench_4nn3fq_s50.yaml")
    ap.add_argument("--feats", default=os.environ.get("WORK", "") + "/ct_feats")
    ap.add_argument("--tensors", default="s_inputs,s_trunk,z_trunk",
                    help="comma-separated subset of the boundary tensors to patch, or "
                         "'each' to run one patch per tensor separately")
    ap.add_argument("--dose", default="1,2,4,8,all")
    ap.add_argument("--samples", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261215)
    ap.add_argument("--shapes-only", action="store_true",
                    help="capture the boundary tensors, print shapes and the "
                         "correspondence, and stop before any diffusion")
    a = ap.parse_args()

    if os.environ.get("BOLTZ_KEYED_NOISE") != "1":
        sys.exit("!! BOLTZ_KEYED_NOISE=1 is required: without it the capture run and the "
                 "baseline run do not share a noise stream and the patch is confounded "
                 "with a noise re-draw (0.171 A run-to-run on this project's records).")

    x, y = a.pair.split(":")
    import token_correspondence as TC
    fa = TC.load_feats(x, a.feats)
    fb = TC.load_feats(y, a.feats)
    pairs, ea, eb, atomised = TC.check(fa, fb, x, y)

    dev = "cuda" if torch.cuda.is_available() else "cpu"
    import hydra, omegaconf
    raw = omegaconf.OmegaConf.load(a.config)
    skeleton = hydra.utils.instantiate(raw.model)
    model = type(skeleton).load_from_checkpoint(
        a.ckpt, map_location="cpu", strict=False, **(skeleton.hparams))
    del skeleton
    model.to(dev).eval()

    def to_dev(f):
        return {k: (v.to(dev) if torch.is_tensor(v) else v) for k, v in f.items()}
    FA, FB = to_dev(fa), to_dev(fb)

    with Boundary(model.structure_module) as B:
        donor = capture(model, FB, B)
        print("\n[boundary] tensors crossing trunk -> diffusion, as captured on "
              f"{y}:")
        for k in BOUNDARY_KEYS:
            print(f"   {k:10s} {tuple(donor[k].shape)}  {donor[k].dtype}")
        host = capture(model, FA, B)
        print(f"[boundary] same, on {x}:")
        for k in BOUNDARY_KEYS:
            print(f"   {k:10s} {tuple(host[k].shape)}")

        pep_a = peptide_positions(fa)
        print(f"\n[positions] peptide tokens in {x}: {len(pep_a)} -> {pep_a}")
        print(f"[positions] of those, with a 1:1 partner: "
              f"{len([p for p in pep_a if p in dict(pairs)])}")
        print(f"[positions] groove control of the same size: {groove_positions(fa, len(pep_a))}")

        # How big is the real difference at the peptide, per tensor? If it is ~0 for a
        # tensor, patching it cannot do anything and a null there says nothing -- the
        # same inert-pathway trap that the conditioning arms fell into.
        a2b = dict(pairs)
        print("\n[donor delta at the peptide] relative L2 of (B - A) over patched positions:")
        for k in ("s_inputs", "s_trunk"):
            pos = [p for p in pep_a if p in a2b]
            ia = torch.tensor(pos, device=dev)
            ib = torch.tensor([a2b[p] for p in pos], device=dev)
            hb = host[k].index_select(1, ia).float()
            db = donor[k].index_select(1, ib).float()
            rel = float((db - hb).norm() / hb.norm().clamp_min(1e-12))
            print(f"   {k:10s} relative L2 = {rel:.4e}"
                  + ("   <-- INERT: patching this cannot matter" if rel < 1e-6 else ""))

        if a.shapes_only:
            print("\n[shapes-only] stopping before diffusion, as asked.")
            return

        print("\n!! sampling arms are not implemented in this revision: the boundary and "
              "the correspondence are verified first, on GPU, before any sampling claim.")


if __name__ == "__main__":
    main()
