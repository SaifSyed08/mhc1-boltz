"""Causal activation patching across Boltz-1's trunk-to-diffusion boundary.

THE BOUNDARY, READ OFF THE CODE RATHER THAN THE LITERATURE. In
boltz-src/src/boltz/model/model.py the trunk ends at

    line 320:  s, z = pairformer_module(s, z, mask=mask, pair_mask=pair_mask)

and the diffusion module is entered at

    line 344:  self.structure_module.sample(
                   s_trunk=s, z_trunk=z, s_inputs=s_inputs, feats=feats,
                   relative_position_encoding=relative_position_encoding,
                   atom_mask=feats["atom_pad_mask"], ...)

so the boundary is WIDER than the published account of it:

    s_inputs   input_embedder output -- BYPASSES the Pairformer entirely
    s_trunk    the Pairformer's single representation
    z_trunk    the Pairformer's pair representation
    rel_pos    relative_position_encoding, a pure function of token positions
    feats      THE WHOLE FEATURE DICT, atom-level reference features included

The published probing/steering work edits s_trunk only and lists z steering and
trunk-to-diffusion patching as future work. Two of the others matter here:

  * s_inputs is a third representational route, and the one a per-residue chemical change
    would travel most directly, because the input embedder is where atom features enter.
  * feats is not a representation at all -- it hands the diffusion module ref_element,
    ref_atom_name_chars, ref_pos and the rest DIRECTLY. The diffusion module therefore has
    its own, independent view of the phosphate atoms; it does not have to learn about them
    through the trunk.

WHAT THAT MEANS FOR THE INFERENCE THIS SCRIPT CAN SUPPORT. The patched run keeps A's feats,
and A has no phosphate atoms to describe. So:

  * if patching s_inputs / s_trunk / z_trunk recovers the differential, the TRUNK route is
    SUFFICIENT -- a positive result is clean.
  * if it does not, the result is NOT "the information is in the diffusion module". It is
    "the trunk route alone is not sufficient", and the atom-feature route remains untested,
    because A's feats cannot be given phosphate atoms without changing the atom set and
    thereby the whole comparison. A null here must be reported with that limit attached.

rel_pos is deliberately NOT patched: it encodes token positions, and A and B do not have the
same token count, so importing B's version imports B's token layout rather than any chemical
information. That is a different experiment and is not confounded into this one.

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

# The three REPRESENTATIONAL tensors this script may patch.
BOUNDARY_KEYS = ("s_inputs", "s_trunk", "z_trunk")
# Also crossing, and deliberately left alone; asserted present so that a Boltz revision
# which stops passing them cannot silently change what "the boundary" means.
BOUNDARY_ALSO = ("relative_position_encoding", "feats")


class _StopAfterCapture(Exception):
    """Raised to abort the forward pass once the boundary tensors are in hand."""


class Boundary:
    """Intercepts structure_module.sample to capture and/or rewrite the boundary tensors."""

    def __init__(self, module):
        self.module = module
        self._real = module.sample
        self.captured = None
        self.captured_full = None
        self.patch_fn = None
        self.capture_only = False
        self.ct_owner = None

    def __enter__(self):
        def wrapper(*args, **kw):
            missing = [k for k in BOUNDARY_KEYS + BOUNDARY_ALSO if k not in kw]
            if missing:
                raise RuntimeError(
                    f"structure_module.sample was called without {missing}; the boundary "
                    f"is not what this script assumes. Re-read model.py around the "
                    f"structure_module.sample call before trusting any patch.")
            if args:
                raise RuntimeError(
                    f"structure_module.sample received {len(args)} POSITIONAL argument(s); "
                    f"this script replays it by keyword and would silently drop them.")
            self.captured = {k: kw[k].detach().clone() for k in BOUNDARY_KEYS}
            # The full call, kept so each patch condition can be replayed by calling
            # sample() directly instead of re-running the trunk. The trunk is identical
            # across every condition on one record, so replaying it would not only waste
            # the expensive half of the model, it would leave open whether the conditions
            # really shared a trunk state. Replaying from one capture makes that exact.
            self.captured_full = dict(kw)
            if self.capture_only:
                raise _StopAfterCapture
            if self.patch_fn is not None:
                kw = self.patch_fn(dict(kw))
            return self._real(**kw)
        self.module.sample = wrapper
        return self

    def replay(self, patch_fn=None, seed=None, multiplicity=None):
        """Call the real sample() on the captured kwargs, optionally patched.

        `_ct` is re-asserted by the caller: model.forward sets structure_module._ct just
        before sample(), so a replay inherits whichever record was captured LAST. That is
        a silent cross-record leak if the capture order ever changes, so replay() refuses
        to run unless the caller has stated which record the context belongs to.
        """
        if self.captured_full is None:
            raise RuntimeError("nothing captured: run capture() first")
        if self.ct_owner is None:
            raise RuntimeError("replay() requires ct_owner to be set to the record whose "
                               "trunk was captured last, so a stale _ct cannot leak")
        kw = dict(self.captured_full)
        if patch_fn is not None:
            kw = patch_fn(kw)
        if multiplicity is not None:
            # WITHOUT THIS, --samples IS A DEAD ARGUMENT. replay() reuses the kwargs the
            # real forward() built, and model(feats) called outside the validation loop
            # uses diffusion_samples=1, so job 3682090 printed "12 conditions x 10 samples"
            # and wrote ONE sample per condition, leaving every bootstrap CI degenerate.
            kw["multiplicity"] = int(multiplicity)
        if seed is not None:
            torch.manual_seed(seed)
        with torch.no_grad():
            out = self._real(**kw)
        if multiplicity is not None:
            got = out["sample_atom_coords"].shape[0]
            if got != int(multiplicity):
                raise RuntimeError(
                    f"asked for {multiplicity} samples and got {got}: the sample count is "
                    f"not controlled by `multiplicity` in this Boltz revision, and every "
                    f"interval computed from it would be wrong.")
        return out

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


def make_patch(donor, pairs, positions, tensors, scale=1.0, mode="real", rng=None,
               z_block="diag", cross_positions=None):
    """Build a patch function.

    donor     : captured boundary tensors from state B
    pairs     : [(i_a, i_b)] one-to-one token correspondence
    positions : the subset of i_a to overwrite
    tensors   : which of BOUNDARY_KEYS to touch
    mode      : 'real'   -> write B's value at the corresponding token
                'random' -> write a random direction of the SAME per-token norm as the
                            real difference, so magnitude is held fixed and only the
                            direction is destroyed
    z_block   : for z_trunk only.
                'diag'  -> the peptide x peptide block alone: how the patched tokens
                           relate to EACH OTHER.
                'cross' -> the peptide x MHC and MHC x peptide blocks alone, leaving the
                           peptide's internal pair map untouched: how the patched tokens
                           relate to the GROOVE.
                'both'  -> diag and cross together.
                The split matters because these are two different hypotheses about how the
                phosphate reaches the coordinates. A phosphate that reorganises the peptide
                internally and one that changes how the peptide reads the groove are not the
                same mechanism, and the diagonal-only patch used so far could not tell them
                apart -- it silently tested the first and left the second untested.
    cross_positions : i_a indices forming the OTHER side of the cross block (the MHC
                tokens). Required when z_block touches 'cross'.
    """
    a2b = dict(pairs)
    pos = sorted(set(positions))
    missing = [p for p in pos if p not in a2b]
    if missing:
        raise ValueError(f"positions without a 1:1 partner: {missing[:8]}. The phosphosite "
                         f"has no partner by construction; pool it explicitly or drop it.")
    idx_a = torch.tensor(pos, dtype=torch.long)
    idx_b = torch.tensor([a2b[p] for p in pos], dtype=torch.long)

    if z_block not in ("diag", "cross", "both"):
        raise ValueError(f"z_block must be diag, cross or both, not {z_block!r}")
    idx_c = idx_d = torch.tensor([], dtype=torch.long)
    if z_block in ("cross", "both"):
        if "z_trunk" not in tensors:
            raise ValueError(f"z_block={z_block} only affects z_trunk, which is not in "
                             f"{tensors}; refusing a run whose label would claim a "
                             f"cross-block patch that never happened.")
        if not cross_positions:
            raise ValueError("z_block touches 'cross' but cross_positions is empty")
        cpos = sorted(set(cross_positions) - set(pos))
        cmiss = [c for c in cpos if c not in a2b]
        if cmiss:
            raise ValueError(f"cross positions without a 1:1 partner: {cmiss[:8]}")
        idx_c = torch.tensor(cpos, dtype=torch.long)
        idx_d = torch.tensor([a2b[c] for c in cpos], dtype=torch.long)

    bad = [t for t in tensors if t not in BOUNDARY_KEYS]
    if bad:
        raise ValueError(f"not patchable: {bad}. Patchable tensors are {BOUNDARY_KEYS}; "
                         f"relative_position_encoding and feats cross the boundary too but "
                         f"are deliberately left alone (see the module docstring).")

    def fn(kw):
        for key in tensors:
            cur = kw[key]
            src = donor[key]
            if key == "z_trunk":
                new = cur.clone()
                ia, ib = idx_a.to(cur.device), idx_b.to(cur.device)
                if z_block in ("diag", "both"):
                    # peptide x peptide: how the patched tokens relate to each other.
                    blk = src.index_select(1, ib).index_select(2, ib)
                    if mode == "random":
                        blk = _matched_random(
                            cur.index_select(1, ia).index_select(2, ia), blk, rng)
                    tmp = new.index_select(1, ia)
                    tmp.index_copy_(2, ia, blk)
                    new.index_copy_(1, ia, tmp)
                if z_block in ("cross", "both"):
                    # peptide x MHC and MHC x peptide: how the patched tokens relate to the
                    # groove. Patched symmetrically, because z is used as a pair map in both
                    # orientations and writing only one side would be a different edit from
                    # the one being described.
                    jc = idx_c.to(cur.device)
                    jd = idx_d.to(cur.device)
                    rows = src.index_select(1, ib).index_select(2, jd)
                    cols = src.index_select(1, jd).index_select(2, ib)
                    if mode == "random":
                        rows = _matched_random(
                            cur.index_select(1, ia).index_select(2, jc), rows, rng)
                        cols = _matched_random(
                            cur.index_select(1, jc).index_select(2, ia), cols, rng)
                    tmp = new.index_select(1, ia)
                    tmp.index_copy_(2, jc, rows)
                    new.index_copy_(1, ia, tmp)
                    tmp2 = new.index_select(1, jc)
                    tmp2.index_copy_(2, ia, cols)
                    new.index_copy_(1, jc, tmp2)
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
    ap.add_argument("--subsets", type=int, default=0,
                    help="random residue subsets of each dose size, in addition to the "
                         "ordered first-n selection. Without this, dose and residue "
                         "IDENTITY are confounded: 'n4' has always meant the FIRST four "
                         "peptide tokens, so a dose-response curve could equally be a map "
                         "of which residues happen to matter.")
    ap.add_argument("--z-block", default="diag", choices=("diag", "cross", "both"),
                    help="for z_trunk: peptide x peptide (diag), peptide x MHC (cross), or "
                         "both. Every z_trunk result so far is diag-only.")
    ap.add_argument("--samples", type=int, default=10)
    ap.add_argument("--n-random", type=int, default=1,
                    help="independent matched-norm random directions per dose; 1 cannot "
                         "separate a real direction from draw variance")
    ap.add_argument("--seed", type=int, default=20261215)
    ap.add_argument("--out", default="runs/eval_val99",
                    help="root under which patch_<condition>/structures/<rec>/coords.npz go")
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

    # Independent confound audit, 2026-12-27 (reports/LEDGER_every_direction.md,
    # phase-2 section): BOUNDARY_KEYS never includes pocket_feature, but it is a
    # real, coordinate-derived channel (featurizer.py process_token_features,
    # built from true atom coords with probability
    # val_binder_pocket_conditioned_prop=0.3 in this eval config) that reaches the
    # trunk through a different path. The audit verified pocket_feature is
    # all-UNSPECIFIED (class 0) for 4nny/4nnx/3fqt/3fqu's existing ct_feats, so the
    # original sufficiency result is clean -- but nothing enforced that, and a
    # freshly-built ct_feats for a NEW pair (7ciq/7cir) could draw it live by
    # chance. Assert it explicitly rather than re-trust the same luck silently.
    for _name, _f in ((x, fa), (y, fb)):
        if "pocket_feature" in _f:
            _cls = _f["pocket_feature"].argmax(-1)
            _live = int((_cls != 0).sum())
            if _live:
                sys.exit(
                    f"!! {_name}: pocket_feature has {_live} token(s) NOT class 0 "
                    "(UNSPECIFIED) -- this record's ct_feats carries a live, "
                    "coordinate-derived pocket conditioning signal outside "
                    "BOUNDARY_KEYS. Rebuild ct_feats with "
                    "binder_pocket_conditioned_prop=0 before trusting any "
                    "trunk-patching recovery number on this pair."
                )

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
        pos = [p for p in pep_a if p in a2b]
        ia = torch.tensor(pos, device=dev)
        ib = torch.tensor([a2b[p] for p in pos], device=dev)
        for k in BOUNDARY_KEYS:
            if k == "z_trunk":
                hb = host[k].index_select(1, ia).index_select(2, ia).float()
                db = donor[k].index_select(1, ib).index_select(2, ib).float()
            else:
                hb = host[k].index_select(1, ia).float()
                db = donor[k].index_select(1, ib).float()
            rel = float((db - hb).norm() / hb.norm().clamp_min(1e-12))
            note = ("   <-- EXACTLY INERT at corresponding positions" if rel < 1e-6 else "")
            print(f"   {k:10s} relative L2 = {rel:.4e}{note}")
        print("   (positions are the peptide tokens WITH a 1:1 partner -- every peptide\n"
              "    residue EXCEPT the phosphosite, which has none by construction.)")

        # THE GROOVE CONTROL HAS TO BE A CONTROL, NOT A SECOND IDENTITY PATCH. The phospho
        # signal decays with distance, so if the donor delta at the groove positions is
        # ~0 then patching them is close to the identity and "the groove does nothing" is
        # trivially true -- the same trap as s_inputs, which is exactly zero. Reported so
        # the control can be judged rather than assumed.
        gsel0 = [g for g in groove_positions(fa, len(pep_a)) if g in a2b]
        if gsel0:
            iga = torch.tensor(gsel0, device=dev)
            igb = torch.tensor([a2b[g] for g in gsel0], device=dev)
            print(f"[donor delta at the groove control] over {len(gsel0)} positions:")
            for k in BOUNDARY_KEYS:
                if k == "z_trunk":
                    hb = host[k].index_select(1, iga).index_select(2, iga).float()
                    db = donor[k].index_select(1, igb).index_select(2, igb).float()
                else:
                    hb = host[k].index_select(1, iga).float()
                    db = donor[k].index_select(1, igb).float()
                rel = float((db - hb).norm() / hb.norm().clamp_min(1e-12))
                note = ("   <-- near-identity: a null here is trivial, not a control"
                        if rel < 1e-3 else "")
                print(f"   {k:10s} relative L2 = {rel:.4e}{note}")

        if a.shapes_only:
            print("\n[shapes-only] stopping before diffusion, as asked.")
            return

        # The host trunk state must be A's: replay() reuses whatever was captured last,
        # and `_ct` is set by forward() just before sample(). A was captured last above.
        B.ct_owner = x

        pep = [p_ for p_ in pep_a if p_ in a2b]
        doses = []
        for tok in a.dose.split(","):
            tok = tok.strip()
            if not tok:
                continue
            doses.append(len(pep) if tok == "all" else int(tok))
        tensor_sets = ([[t] for t in BOUNDARY_KEYS] if a.tensors == "each"
                       else [a.tensors.split(",")])

        rng = torch.Generator(device=dev); rng.manual_seed(a.seed + 7)
        # `rng` above is a torch.Generator and is consumed ONLY by _matched_random's
        # torch.randn(generator=rng). The residue-subset draw below needs numpy and
        # must not share it: a torch.Generator has no .choice (this raised
        # AttributeError and killed job 3683636 AFTER its measurement had printed),
        # and sharing one stream would make the random-direction draws depend on
        # whether --subsets was passed.
        srng = np.random.default_rng(a.seed + 11)
        root = os.path.join(a.out, "")
        conditions = []

        # BASELINE first: no patch at all. Every effect below is measured against this,
        # and it shares the trunk capture and the noise stream with every patched arm.
        conditions.append(("baseline", None))
        # The MHC side of the cross block: every non-peptide token with a 1:1 partner.
        mhc_all = [i for i, _ in pairs if i not in set(pep)]
        zb = a.z_block
        mk = lambda sel, mode="real", rng_=None: make_patch(
            donor, pairs, sel, ts, mode=mode, rng=rng_,
            z_block=zb if "z_trunk" in ts else "diag",
            cross_positions=mhc_all)

        for ts in tensor_sets:
            label_t = "+".join(ts)
            for nd in doses:
                sel = pep[:nd]
                conditions.append((f"real_{label_t}_n{nd}", mk(sel)))
                # RANDOM RESIDUE SUBSETS of the same size. 'real_..._n4' is the first four
                # peptide tokens and nothing else; if those four happen to be the ones that
                # matter, the dose curve is really a residue map. Drawing subsets of the
                # same size separates "how many" from "which".
                if a.subsets and 0 < nd < len(pep):
                    for j in range(a.subsets):
                        ssel = sorted(srng.choice(len(pep), size=nd, replace=False).tolist())
                        ssel = [pep[i] for i in ssel]
                        conditions.append((f"sub{j}_{label_t}_n{nd}", mk(ssel)))
                # SEVERAL random draws per dose, not one. With a single draw, "the real
                # direction is special" cannot be told apart from draw-to-draw variance --
                # and at n4 one draw gave cos +0.738 while at n8 another gave -0.572, which
                # is exactly that variance masquerading as a result. The published steering
                # work nulls against 19 directions for the same reason.
                for j in range(a.n_random):
                    conditions.append((f"rand{j}_{label_t}_n{nd}",
                                       mk(sel, mode="random", rng_=rng)))
            gsel = groove_positions(fa, len(pep))
            gsel = [g for g in gsel if g in a2b][:len(pep)]
            conditions.append((f"groove_{label_t}_n{len(gsel)}", mk(gsel)))

        print(f"\n[plan] {len(conditions)} conditions x {a.samples} samples, "
              f"replayed from ONE trunk capture on {x}")
        for name, fn in conditions:
            torch.manual_seed(a.seed)
            out = B.replay(patch_fn=fn, seed=a.seed, multiplicity=a.samples)
            coords = out["sample_atom_coords"]
            pad = FA["atom_pad_mask"][0].bool()
            preds = [coords[k][pad].float().cpu().numpy() for k in range(coords.shape[0])]
            true = FA["coords"][0, 0][pad].float().cpu().numpy()
            resolved = FA["atom_resolved_mask"][0][pad].bool().cpu().numpy()
            d = os.path.join(root, f"patch_{name}", "structures", x)
            os.makedirs(d, exist_ok=True)
            np.savez_compressed(os.path.join(d, "coords.npz"), true=true,
                                resolved=resolved, pred=np.stack(preds),
                                record_id=np.array(x))
            print(f"   {name:34s} {len(preds)} samples -> {d}")

        print(f"\n[done] dumps written under {root}patch_*/structures/{x}/coords.npz, in the "
              f"same layout score_phosbench.Rec reads, so scoring reuses the validated "
              f"frame logic rather than reimplementing it.")


if __name__ == "__main__":
    main()
