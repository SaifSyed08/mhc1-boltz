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
import json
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

ALLOWED_PAIRS = {("4nny", "4nnx"), ("3fqt", "3fqu")}
FORBIDDEN = {"7ciq", "7cir", "7dyn", "7rzd", "7rzj", "7s8f", "7s8a", "7s7e", "7s7f"}
ARMS = ("zeroshot", "ordinary", "diff", "both", "sham")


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
    """(N,) string keys 'asym:resi:name' and (N,) int64 hash keys, over PADDED atoms only."""
    pad = feats["atom_pad_mask"].bool()[0].cpu().numpy()
    a2t = feats["atom_to_token"]
    tok = (a2t.argmax(-1) if a2t.dim() == 3 else a2t)[0].cpu().numpy()
    asym = feats["asym_id"][0].cpu().numpy()[tok]
    resi = feats["residue_index"][0].cpu().numpy()[tok]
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
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--sigma", type=float, default=1.0,
                    help="fixed noise level for the paired step; both members share it")
    ap.add_argument("--feats", default=os.environ.get("WORK", "") + "/ct_feats")
    ap.add_argument("--ckpt", default=os.environ.get("WORK", "") + "/boltz_ckpt/boltz1_conf.ckpt")
    ap.add_argument("--out", required=True)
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
    xb = fb["coords"][0, 0][idx_b]
    _, _, ratio0, cos0 = DL.differential_ratio(xb, xa, xb, xa)
    print(f"[setup] crystal differential: |xa-xb| over shared atoms = "
          f"{float(torch.linalg.norm(xb - xa)):.3f} A (ratio {float(ratio0):.3f} by "
          f"construction)", flush=True)

    if a.arm == "zeroshot":
        print("[arm] zeroshot: no training; this arm exists to print the NULL value of "
              "every criterion in the same table as the trained arms.", flush=True)

    # ---- model -------------------------------------------------------------------
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "boltz-src", "src"))
    try:
        from boltz.model.model import Boltz1
        from boltz.model.modules.diffusion import AtomDiffusion
    except Exception as e:
        die(f"cannot import boltz ({type(e).__name__}: {e}); this script runs on LS6 only")
    if not os.path.exists(a.ckpt):
        die(f"no checkpoint at {a.ckpt}")
    model = Boltz1.load_from_checkpoint(a.ckpt, map_location=dev, strict=False)
    model.to(dev)
    model.train()

    # ---- the step-0 inertness gate ------------------------------------------------
    # Only meaningful once the conditioning layers are attached; until then it is vacuous
    # and says so, rather than printing a reassuring pass.
    cond = getattr(model, "phospho_conditioning", None)
    if cond is None:
        print("[gate] no PhosphoConditioning attached to this checkpoint: the step-0 "
              "inertness gate is VACUOUS for this arm, not passed. Arms that inject the "
              "mask must attach it and re-run this gate.", flush=True)
    else:
        s = torch.randn(1, fa["token_pad_mask"].shape[1], cond.w_s.out_features, device=dev)
        z = torch.randn(1, s.shape[1], s.shape[1], cond.w_zi.out_features, device=dev)
        cond.assert_inert(s, z, PM.token_phospho_mask(fb))
        print("[gate] step-0 inertness: PASS (the module is a no-op at initialisation)",
              flush=True)

    opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=a.lr)
    keys_a = {k: i for i, k in enumerate(common)}

    def keys_fn_for(idx_map):
        return lambda feats: idx_map

    log = []
    n_steps = 1 if a.selftest else (0 if a.arm == "zeroshot" else a.steps)
    for step in range(n_steps):
        t0 = time.time()
        coup = PT.Coupling(sigma=a.sigma)
        # one augmentation for BOTH members (trap 2), or none at all
        coup.augmentation = None

        outs = {}
        for tag, feats, idx in (("NP", fa, idx_a), ("P", fb, idx_b)):
            ident = atom_identity(feats)[1]
            with PT.coupled(AtomDiffusion, coup, tag, keys_fn_for(ident)):
                o = model(feats=feats, recycling_steps=0, multiplicity_diffusion_train=1,
                          diffusion_samples=1)
            outs[tag] = o
        coup.assert_both_members_ran()

        d_np = coup.calls[0][1]["denoised_atom_coords"][0][idx_a]
        d_p = coup.calls[1][1]["denoised_atom_coords"][0][idx_b]
        w = torch.tensor(pep.astype(np.float64), device=dev)

        l_struct = ((d_np - xa) ** 2).mean() + ((d_p - xb) ** 2).mean()
        l_diff = DL.differential_loss(d_p, d_np, xb, xa, sigma_p=a.sigma, sigma_np=a.sigma,
                                     weights=w)
        if a.arm == "ordinary":
            loss = l_struct
        elif a.arm == "diff":
            loss = l_diff
        elif a.arm == "both":
            loss = l_struct + l_diff
        elif a.arm == "sham":
            die("arm `sham` needs a scrambled partner record; not wired yet")
        else:
            loss = l_struct

        opt.zero_grad(set_to_none=True)
        loss.backward()
        gn = torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0)
        opt.step()

        _, _, ratio, cos = DL.differential_ratio(d_p[pep], d_np[pep], xb[pep], xa[pep])
        row = dict(step=step, loss=float(loss), l_struct=float(l_struct),
                   l_diff=float(l_diff), ratio=float(ratio), cos=float(cos),
                   grad_norm=float(gn), secs=round(time.time() - t0, 1))
        log.append(row)
        if step % 10 == 0 or step == n_steps - 1 or a.selftest:
            print(f"[step {step:4d}] loss={row['loss']:.4f} struct={row['l_struct']:.4f} "
                  f"diff={row['l_diff']:.4f} ratio={row['ratio']:.3f} cos={row['cos']:+.3f} "
                  f"|g|={row['grad_norm']:.2f} {row['secs']}s", flush=True)

    with open(os.path.join(a.out, "trainlog.json"), "w") as fh:
        json.dump(dict(arm=a.arm, pair=[ra, rb], steps=n_steps, lr=a.lr, sigma=a.sigma,
                       seed=a.seed, log=log), fh, indent=1)

    if a.selftest:
        print("[selftest] one step completed; gates ran; nothing saved. "
              "The ratio above is a NOISY proxy computed from a single denoised step at "
              "sigma=%.2f, NOT the sampled-ensemble ratio the plan reports as the primary "
              "endpoint. Full evaluation goes through the normal sampling pipeline."
              % a.sigma, flush=True)
        return 0
    if n_steps:
        torch.save({"state_dict": model.state_dict(), "arm": a.arm, "pair": [ra, rb]},
                   os.path.join(a.out, "final.ckpt"))
        print(f"[done] wrote {a.out}/final.ckpt", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
