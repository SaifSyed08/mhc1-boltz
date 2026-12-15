#!/usr/bin/env python3
"""Decompose the TRUNK splice into its four functional components.

`splice_trunk_diffusion.py` showed the trunk carries 96.3% of fine-tuning's recall gain on
the trained pair and 124% of its transfer damage on the unseen one. "The trunk" is four
different things, so this splits that bucket and asks which part is responsible, reusing the
same two checkpoints with no retraining.

    embed       input_embedder, s_init, z_init_1, z_init_2, rel_pos, token_bonds
    msa         msa_module
    pairformer  pairformer_module
    recycle     s_norm, z_norm, s_recycle, z_recycle

Two arm families, because sufficiency and necessity are different questions and the splice
result was already sub-additive (FP + PF = -0.8728 against FF's -0.7663, so the parts do not
simply add):

    only_<part>     base everywhere, <part> from the donor      -- is this part SUFFICIENT?
    without_<part>  donor trunk everywhere, <part> from base    -- is this part NECESSARY?

The diffusion module is taken from `base` in every arm, matching the FP arm that localised
the effect to the trunk in the first place.

READ THE PER-PART DELTAS BEFORE THE SCORES. A component that barely moved under fine-tuning
cannot carry the gain, and a null from it is trivial rather than informative -- the same trap
the conditioning arms fell into, where a pathway was reported as tested when its weights had
never left zero. The relative L2 per part is printed first for that reason.

Every guard from the parent script is kept: donors must share an exact key set and shapes,
the partition must cover every key, and each written tensor is verified against its intended
donor.
"""

from __future__ import annotations

import argparse
import sys

import torch

PARTS = {
    "embed":      ("input_embedder", "s_init", "z_init_1", "z_init_2", "rel_pos", "token_bonds"),
    "msa":        ("msa_module",),
    "pairformer": ("pairformer_module",),
    "recycle":    ("s_norm", "z_norm", "s_recycle", "z_recycle"),
}
DIFFUSION = ("structure_module",)
HEADS = ("distogram_module",)


def part_of(key: str):
    p = key.split(".")[0]
    for name, prefixes in PARTS.items():
        if p in prefixes:
            return name
    if p in DIFFUSION:
        return "diffusion"
    if p in HEADS:
        return "heads"
    return None


def load_sd(path):
    ck = torch.load(path, map_location="cpu", weights_only=False)
    if "state_dict" not in ck:
        sys.exit(f"!! {path}: no 'state_dict' -- not a Lightning checkpoint")
    return ck, ck["state_dict"]


def rel_l2(a, b):
    num = torch.linalg.vector_norm((a.float() - b.float()).flatten())
    den = torch.linalg.vector_norm(a.float().flatten())
    return float(num / den) if float(den) > 0 else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True, help="pretrained checkpoint, in eval key space")
    ap.add_argument("--donor", required=True, help="fine-tuned checkpoint")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--parts", default="embed,msa,pairformer,recycle")
    ap.add_argument("--families", default="only,without")
    ap.add_argument("--report-only", action="store_true")
    a = ap.parse_args()

    bck, B = load_sd(a.base)
    dck, D = load_sd(a.donor)

    kb, kd = set(B), set(D)
    if kb != kd:
        only_b, only_d = sorted(kb - kd)[:5], sorted(kd - kb)[:5]
        sys.exit(f"!! donors disagree on {len(kb ^ kd)} keys. only in base: {only_b} ... "
                 f"only in donor: {only_d}")
    bad = [k for k in B if B[k].shape != D[k].shape]
    if bad:
        sys.exit(f"!! {len(bad)} keys differ in shape, e.g. {bad[:3]}")

    buckets: dict[str, list[str]] = {}
    unknown = set()
    for k in B:
        name = part_of(k)
        if name is None:
            unknown.add(k.split(".")[0])
        else:
            buckets.setdefault(name, []).append(k)
    if unknown:
        sys.exit(f"!! unrecognised top-level prefixes: {sorted(unknown)}. Assign each to a "
                 f"part, DIFFUSION or HEADS and say why, or the splice drops them.")
    total = sum(len(v) for v in buckets.values())
    print(f"[partition] " + " + ".join(f"{len(v)} {k}" for k, v in sorted(buckets.items()))
          + f" = {total} (checkpoint has {len(B)})")
    assert total == len(B), (total, len(B))

    print("\n[deltas] how much each part actually moved under fine-tuning")
    print(f"  {'part':<12} {'tensors':>8} {'differing':>10} {'relative L2':>13}")
    moved = {}
    for name in sorted(buckets):
        keys = buckets[name]
        diff = [k for k in keys if not torch.equal(B[k], D[k])]
        if diff:
            num = torch.sqrt(sum(torch.linalg.vector_norm(
                (D[k].float() - B[k].float()).flatten()) ** 2 for k in diff))
            den = torch.sqrt(sum(torch.linalg.vector_norm(
                B[k].float().flatten()) ** 2 for k in diff))
            r = float(num / den) if float(den) > 0 else float("nan")
        else:
            r = 0.0
        moved[name] = (len(diff), r)
        flag = "   <-- INERT: a null from this part is trivial" if not diff else ""
        print(f"  {name:<12} {len(keys):>8} {len(diff):>10} {r:>13.3e}{flag}")

    if a.report_only:
        return 0

    from pathlib import Path
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    parts = [p.strip() for p in a.parts.split(",") if p.strip()]
    fams = [f.strip() for f in a.families.split(",") if f.strip()]
    for p in parts:
        if p not in PARTS:
            sys.exit(f"!! unknown part {p}; choose from {sorted(PARTS)}")
        if moved[p][0] == 0:
            print(f"\n[skip] {p} is numerically inert between these donors; refusing to "
                  f"write an arm that cannot differ from base.")
            continue
        for fam in fams:
            # only_<p>:    base everywhere, p from donor
            # without_<p>: donor trunk everywhere, p from base; diffusion always from base
            if fam == "only":
                src = {k: (D if part_of(k) == p else B) for k in B}
            elif fam == "without":
                src = {k: (B if part_of(k) in (p, "diffusion", "heads") else D) for k in B}
            else:
                sys.exit(f"!! unknown family {fam}")
            out = dict(bck)
            out["state_dict"] = {k: src[k][k].clone() for k in B}
            for k in B:
                assert torch.equal(out["state_dict"][k], src[k][k]), k
            path = outdir / f"splice_{fam}_{p}" / "final.ckpt"
            path.parent.mkdir(parents=True, exist_ok=True)
            torch.save(out, path)
            nd = sum(1 for k in B if not torch.equal(out["state_dict"][k], B[k]))
            print(f"[write] {path}  ({nd} tensors differ from base)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
