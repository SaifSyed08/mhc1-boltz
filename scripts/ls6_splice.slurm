#!/bin/bash
#SBATCH -J mhc1-splice
#SBATCH -o logs/splice.%j.out
#SBATCH -e logs/splice.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003
#
# Builds the trunk/diffusion splices. CPU-only, but it CANNOT run on the login
# node: two 3 GB checkpoints exceed the login node's memory cgroup, and even
# torch.load(mmap=True) fails there with "unable to mmap 3595352714 bytes".
set -euo pipefail
cd "$WORK/mhc1-boltz"
source .venv-ls6/bin/activate

# THE PRETRAINED DONOR IS THE ZEROSHOT CHECKPOINT, NOT boltz1_conf.ckpt.
# boltz1_conf.ckpt carries 6611 tensors; the fine-tuning path writes 3709 and drops
# the 2902-tensor confidence_module, which the eval model is not built with either
# (no eval log reports a missing key). Splicing the raw pretrained file against a
# fine-tuned one therefore trips the key-set guard -- job 3681964 died on exactly
# that, correctly. Step 0 below is what makes the substitution safe: zeroshot takes
# no optimiser steps, and all 3709 shared tensors were verified bit-identical to
# boltz1_conf.ckpt, so it IS the pretrained weights in the eval model's key space.
PRE=data/assets/boltz1_conf.ckpt
P=runs/captest/zeroshot_4nny-4nnx_s20261214/final.ckpt   # pretrained, eval key space
F=runs/captest/ft_4nny-4nnx_s20261214/final.ckpt         # ordinary fine-tune
OUT=runs/captest/splice
# One directory per splice, named like an arm, because ls6_captest_eval.slurm
# resolves an arm to runs/captest/<arm>/final.ckpt and nothing else.
mkdir -p "$OUT" runs/captest/splice_FP runs/captest/splice_PF runs/captest/splice_PPs

echo "######## 0. is the zeroshot arm really the pretrained weights?"
# The four-way table's PP cell is the existing zeroshot run. That is only legitimate
# if zeroshot never stepped. Checked here rather than taken from the arm's name.
python -I - "$PRE" "$P" <<'PY'
import sys, torch
a = torch.load(sys.argv[1], map_location="cpu", weights_only=False)["state_dict"]
b = torch.load(sys.argv[2], map_location="cpu", weights_only=False)["state_dict"]
ka, kb = set(a), set(b)
print(f"  only in pretrained: {len(ka-kb)} (confidence_module, dropped by fine-tuning)"
      f"   only in zeroshot: {len(kb-ka)}")
sh = ka & kb
nd = [k for k in sh if not torch.equal(a[k].float(), b[k].float())]
print(f"  shared {len(sh)}, differing {len(nd)}")
if nd:
    print(f"!! zeroshot DIFFERS from pretrained in {len(nd)} tensors, e.g. {nd[:3]}")
    print("!! the PP cell cannot be the zeroshot run; splice PP explicitly instead")
else:
    print("  zeroshot IS the pretrained weights: the PP cell is legitimate")
PY

echo; echo "######## 1. FP = ft trunk + pretrained diffusion"
python -I scripts/splice_trunk_diffusion.py --trunk "$F" --diffusion "$P" --out "$OUT/../splice_FP/final.ckpt"

echo; echo "######## 2. PF = pretrained trunk + ft diffusion"
python -I scripts/splice_trunk_diffusion.py --trunk "$P" --diffusion "$F" --out "$OUT/../splice_PF/final.ckpt"

echo; echo "######## 3. PPs = pretrained trunk + pretrained diffusion (COMPATIBILITY CONTROL)"
# Both donors identical, so every bucket is inert by construction: --allow-inert is
# correct here and only here. The point is not the weights -- they are the pretrained
# weights -- but the round trip. If sampling PPs does not reproduce `zeroshot` exactly,
# then the save/load path itself perturbs the model and PF and FP mean nothing.
python -I scripts/splice_trunk_diffusion.py --trunk "$P" --diffusion "$P" \
       --out "$OUT/../splice_PPs/final.ckpt" --allow-inert

echo; echo "######## sizes"
ls -la runs/captest/splice_FP runs/captest/splice_PF runs/captest/splice_PPs
echo "######## done rc=0"
