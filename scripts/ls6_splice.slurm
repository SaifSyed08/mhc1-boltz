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

P=data/assets/boltz1_conf.ckpt                       # pretrained
F=runs/captest/ft_4nny-4nnx_s20261214/final.ckpt     # ordinary fine-tune
Z=runs/captest/zeroshot_4nny-4nnx_s20261214/final.ckpt
OUT=runs/captest/splice
mkdir -p "$OUT"

echo "######## 0. is the zeroshot arm really the pretrained weights?"
# The four-way table's PP cell is the existing zeroshot run. That is only legitimate
# if zeroshot never stepped. Checked here rather than taken from the arm's name.
python -I - "$P" "$Z" <<'PY'
import sys, torch
a = torch.load(sys.argv[1], map_location="cpu", weights_only=False)["state_dict"]
b = torch.load(sys.argv[2], map_location="cpu", weights_only=False)["state_dict"]
ka, kb = set(a), set(b)
print(f"  only in pretrained: {len(ka-kb)}   only in zeroshot: {len(kb-ka)}")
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
python -I scripts/splice_trunk_diffusion.py --trunk "$F" --diffusion "$P" --out "$OUT/FP.ckpt"

echo; echo "######## 2. PF = pretrained trunk + ft diffusion"
python -I scripts/splice_trunk_diffusion.py --trunk "$P" --diffusion "$F" --out "$OUT/PF.ckpt"

echo; echo "######## 3. PPs = pretrained trunk + pretrained diffusion (COMPATIBILITY CONTROL)"
# Both donors identical, so every bucket is inert by construction: --allow-inert is
# correct here and only here. The point is not the weights -- they are the pretrained
# weights -- but the round trip. If sampling PPs does not reproduce `zeroshot` exactly,
# then the save/load path itself perturbs the model and PF and FP mean nothing.
python -I scripts/splice_trunk_diffusion.py --trunk "$P" --diffusion "$P" \
       --out "$OUT/PPs.ckpt" --allow-inert

echo; echo "######## sizes"
ls -la "$OUT"
echo "######## done rc=0"
