#!/bin/bash
#SBATCH -J mhc1-spliceparts
#SBATCH -o logs/spliceparts.%j.out
#SBATCH -e logs/spliceparts.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:45:00
#SBATCH -A MCB26003
# CPU only, and deliberately not the login node: two 3 GB checkpoints exceed the login
# node's memory cgroup, and even torch.load(mmap=True) fails there.
set -euo pipefail
cd "$WORK/mhc1-boltz"
source .venv-ls6/bin/activate

# The pretrained donor is the ZEROSHOT checkpoint, not data/assets/boltz1_conf.ckpt: the
# latter carries 2902 extra confidence_module keys that the eval model is not built with,
# so it is not in the eval key space. Verified bit-identical to the pretrained weights on
# the 3709 shared tensors by job 3682003.
P=runs/captest/zeroshot_4nny-4nnx_s20261214/final.ckpt
F=runs/captest/ft_4nny-4nnx_s20261214/final.ckpt

echo "######## deltas per trunk component"
python -I scripts/splice_trunk_parts.py --base "$P" --donor "$F" \
    --outdir runs/captest --report-only

echo
echo "######## building arms"
python -I scripts/splice_trunk_parts.py --base "$P" --donor "$F" \
    --outdir runs/captest --parts "${PARTS:-embed,msa,pairformer,recycle}" \
    --families "${FAMS:-only,without}"

echo
echo "######## written"
ls -la runs/captest/splice_only_* runs/captest/splice_without_* 2>/dev/null | grep final.ckpt || true
