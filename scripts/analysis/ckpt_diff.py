"""Compare two checkpoints: stored hyper_parameters and the structure weights themselves.

Written because `capeval_zeroshot` and `bp_r0` are supposed to be the SAME pretrained model
and gave 7s7e/7s7f displacement errors of 0.569 and 0.298 -- a 91% disagreement, while
4nny/4nnx agreed to 2.6%. `capeval_zeroshot` is the pretrained file re-saved through
finetune_capacity.py, so either the re-save changed the weights, or the two checkpoints
carry different stored hparams and Lightning prefers those over the eval config.

Needs a compute node: the two files are 3.0 and 3.6 GB and a login node cannot mmap them.
"""
import torch, sys
A = 'data/assets/boltz1_conf.ckpt'
B = 'runs/captest/zeroshot_4nny-4nnx_s20261214/final.ckpt'
a = torch.load(A, map_location='cpu', weights_only=False)
b = torch.load(B, map_location='cpu', weights_only=False)
ha = a.get('hyper_parameters', {}) or {}
hb = b.get('hyper_parameters', {}) or {}
print('ORIGINAL diffusion_process_args:', dict(ha.get('diffusion_process_args', {})))
print('ZEROSHOT diffusion_process_args:', dict(hb.get('diffusion_process_args', {})))
for k in sorted(set(ha) | set(hb)):
    va, vb = ha.get(k, '<absent>'), hb.get(k, '<absent>')
    if str(va) != str(vb):
        print(f'  HPARAM DIFFERS {k}: original={str(va)[:70]} | zeroshot={str(vb)[:70]}')
sa, sb = a.get('state_dict', {}), b.get('state_dict', {})
ka, kb = set(sa), set(sb)
print(f'n keys: original {len(ka)}, zeroshot {len(kb)}; only-orig {len(ka-kb)}, only-zs {len(kb-ka)}')
print('  sample only-orig:', sorted(ka-kb)[:3])
nd = 0; worst = ('', 0.0)
for k in sorted(ka & kb):
    x, y = sa[k], sb[k]
    if x.shape != y.shape:
        nd += 1; continue
    d = float((x.float() - y.float()).abs().max())
    if d > 0:
        nd += 1
        if d > worst[1]: worst = (k, d)
print(f'STRUCTURE WEIGHTS: {nd} of {len(ka & kb)} shared tensors differ; worst {worst[0]} max|diff|={worst[1]:.3e}')
