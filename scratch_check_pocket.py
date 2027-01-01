import torch, sys, os

WORK = os.environ["WORK"]
records = ["4nny", "4nnx", "3fqt", "3fqu"]
# pocket_contact_info = {"UNSPECIFIED": 0, "UNSELECTED": 1, "POCKET": 2, "BINDER": 3}
for rid in records:
    p = os.path.join(WORK, "ct_feats", f"{rid}.pt")
    f = torch.load(p, map_location="cpu", weights_only=False)
    if isinstance(f, (list, tuple)):
        f = f[0]
    pf = f["pocket_feature"]
    print(rid, "pocket_feature shape", tuple(pf.shape))
    # one-hot over 4 classes; argmax per token
    idx = pf[0].argmax(dim=-1)
    import collections
    counts = collections.Counter(idx.tolist())
    print(rid, "class counts (0=UNSPEC,1=UNSEL,2=POCKET,3=BINDER):", dict(counts))
    n_tok = pf.shape[1]
    print(rid, "n_tokens", n_tok)
