"""Measure the conditioning's contribution AT THE ACTIVATION LEVEL, not as a weight-norm ratio.

conditioning_norms.py compares |W_s| against |s_init.weight|. That is a proxy with a real flaw:
the two layers consume different inputs. s_init consumes s_inputs (455 dims, at whatever scale
the pretrained embedder produces); w_s consumes the scalar mask, which is exactly 1.0 at a
flagged token and 0.0 everywhere else. The ratio of their weight norms answers a question
nobody asked.

What matters is how much the conditioning MOVES THE ACTIVATION it is added into:

    added vector at a flagged token  =  w_s(1.0)  =  the weight column itself
    the thing it is added to         =  s_inputs[flagged token]

This reports |added| / |s_inputs| at the flagged tokens -- the number that says whether the
conditioning can influence anything downstream -- plus the cosine between them, since a large
addition parallel to what is already there changes the direction of nothing.

Exposed as a function rather than a script because building the model needs the hydra skeleton
in finetune_capacity.py, and that construction must exist in exactly one place (the project has
already been bitten by a hand-rolled constructor twice: see that file's comment at line 323).
"""
import torch


def probe_activation(model, feats, mask_fn, label=""):
    """Print the activation-level size of the conditioning. Returns the ratio, or None."""
    m = mask_fn(feats)
    flagged = torch.nonzero(m[0] > 0).ravel()
    print(f"[act  ] {label} tokens={m.shape[1]} flagged={len(flagged)}", flush=True)
    if len(flagged) == 0:
        print("[act  ] !! no flagged token -- nothing to measure on this record", flush=True)
        return None

    grab = {}

    def hook(mod, inp, out):
        grab["s"] = out.detach()

    h = model.input_embedder.register_forward_hook(hook)
    try:
        with torch.no_grad():
            out = model.input_embedder(feats)
        s = grab.get("s", out).detach()
    finally:
        h.remove()

    s = s[0].float()
    cond = getattr(model, "phospho_conditioning", None)
    fl = set(flagged.tolist())
    idx_un = [i for i in range(s.shape[0]) if i not in fl]
    n_fl = s[flagged].norm(dim=-1)
    print(f"[act  ] |s_inputs| flagged mean={float(n_fl.mean()):.4f} "
          f"elsewhere mean={float(s[idx_un].norm(dim=-1).mean()):.4f}", flush=True)
    if cond is None:
        print("[act  ] no phospho_conditioning on this model: activation scale only", flush=True)
        return None

    one = torch.ones(1, device=s.device, dtype=s.dtype)
    add = cond.w_s(one).float()          # exactly the added vector where m == 1
    an = float(add.norm())
    ratio = an / float(n_fl.mean())
    cos = torch.nn.functional.cosine_similarity(add[None, :], s[flagged], dim=-1)
    print(f"[act  ] |added|={an:.4e}  |s_inputs|={float(n_fl.mean()):.4e}  "
          f"RATIO={ratio:.4e}  cos={float(cos.mean()):+.4f}", flush=True)
    print(f"[act  ] the conditioning shifts a flagged token's embedding by "
          f"{ratio*100:.4f}% of its own length", flush=True)
    if ratio < 1e-3:
        print("[act  ] VERDICT: below 0.1% -- it cannot plausibly change a downstream decision; "
              "the mask arm is UNTESTED, not negative", flush=True)
    else:
        print("[act  ] VERDICT: at or above 0.1% -- a null result starts to be informative",
              flush=True)
    return ratio
