"""Did the phospho conditioning ever leave its zero initialisation?

THE QUESTION THIS SETTLES. The conditioning is zero-initialised and trained at lr=1e-5. If its
weights stay near zero, a mask arm is bit-identical to the plain fine-tune -- and "mask == ft"
then means "the conditioning never trained", NOT "the mask does not help". Those two readings
look the same in the results table and mean opposite things.

WHAT IS REPORTED, AND WHAT IT IS A PROXY FOR. The honest measurement is whether the
conditioning changes the model's OUTPUT, which needs a forward pass. What a checkpoint can give
is the weight norm, and the useful form is its ratio to the layer the conditioning adds into:
w_s feeds the same sum as input_embedder's output (which s_init consumes), and w_zi/w_zj feed
the same sum as rel_pos.linear_layer's output. A ratio of ~1e-3 means the conditioning's
contribution to that sum is three orders of magnitude below the existing term, which no
downstream nonlinearity is likely to amplify into an effect. It is a proxy, stated as one: a
small norm cannot prove no effect, but it does show the parameters barely moved from zero.

Usage:  python3 -I scripts/analysis/conditioning_norms.py <ckpt> [<ckpt> ...]
"""
import sys
import torch

REF = {"w_s": "s_init.weight", "w_zi": "rel_pos.linear_layer.weight",
       "w_zj": "rel_pos.linear_layer.weight", "w_zij": "rel_pos.linear_layer.weight"}


def one(path):
    # mmap: these checkpoints are ~3 GB and only ~711 of their parameters are wanted. A full
    # load OOMs a login node (observed earlier in this project), and the heavy read is
    # pointless when the tensors of interest are tiny.
    try:
        sd = torch.load(path, map_location="cpu", weights_only=False, mmap=True)
    except Exception:
        sd = torch.load(path, map_location="cpu", weights_only=False)
    sd = sd.get("state_dict", sd)
    cond = {k: v for k, v in sd.items() if "phospho_conditioning" in k and k.endswith("weight")}
    print(f"\n=== {path}")
    if not cond:
        print("  no phospho_conditioning in this checkpoint "
              "(expected for zeroshot, ft, diff -- those arms never attach it)")
        return None
    worst = 0.0
    for k, v in sorted(cond.items()):
        short = k.split("phospho_conditioning.")[-1].split(".")[0]
        refk = next((kk for kk in sd if kk.endswith(REF.get(short, "@@"))), None)
        rn = float(sd[refk].norm()) if refk else float("nan")
        n = float(v.norm())
        ratio = n / rn if rn and rn == rn else float("nan")
        worst = max(worst, ratio if ratio == ratio else 0.0)
        print(f"  {short:5s} |W|={n:.3e}  ref({REF.get(short,'?')})={rn:.3e}  "
              f"ratio={ratio:.3e}  max|w|={float(v.abs().max()):.3e}")
    # The verdict, so the reader does not have to apply the threshold themselves.
    if worst == 0.0:
        print("  VERDICT: EXACTLY ZERO -- the conditioning never received a gradient at all. "
              "A mask arm built from this checkpoint IS the plain fine-tune.")
    elif worst < 1e-3:
        print(f"  VERDICT: ratio {worst:.1e} < 1e-3 -- the conditioning barely left zero. "
              "'mask == ft' from this run is UNTESTED AT THIS LEARNING RATE, not a negative "
              "result for the mask. Re-run with the conditioning in its own param group.")
    else:
        print(f"  VERDICT: ratio {worst:.1e} -- the conditioning moved substantially, so a "
              "match with `ft` is a real negative for the mask.")
    return worst


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    for p in sys.argv[1:]:
        try:
            one(p)
        except Exception as e:                                   # noqa: BLE001
            print(f"\n=== {p}\n  UNREADABLE: {type(e).__name__}: {e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
