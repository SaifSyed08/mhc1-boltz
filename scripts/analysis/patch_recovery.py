"""How much of the TRUE differential did a patch cause the model to produce?

THE METRIC. Record A is the unmodified state, B the phosphorylated one. In one common
frame, the differential the crystals show is

    u = truth_B - truth_A                      (per shared peptide position)

and the shift a patch caused in the prediction is

    delta_k = pred_patched[k] - pred_baseline[k]

Recovery is the component of delta along u, as a fraction of u:

    recovery = <delta, u> / <u, u>

1.0 means the patch moved the prediction exactly as far along the true differential as the
crystals do; 0.0 means it moved it not at all along that direction; a negative value means
it moved the prediction the WRONG way. The projection matters rather than the raw distance:
a patch can move the peptide a long way and recover nothing, which is precisely what a
matched-norm random control is expected to do. Both are reported.

WHY PER-SAMPLE PAIRING IS LEGITIMATE HERE, AND UNUSUALLY STRONG. Every condition is a
REPLAY of one captured trunk state on one record with one seed, so the baseline and the
patched arm share their noise draw exactly -- not approximately, as two separate runs would.
delta_k is therefore the patch's effect on sample k with everything else held fixed, and the
bootstrap over k estimates the mean effect with the noise already differenced away.

WHAT IT CANNOT TELL YOU. See patch_trunk_to_diffusion.py: feats crosses the boundary too,
so the diffusion module sees the phosphate atoms directly. A positive recovery means the
trunk route SUFFICES. A null means the trunk route alone does not suffice, not that the
information is absent from the trunk, because A's feats carry no phosphate atoms to begin
with.
"""
import os, sys, argparse
import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_state_contrast as S


def frame_and_truth(root, truth_arm, a, b):
    """Peptide truth for both states in ONE frame, plus the paired position list."""
    ra = S.Rec(a, os.path.join(root, truth_arm))
    rb = S.Rec(b, os.path.join(root, truth_arm))
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(msg)
    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    GA = np.array([ga[k] for k in sg])
    GB = np.array([gb[k] for k in sg])
    ref = ra.true[GA]
    TB = S.kabsch(rb.true[GB], ref)
    pa, pb = S.peptide_map(ra), S.peptide_map(rb)
    sp = sorted(set(pa) & set(pb))
    PA = np.array([pa[k] for k in sp])
    PB = np.array([pb[k] for k in sp])
    return ra, PA, ra.true[PA], TB(rb.true[PB]), sp, GA, ref


def preds_in_frame(root, arm, a, PA, GA, ref):
    """Predicted peptide coordinates for record `a`, each sample aligned on the groove."""
    r = S.Rec(a, os.path.join(root, arm))
    ok, msg = r.order_ok()
    if not ok:
        raise RuntimeError(msg)
    out = []
    for k in range(r.n):
        T = S.kabsch(r.pred[k][GA], ref)
        out.append(T(r.pred[k][PA]))
    return np.stack(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--pair", default="4nny:4nnx")
    ap.add_argument("--truth-arm", required=True,
                    help="an arm whose dumps hold BOTH records, for truth and the frame "
                         "(e.g. capeval_zeroshot_4nny-4nnx_s20261214_keyed_3fqB)")
    ap.add_argument("--baseline", default="patch_baseline")
    ap.add_argument("--arms", default="",
                    help="comma-separated patch arms; default = every patch_* but the baseline")
    ap.add_argument("--boot", type=int, default=4000)
    a = ap.parse_args()
    x, y = a.pair.split(":")

    ra, PA, truth_a, truth_b, sp, GA, ref = frame_and_truth(a.root, a.truth_arm, x, y)
    u = truth_b - truth_a
    nu = float(np.sqrt((u * u).sum()))
    print(f"pair {x}/{y}: {len(sp)} shared peptide positions, "
          f"|true differential| = {nu:.4f} A  (rms {nu/np.sqrt(len(sp)):.4f} A/atom)")
    if nu < 1e-6:
        sys.exit("!! the two crystals show no differential at these positions; recovery "
                 "is undefined")

    base = preds_in_frame(a.root, a.baseline, x, PA, GA, ref)
    arms = ([s_.strip() for s_ in a.arms.split(",") if s_.strip()] or
            sorted(d for d in os.listdir(a.root)
                   if d.startswith("patch_") and d != a.baseline))

    print(f"\nbaseline {a.baseline}: {len(base)} samples\n")
    print(f"{'arm':38}{'recovery':>10}{'95% CI':>22}{'|shift|':>9}{'cos':>7}{'rec/A':>8}")
    rng = np.random.default_rng(17)
    for arm in arms:
        try:
            pp = preds_in_frame(a.root, arm, x, PA, GA, ref)
        except Exception as e:
            print(f"{arm:38}  !! {type(e).__name__}: {e}")
            continue
        n = min(len(pp), len(base))
        if n != len(pp) or n != len(base):
            print(f"   [warn] {arm}: {len(pp)} samples vs baseline {len(base)}; using {n}")
        d = pp[:n] - base[:n]                       # (n, npos, 3)
        rec = (d * u).sum(axis=(1, 2)) / (nu ** 2)  # per sample
        mag = np.sqrt((d * d).sum(axis=(1, 2)))
        cos = np.divide((d * u).sum(axis=(1, 2)), mag * nu,
                        out=np.zeros(n), where=mag > 1e-12)
        bs = np.array([rec[rng.integers(0, n, n)].mean() for _ in range(a.boot)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        per = rec.mean() / mag.mean() if mag.mean() > 1e-12 else float("nan")
        print(f"{arm:38}{rec.mean():+10.4f}  [{lo:+.4f}, {hi:+.4f}]"
              f"{mag.mean():9.3f}{cos.mean():+7.3f}{per:+8.3f}")

    print("\nrecovery = <pred_patched - pred_baseline, truth_B - truth_A> / |truth_B - truth_A|^2.")
    print("|shift| is how far the patch moved the peptide at all.")
    print()
    print("READ cos FIRST, NOT recovery. The random control is norm-matched in REPRESENTATION")
    print("space, and that does not carry over to coordinate space: in job 3682090 the real")
    print("patch moved the peptide 1.701 A and its matched-norm random twin only 0.411 A. So a")
    print("larger recovery for the real patch is partly just a larger shift, and `recovery`")
    print("alone cannot separate direction from magnitude. cos is magnitude-free -- it is the")
    print("alignment of the shift with the true differential -- and rec/A normalises recovery")
    print("by distance moved. A real pathway shows a high cos that a random patch of ANY size")
    print("does not reproduce. Judge the controls on cos and rec/A; quote recovery only to say")
    print("how much of the differential was actually produced.")


if __name__ == "__main__":
    main()
