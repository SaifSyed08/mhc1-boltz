"""Cross-validate src/differential_loss.differential_ratio against the ratios already
published in RESULT_the_model_underproduces_the_differential.md, which were computed by a
SEPARATE script (cross_error_matrix.py) with its own arithmetic. If the module and the
published table disagree, one is wrong and the fine-tune would optimise a different
quantity than the one reported."""
import sys, os, numpy as np, torch
sys.path.insert(0, "scripts"); sys.path.insert(0, "scripts/analysis")
sys.path.insert(0, os.environ["WORK"] + "/_pmtest")
import score_state_contrast as S
import importlib.util as _ilu
_sp = _ilu.spec_from_file_location("_cem", os.environ["WORK"] + "/_pmtest/cross_error_matrix.py")
# import geom WITHOUT running the module body (it has no __main__ guard and reprints the matrix)
_src = open(os.environ["WORK"] + "/_pmtest/cross_error_matrix.py").read().split("def rms")[0]
_ns = {"sys": sys, "np": np, "S": S}
exec(compile(_src, "cross_error_matrix.py", "exec"), _ns)
geom = _ns["geom"]
import differential_loss as DL

ARMS = {"s08": "runs/eval_val99/bp_r0", "s15": "runs/eval_val99/rep_resid_w2_s20261215_w0", "s16": "runs/eval_val99/rep_resid_w2_s20261216_w0"}
WANT = {("7ciq", "7dyn"): (0.13, 0.16), ("7ciq", "7cir"): (0.27, 0.32),
        ("4nny", "4nnx"): (0.56, 0.59), ("7s8f", "7s8a"): (0.80, 0.95),
        ("7s7e", "7s7f"): (0.87, 0.96)}
print("%-12s%6s%11s%11s%9s%8s%11s" % ("pair", "seed", "|dPred|", "|dXtal|", "ratio", "cos", "published"))
bad = 0
for (a, b), (lo, hi) in WANT.items():
    for sd, arm in ARMS.items():
        A, B, xa, xb = geom(arm, a, b)[:4]
        # ensemble means, matching how the published table was computed
        mA, mB = A.mean(0), B.mean(0)
        npred, ntrue, ratio, cos = DL.differential_ratio(
            torch.tensor(mB), torch.tensor(mA), torch.tensor(xb), torch.tensor(xa))
        ok = lo - 0.02 <= float(ratio) <= hi + 0.02
        bad += (not ok)
        print("%-12s%6s%11.3f%11.3f%9.3f%8.3f%11s" % (f"{a}/{b}", sd, npred, ntrue, ratio, cos,
              f"{lo:.2f}-{hi:.2f}" + ("" if ok else "  MISMATCH")))
print("\nFAILED -- module and published table disagree" if bad else
      "\nthe module reproduces every published ratio, independently computed")
