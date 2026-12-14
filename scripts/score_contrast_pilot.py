#!/usr/bin/env python3
"""Does the same-x_t denoiser difference point the right way? (the pilot, w = 0)

For a phospho record B and its unmodified partner A, at every logged denoising
step t the sampler recorded D_B(x_t | B) and D_A(x_t | A), both evaluated on the
SAME noisy coordinates (B's trajectory, restricted to the shared atoms). This
script scores  D_B - D_A  through exactly the machinery that scores final
samples (`score_state_contrast.score_pair`: same groove frame, same peptide CA
set, same signed projection onto the crystal displacement), so the two cannot
disagree because of a second implementation.

WHAT IS COMPARED, so that a number can be read against its own null:
  * per-step, same-x_t contrast       -- the quantity guidance would amplify
  * final sample, divergent chains    -- B's own final structure vs A's final
                                         structure from the baseline arm
The first isolates the conditioning; the second also carries two chains that
have drifted apart. If the first is clean and the second is not, isolating them
was worth doing. If neither has signal, amplification cannot help.

PRE-REGISTERED DECISION RULE (written before any pilot data exists, and not to be
edited after it is seen):

  GO    -- amplification is worth testing -- iff BOTH
          (1) over the LATE window (the last third of logged steps, where the
              structure is committed) the mean signed projection is POSITIVE for
              both post-cutoff responsive pairs (7ciq/7cir, 7ciq/7dyn) and for at
              least 3 of the 4 responsive pairs, and
          (2) the mean |dpred| of the responsive pairs is at least 1.5x that of
              the control pairs (the delta must be selective, not just large).
  NO-GO -- otherwise. The existing signal does not point at the crystal, so
          amplifying it amplifies noise; the next step is to TEACH the model
          (paired fine-tuning), not to scale up what it has.

Units: projection in Angstroms, divided by sqrt(n_CA) as in the final scorer.
Controls are compared by |dpred|, not by a recovery fraction: their crystal
displacement is ~0, so a fraction of it is unstable.

Usage:
    python3 -I scripts/score_contrast_pilot.py <pilot_arm> <logdir> <baseline_arm>
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from score_phosbench import Rec  # noqa: E402
from score_state_contrast import REGIME, score_pair, seen_in_training  # noqa: E402

# (A = unmodified partner, B = phosphorylated, guided member)
PAIRS = [
    ("7ciq", "7cir"), ("7ciq", "7dyn"), ("4nny", "4nnx"),
    ("3fqt", "3fqu"),
    ("7rzd", "7rzj"), ("7s8f", "7s8a"), ("7s7e", "7s7f"), ("3fqw", "3fqx"),
]
# 4no0/4no2 and 5iek/5ieh were DROPPED after job 3676101: the guard refused them (the
# unmodified partner resolves 16 / 6 atoms the phospho record lacks, and the partner
# denoiser cannot be fed coordinates that do not exist). Dropping happened before any
# pilot number was computed. The rule below was amended at the same time, 4 -> 3
# responsive pairs, "at least 3 of 4" -> "at least 2 of 3".
RESPONSIVE = {("7ciq", "7cir"), ("7ciq", "7dyn"), ("4nny", "4nnx")}
POST_RESPONSIVE = {("7ciq", "7cir"), ("7ciq", "7dyn")}
CONTROLS = {("7rzd", "7rzj"), ("7s8f", "7s8a"), ("7s7e", "7s7f"), ("3fqw", "3fqx")}


def per_step(pilot, logdir, base, a, b):
    """Rows (step, sigma, mean_proj_A, frac_pos, mean_dpred, rms_xtal) for one pair."""
    f = Path(logdir) / f"{b}.npz"
    if not f.exists():
        return None, f"no log for {b}"
    d = np.load(f)
    if d["den_b"].ndim != 4:
        return None, f"{b}: log is empty"
    nb = Rec(b, pilot).pred.shape[1]
    na = Rec(a, base).pred.shape[1]
    rows = []
    for t in range(d["den_b"].shape[0]):
        r = score_pair(pilot, a, b, arm_a=base, arm_b=pilot,
                       pred_a=d["den_a"][t][:, :na].astype(np.float64),
                       pred_b=d["den_b"][t][:, :nb].astype(np.float64))
        if not r.ok:
            return None, f"{a}/{b} step {int(d['steps'][t])}: {r.why}"
        rows.append((int(d["steps"][t]), float(d["sigma"][t]), float(r.proj.mean()),
                     float((r.proj > 0).mean()), float(r.rms_dpred.mean()), r.rms_xtal))
    return rows, ""


def main() -> int:
    if len(sys.argv) < 4:
        print(__doc__)
        return 2
    pilot, logdir, base = sys.argv[1:4]
    print(__doc__.split("Usage:")[0])
    print(f"pilot arm={pilot}  log={logdir}  baseline(A records)={base}\n")

    late, results, problems = {}, {}, []
    for a, b in PAIRS:
        rows, why = per_step(pilot, logdir, base, a, b)
        if rows is None:
            problems.append(f"{a}/{b}: {why}")
            continue
        results[(a, b)] = rows
        k0 = int(len(rows) * 2 / 3)
        w = rows[k0:]
        late[(a, b)] = (float(np.mean([r[2] for r in w])), float(np.mean([r[3] for r in w])),
                        float(np.mean([r[4] for r in w])), rows[0][5])

    for (a, b), rows in results.items():
        regime = REGIME.get((a, b), ("?", 0))[0]
        print(f"==== {a}/{b}  {regime:<10} {seen_in_training(a, b):<5} "
              f"crystal displacement {rows[0][5]:.3f} A")
        print(f"   {'step':>5} {'sigma':>9} {'mean proj':>10} {'frac>0':>7} {'|dpred|':>8}")
        for r in rows[:: max(1, len(rows) // 10)] + [rows[-1]]:
            print(f"   {r[0]:>5} {r[1]:>9.3f} {r[2]:>10.3f} {r[3]:>7.2f} {r[4]:>8.3f}")
    if problems:
        print("\nNOT SCORED:")
        for p in problems:
            print("  ", p)

    print("\n" + "=" * 78)
    print("LATE WINDOW (last third of logged steps)")
    print(f"{'pair':<11}{'regime':<12}{'seen':<6}{'mean proj':>10}{'frac>0':>8}{'|dpred|':>9}")
    for (a, b), (mp, fp, dp, _) in late.items():
        print(f"{a}/{b:<6}{REGIME.get((a, b), ('?', 0))[0]:<12}{seen_in_training(a, b):<6}"
              f"{mp:>10.3f}{fp:>8.2f}{dp:>9.3f}")

    resp = [late[p] for p in RESPONSIVE if p in late]
    ctrl = [late[p] for p in CONTROLS if p in late]
    post = [late[p] for p in POST_RESPONSIVE if p in late]
    if len(resp) < 3 or len(post) < 2 or len(ctrl) < 3:
        print("\nVERDICT: not enough pairs scored to apply the pre-registered rule.")
        return 1
    pos_resp = sum(1 for r in resp if r[0] > 0)
    pos_post = sum(1 for r in post if r[0] > 0)
    ratio = np.mean([r[2] for r in resp]) / max(np.mean([r[2] for r in ctrl]), 1e-9)
    c1 = pos_post == 2 and pos_resp >= 2
    c2 = ratio >= 1.5
    print(f"\n(1) positive projection: post-cutoff responsive {pos_post}/2, "
          f"all responsive {pos_resp}/3  -> {'PASS' if c1 else 'FAIL'}")
    print(f"(2) |dpred| responsive / control = {ratio:.2f}x (need >= 1.5)  -> "
          f"{'PASS' if c2 else 'FAIL'}")
    print("\nVERDICT: " + ("GO -- test amplification." if (c1 and c2) else
          "NO-GO -- the same-x_t signal does not point at the crystal selectively; "
          "amplifying it would amplify noise. Next: teach the model."))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
