#!/usr/bin/env python3
"""The state contrast under matched noise: does phosphorylation alone move the peptide?

WHAT IS NEW HERE, AND WHY IT COULD NOT BE ASKED BEFORE
------------------------------------------------------
Every previous version of this measurement compared an unmodified record's
ensemble against a phosphorylated record's ensemble, and had to average over
sample pairs because the two runs had unrelated noise. The chemistry effect sat
underneath a complete re-draw of the noise field, against a same-recipe
run-to-run median of 0.171 A, and
`reports/RESULT_oracle_controlled.md` found the within-state oracle BEATING the
cross-state oracle for our own target -- i.e. the apparent state signal was
ensemble diversity.

With `BOLTZ_KEYED_NOISE=1` (src/keyed_noise.py), sample k of the unmodified
record and sample k of the phosphorylated record receive **bit-identical noise on
every atom they share**, and `scripts/check_pair_coupling.py` verifies per pair
that they do share essentially all of them -- 10 of 11 benchmark pairs couple at
>= 0.999, with the unshared atoms being exactly the phosphate groups.

So for a coupled pair, `d_pred[k] = peptide(B, k) - peptide(A, k)` is not a
difference of two draws. It is the **causal effect of adding the phosphate**,
holding the noise fixed. No averaging is needed to see it, and its null is zero
by construction rather than by assumption.

THE STATISTIC
-------------
In one common groove frame (180 alpha1/alpha2 CA, each sample superposed on the
pair's shared truth groove -- never on its own truth, which measures the frame
difference and once produced a 48 A "peptide change"):

    d_xtal      = peptide_CA(crystal B) - peptide_CA(crystal A)
    rms_xtal    = sqrt(mean_i |d_xtal_i|^2)        == the deposits' own pepCA change
    u           = d_xtal / ||d_xtal||_2            (unit, over R^(3n))
    proj[k]     = <d_pred[k], u> / sqrt(n)         (A, RMS-normalised)
    recovered   = mean_k proj[k] / rms_xtal        (a REGRESSION COEFFICIENT, not a distance)

    WHAT `recovered` DOES NOT MEAN. dp == d_xtal gives recovered == 1.000, but the
    converse is FALSE: recovered == 1.000 says only that dp's component ALONG
    d_xtal matches, and says nothing about dp's component orthogonal to it, which
    is unbounded. A prediction can score recovered == 1.0 and sit arbitrarily far
    from crystal B. Measured on the real arms, the orthogonal component is where
    most of the displacement error lives, and on 7ciq/7cir the guided full-vector
    error is WORSE than predicting no motion at all -- 2.29-2.63 A against 1.843 A
    (RESULT_displacement_vector_error.md). Never quote `recovered` as structural
    accuracy; quote the full-vector RMSE beside it.

A PROJECTION, never a cosine: `reports/LIVE.md` records that the cosine is
scale-free, so buying n shrinks its noise magnitude but not its direction, and
per-position its null is 0.95 BY CONSTRUCTION. The projection is in Angstroms and
its null does shrink with n.

THREE CONTROLS, because a signed projection on a direction chosen from the answer
will look good for trivial reasons otherwise
--------------------------------------------------------------------------------
  decoupled   the same projection over all i != j pairs, (B_j - A_i): the OLD,
              unpaired estimator.

              CORRECTION, 2026-12-13, found by running this scorer on the
              existing unkeyed arm before trusting it: the decoupled and coupled
              MEANS are algebraically the same quantity. Both reduce to
              <mean(B) - mean(A), u>, so comparing them is a control that cannot
              fire -- and the first version of this file presented it as the
              headline control. On runs/eval_val99/pb_off the two columns agreed
              to three decimals in all eleven rows, which is what exposed it.

              So coupling does NOT change the estimate. What it changes is the
              DISPERSION: with a shared noise field the per-sample differences
              stop being dominated by two unrelated draws, the standard error of
              the mean falls, and the per-sample sign test becomes a valid paired
              test instead of a comparison of two ensembles. That is the real and
              only claim, and it is reported as a variance-reduction ratio rather
              than as a shift in the mean.
  within      (B_j - B_i) projected on the same u -- ensemble diversity along the
              crystal direction, the `within-ctl` of RESULT_oracle_controlled.md.
              Reported as its standard deviation, so the coupled mean can be
              quoted as a multiple of it. This is the null that CAN fire: for our
              own target the unkeyed run gives within 0.548 A against a state
              difference of 0.687 A, i.e. the ensemble wanders along the crystal
              direction about as far as the chemistry moves it.
  do-nothing  proj = 0 exactly. Predicting no motion at all.

AND THE SPECIFICITY CONTROL SAIF ASKED FOR, which is the point of the pair set:
five of the eleven pairs are families where **phosphorylation does not rearrange
the peptide** (d_xtal 0.084 - 0.290 A, at or below the 0.287-0.870 A crystal-form
floor). For those the criterion is inverted: `rms_dpred` must stay SMALL. A fix
that manufactures motion everywhere is not a fix, and only a set containing both
regimes can tell the difference.

Usage:
    python3 -I scripts/score_state_contrast.py runs/eval_val99/keyed_on_r1
    python3 -I scripts/score_state_contrast.py <coupled_arm> --compare <unkeyed_arm>
"""

from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_phosbench import GROOVE, PAIRS, Rec, kabsch, rmsd  # noqa: E402

# d_xtal from reports/RESULT_the_benchmark.md, and the regime each pair is in.
# The threshold is the crystal-form floor: same peptide, same state, different
# crystal, measured at 0.287-0.870 A (mean 0.677). A pair whose two deposits
# differ by less than that has no conformational change for a model to find.
FLOOR_LO = 0.287
REGIME = {
    ("7rzd", "7rzj"): ("control", 0.084),
    ("5iek", "5ieh"): ("control", 0.113),
    ("7s7e", "7s7f"): ("control", 0.143),
    ("3fqw", "3fqx"): ("control", 0.145),
    ("7s8f", "7s8a"): ("control", 0.290),
    ("4no5", "4no3"): ("borderline", 0.504),
    ("3fqt", "3fqu"): ("marginal", 0.755),
    ("4nny", "4nnx"): ("responsive", 1.698),
    ("7ciq", "7cir"): ("responsive", 1.843),
    ("7ciq", "7dyn"): ("responsive", 2.314),
    ("4no0", "4no2"): ("responsive", 2.540),
}
# Initial PDB release date per record, from the RCSB GraphQL API on 2026-12-13.
# Boltz-1 trains on every PDB entry released BEFORE 2021-09-30 (Boltz-1 paper,
# the AlphaFold3 cutoff), so a record dated earlier WAS SEEN IN TRAINING.
#
# WHY THIS LIVES IN THE SCORER AND NOT IN A FOOTNOTE. 12 of the 21 benchmark
# records are training data, and the split falls exactly along peptide family:
# 3FQ, 4NN/4NO and 5IE are pre-cutoff, while 7CI/7DYN and 7RZ/7S7/7S8 are
# post-cutoff. The ONE pair that recovers its displacement, 4nny/4nnx, is a
# training pair. A recovery number read without this label cannot distinguish
# "the model learned that a phosphate moves the peptide" from "the model has
# already seen this answer", so it is printed in every row.
RELEASED = {
    "3fqt": "2009-03-03", "3fqu": "2009-03-03",
    "3fqw": "2009-03-03", "3fqx": "2009-03-03",
    "4nny": "2014-11-19", "4nnx": "2014-11-19",
    "4no0": "2014-11-19", "4no2": "2014-11-19",
    "4no5": "2014-12-24", "4no3": "2014-12-24",
    "5iek": "2016-12-07", "5ieh": "2016-12-07",
    "7ciq": "2022-03-09", "7cir": "2022-03-09", "7dyn": "2022-03-09",
    "7s7e": "2022-11-02", "7s7f": "2022-11-02",
    "7rzd": "2022-11-02", "7rzj": "2022-11-02",
    "7s8f": "2022-11-02", "7s8a": "2022-11-02",
}
BOLTZ1_TRAIN_CUTOFF = "2021-09-30"


def seen_in_training(a, b):
    """'train' if BOTH members predate the cutoff, 'post' if NEITHER does.

    Returns 'MIXED' rather than guessing when the members straddle the cutoff:
    such a pair is neither a recall test nor a generalisation test and must not
    be pooled with either. No current pair is mixed; the branch exists so that
    adding one cannot silently mislabel it.
    """
    da, db = RELEASED.get(a), RELEASED.get(b)
    if da is None or db is None:
        return "unk"
    ta, tb = da < BOLTZ1_TRAIN_CUTOFF, db < BOLTZ1_TRAIN_CUTOFF
    if ta and tb:
        return "train"
    if not ta and not tb:
        return "post"
    return "MIXED"


MIN_GROOVE = 120
# Worst tolerable per-sample groove fit, matching score_phosbench.py's FIT_MAX.
FIT_MAX = 1.0
# Set from the CLI; a one-element list so the scoring function can read it
# without a global statement. False = score every sample (the historical
# behaviour), True = keep only samples whose BOTH members pass the covalent-bond
# gate.
_GATE = [False]
# NOTE, not a guard (audit blocker 10, 2026-12-14). Shared-atom coverage is checked by
# scripts/check_pair_coupling.py, which computes |shared| / min(|A|,|B|) over ATOM keys and
# flags anything under 0.95; 4no5/4no3 fails there at 0.913. This file never computed or
# read that quantity, so a constant named MIN_COVER sitting beside MIN_GROOVE and FIT_MAX --
# both of which ARE enforced below -- read as a third enforced threshold and was not one.
# It is recorded as a cross-reference rather than reinstated as a guard, because enforcing a
# coverage computed in THIS file's key space (residue positions) would be a different and
# weaker check wearing the same name: that space gives 1.000 for every pair, including ones
# check_pair_coupling rejects. Run check_pair_coupling.py for the real check.
COVER_CHECKED_BY = "scripts/check_pair_coupling.py"   # threshold 0.95 lives there


def peptide_map(r: Rec) -> dict[int, int]:
    """{position within the peptide chain: dump atom index of its CA}.

    Keyed by POSITION for the same reason Rec.groove_map is: two records of a
    pair may resolve different residues, and matching by rank within a filtered
    list silently compares different positions. `score_restraint_v2.chains_of`
    rejects anything that is not a 10-mer, which is why this is written here --
    four of the family deposits are 9-mers and nine scripts import that picker.
    """
    got = r._chain(True)
    if got is None:
        return {}
    rn, ri = got
    out = {}
    for k in range(rn):
        a = r.atom_idx(ri + k, {"CA"})
        if "CA" in a and r.resolved[a["CA"]]:
            out[k] = a["CA"]
    return out


def sign_p(n_pos: int, n: int) -> float:
    """Two-sided exact binomial sign test against p=0.5."""
    if n == 0:
        return float("nan")
    k = max(n_pos, n - n_pos)
    tail = sum(math.comb(n, j) for j in range(k, n + 1)) / (2.0 ** n)
    return min(1.0, 2.0 * tail)


class PairResult:
    __slots__ = ("a", "b", "regime", "d_xtal_lit", "ok", "why", "rms_xtal", "n_pos_ca",
                 "short", "why_short",
                 "n_samp", "proj", "rms_dpred", "decoupled", "within", "per_res",
                 "fit_a", "fit_b", "kept")


def score_pair(arm: str, a: str, b: str, arm_a=None, arm_b=None,
               pred_a=None, pred_b=None) -> PairResult:
    """Score one pair.

    `arm_a` / `arm_b` let the two members come from DIFFERENT run directories
    (default: both from `arm`), and `pred_a` / `pred_b` replace a member's
    coordinates with an (S, N, 3) array in that member's dump atom order. Both
    exist so the contrast-guidance pilot can score INTERMEDIATE denoised
    predictions through exactly this code -- same frame, same groove atoms, same
    statistic -- instead of a second implementation that could disagree with it.
    """
    res = PairResult()
    res.a, res.b = a, b
    res.regime, res.d_xtal_lit = REGIME.get((a, b), ("unknown", float("nan")))
    res.ok, res.why = False, ""
    res.short, res.why_short = False, ""

    try:
        ra, rb = Rec(a, arm_a or arm), Rec(b, arm_b or arm)
        if pred_a is not None:
            ra.pred = np.asarray(pred_a, dtype=np.float64)
        if pred_b is not None:
            rb.pred = np.asarray(pred_b, dtype=np.float64)
    except FileNotFoundError as exc:
        res.why = f"missing dump: {exc}"
        return res

    for r in (ra, rb):
        good, msg = r.order_ok()
        if not good:
            res.why = f"{r.pid} atom order: {msg}"
            return res

    # ---- one common frame, built from groove positions resolved in BOTH ------
    ga, gb = ra.groove_map(), rb.groove_map()
    shared_g = sorted(set(ga) & set(gb))
    if len(shared_g) < MIN_GROOVE:
        res.why = f"only {len(shared_g)} shared groove CA (need {MIN_GROOVE})"
        return res
    GA = np.array([ga[k] for k in shared_g])
    GB = np.array([gb[k] for k in shared_g])
    ref = ra.true[GA]                       # A's truth groove is the common frame

    # Truth of B into A's frame.
    TB_true = kabsch(rb.true[GB], ref)
    res.fit_b = rmsd(TB_true(rb.true[GB]), ref)
    res.fit_a = 0.0

    # ---- peptide correspondence, by position --------------------------------
    pa, pb = peptide_map(ra), peptide_map(rb)
    shared_p = sorted(set(pa) & set(pb))
    if len(shared_p) < 5:
        res.why = f"only {len(shared_p)} shared peptide CA"
        return res
    PA = np.array([pa[k] for k in shared_p])
    PB = np.array([pb[k] for k in shared_p])
    res.n_pos_ca = len(shared_p)

    xa = ra.true[PA]
    xb = TB_true(rb.true[PB])
    d_xtal = xb - xa
    res.rms_xtal = float(np.sqrt((d_xtal ** 2).sum(axis=1).mean()))
    nrm = float(np.linalg.norm(d_xtal))
    if nrm < 1e-9:
        res.why = "the two crystals are identical in this frame"
        return res
    u = d_xtal / nrm
    sq = math.sqrt(len(shared_p))

    # ---- predictions into the same frame ------------------------------------
    # Blocker 8 (audit 2026-12-14): this was a silent min() with no check that the two
    # members have equal sample counts. A partner arm that produced 20 of 50 samples
    # yielded a 20-sample paired statistic printed as "20/20" in `kept`, with an SE that
    # looks tighter than it is. score_phosbench.py refuses to pool across unequal counts;
    # this scorer did not even notice. Now it says so, loudly, in the row itself.
    na, nb = len(ra.pred), len(rb.pred)
    n = min(na, nb)
    res.n_samp = n
    res.short = (na != nb)
    if res.short:
        res.why_short = f"UNEQUAL SAMPLES {a}={na} {b}={nb}, paired over {n}"

    if n < 2:
        res.why = f"only {n} samples"
        return res

    # ---- optional chemical-validity restriction -----------------------------
    # About 30% of samples at a modified site have a peptide bond outside the
    # 1.20-1.45 A covalent window (RESULT_the_defect_is_at_the_modified_bond.md),
    # so an unrestricted statistic is partly a statistic about broken geometry.
    # This project has already retracted one headline for comparing broken
    # structures against intact ones. A sample is kept only if BOTH members of
    # the pair pass, because the paired difference needs both.
    if _GATE[0]:
        from check_chem_validity import read_dump, violations
        keep = []
        for k in range(n):
            try:
                bad = violations(read_dump(a, arm, k)) or violations(read_dump(b, arm, k))
            except Exception as exc:                          # noqa: BLE001
                bad = [f"{type(exc).__name__}: {exc}"]
            if not bad:
                keep.append(k)
        res.kept = keep
        if len(keep) < 2:
            res.why = (f"only {len(keep)} of {n} samples pass the chemical-validity "
                       f"gate in both members; refusing to compute a paired "
                       f"statistic over fewer than 2")
            return res
    else:
        res.kept = list(range(n))

    # FRAME-FIT GUARD. Added 2026-12-14 after an audit found this scorer computes
    # res.fit_b, hardcodes fit_a = 0.0, prints neither, and never checks the PER-SAMPLE
    # groove fit at all -- while its sibling score_phosbench.py refuses a pair whose worst
    # per-sample fit exceeds FIT_MAX. A sample whose groove is badly predicted has its
    # peptide mapped through a meaningless frame and would still contribute to proj, the
    # SE and the sign count. Measured across every arm on disk before adding this: median
    # 0.29-0.46 A, p95 <= 0.53, worst single sample 0.598 A, and 0 of 3,800 sample-fits
    # above 1.0 -- so NO published number was affected and this guard is prophylactic.
    # It is written to be inert on that data and verified so.
    def groove_fit(r, Gidx, k):
        return rmsd(kabsch(r.pred[k][Gidx], ref)(r.pred[k][Gidx]), ref)

    bad_fit = []
    for r, Gidx in ((ra, GA), (rb, GB)):
        for k in range(min(len(ra.pred), len(rb.pred))):
            f = groove_fit(r, Gidx, k)
            if f > FIT_MAX:
                bad_fit.append((r.pid, k, f))
    if bad_fit:
        res.why = (f"{len(bad_fit)} sample(s) have a groove fit above {FIT_MAX} A "
                   f"(worst: {max(b[2] for b in bad_fit):.3f} A on "
                   f"{max(bad_fit, key=lambda b: b[2])[0]}); the peptide of such a sample is "
                   f"mapped through a frame that does not describe it, so refusing to score "
                   f"this pair rather than averaging over meaningless coordinates")
        return res

    def moved(r, Gidx, Pidx, k):
        T = kabsch(r.pred[k][Gidx], ref)
        return T(r.pred[k][Pidx])

    # Only gate-passing samples, and the SAME indices for both members, so the
    # pairing survives the restriction.
    use = res.kept
    PAk = np.stack([moved(ra, GA, PA, k) for k in use])
    PBk = np.stack([moved(rb, GB, PB, k) for k in use])
    n = len(use)

    # COUPLED: same sample index, so the noise field is shared and the only
    # difference between the two inputs is the phosphate.
    dp = PBk - PAk                                   # (n, n_pos, 3)
    res.proj = np.array([float((dp[k] * u).sum()) / sq for k in range(n)])
    res.rms_dpred = np.array([float(np.sqrt((dp[k] ** 2).sum(axis=1).mean()))
                              for k in range(n)])
    res.per_res = (dp.mean(axis=0) * u).sum(axis=1) / 1.0   # per-position, A

    # DECOUPLED: every i != j. The old, confounded estimator.
    dec = []
    for i in range(n):
        for j in range(n):
            if i != j:
                dec.append(float(((PBk[j] - PAk[i]) * u).sum()) / sq)
    res.decoupled = np.array(dec)

    # WITHIN: ensemble diversity along the same direction.
    wit = []
    for i in range(n):
        for j in range(n):
            if i != j:
                wit.append(float(((PBk[j] - PBk[i]) * u).sum()) / sq)
    res.within = np.array(wit)

    res.ok = True
    return res


def report(arm: str, results: list[PairResult]) -> None:
    print()
    print("=" * 100)
    print(f"STATE CONTRAST UNDER MATCHED NOISE   arm = {arm}")
    print("  frame      : 180 shared groove CA, every sample superposed on the pair's")
    print("               shared truth groove (one common frame, never its own truth)")
    print("  proj       : <peptide(B,k) - peptide(A,k), u> / sqrt(n_CA),  u = d_xtal/|d_xtal|")
    print("               units A, RMS-normalised so it is comparable to rms_xtal")
    print("  recovered  : mean(proj) / rms_xtal -- a regression coefficient on u, NOT a")
    print("               distance. recovered=1.0 does NOT imply the displacement was")
    print("               recovered: it constrains only the component ALONG u and leaves")
    print("               the orthogonal component free. See RESULT_displacement_vector_error.md,")
    print("               where 7ciq/7cir scores 8-18% recovery while its full-vector error is")
    print("               WORSE than predicting no motion. Quote full-vector RMSE beside it.")
    print("  (former text) 1.0 = the crystal displacement exactly,")
    print("               0.0 = no motion, negative = motion AWAY from the phospho crystal")
    print("  se         : SD(proj)/sqrt(n) ACROSS DIFFUSION SAMPLES -- and the diffusion")
    print("               sample is NOT the inferential unit for any claim about a record,")
    print("               a method or a seed (audit blocker 11, 2026-12-14). The 50 samples")
    print("               of one arm share a checkpoint, a record, a seed and a noise")
    print("               schedule, so they estimate how much THIS arm's ensemble wanders,")
    print("               not how much the result would move if the experiment were rerun.")
    print("               MEASURED, 3 seeds, scripts/analysis/between_seed.py: the between-")
    print("               seed SE is 0.6-1.3x this se, NOT the 4-6x an earlier draft of this")
    print("               legend asserted -- that figure was carried over from the audit note")
    print("               without being computed, and it is wrong. What IS true: 7ciq/7cir's")
    print("               proj is 0.337 / 0.302 / 0.155 across seeds, a between-seed SD of")
    print("               0.097 on a mean of 0.264, i.e. 37% relative. So the printed se is")
    print("               the right MAGNITUDE here by coincidence, while still being the")
    print("               wrong QUANTITY: it is the Monte-Carlo error of one arm's own mean,")
    print("               and says nothing about whether a rerun would agree. Quote the")
    print("               per-seed values themselves; do not let this se stand in for them.")
    print("  vs with    : mean(proj) / SD(within).  The state effect in units of how far")
    print("               the SAME state's ensemble wanders along the same direction.")
    print("  best/worst : the single most and least recovering SAMPLE, as a fraction of")
    print("               the crystal displacement. ORACLE vs MEAN. If `best` is large while")
    print("               `mean proj` is ~0, the generator DOES place the peptide correctly")
    print("               sometimes and the failure is SELECTION, not generation -- a")
    print("               different failure with a different fix. If `best` is also ~0 the")
    print("               conformer is absent from the sampled distribution entirely.")
    print("               NOT a success criterion: with k samples the max of k draws rises")
    print("               with k even under the null, so compare `best` against the CONTROL")
    print("               pairs' `best`, never against zero.")
    print("  varred     : SD(unpaired) / SD(paired).  What coupling actually buys. The")
    print("               two MEANS are algebraically identical -- both are")
    print("               <mean(B)-mean(A), u> -- so coupling changes the dispersion and")
    print("               the validity of the paired sign test, never the estimate.")
    print("=" * 100)

    print()
    print("RESPONSIVE / MARGINAL pairs -- the crystals really do differ, so there is")
    print("a direction to get right. Criterion: proj > 0, large, and above `within`.")
    print()
    hdr = (f"{'pair':<12} {'regime':<11} {'rms_xtal':>8} {'nCA':>4} {'mean proj':>10} "
           f"{'SE':>6} {'+/n':>6} {'sign p':>8} {'recovered':>10} {'vs with':>8} "
           f"{'varred':>7} {'|dpred|':>8} {'kept':>7} {'seen':>6} "
           f"{'best':>7} {'worst':>7}")
    print(hdr)
    print("-" * len(hdr))

    def row(r: PairResult) -> str:
        m = float(r.proj.mean())
        n = len(r.proj)
        sd = float(r.proj.std(ddof=1)) if n > 1 else float("nan")
        se = sd / math.sqrt(n) if n > 1 else float("nan")
        npos = int((r.proj > 0).sum())
        # The null that can actually fire: how many SDs of same-state ensemble
        # wander along this direction is the state difference worth?
        wsd = float(r.within.std(ddof=1)) if len(r.within) > 1 else float("nan")
        vs_within = m / wsd if wsd and np.isfinite(wsd) and wsd > 1e-9 else float("nan")
        # Variance reduction from pairing: the dispersion of the unpaired
        # estimator over the dispersion of the paired one. This, not a shift in
        # the mean, is what coupling buys.
        dsd = float(r.decoupled.std(ddof=1)) if len(r.decoupled) > 1 else float("nan")
        varred = dsd / sd if sd and np.isfinite(sd) and sd > 1e-9 else float("nan")
        warn = f"  !! {r.why_short}" if getattr(r, "short", False) else ""
        return (f"{r.a}/{r.b:<7} {r.regime:<11} {r.rms_xtal:>8.3f} {r.n_pos_ca:>4} "
                f"{m:>10.3f} {se:>6.3f} {npos:>3}/{n:<2} "
                f"{sign_p(npos, n):>8.4f} {m / r.rms_xtal:>10.3f} "
                f"{vs_within:>8.2f} {varred:>7.2f} "
                f"{float(r.rms_dpred.mean()):>8.3f} "
                f"{len(r.kept)}/{r.n_samp:<3} "
                f"{seen_in_training(r.a, r.b):>6} "
                f"{float(r.proj.max()) / r.rms_xtal:>7.3f} "
                f"{float(r.proj.min()) / r.rms_xtal:>7.3f}" + warn)

    hot = [r for r in results if r.ok and r.regime in ("responsive", "marginal")]
    cold = [r for r in results if r.ok and r.regime in ("control", "borderline")]
    for r in sorted(hot, key=lambda x: -x.rms_xtal):
        print(row(r))

    print()
    print("CONTROL pairs -- phosphorylation does NOT rearrange these peptides")
    print(f"(both deposits agree to within the {FLOOR_LO}-0.870 A crystal-form floor).")
    print("Criterion is INVERTED: |dpred| must stay small. `recovered` is not")
    print("meaningful here, because there is no real direction to recover.")
    print()
    print(hdr)
    print("-" * len(hdr))
    for r in sorted(cold, key=lambda x: -x.rms_xtal):
        print(row(r))

    skipped = [r for r in results if not r.ok]
    if skipped:
        print()
        print("NOT SCORED:")
        for r in skipped:
            print(f"  {r.a}/{r.b}: {r.why}")

    # ---- the specificity comparison, stated as one number -------------------
    if hot and cold:
        h = float(np.mean([r.rms_dpred.mean() for r in hot]))
        c = float(np.mean([r.rms_dpred.mean() for r in cold]))
        print()
        print("SPECIFICITY (the whole point of carrying the controls):")
        print(f"  mean |dpred| on responsive/marginal pairs : {h:.3f} A  (n={len(hot)})")
        print(f"  mean |dpred| on control pairs             : {c:.3f} A  (n={len(cold)})")
        if c > 1e-9:
            print(f"  ratio                                     : {h / c:.2f}x")
        print("  A model that reads the phosphate CORRECTLY moves the peptide where the")
        print("  crystals move and leaves it alone where they do not, so this ratio should")
        print("  exceed 1. A ratio near 1 means any motion produced is indiscriminate.")

    # ---- per-residue, because a field statistic can ride on one position ----
    print()
    print("PER-POSITION mean projection (A), responsive/marginal pairs only.")
    print("STRATEGY_four_fixes_assessed.md flagged that a whole-field cosine can be")
    print("carried by a single well-placed residue; this is that check.")
    for r in sorted(hot, key=lambda x: -x.rms_xtal):
        cells = " ".join(f"{v:+6.2f}" for v in r.per_res)
        print(f"  {r.a}/{r.b:<7} P1..P{r.n_pos_ca}: {cells}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("arm")
    ap.add_argument("--chem-gate", action="store_true",
                    help="keep only samples where BOTH members pass the covalent-"
                         "bond gate (see RESULT_the_defect_is_at_the_modified_bond.md)")
    ap.add_argument("--compare", default=None,
                    help="an UNKEYED arm, scored the same way for contrast")
    args = ap.parse_args()
    _GATE[0] = bool(args.chem_gate)

    print(__doc__)
    print("SAMPLE SET: " + ("chemically valid samples only (--chem-gate)"
                           if _GATE[0] else "ALL samples (no validity gate)"))
    for arm in [args.arm] + ([args.compare] if args.compare else []):
        if not os.path.isdir(os.path.join(arm, "structures")):
            print(f"!! {arm}/structures not found")
            return 1
        results = [score_pair(arm, a, b) for a, b in PAIRS]
        report(arm, results)
        if args.compare:
            print()
            print("NOTE on the comparison arm: without keyed noise the 'coupled' column")
            print("is not coupled at all -- sample k of the two records had unrelated")
            print("noise -- so its `proj` column is an unpaired difference and should be")
            print("read as a second copy of `decoup`, not as a state contrast.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
