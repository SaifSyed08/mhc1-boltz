#!/usr/bin/env python3
"""Five standing checks that every bound/comparison claim in reports/ must pass.

WHY THIS FILE EXISTS. On 2026-12-08 the project published "no single-conformation
predictor can beat 0.655 A, and the best checkpoint achieves 0.656 A" and
retracted it the same day. An independent audit found it wrong four ways, and
three of the four were the same class of error:

  1. a MEAN was compared against a MEDIAN (0.655 was a mean of per-record
     floors; the median was 0.457);
  2. the two sides of the comparison came from DIFFERENT RECORD SETS (the model
     number was a global median from reports/RESULT_dataset_structure.md, not
     the 26 records the floor was computed on);
  3. the floor divided by n-1 instead of n -- the 1-medoid COST, which excludes
     the candidate's own zero distance. For a two-member family that overstates
     the achievable mean error by exactly 2x, and 58 of 83 families had n=2;
  4. and the one that should have been caught in a minute: 7 to 12 of the 26
     records SCORED BELOW THEIR OWN FAMILY FLOOR. A bound that 46% of its
     records beat is not a bound.

None of these needed new data to catch. Each is one line. So they are one line
now, and anything in reports/ that states a bound or a two-number comparison
calls them before the number is written down.

Import them:
    from claim_checks import check_bound, check_self_distance, check_comparable
or run the self-test:
    python3 scripts/claim_checks.py
"""

from __future__ import annotations

import math
import statistics
from collections.abc import Mapping, Sequence


class ClaimError(AssertionError):
    """A claim failed a standing check. The message names the fix, not the rule."""


# ---------------------------------------------------------------------------
# CHECK 1: does anything beat the bound?
# ---------------------------------------------------------------------------
def check_bound(bound: Mapping[str, float], achieved: Mapping[str, float],
                *, label: str = "bound", tol: float = 1e-9,
                allow: int = 0) -> list[str]:
    """Fail if any record's achieved value is below the bound claimed for it.

    `bound` and `achieved` are keyed by record id. Only the intersection is
    checked, and the intersection is reported, because a bound computed on one
    record set and an achievement on another is check_comparable's problem.

    `allow` exists for a bound that is genuinely probabilistic (a CI edge, a
    sampled estimate) where a small number of crossings is expected and the
    report says so. The DEFAULT IS ZERO: a deterministic bound like an
    irreducible-deposit floor must never be crossed, and if it is, the bound is
    wrong -- not the data.
    """
    shared = sorted(set(bound) & set(achieved))
    if not shared:
        raise ClaimError(f"{label}: bound and achieved share no records "
                         f"({len(bound)} vs {len(achieved)} keys) -- "
                         f"you are about to compare two different experiments")
    beaten = [(r, achieved[r], bound[r]) for r in shared
              if achieved[r] < bound[r] - tol]
    lines = [f"{label}: {len(shared)} shared records, "
             f"{len(beaten)} beat the bound"]
    for r, a, b in sorted(beaten, key=lambda t: t[1] - t[2])[:10]:
        lines.append(f"    {r}: achieved {a:.3f} < bound {b:.3f}  "
                     f"({b - a:.3f} below)")
    if len(beaten) > allow:
        raise ClaimError("\n".join(
            lines + [f"  -> {len(beaten)} of {len(shared)} records beat a bound "
                     f"that allows {allow}. It is not a bound. Fix the "
                     f"computation before writing the number down."]))
    return lines


# ---------------------------------------------------------------------------
# CHECK 2: is the self-distance in the average?
# ---------------------------------------------------------------------------
def best_single_conformation(dist: Sequence[Sequence[float]]) -> tuple[int, float]:
    """The floor: min over candidates p of the MEAN distance from p to ALL members.

    `dist` is a full square symmetric matrix with a zero diagonal. The mean is
    over n members INCLUDING p itself, whose distance is 0, because the quantity
    being bounded is "the mean error a single predicted conformation makes over
    this family" and that family includes the member it sits on.

    The 1-medoid cost, sum_{o != p} / (n-1), is a different quantity and is
    larger by n/(n-1). For n=2 it is exactly 2x. Do not use it as a floor.
    """
    n = len(dist)
    if n == 0:
        raise ClaimError("empty distance matrix")
    for i, row in enumerate(dist):
        if len(row) != n:
            raise ClaimError(f"distance matrix is not square: row {i} has "
                             f"{len(row)} entries, expected {n}")
        if abs(row[i]) > 1e-9:
            raise ClaimError(f"distance matrix diagonal is not zero at {i} "
                             f"({row[i]}). The self-distance MUST be present "
                             f"and zero, or the denominator is wrong.")
    costs = [statistics.fmean(dist[p]) for p in range(n)]
    best = min(range(n), key=costs.__getitem__)
    return best, costs[best]


def check_self_distance(dist: Sequence[Sequence[float]], claimed: float,
                        *, label: str = "floor", rtol: float = 1e-6) -> list[str]:
    """Fail if `claimed` matches the n-1 denominator instead of n.

    This catches the exact error made on 2026-12-08: it recomputes the floor
    both ways and tells you which one the claimed number is.
    """
    n = len(dist)
    _, correct = best_single_conformation(dist)
    if n > 1:
        medoid = min(statistics.fmean([d for j, d in enumerate(dist[p]) if j != p])
                     for p in range(n))
    else:
        medoid = 0.0
    lines = [f"{label}: n={n}  correct (divide by n) {correct:.4f}  "
             f"1-medoid cost (divide by n-1) {medoid:.4f}"]
    if n > 1 and math.isclose(claimed, medoid, rel_tol=rtol) and not \
            math.isclose(claimed, correct, rel_tol=rtol):
        raise ClaimError("\n".join(lines + [
            f"  -> claimed {claimed:.4f} is the 1-medoid COST, which divides by "
            f"n-1 and so EXCLUDES the candidate's own zero distance. It "
            f"overstates the achievable mean error by n/(n-1) = "
            f"{n / (n - 1):.3f}x. Use {correct:.4f}."]))
    if not math.isclose(claimed, correct, rel_tol=1e-4):
        raise ClaimError("\n".join(lines + [
            f"  -> claimed {claimed:.4f} matches neither denominator. "
            f"Something else is wrong."]))
    return lines


# ---------------------------------------------------------------------------
# CHECK 3: is the comparison mean-to-mean on the same records?
# ---------------------------------------------------------------------------
def check_comparable(left: Mapping[str, float], right: Mapping[str, float],
                     *, left_name: str = "left", right_name: str = "right",
                     left_stat: str = "mean", right_stat: str = "mean",
                     require_identical_records: bool = True) -> list[str]:
    """Fail if two sides of a published comparison are not actually comparable.

    Two ways a comparison here has already gone wrong:
      * one side a mean, the other a median -- so `left_stat` and `right_stat`
        must be the same string, and the caller has to say which they are;
      * one side computed over 26 records, the other over 99 -- so by default
        the key sets must be IDENTICAL, not merely overlapping.

    Returns the lines to paste into the report, including the statistic name and
    the record count, so the published table carries its own provenance.
    """
    if left_stat != right_stat:
        raise ClaimError(
            f"comparing {left_name} ({left_stat}) against {right_name} "
            f"({right_stat}). A mean and a median are not comparable. "
            f"Recompute one side with the other's statistic.")
    lk, rk = set(left), set(right)
    if require_identical_records and lk != rk:
        only_l, only_r = sorted(lk - rk), sorted(rk - lk)
        raise ClaimError(
            f"{left_name} has {len(lk)} records, {right_name} has {len(rk)}, "
            f"and they are not the same set.\n"
            f"    only in {left_name} ({len(only_l)}): {', '.join(only_l[:8])}"
            f"{' ...' if len(only_l) > 8 else ''}\n"
            f"    only in {right_name} ({len(only_r)}): {', '.join(only_r[:8])}"
            f"{' ...' if len(only_r) > 8 else ''}\n"
            f"  -> restrict both sides to the intersection "
            f"({len(lk & rk)} records) and recompute, or say in the report "
            f"that the two numbers describe different sets.")
    shared = sorted(lk & rk)
    agg = statistics.fmean if left_stat == "mean" else statistics.median
    lv, rv = agg([left[r] for r in shared]), agg([right[r] for r in shared])
    return [f"{left_name} {left_stat} {lv:.4f} vs {right_name} {right_stat} "
            f"{rv:.4f} over the SAME {len(shared)} records "
            f"(difference {rv - lv:+.4f})"]


# ---------------------------------------------------------------------------
# CHECK 4: does the n printed in a row match the n it was computed over?
# ---------------------------------------------------------------------------
def check_row(n_claimed: int, used: Sequence | Mapping | int,
              *, label: str = "row") -> list[str]:
    """Fail if a table row's stated count differs from what produced its numbers.

    Added 2026-12-08 after the second EPR audit. The published table read
    "all 99 | 99 records / 69 peptides" beside a clustered median of
    "-0.255 (53/70)": the count column had been hand-edited to the corrected
    69-cluster value while the statistic beside it was left at the buggy
    70-cluster one. check_comparable cannot see this, because it keys on record
    ids and never looks at the number a human typed into the row.

    The same row also read "clean held-out | 51 / 41", a combination NEITHER
    clustering produces (the buggy one gives 51/42, the corrected one 50/41).
    An impossible pair like that is the signature of a partially applied fix.
    """
    n_used = used if isinstance(used, int) else len(used)
    lines = [f"{label}: printed n={n_claimed}, computed over n={n_used}"]
    if n_claimed != n_used:
        raise ClaimError("\n".join(lines + [
            f"  -> the row says {n_claimed} but its numbers came from "
            f"{n_used}. Either the count or the statistic is stale; a "
            f"partially applied fix leaves exactly this signature."]))
    return lines


# ---------------------------------------------------------------------------
# CHECK 5: are the point estimate and its CI the same estimand?
# ---------------------------------------------------------------------------
def check_estimand(point_name: str, ci_name: str,
                   *, label: str = "interval") -> list[str]:
    """Fail if a point estimate is quoted with a CI for a different statistic.

    Added 2026-12-08. The EPR table's point estimate was the CLUSTERED median
    (median of per-peptide means) while its CI was a percentile interval for the
    POOLED-RECORD median. Two different estimands, so the interval does not
    describe the number it sits next to. Here the mismatch happened to be
    conservative -- bootstrapping the printed statistic gave an upper bound 2.5x
    further from zero -- which is worse, not better: it meant a real result was
    being talked down for a reason that was not real.

    This check is deliberately about NAMES, not numbers. Nothing in the data
    reveals which estimand a bootstrap targeted; only the caller knows, so the
    caller has to say, and the two strings have to match.
    """
    lines = [f"{label}: point estimate is '{point_name}', CI is for '{ci_name}'"]
    if point_name != ci_name:
        raise ClaimError("\n".join(lines + [
            f"  -> the interval does not describe the number beside it. "
            f"Bootstrap the statistic you actually print ('{point_name}'), or "
            f"print the statistic the interval describes ('{ci_name}')."]))
    return lines


# ---------------------------------------------------------------------------
# Self-test: every case below is a real error this project made.
# ---------------------------------------------------------------------------
def _selftest() -> int:
    failures = 0

    def expect_raise(what, fn):
        nonlocal failures
        try:
            fn()
        except ClaimError as e:
            print(f"  caught {what}:\n    " + str(e).replace("\n", "\n    "))
            return
        failures += 1
        print(f"  !! MISSED {what}")

    def expect_ok(what, fn):
        nonlocal failures
        try:
            for line in fn():
                print(f"  ok {what}: {line}")
        except ClaimError as e:
            failures += 1
            print(f"  !! FALSE ALARM on {what}: {e}")

    print("CHECK 1 -- does anything beat the bound?")
    # The real shape of the 2026-12-08 failure: 7DYN scored 0.38 against a
    # family floor of 2.06.
    expect_raise("a bound 2 of 4 records beat", lambda: check_bound(
        {"7dyn": 2.06, "7cir": 0.90, "7ciq": 0.50, "7cis": 0.40},
        {"7dyn": 0.38, "7cir": 0.72, "7ciq": 0.61, "7cis": 0.55},
        label="deposited floor"))
    expect_ok("a bound nothing beats", lambda: check_bound(
        {"7dyn": 0.30, "7cir": 0.40}, {"7dyn": 0.38, "7cir": 0.72},
        label="deposited floor"))
    expect_raise("bound and achieved sharing no records", lambda: check_bound(
        {"a": 1.0}, {"b": 2.0}))

    print("\nCHECK 2 -- is the self-distance in the average?")
    # Two deposits 2.55 A apart (the RRFSRSPIRR spread). A single conformation
    # placed on one of them averages 1.275 A, not 2.55 A.
    two = [[0.0, 2.55], [2.55, 0.0]]
    expect_ok("the n denominator on a 2-member family",
              lambda: check_self_distance(two, 1.275, label="RRFSRSPIRR floor"))
    expect_raise("the n-1 denominator on a 2-member family",
                 lambda: check_self_distance(two, 2.55, label="RRFSRSPIRR floor"))
    expect_raise("a non-zero diagonal", lambda: check_self_distance(
        [[0.1, 2.55], [2.55, 0.0]], 1.275))
    best, cost = best_single_conformation(
        [[0.0, 1.0, 3.0], [1.0, 0.0, 2.5], [3.0, 2.5, 0.0]])
    print(f"  ok 3-member family: best member {best}, floor {cost:.4f} "
          f"(= (1.0+0.0+2.5)/3)")
    assert math.isclose(cost, 3.5 / 3), cost

    print("\nCHECK 3 -- is the comparison mean-to-mean on the same records?")
    floor = {"a": 0.30, "b": 0.50, "c": 0.40}
    model = {"a": 0.70, "b": 0.90, "c": 0.75}
    expect_ok("mean vs mean on 3 shared records", lambda: check_comparable(
        floor, model, left_name="floor", right_name="model"))
    expect_raise("mean vs median", lambda: check_comparable(
        floor, model, left_name="floor", right_name="model",
        left_stat="mean", right_stat="median"))
    expect_raise("26 records vs 99", lambda: check_comparable(
        floor, dict(model, d=0.6, e=0.8), left_name="floor", right_name="model"))

    print("\nCHECK 4 -- does the printed n match the computed n?")
    # The real shape: "all 99 | 99 / 69" printed beside a median from 70 clusters.
    expect_ok("a row whose count matches",
              lambda: check_row(69, 69, label="all 99 clustered"))
    expect_raise("a count edited to 69 beside a statistic from 70",
                 lambda: check_row(69, 70, label="all 99 clustered"))
    # "clean held-out | 51 / 41" is impossible under either clustering.
    expect_raise("an impossible 51/41 against the corrected 50/41",
                 lambda: check_row(51, 50, label="clean held-out records"))

    print("\nCHECK 5 -- is the CI for the statistic actually printed?")
    expect_ok("matched estimands", lambda: check_estimand(
        "clustered median", "clustered median", label="clean held-out"))
    expect_raise("a clustered median quoted with a pooled-record CI",
                 lambda: check_estimand("clustered median",
                                        "pooled-record median",
                                        label="clean held-out"))

    print()
    if failures:
        print(f"SELF-TEST FAILED: {failures} case(s)")
    else:
        print("SELF-TEST PASSED: all five checks fire on the real errors and "
              "stay quiet on the correct versions.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(_selftest())
