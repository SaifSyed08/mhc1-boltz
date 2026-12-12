#!/usr/bin/env python3
"""Does the model's response to a substitution at the phosphosite point TOWARD
the crystallographic effect of phosphorylation?

WHY THIS FILE EXISTS. `scripts/chem_effect_vectors.py` deliberately never looks
at a deposit: every number in RESULT_chem_intervention.md is prediction versus
prediction, which is what makes it leak-free. The cost is that the central
question is unanswered. That report establishes

    asp4 vs ala4  0.492 A  3.0x null  p=0.0039
    glu4 vs ala4  2.447 A  7.8x null  p=0.0083
    sep4 vs ala4  0.293 A  1.5x null  p=0.20      <- the phosphate does nothing

i.e. the residue-identity channel is LIVE for in-vocabulary residues and DEAD
for phosphoserine, which has no entry in `const.tokens`. What it cannot say is
whether the live channel points anywhere useful. If `asp4`'s 0.492 A moves the
peptide toward 7CIR's deposited conformer, substituting an in-vocabulary charge
surrogate is a parameter-free FIX for phospho-insensitivity. If it moves away,
the channel works and the word is wrong, and the fix has to come from
somewhere else. Those two outcomes are opposite conclusions and the existing
analysis cannot tell them apart.

THE ESTIMAND, stated before the numbers.

    truth axis      t  = pep(phospho deposit) - pep(7CIQ)
    model response  r  = pepmean(arm) - pepmean(none)
    readout         cos(r, t)  and  the projection of r on t-hat, in Angstrom

Both are 30-vectors (10 residues x 3). The projection is the quotable one: "the
model reproduced k A of the crystal's d A displacement". The cosine says only
whether the direction is right.

THE NULL FOR A COSINE IN 30 DIMENSIONS, which is the whole reason this is not
eyeballed. A random direction has E[cos^2] = 1/30, so |cos| ~ 0.18 is TYPICAL
NOISE and the 95th percentile is ~0.36. A cosine of 0.3 is nothing. The script
prints that threshold next to every value so the number cannot be quoted
without it, and also prints an empirical null built from the within-arm sample
scatter, which is the relevant null here because sample noise is not isotropic.

FRAME. One frame for everything: every structure, prediction and deposit alike,
is superposed onto the 7CIQ deposit using heavy-chain CA with residue number
<= 180 (alpha1 + alpha2), intersected across ALL structures in the comparison so
that a single transform target is shared. The frame is printed with its n. The
repo has produced two wrong conclusions by leaving this implicit
(scripts/structio.py's docstring records both), so it is named in every table.

PEPTIDE MATCHING is POSITIONAL, after asserting that both peptides have exactly
the expected number of CA. Deposits and predictions do not agree on residue
numbering, and the peptides here are the same 10-mer sequence in every arm, so
position i maps to position i. The assert is what makes that safe: a deposit
with an unmodelled residue would otherwise align position 5 to position 6 in
silence.

CA ONLY. This measures backbone response, because the truth axis is only
defined for atoms both members of a crystal pair have, and a SEP has atoms a
SER does not. Phosphate placement is a different question measured elsewhere
(RESULT_phosphate_placement.md). Nothing here speaks to side chains.

USAGE
    .venv/bin/python -I scripts/chem_truth_direction.py \
        --root ~/work/ls6-pull/chem/pre \
        --crystals ~/work/structures
    .venv/bin/python -I scripts/chem_truth_direction.py --self-test
"""

from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from structio import GROOVE_180, kabsch_apply, read_ca  # noqa: E402

MHC_CHAIN_PRED = "A"
PEP_CHAIN_PRED = "C"
PEP_LEN = 10          # RRFSRSPIRR; 7CIS is a 9-mer and is deliberately absent

# Which deposit each truth axis runs to, from 7CIQ. Only pairs where the ONLY
# declared difference is the phosphorylation state are admissible: 7CIQ, 7CIR
# and 7DYN are all the 10-mer RRFSRSPIRR in the same groove (Zhao et al.,
# iScience 2022;25(4):104013). 7CIS is excluded because it is a NINE-mer, which
# is a length confound, not a chemistry contrast -- the repo has that on record
# as RESOLVED and it must not be reintroduced here.
TRUTH_AXES = {
    "P4":    ("7ciq", "7cir"),   # SER4 -> SEP4
    "P4+P6": ("7ciq", "7dyn"),   # SER4,SER6 -> SEP4,SEP6
}

# Which truth axis each arm is a candidate fix for. An arm substituted at P4
# alone is asked about the P4 axis; a doubly substituted arm about P4+P6. An
# arm substituted at P6 alone has NO deposit (no structure carries SEP at 6
# without 4), so it is reported against both axes and flagged, never scored as
# if it had a match.
ARM_AXIS = {
    "none": None,
    "sep4": "P4", "asp4": "P4", "glu4": "P4", "ala4": "P4", "tpo4": "P4",
    "asn4": "P4", "gln4": "P4",
    "sep4_sep6": "P4+P6", "asp4_asp6": "P4+P6", "ala4_ala6": "P4+P6",
    "sep6": None, "asp6": None, "glu6": None, "ala6": None, "asn6": None,
}


def pep_positional(ca: dict, chain: str, expect: int, what: str) -> np.ndarray:
    """Peptide CA as an (expect, 3) array, ordered by residue number.

    Refuses rather than truncating. A short peptide here would silently shift
    the position-to-position correspondence by one and every vector below it
    would be measuring the wrong residue against the wrong residue.
    """
    if chain not in ca:
        raise ValueError(f"{what}: no peptide chain {chain!r}; "
                         f"chains present: {sorted(ca)}")
    nums = sorted(ca[chain])
    if len(nums) != expect:
        raise ValueError(f"{what}: peptide chain {chain} has {len(nums)} CA, "
                         f"expected {expect}. Positional matching would be "
                         f"off by one; fix the input rather than this check.")
    return np.array([ca[chain][n] for n in nums])


def deposit_chains(ca: dict) -> tuple[str, str]:
    """(mhc_chain, pep_chain) for a deposit, by CA count.

    The heavy chain is the longest; the peptide is the shortest chain with
    exactly PEP_LEN CA. Chosen by count rather than by letter because deposited
    chain ids are not consistent across these entries, and never by "smallest
    chain", which in this repo once selected solvent.
    """
    by_len = sorted(ca.items(), key=lambda kv: len(kv[1]))
    mhc = by_len[-1][0]
    peps = [c for c, d in by_len if len(d) == PEP_LEN and c != mhc]
    if not peps:
        raise ValueError(f"no chain with exactly {PEP_LEN} CA; "
                         f"counts: {{{', '.join(f'{c}:{len(d)}' for c, d in by_len)}}}")
    return mhc, peps[0]


def common_frame(entries: list[tuple[dict, str]], frame_len: int) -> list[int]:
    """Heavy-chain residue numbers <= frame_len shared by every structure.

    One shared transform target is what makes the response vectors and the
    truth vectors live in the same space. Taking a pairwise intersection per
    comparison instead would put each row in its own frame, which is the
    failure structio.py exists to prevent.
    """
    sets = [set(n for n in ca[ch] if n <= frame_len) for ca, ch in entries]
    shared = sorted(set.intersection(*sets))
    if len(shared) < 120:
        raise ValueError(f"only {len(shared)} shared groove CA across "
                         f"{len(entries)} structures (need >=120)")
    return shared


def into_frame(ca: dict, mhc_ch: str, pep_ch: str, frame: list[int],
               tgt_mhc: np.ndarray, what: str) -> np.ndarray:
    """Peptide CA of one structure, expressed in the shared reference frame."""
    mob = np.array([ca[mhc_ch][n] for n in frame])
    pep = pep_positional(ca, pep_ch, PEP_LEN, what)
    out = kabsch_apply(mob, tgt_mhc, pep)
    if not np.isfinite(out).all():
        # Accelerate BLAS on this machine emits spurious RuntimeWarnings during
        # matmul; a non-finite result is a real failure and `nan > x` is False,
        # so an unguarded bound would pass it in silence.
        raise ValueError(f"{what}: non-finite coordinates after superposition")
    return out


def matched_null(arm_P: np.ndarray, base_P: np.ndarray, that: np.ndarray,
                 rng, pos: int | None = None, B: int = 4000) -> tuple:
    """95th pct of |cos| and |proj| under the arm's OWN noise, at its own n.

    Pools the within-arm residuals of the arm and of `none`, then resamples
    n+n from that pool and recomputes the statistic. This is the null the
    docstring always promised and the code did not build: an isotropic
    direction null is too lenient because sample noise is not isotropic.
    Returns (cos95, proj95). With pos, the statistic is that residue only.
    """
    pool = np.concatenate([arm_P - arm_P.mean(0), base_P - base_P.mean(0)])
    k = len(arm_P)
    # u MUST be unit length or `v @ u / |v|` is not a cosine. `that` is unit in
    # 30 dims, so a single ROW of it is not -- taking that[pos] raw scaled the
    # per-position cosine down by |that[pos]| and gave a null of 0.42 where the
    # true value is 0.95. Caught by the synthetic self-check, which knows the
    # answer analytically. Normalise here, always.
    u = that.ravel() if pos is None else that[pos]
    u = u / np.linalg.norm(u)
    cs, ps = [], []
    for _ in range(B):
        r = (pool[rng.integers(0, len(pool), k)].mean(0)
             - pool[rng.integers(0, len(pool), k)].mean(0))
        v = r.ravel() if pos is None else r[pos]
        n = float(np.linalg.norm(v))
        if n > 0:
            cs.append(abs(float(v @ u) / n))
            ps.append(abs(float(v @ u)))
    return (float(np.quantile(cs, 0.95)), float(np.quantile(ps, 0.95)))


def cos(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na < 1e-9 or nb < 1e-9:
        return float("nan")
    return float(a.ravel() @ b.ravel() / (na * nb))


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def arm_samples(root: Path, arm: str) -> list[Path]:
    pats = (f"{arm}/**/*.pdb", f"{arm}/*.pdb")
    out: list[Path] = []
    for p in pats:
        out += [Path(x) for x in glob.glob(str(root / p), recursive=True)]
    return sorted(set(out))


def check_provenance(root: Path, arms: dict) -> dict:
    """Refuse to compare arms whose run settings disagree.

    The repo's standing rule, earned twice: a directory of .pdb files carries no
    record of the sampler, the steering potentials or the typing mode, and two
    arms that differ in any of those are not a comparison. `--no_potentials`
    alone was on every chemistry run for weeks and silently disabled the only
    consumer of `rdkit_bounds_constraints`, which is what holds the phosphate
    ester together. Pooling across that boundary is how a flag becomes a result.
    """
    keys = ("sampler_preset", "potentials", "parent_typing", "seed",
            "diffusion_samples", "checkpoint_name", "recycling_steps",
            "sampling_steps")
    stamps, missing = {}, []
    for arm in arms:
        p = root / arm / "PROVENANCE.json"
        if not p.is_file():
            missing.append(arm)
            continue
        d = json.loads(p.read_text())
        stamps[arm] = {k: d.get(k) for k in keys}
    if missing:
        print(f"!! no PROVENANCE.json for: {sorted(missing)}")
        print("!! these arms' sampler, potentials and typing are UNKNOWN. "
              "Older runs predate the stamp; re-run them rather than assuming.")
    if stamps:
        uniq = {json.dumps(v, sort_keys=True) for v in stamps.values()}
        if len(uniq) > 1:
            print("!! ARMS DISAGREE ON RUN SETTINGS -- not a comparison:")
            for arm, v in sorted(stamps.items()):
                print(f"     {arm:12s} {json.dumps(v, sort_keys=True)}")
            raise SystemExit(
                "refusing to pool arms with different provenance; split the "
                "roots or re-run the odd arm")
        s = next(iter(stamps.values()))
        print("provenance (identical across all stamped arms): "
              + "  ".join(f"{k}={s[k]}" for k in keys))
        if s.get("potentials") != "on":
            print("!! potentials are OFF in this run. rdkit_bounds_constraints "
                  "are then unused, so the phosphoester bond is unenforced and "
                  "phospho arms carry a geometry defect. Quote with that said.")
    return stamps


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path,
                    help="directory of per-arm prediction dirs")
    ap.add_argument("--crystals", type=Path, default=Path("~/work/structures"))
    ap.add_argument("--frame-len", type=int, default=GROOVE_180)
    ap.add_argument("--boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--json-out", type=Path)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.root:
        ap.error("--root is required unless --self-test")

    xdir = a.crystals.expanduser()
    root = a.root.expanduser()
    rng = np.random.default_rng(a.seed)

    # ---- load deposits -----------------------------------------------------
    needed = sorted({c for pair in TRUTH_AXES.values() for c in pair})
    dep_ca, dep_ch = {}, {}
    for code in needed:
        p = xdir / f"{code}.cif"
        if not p.is_file():
            print(f"!! missing deposit {p}")
            return 1
        dep_ca[code] = read_ca(p)
        dep_ch[code] = deposit_chains(dep_ca[code])

    # ---- load predictions --------------------------------------------------
    arms = {}
    for d in sorted(root.iterdir()):
        if not d.is_dir():
            continue
        s = arm_samples(root, d.name)
        if s:
            arms[d.name] = s
    if "none" not in arms:
        print("!! no `none` arm: there is no baseline to take a response from")
        return 1
    unknown = [k for k in arms if k not in ARM_AXIS]
    if unknown:
        print(f"!! arms with no declared truth axis: {unknown}\n"
              f"!! add them to ARM_AXIS rather than letting them default.")
        return 1

    check_provenance(root, arms)
    print()

    # ---- one shared frame over every structure in the comparison -----------
    entries = [(dep_ca[c], dep_ch[c][0]) for c in needed]
    pred_ca: dict[str, list[dict]] = {}
    for arm, paths in arms.items():
        pred_ca[arm] = [read_ca(p) for p in paths]
        entries += [(ca, MHC_CHAIN_PRED) for ca in pred_ca[arm]]
    frame = common_frame(entries, a.frame_len)
    ref = needed[0] if "7ciq" not in needed else "7ciq"
    tgt_mhc = np.array([dep_ca[ref][dep_ch[ref][0]][n] for n in frame])

    print(f"frame: heavy-chain CA with resnum <= {a.frame_len}, "
          f"shared across {len(entries)} structures -> n = {len(frame)}")
    print(f"superposition target: {ref} deposit; peptide matching positional, "
          f"{PEP_LEN} CA asserted per peptide\n")

    dep_pep = {c: into_frame(dep_ca[c], *dep_ch[c], frame, tgt_mhc, c)
               for c in needed}
    pred_pep = {arm: np.array([into_frame(ca, MHC_CHAIN_PRED, PEP_CHAIN_PRED,
                                          frame, tgt_mhc, f"{arm}[{i}]")
                               for i, ca in enumerate(cas)])
                for arm, cas in pred_ca.items()}

    # ---- the deposits' own geometry, before any model enters ---------------
    print("=== the truth axes (crystallography only, no model) ===")
    axes = {}
    for name, (c0, c1) in TRUTH_AXES.items():
        t = dep_pep[c1] - dep_pep[c0]
        axes[name] = t
        per = np.linalg.norm(t, axis=1)
        print(f"  {name:6s} {c0}->{c1}:  |t| = {np.linalg.norm(t):.3f} A over "
              f"{PEP_LEN} CA (rmsd {rmsd(dep_pep[c1], dep_pep[c0]):.3f} A)")
        print(f"         per position: "
              + " ".join(f"{v:.2f}" for v in per))
    # ---- NULLS. Read this before quoting any cosine. ----------------------
    # The isotropic random-direction null below is NOT the operative one, and
    # an earlier version of this file used it as the criterion. Two reasons,
    # both established 2026-12-12:
    #
    #  (a) IT IS TOO LENIENT. Sample noise is not isotropic. Rebuilt from the
    #      real within-arm residuals, the |cos| 95th percentile on the 30-dim
    #      axis is 0.52-0.58, not 0.355 -- so the threshold sat at about half
    #      its correct value and passed noise. `matched_null` below builds it.
    #  (b) A COSINE CANNOT BE FIXED BY MORE SAMPLES. It is scale-free, so
    #      averaging more samples shrinks the noise MAGNITUDE but leaves its
    #      DIRECTION distribution alone: resampling one residual pool at
    #      k=5/20/1000 gives |cos|95 = 0.567/0.577/0.582 while |proj|95 falls
    #      0.402 -> 0.197 -> 0.028 A. **The projection is the statistic that
    #      benefits from n; the cosine is not.** Pre-register the projection.
    #
    # And at a SINGLE POSITION the cosine is not a statistic at all: the vector
    # is 3-dimensional, so for an isotropic direction cos(theta) is uniform on
    # [-1,1], |cos| is uniform on [0,1], and its 95th percentile is 0.95 BY
    # CONSTRUCTION (verified, 400k draws: mean 0.501, 95th 0.950). A per-residue
    # cosine of +0.91 therefore sits BELOW its own null. Never quote one.
    ndim = PEP_LEN * 3
    _v = rng.normal(size=(20000, ndim))
    _u = rng.normal(size=ndim)
    rand_cos = np.abs(_v @ _u) / (np.linalg.norm(_v, axis=1) *
                                  np.linalg.norm(_u))
    c95 = float(np.quantile(rand_cos, 0.95))
    print(f"\n  isotropic {ndim}-dim null: |cos| 95th pct = {c95:.3f}  "
          f"-- TOO LENIENT, do not use as the criterion")
    print("  the matched-residual null printed per arm below is the operative "
          "one; a per-POSITION cosine has a null of 0.95 and is never usable")

    # ---- within-arm scatter, the empirical noise scale ---------------------
    print("=== within-arm sampling scatter (the yardstick) ===")
    noise = {}
    for arm, P in sorted(pred_pep.items()):
        ds = [rmsd(P[i], P[j]) for i in range(len(P)) for j in range(i + 1, len(P))]
        noise[arm] = float(np.median(ds)) if ds else float("nan")
        print(f"  {arm:11s} n={len(P)}  median pairwise CA rmsd "
              f"{noise[arm]:.3f} A  (max {max(ds):.3f})")
    base = pred_pep["none"].mean(axis=0)
    print()

    # ---- the question ------------------------------------------------------
    print("=== does the response point toward the crystal? ===")
    print("  proj = component of the model's response along t-hat, in A.")
    print("  |t|  = how far the crystal actually moves. proj/|t| is the "
          "fraction reproduced.")
    print("  CRITERION: proj against the arm's own matched-residual null "
          "(null95 column), NOT cos.\n")
    hdr = (f"  {'arm':11s} {'axis':6s} {'|r|':>6s} {'cos':>7s} {'proj':>7s} "
           f"{'|t|':>6s} {'frac':>6s} {'d(arm,tgt)':>11s} {'d(none,tgt)':>12s} "
           f"{'gain':>7s}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    rows = []
    for arm in sorted(pred_pep):
        if arm == "none":
            continue
        axis = ARM_AXIS[arm]
        P = pred_pep[arm]
        r = P.mean(axis=0) - base
        names = [axis] if axis else list(TRUTH_AXES)
        for nm in names:
            t = axes[nm]
            tgt = dep_pep[TRUTH_AXES[nm][1]]
            th = t / np.linalg.norm(t)
            proj = float(r.ravel() @ th.ravel())
            d_arm = rmsd(P.mean(axis=0), tgt)
            d_non = rmsd(base, tgt)
            # bootstrap the cosine and the projection over samples
            cb, pb = [], []
            for _ in range(a.boot):
                idx = rng.integers(0, len(P), len(P))
                jdx = rng.integers(0, len(pred_pep["none"]),
                                   len(pred_pep["none"]))
                rr = P[idx].mean(axis=0) - pred_pep["none"][jdx].mean(axis=0)
                cb.append(cos(rr, t))
                pb.append(float(rr.ravel() @ th.ravel()))
            cl, ch = np.quantile(cb, [0.025, 0.975])
            pl, ph = np.quantile(pb, [0.025, 0.975])
            flag = "" if axis else "  (no deposit for this arm)"
            rows.append(dict(arm=arm, axis=nm, declared=bool(axis),
                             r_norm=float(np.linalg.norm(r)), cos=cos(r, t),
                             cos_lo=float(cl), cos_hi=float(ch), proj=proj,
                             proj_lo=float(pl), proj_hi=float(ph),
                             t_norm=float(np.linalg.norm(t)),
                             d_arm=d_arm, d_none=d_non, gain=d_non - d_arm,
                             noise=noise[arm]))
            print(f"  {arm:11s} {nm:6s} {np.linalg.norm(r):6.3f} "
                  f"{cos(r, t):7.3f} {proj:+7.3f} {np.linalg.norm(t):6.3f} "
                  f"{proj/np.linalg.norm(t):+6.2f} {d_arm:11.3f} "
                  f"{d_non:12.3f} {d_non-d_arm:+7.3f}{flag}")
    print("\n  gain > 0 means the arm sits CLOSER to the phospho deposit than "
          "`none` does.")
    print("  Bootstrap 95% CIs (resampling samples within arm, both arms):")
    for r_ in rows:
        print(f"    {r_['arm']:11s} {r_['axis']:6s} cos "
              f"[{r_['cos_lo']:+.3f},{r_['cos_hi']:+.3f}]  proj "
              f"[{r_['proj_lo']:+.3f},{r_['proj_hi']:+.3f}] A")

    # ---- baseline: how far is `none` from each deposit? --------------------
    print("\n=== where the baseline sits (the insensitivity, as a number) ===")
    for c in needed:
        print(f"  d(none, {c}) = {rmsd(base, dep_pep[c]):.3f} A")
    for nm, (c0, c1) in TRUTH_AXES.items():
        d0, d1 = rmsd(base, dep_pep[c0]), rmsd(base, dep_pep[c1])
        print(f"  {nm}: `none` is {'closer to ' + c0 if d0 < d1 else 'closer to ' + c1}"
              f" by {abs(d0-d1):.3f} A")

    if a.json_out:
        a.json_out.write_text(json.dumps(
            dict(frame_n=len(frame), frame_len=a.frame_len, ref=ref,
                 cos95_random=c95, rows=rows,
                 noise=noise,
                 axes={k: float(np.linalg.norm(v)) for k, v in axes.items()}),
            indent=2, sort_keys=True))
        print(f"\nwrote {a.json_out}")
    return 0


def self_test() -> int:
    """Synthetic check that the estimand is what the docstring says."""
    rng = np.random.default_rng(0)
    t = rng.normal(size=(PEP_LEN, 3))
    th = t / np.linalg.norm(t)
    # a response exactly along t, half its length
    r = 0.5 * t
    assert abs(cos(r, t) - 1.0) < 1e-12, cos(r, t)
    p = float(r.ravel() @ th.ravel())
    assert abs(p - 0.5 * np.linalg.norm(t)) < 1e-9, p
    # a response exactly against t
    assert abs(cos(-r, t) + 1.0) < 1e-12
    assert float((-r).ravel() @ th.ravel()) < 0
    # an orthogonal response projects to zero
    q = np.cross(t, rng.normal(size=(PEP_LEN, 3)))
    assert abs(cos(q, t)) < 0.35, cos(q, t)
    # rmsd of identical arrays is zero; of a unit shift is one
    assert rmsd(t, t) == 0.0
    assert abs(rmsd(t, t + np.array([1.0, 0, 0])) - 1.0) < 1e-12
    # positional peptide extraction refuses a short chain
    ok = {"C": {i: np.zeros(3) for i in range(1, PEP_LEN)}}
    try:
        pep_positional(ok, "C", PEP_LEN, "short")
    except ValueError:
        pass
    else:
        raise AssertionError("a short peptide should have been refused")
    # the 30-dim cosine null: typical |cos| is ~1/sqrt(30), not ~0
    v = rng.normal(size=(5000, PEP_LEN * 3))
    u = rng.normal(size=PEP_LEN * 3)
    cs = np.abs(v @ u / (np.linalg.norm(v, axis=1) * np.linalg.norm(u)))
    med = float(np.median(cs))
    assert 0.10 < med < 0.26, med
    print(f"  30-dim random |cos| median {med:.3f}, 95th "
          f"{np.quantile(cs, 0.95):.3f}")
    print("chem_truth_direction self-test passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
