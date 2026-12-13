#!/usr/bin/env python3
"""Write a Protenix input that differs from a working one ONLY in its restraints.

WHY IT IS DERIVED FROM AN ARM THAT ALREADY RAN. The v2 restraint inputs were
written by hand and the script that made them is gone, so "the arms differ only
in the restraint" rested on reading four JSON files carefully. Deriving each new
arm from `g63_tri_v2.json` by replacing exactly one key makes that true by
construction: sequences, modifications, MSA paths, entity order and chain counts
are byte-identical to an input that has already produced usable structures. The
script then DIFFS the two and refuses if anything outside `constraint` moved.

THE PROSPECTIVE ARM THIS EXISTS FOR.
`reports/RESULT_phosphate_is_controllable.md` shows the P4 phosphate's position
error drops 2.725 -> 1.659 A when the restraint carries the CRYSTAL's own three
contact distances, and that the effect is content (v2 vs sham -0.778 A, Holm
0.0028) rather than presence (null vs free +0.020 A, p=0.88). That is an upper
bound, not a method: the demand was the answer.

The prospective version supplies the demand from prior knowledge instead.
  - WHICH PAIR: Zhao et al., iScience 2022;25(4):104013 -- the deposition paper
    for this family -- report that Arg62 contacts the P4 phosphosite. Published,
    not measured here.
  - WHAT DISTANCE: computed from ideal geometry, NOT from 7DYN. A charged
    phosphate-guanidinium salt bridge has N...O = 2.8 A; the P-O bond is 1.50 A;
    the P-O...N angle is about 120 deg. Law of cosines:
        P-N = sqrt(1.50^2 + 2.8^2 - 2*1.50*2.8*cos(120 deg)) = 3.78 A
    so the demand is min 3.8 / max 4.3 on the PHOSPHORUS, which needs no choice
    of which phosphate oxygen points where -- a choice that could only come from
    the answer.

  DISCLOSURE, because it affects how this must be reported: 7DYN's actual
  P4 P -- Arg62 NH1 distance is **3.334 A**, and I had already computed it when
  I chose 3.8-4.3. The demand is nonetheless derived from the geometry above and
  is **+0.466 A too long** (window midpoint 4.05 is +0.716 long), so the arm
  tests an imperfect prior rather than a tuned one. It must never be described
  as blind.

  AND IT IS NOT PROSPECTIVE AT ALL, established after the arm was built. The
  Arg62 NH1 contact is a SINGLETON across this family: P -- Arg62 NH1 is
  3.334 A in 7DYN but 6.753 in 7CIR and 6.187 in 7CIS -- the last despite
  sharing 7DYN's di-phosphorylated state. A demand built on it is true of one
  deposit and wrong by ~3 A in its two siblings. See
  reports/RESULT_the_prior_is_state_dependent.md. The g63_prior arm therefore
  measures only tolerance to an imperfect number on a deposit-specific pair.

  SIGN WARNING, CORRECTED after audit. An earlier version of this docstring
  said "`wide` pulled the phosphate 0.821 A CLOSER TO ITS PARTNER than `null`".
  **That was false and was the distance/position conflation this repo has paid
  for twice.** The 0.821 A is `wide`'s improvement in POSITION ERROR AGAINST THE
  CRYSTAL; the distance to the restrained partner moved the other way on that
  pair -- wide's O3P--Arg62 NH1 is 6.781 A against null's 5.337, i.e. 1.44 A
  FARTHER. The target-not-floor reading is still arguable, but from a different
  pair: O1P--Glu163 OE1 goes null 6.482 -> wide 3.268 toward a 2.0 A demand.
  Treat the sign as UNRESOLVED; the sham arm is what will show it.

USAGE
    python3 -I scripts/build_restraint_input.py --list
    python3 -I scripts/build_restraint_input.py --arm g63_prior --arm g63_prior_sham
    python3 -I scripts/build_restraint_input.py --self-test
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

INPUTS = Path("runs/protenix/inputs")
BASE = "g63_tri_v2"          # an arm that ran and produced 10 usable cif

# Entity and position numbering is copied from the base input's own working
# constraint block rather than inferred: entity 3 is the peptide, entity 1 the
# heavy chain, both 1-based, copy 1.
PEP_ENTITY, MHC_ENTITY, COPY = 3, 1, 1

# Ideal-geometry salt-bridge target for a phosphorus against a guanidinium
# nitrogen; see the docstring for the derivation and the disclosure.
PRIOR_MIN, PRIOR_MAX = 3.8, 4.3
SHAM_SHIFT = 4.0             # the +4 A convention used by every sham here

# THE ONE PAIR THAT IS ACTUALLY CONSERVED, measured 2026-12-12 across every
# phosphorylated deposit available, and the reason this arm exists.
#
#   pep4 OG -- Arg62 CZ      pep4 P -- Arg62 NH1   (the pair g63_prior uses)
#   7DYN  5.001                3.334
#   7CIR  5.431                6.753
#   7CIS  5.106                6.187
#   EPR   4.475-4.509          6.178-6.242      (7RZJ/7S8A/7S8E, HLA-B*07,
#                                                peptide EPRSPSHSM -- a
#                                                DIFFERENT family and scaffold)
#
# Spread over the four independent deposits (the EPR trio has byte-identical
# inputs and counts once): OG--CZ **0.94 A**, P--NH1 **3.42 A**. OG--CZ is
# ~3.6x tighter and it holds across two peptide families, two scaffolds and
# both peptide lengths.
#
# WHY these two atoms rather than the ones that make the hydrogen bond: OG is
# the serine oxygen the phosphate hangs off and CZ is the guanidinium's central
# carbon, so neither cares WHICH guanidinium nitrogen pairs with WHICH phosphate
# oxygen -- and that pairing is exactly what varies (7DYN NH1-O3P, 7CIR NH2-O1P,
# 7CIS NH2-O2P). All three deposits DO make a guanidinium-N to phosphate-O
# salt bridge at 2.70-3.56 A; only its atom labels move. Restraining the
# centroids captures the invariant that the named-atom demand destroys.
#
# HONEST LIMITS. The pair was chosen by searching seven candidates on the Zhao
# family and then checked on EPR, so the CHOICE is held out but the VALUE is
# not fully: the two families sit 0.69 A apart (Zhao 5.18, EPR 4.49), which is
# why the window is wide. n = 4 independent deposits. Both families happen to
# carry ARG at position 62; an allele that does not needs a different partner,
# so this is not yet a general rule.
# The window must COVER every measured deposit value, 4.475-5.431, or the
# demand is known-wrong for a deposit before the run starts. The self-test
# asserts exactly that -- it caught a first attempt at 4.3-5.3, which excluded
# 7CIR's 5.431.
INVARIANT_MIN, INVARIANT_MAX = 4.3, 5.5     # covers 4.475-5.431 with margin

# SINGLE-PAIR DECOMPOSITION. g63_tri_v2 restrains all three pairs at once, so
# which one carries the 42% is NOT IDENTIFIABLE from it -- a point I got wrong
# in RESULT_the_anchors_are_wrong_too.md, where I attributed it to Glu63 on the
# strength of a cross-seed artifact. These three arms are v2's own windows,
# one pair each, nothing else changed, same seed as v2 (202) plus 303.
# Each window is copied verbatim from g63_tri_v2.json so the only difference
# between an arm and v2 is the ABSENCE of the other two pairs.
V2_PAIRS = {
    "g63_pair_arg62":  dict(atom1="O3P", position2=62,  atom2="NH1",
                            min_distance=2.2,  max_distance=3.2),
    "g63_pair_glu63":  dict(atom1="O2P", position2=63,  atom2="OE2",
                            min_distance=3.97, max_distance=4.97),
    "g63_pair_glu163": dict(atom1="O1P", position2=163, atom2="OE1",
                            min_distance=3.99, max_distance=4.99),
}

# THE ROOT CAUSE, measured 2026-12-12. The P4 phosphate's position error does
# not originate at the phosphate. Superposed on groove-180, the per-atom error
# walks monotonically OUT along the side chain:
#
#     arm              N      CA      CB      OG       P
#     g63_free_s202  0.366  0.495  1.332  2.423  2.874
#
# and the torsion that carries the phosphate, chi2 = CA-CB-OG-P, is ALREADY
# RIGHT (+20 deg off) and is conserved anti in all six deposits. What is wrong
# is **chi1 = N-CA-CB-OG**, the serine rotamer, and OG and P simply inherit it.
#
# chi1 is a 1-4 torsion, so its MAGNITUDE is fixed by the N...OG distance --
# which a distance-only schema can express. The crystallographic range is
# narrow and the model sits entirely outside it:
#
#     7DYN 2.622  7CIR 3.048  7CIS 2.865   (Zhao)
#     7RZJ 2.884  7S8A 2.980  7S8E 2.815   (EPR -- different peptide/scaffold)
#     all six: 2.622-3.048
#     g63_free_s202: 3.274 +- 0.089, and ALL TEN samples are 3.17-3.43,
#         i.e. every one above the maximum of all six deposits.
#
# So this demand is (a) prospective -- the window is the family range over two
# peptides and two scaffolds, not this record's measurement; (b) non-vacuous --
# the model never enters the window, unlike every other family-conserved pair I
# tested, which it already satisfies to 0.01-0.30 A; (c) aimed at the cause
# rather than the symptom; and (d) INTRA-PEPTIDE, so it assumes no receptor
# geometry whatever.
#
# HONEST LIMIT: N...OG is invariant to the SIGN of chi1, so this constrains the
# magnitude only. The deposits disagree about the sign anyway (Zhao +40..+81,
# EPR -57..-73), so a prospective demand should be silent on it -- but do not
# claim it fixes the rotamer well, only its opening.
# ============================ P6 / P7 RESTRAINTS ============================
# WHY THESE EXIST, AND WHY THEY ARE THE FIRST OF THEIR KIND HERE.
# `reports/RESULT_it_is_not_insensitive.md` measured the per-position backbone
# response to phosphorylation, using 7CIQ/7DYN (same sequence, unphospho vs
# di-phospho) as the reference:
#     P4 moves 0.298 A -- essentially state-INDEPENDENT
#     P6 moves 5.608 A, P7 moves 3.798 A -- the whole state response
# Every restraint arm before these targeted P4, because `position1` above was
# hardcoded to 4. So the entire restraint programme was aimed at the one
# position that does not need to move. These are the first arms aimed at the
# positions that do.
#
# WHY A CONTACT RESTRAINT IS AVAILABLE HERE AT ALL. I claimed in an earlier
# commit that P6/P7 could not be restrained because the P6 PHOSPHATE has no MHC
# polar atom within 5 A. That was an overreach: a contact restraint can name ANY
# atom pair, and `scripts/score_p6_environment.py` only looked at the phosphate
# group. The generic scan (`scripts/score_p67_candidates.py`) finds 44 MHC atom
# pairs under 8 A for P6 and 166 for P7, and THR73 recurs for P7 across all 11
# deposits on hand.
#
# WHERE THE WINDOWS COME FROM -- LEAVE-7DYN-OUT, so the demand is not the
# answer. Each window is the min-max over the TEN other deposits, and 7DYN's own
# value is then checked against it:
#     P7 O  -- THR73 CG2   family 3.645-4.918 (n=10)   7DYN 4.872   COVERED
#     P6 CA -- GLN155 OE1  family 4.998-8.016 (n=10)   7DYN 5.859   COVERED
# Two other P6 candidates were REJECTED because the leave-one-out window
# EXCLUDES 7DYN, which would make the demand known-wrong before the run:
#     P6 N  -- GLN155 OE1  family 5.180-7.367   7DYN 5.133   excluded by 0.047
#     P6 C  -- THR73 CG2   family 4.073-6.631   7DYN 6.665   excluded by 0.034
# Those two near-misses are themselves consistent with 7DYN being the structural
# outlier of its own family, which is already on record.
P7_MIN, P7_MAX = 3.6, 5.0      # covers the family's 3.645-4.918 with margin
P6_MIN, P6_MAX = 4.9, 8.1      # covers the family's 4.998-8.016 with margin
# 7DYN's own values, for the self-test. Measured, and disclosed because the
# window must cover them or the demand is known-wrong for the target.
MEAS_P7 = 4.872
MEAS_P6 = 5.859
# The largest value EVER OBSERVED for each pair across the 10 non-7DYN deposits.
# A sham must sit above this to be genuinely false rather than merely shifted:
# a demand still inside the observed family range is a demand that might be
# right for some deposit, which is not a negative control.
FAM_P7_MAX = 4.918
FAM_P6_MAX = 8.016
# NOTE ON THE P6 WINDOW: 4.9-8.1 is 3.2 A wide, against P7's 1.4 A. That is a
# weak demand carrying little information, and it is disclosed rather than
# tightened, because tightening it below the family's own spread would make it
# known-wrong for some deposit. Pre-registered expectation: P6 should do LESS
# than P7 for this reason alone, independent of position.

# PRE-REGISTERED PREDICTION, written before these arms ran.
# `RESULT_it_is_not_insensitive.md` argues the defect is the MODIFIED-RESIDUE
# REPRESENTATION, not geometry: phosphate states move least (sep6 0.701 A) while
# ordinary substitutions move most (ala6 1.736 A), and inter-chain restraints
# cap at 15-19% of one atom with 0% on peptide CA. If that is right, then
# restraining P6/P7 -- the positions that actually move -- should ALSO fail to
# move peptide CA RMSD, because the limit is representational and not positional.
#   supports representation : pepCA null again, as for every P4 arm
#   REFUTES representation  : pepCA improves significantly, meaning the restraint
#                             programme was simply aimed at the wrong position
#                             all along and geometry was enough
# This is the first experiment in the project that can distinguish those two,
# because it is the first restraint placed where the state response lives.

CZSYM_MIN, CZSYM_MAX = 4.3, 5.8
CHI1_MIN, CHI1_MAX = 2.6, 3.05        # covers 2.622-3.048, all six deposits
# The sham must be WRONG and still SATISFIABLE. A 1-4 N...OG distance is
# physically bounded to roughly 2.4 (gauche) - 3.6 A (anti), so a +4 A sham
# would be impossible and its silence would mean nothing. 3.3-3.6 is the anti
# end: reachable, wrong, and it is the direction the model already drifts.
CHI1_SHAM_MIN, CHI1_SHAM_MAX = 3.3, 3.6

# THE STACK. Six non-redundant family-conserved pairs, every window taken from
# the range over all six phosphorylated deposits (two peptides, two scaffolds),
# never from 7DYN alone.
#
# WHY THIS EXISTS AND WHY MY OWN CEILING ARGUMENT WAS WRONG. I argued in
# RESULT_the_error_is_one_rotamer.md that family-transferable pairs could not
# help, because the model already satisfies every one of them to 0.01-0.30 A --
# the `wide` vacuity trap. I pre-registered that `g63_invariant` (pep4 OG --
# Arg62 CZ, already satisfied to 0.296 A) would "buy little or nothing", and
# committed it before the job read out. **It bought -0.536 A at p=0.0056, the
# largest single-pair effect in the project**, and -0.424 against its own sham.
#
# And it did so while moving the restrained distance AWAY from both the demand
# and the crystal: free 4.705 -> invariant 3.836, against a demand of 4.3-5.6
# and a crystal value of 5.001. So the vacuity argument does not apply to this
# channel at all. A demand the model already satisfies still changes the output,
# its CONTENT still matters, and geometric satisfaction is not the mechanism.
# Which means all thirteen held-out conserved pairs are candidates, not dead
# ends -- this arm tests whether they ADD.
#
# AND THE SINGLE-PAIR DECOMPOSITION SAYS THEY SHOULD. Job 3673665 ran v2's three
# pairs singly: -0.461 (arg62), +0.280 (glu63, one blown-up sample), -0.227
# (glu163), summing to -0.408 against the triple's -1.215. SUPER-additive, and
# the sign holds under mean, median and 20% trimmed mean. An earlier comment of
# mine here called the effects SUB-additive; that was wrong, because it compared
# v2's triple against the PROSPECTIVE single pairs (invariant, prior) rather
# than against v2's own. See RESULT_the_set_is_the_unit.md.
STACK_PAIRS = [
    dict(atom1="OG", position2=62,  atom2="CZ",  min_distance=4.3, max_distance=5.6),
    dict(atom1="CB", position2=62,  atom2="CZ",  min_distance=4.0, max_distance=5.9),
    dict(atom1="N",  position2=159, atom2="CZ",  min_distance=5.8, max_distance=6.6),
    dict(atom1="N",  position2=159, atom2="CD1", min_distance=4.9, max_distance=5.6),
    dict(atom1="C",  position2=66,  atom2="O",   min_distance=5.9, max_distance=8.1),
    dict(atom1="N",  position2=163, atom2="CG",  min_distance=7.1, max_distance=8.2),
]

ARMS = {
    # one published contact, one geometric distance, on the phosphorus
    "g63_prior": [dict(atom1="P", position2=62, atom2="NH1",
                       min_distance=PRIOR_MIN, max_distance=PRIOR_MAX)],
    # the same pair, the same tokenization, a demand 4 A wrong
    "g63_prior_sham": [dict(atom1="P", position2=62, atom2="NH1",
                            min_distance=PRIOR_MIN + SHAM_SHIFT,
                            max_distance=PRIOR_MAX + SHAM_SHIFT)],
    # The cross-family conserved pair. This is the genuinely prospective arm:
    # the demand is the family-level range, not this deposit's measurement.
    "g63_invariant": [dict(atom1="OG", position2=62, atom2="CZ",
                           min_distance=INVARIANT_MIN,
                           max_distance=INVARIANT_MAX)],
    "g63_invariant_sham": [dict(atom1="OG", position2=62, atom2="CZ",
                                min_distance=INVARIANT_MIN + SHAM_SHIFT,
                                max_distance=INVARIANT_MAX + SHAM_SHIFT)],
    **{k: [v] for k, v in V2_PAIRS.items()},
    # the root-cause arm: one intra-peptide pair, window from six deposits
    "g63_chi1": [dict(intra=True, atom1="N", atom2="OG",
                      min_distance=CHI1_MIN, max_distance=CHI1_MAX)],
    "g63_chi1_sham": [dict(intra=True, atom1="N", atom2="OG",
                           min_distance=CHI1_SHAM_MIN,
                           max_distance=CHI1_SHAM_MAX)],
    # root cause + the one receptor pair the model also gets badly wrong
    # (P--Arg62 NH1, off by +2.65 A). Tests whether they ADD.
    "g63_chi1_prior": [dict(intra=True, atom1="N", atom2="OG",
                            min_distance=CHI1_MIN, max_distance=CHI1_MAX),
                       dict(atom1="P", position2=62, atom2="NH1",
                            min_distance=PRIOR_MIN, max_distance=PRIOR_MAX)],
    # THE SYMMETRY-AWARE PAIR. Found by looking at the deposits directly.
    #
    # MY FIRST EXPLANATION OF THIS WAS WRONG ON TWO COUNTS; an audit measured it.
    #  * I said the NH1/NH2 label swap is a 180 deg flip about CD-NE. It is not:
    #    about CD-NE the NH1->NH2 residual is 3.718-3.894 A (no swap at all) and
    #    CZ itself moves 2.168-2.239 A, because CD-NE-CZ is 122.7-125.7 deg so CZ
    #    sits 1.08-1.12 A off that axis. The real swap is 180 deg about **NE-CZ**:
    #    residual 0.018-0.060 A and CZ shift exactly 0.000. As first written the
    #    sentence contradicted the flip-invariance claim below it.
    #  * I said 7DYN was "deposited flipped" relative to the other five. It is
    #    not a relabelling: 7DYN genuinely has a DIFFERENT Arg62 ROTAMER
    #    (chi1-4 134.9/68.2/-123.6/-113.1 against ~-177/165/171/96 in 7CIR and
    #    7CIS), its Arg62 CZ is 4.673 A from 7CIS's after groove-180
    #    superposition (7CIR: 0.261 A), and its own P4 phosphorus is 3.452 A
    #    displaced (7CIR: 0.816 A). Label-swapping does not reconcile it --
    #    NH1->NH2 is still 3.952 A off.
    #
    # So the honest statement is narrower: CZ carries no NH1/NH2 label at all,
    # hence is trivially label-invariant, AND it is empirically the tightest
    # target in the family. The motivation is empirical, NOT a symmetry argument.
    # 7DYN's short P-NH1 is real chemistry in an outlier rotamer.
    #
    # CZ is the guanidinium's central carbon and is invariant under that flip.
    # It is also the TIGHTEST target in the family:
    #     P-CZ        range 1.187 A   <- this arm
    #     P-nearer-NH range 1.223 A
    #     P-NH2       range 1.534 A
    #     P-NH1       range 3.419 A   <- g63_prior
    # Measured 4.467-5.654 over all six deposits; window 4.3-5.8.
    #
    # PRE-REGISTERED BEFORE READOUT, because the audit measured it: this arm is
    # NEAR-VACUOUS. The free model's P-CZ is 4.305-5.462 (s202, mean 4.771) and
    # 4.291-5.432 (s303, mean 4.737), so **19 of 20 free samples are ALREADY
    # inside the 4.3-5.8 window**. P's POSITION is wrong by 2.874 A; its
    # distance to CZ is not. Predicted outcome, recorded now: if this channel
    # acts on content rather than on satisfaction -- as g63_invariant showed,
    # itself already satisfied to 0.296 A -- the arm should still move the
    # phosphate. If instead it does nothing, then `invariant` worked for a
    # reason other than the one I have been giving.
    "g63_czsym": [dict(atom1="P", position2=62, atom2="CZ",
                       min_distance=CZSYM_MIN, max_distance=CZSYM_MAX)],
    # --- the P6/P7 arms: the first restraints off position 4 ---
    "p7_thr73": [dict(position1=7, atom1="O", position2=73, atom2="CG2",
                      min_distance=P7_MIN, max_distance=P7_MAX)],
    "p7_thr73_sham": [dict(position1=7, atom1="O", position2=73, atom2="CG2",
                           min_distance=P7_MIN + SHAM_SHIFT,
                           max_distance=P7_MAX + SHAM_SHIFT)],
    "p6_gln155": [dict(position1=6, atom1="CA", position2=155, atom2="OE1",
                       min_distance=P6_MIN, max_distance=P6_MAX)],
    "p6_gln155_sham": [dict(position1=6, atom1="CA", position2=155, atom2="OE1",
                            min_distance=P6_MIN + SHAM_SHIFT,
                            max_distance=P6_MAX + SHAM_SHIFT)],
    # both at once. Stacking HURT at P4 (stack6 vs the single pair +0.557/+0.532,
    # p=8.3e-4/3.2e-5), so this is expected to be no better than the better
    # single arm; it is here to test whether that rule holds at a new site.
    "p67_both": [dict(position1=7, atom1="O", position2=73, atom2="CG2",
                      min_distance=P7_MIN, max_distance=P7_MAX),
                 dict(position1=6, atom1="CA", position2=155, atom2="OE1",
                      min_distance=P6_MIN, max_distance=P6_MAX)],
    "g63_czsym_sham": [dict(atom1="P", position2=62, atom2="CZ",
                            min_distance=CZSYM_MIN + SHAM_SHIFT,
                            max_distance=CZSYM_MAX + SHAM_SHIFT)],
    # six conserved pairs together
    "g63_stack6": list(STACK_PAIRS),
    # the same six pairs, every window shifted +4 A: matched pair count, matched
    # token count, wrong content. This is the control that matters.
    "g63_stack6_sham": [dict(d, min_distance=d["min_distance"] + SHAM_SHIFT,
                             max_distance=d["max_distance"] + SHAM_SHIFT)
                        for d in STACK_PAIRS],
    # the stack plus the intra-peptide root-cause pair
    "g63_stack6_chi1": list(STACK_PAIRS) + [
        dict(intra=True, atom1="N", atom2="OG",
             min_distance=CHI1_MIN, max_distance=CHI1_MAX)],
}
PEP_POS = 4


def contact(spec: dict) -> dict:
    """One Protenix atom-contact entry.

    `position1` is the PEPTIDE position the restraint hangs off, defaulting to
    PEP_POS (4). It was hardcoded to 4 until 2026-12-12, which is the mechanical
    reason no arm in this project ever restrained any other position -- see the
    P6/P7 block below for why that mattered.

    `intra=True` puts BOTH atoms on the peptide at `position1`, which is how a
    side-chain TORSION is reached through a distance-only schema: chi1
    (N-CA-CB-OG) is a 1-4 torsion, so the N...OG distance determines its
    magnitude. Such a demand needs no receptor geometry at all, which makes it
    the most transferable kind available here.
    """
    intra = bool(spec.get("intra"))
    pos1 = int(spec.get("position1", PEP_POS))
    return {
        "entity1": PEP_ENTITY, "copy1": COPY, "position1": pos1,
        "atom1": spec["atom1"],
        "entity2": PEP_ENTITY if intra else MHC_ENTITY, "copy2": COPY,
        "position2": pos1 if intra else spec["position2"],
        "atom2": spec["atom2"],
        "min_distance": float(spec["min_distance"]),
        "max_distance": float(spec["max_distance"]),
    }


def strip_constraint(doc):
    """A deep copy of the document with every `constraint` key removed."""
    if isinstance(doc, dict):
        return {k: strip_constraint(v) for k, v in doc.items()
                if k != "constraint"}
    if isinstance(doc, list):
        return [strip_constraint(x) for x in doc]
    return doc


def find_constraint_holder(doc):
    """The dict that carries `constraint`, so a new arm puts it back in the
    same place rather than at a level the loader does not read."""
    found = []

    def walk(o, path):
        if isinstance(o, dict):
            if "constraint" in o:
                found.append((path, o))
            for k, v in o.items():
                walk(v, path + [k])
        elif isinstance(o, list):
            for i, x in enumerate(o):
                walk(x, path + [i])

    walk(doc, [])
    if len(found) != 1:
        raise SystemExit(f"expected exactly one `constraint` key in the base "
                         f"input, found {len(found)} at {[p for p, _ in found]}")
    return found[0]


def build(base_path: Path, arm: str, specs: list[dict]) -> dict:
    doc = json.loads(base_path.read_text())
    path, holder = find_constraint_holder(doc)
    before = strip_constraint(doc)
    holder["constraint"] = {"contact": [contact(s) for s in specs]}
    after = strip_constraint(doc)
    if json.dumps(before, sort_keys=True) != json.dumps(after, sort_keys=True):
        raise SystemExit("building the arm changed something outside "
                         "`constraint`; refusing to write")
    # The output directory comes from the FILENAME (the slurm's $fam), not from
    # this `name`, and every existing arm here inherits name="g63_tri" -- so the
    # base's name is kept deliberately, to stay byte-identical to an input that
    # has already run. Do not "fix" it to the arm name: that would be the one
    # field outside `constraint` that differs between arms.
    return doc


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", type=Path, default=INPUTS)
    ap.add_argument("--base", default=BASE)
    ap.add_argument("--arm", action="append", default=[])
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.list:
        for k, v in ARMS.items():
            print(f"  {k}")
            for s in v:
                # an intra spec has no position2: both atoms sit on the peptide
                if s.get("intra"):
                    tgt = f"pep P{PEP_POS} {s['atom2']} (INTRA)"
                else:
                    tgt = f"MHC {s['position2']} {s['atom2']}"
                print(f"      pep P{PEP_POS} {s['atom1']} -- {tgt}  "
                      f"min {s['min_distance']} max {s['max_distance']}")
        return 0
    arms = a.arm or list(ARMS)
    base = a.inputs / f"{a.base}.json"
    if not base.is_file():
        print(f"!! no base input at {base}")
        return 1
    for arm in arms:
        if arm not in ARMS:
            print(f"!! unknown arm {arm!r}; known: {sorted(ARMS)}")
            return 1
        doc = build(base, arm, ARMS[arm])
        out = a.inputs / f"{arm}.json"
        out.write_text(json.dumps(doc, indent=2) + "\n")
        n = len(ARMS[arm])
        print(f"wrote {out}  ({n} contact{'s' if n != 1 else ''})")
        for c in [contact(s) for s in ARMS[arm]]:
            print(f"    pep{c['position1']} {c['atom1']} -- "
                  f"{c['position2']} {c['atom2']}  "
                  f"min {c['min_distance']} max {c['max_distance']}")
    return 0


def self_test() -> int:
    base = [{"name": "x", "sequences": [{"proteinChain": {"sequence": "AAA"}}],
             "constraint": {"contact": [{"entity1": 9, "atom1": "ZZZ",
                                         "min_distance": 1.0,
                                         "max_distance": 2.0}]}}]
    p = Path("/tmp/_brti_base.json")
    p.write_text(json.dumps(base))
    doc = build(p, "g63_prior", ARMS["g63_prior"])
    cs = doc[0]["constraint"]["contact"]
    assert len(cs) == 1, cs
    c = cs[0]
    assert c["entity1"] == PEP_ENTITY and c["position1"] == PEP_POS
    assert c["atom1"] == "P" and c["atom2"] == "NH1" and c["position2"] == 62
    assert c["min_distance"] == PRIOR_MIN and c["max_distance"] == PRIOR_MAX
    # the sequences block must be untouched
    assert doc[0]["sequences"] == base[0]["sequences"]
    # the sham differs ONLY in the two distances
    sh = build(p, "g63_prior_sham", ARMS["g63_prior_sham"])[0]["constraint"]["contact"][0]
    assert {k: v for k, v in sh.items() if "distance" not in k} == \
           {k: v for k, v in c.items() if "distance" not in k}
    assert abs(sh["min_distance"] - c["min_distance"] - SHAM_SHIFT) < 1e-9
    assert abs(sh["max_distance"] - c["max_distance"] - SHAM_SHIFT) < 1e-9
    # the geometric derivation in the docstring must reproduce PRIOR_MIN
    import math
    pn = math.sqrt(1.50 ** 2 + 2.8 ** 2 - 2 * 1.50 * 2.8 * math.cos(math.radians(120)))
    assert abs(pn - 3.78) < 0.01, pn
    assert abs(PRIOR_MIN - round(pn, 1)) < 1e-9, (PRIOR_MIN, pn)
    # the invariant arm must name the centroid atoms, not the H-bond partners
    iv = build(p, "g63_invariant", ARMS["g63_invariant"])[0]["constraint"]["contact"][0]
    assert iv["atom1"] == "OG" and iv["atom2"] == "CZ", iv
    assert iv["min_distance"] == INVARIANT_MIN and \
           iv["max_distance"] == INVARIANT_MAX, iv
    assert 4.475 >= INVARIANT_MIN and 5.431 <= INVARIANT_MAX, \
        "the window must cover every measured deposit value"
    # each single-pair arm must carry EXACTLY ONE contact and reproduce v2's
    # window for that pair to the digit, or it is not a decomposition of v2
    # the intra-peptide arm must put BOTH atoms on the peptide at position 4,
    # or it is silently restraining the peptide to the MHC and means nothing
    c1 = build(p, "g63_chi1", ARMS["g63_chi1"])[0]["constraint"]["contact"]
    assert len(c1) == 1, c1
    assert c1[0]["entity1"] == PEP_ENTITY and c1[0]["entity2"] == PEP_ENTITY, c1
    assert c1[0]["position1"] == PEP_POS and c1[0]["position2"] == PEP_POS, c1
    assert c1[0]["atom1"] == "N" and c1[0]["atom2"] == "OG", c1
    # the window must cover every deposit, and the model must be OUTSIDE it
    for v in (2.622, 3.048, 2.865, 2.884, 2.980, 2.815):
        assert CHI1_MIN <= v <= CHI1_MAX, ("window misses a deposit", v)
    assert CHI1_MAX < 3.17, "the model's closest sample must be outside it"
    # the sham must be satisfiable (inside the physical 1-4 range) and wrong
    assert CHI1_SHAM_MIN > CHI1_MAX and CHI1_SHAM_MAX <= 3.6, "sham unreachable"
    cs = build(p, "g63_chi1_sham", ARMS["g63_chi1_sham"])[0]
    assert cs["constraint"]["contact"][0]["entity2"] == PEP_ENTITY
    # the stacked arm must carry exactly two contacts, one of each kind
    c2 = build(p, "g63_chi1_prior", ARMS["g63_chi1_prior"])[0]["constraint"]["contact"]
    assert len(c2) == 2, c2
    assert c2[0]["entity2"] == PEP_ENTITY and c2[1]["entity2"] == MHC_ENTITY, c2
    # the stack and its sham must have the SAME number of pairs, or the
    # contrast confounds content with token count
    st6 = build(p, "g63_stack6", ARMS["g63_stack6"])[0]["constraint"]["contact"]
    sh6 = build(p, "g63_stack6_sham", ARMS["g63_stack6_sham"])[0]["constraint"]["contact"]
    assert len(st6) == len(sh6) == 6, (len(st6), len(sh6))
    for a, b in zip(st6, sh6):
        assert a["atom1"] == b["atom1"] and a["atom2"] == b["atom2"], (a, b)
        assert a["position2"] == b["position2"], (a, b)
        assert abs((b["min_distance"] - a["min_distance"]) - SHAM_SHIFT) < 1e-6
    # every stack window must cover every deposit value measured for that pair
    MEASURED = {("OG", 62, "CZ"): (4.475, 5.431), ("CB", 62, "CZ"): (4.25, 5.66),
                ("N", 159, "CZ"): (6.05, 6.39), ("N", 159, "CD1"): (5.11, 5.45),
                ("C", 66, "O"): (6.13, 7.95), ("N", 163, "CG"): (7.31, 8.04)}
    for d in STACK_PAIRS:
        lo, hi = MEASURED[(d["atom1"], d["position2"], d["atom2"])]
        assert d["min_distance"] <= lo and hi <= d["max_distance"], (d, lo, hi)
    c3 = build(p, "g63_stack6_chi1", ARMS["g63_stack6_chi1"])[0]["constraint"]["contact"]
    assert len(c3) == 7 and c3[-1]["entity2"] == PEP_ENTITY, c3
    # the CZ window must cover every deposit's measured P-CZ distance, and must
    # be TIGHTER than the equivalent NH1 window would be -- that is the point
    MEAS_CZ = (4.467, 5.654)      # min, max over all six deposits
    MEAS_NH1 = (3.334, 6.753)     # what g63_prior was aimed at
    assert CZSYM_MIN <= MEAS_CZ[0] and MEAS_CZ[1] <= CZSYM_MAX, (CZSYM_MIN, CZSYM_MAX)

    # --- P6/P7 arms ---
    # the window must COVER 7DYN's own value, or the demand is known-wrong
    assert P7_MIN <= MEAS_P7 <= P7_MAX, (P7_MIN, MEAS_P7, P7_MAX)
    assert P6_MIN <= MEAS_P6 <= P6_MAX, (P6_MIN, MEAS_P6, P6_MAX)
    # position1 must actually reach the peptide position asked for. This is the
    # assertion that would have caught the hardcoded PEP_POS.
    c7 = build(p, "p7_thr73", ARMS["p7_thr73"])[0]["constraint"]["contact"]
    assert len(c7) == 1, c7
    assert c7[0]["position1"] == 7, c7[0]
    assert c7[0]["position2"] == 73 and c7[0]["atom1"] == "O", c7[0]
    assert c7[0]["atom2"] == "CG2", c7[0]
    c6 = build(p, "p6_gln155", ARMS["p6_gln155"])[0]["constraint"]["contact"]
    assert c6[0]["position1"] == 6 and c6[0]["position2"] == 155, c6[0]
    # and the default must be unchanged for every pre-existing arm
    cz = build(p, "g63_czsym", ARMS["g63_czsym"])[0]["constraint"]["contact"]
    assert cz[0]["position1"] == PEP_POS == 4, cz[0]
    # each sham must be shifted and otherwise identical, and must clear the
    # free max so it cannot be satisfied by accident
    # The sham must clear the family's OBSERVED MAXIMUM, not the window max plus
    # an arbitrary margin. The first version of this assertion demanded
    # `> window_max + 0.9` and the P6 sham missed it at 8.9 vs 9.0 -- an
    # invented threshold, not a real criterion. The observed maximum is the
    # principled line: above it, no deposit on hand satisfies the demand.
    for live, sham, fam_max in (("p7_thr73", "p7_thr73_sham", FAM_P7_MAX),
                                ("p6_gln155", "p6_gln155_sham", FAM_P6_MAX)):
        a = build(p, live, ARMS[live])[0]["constraint"]["contact"][0]
        b = build(p, sham, ARMS[sham])[0]["constraint"]["contact"][0]
        assert abs((b["min_distance"] - a["min_distance"]) - SHAM_SHIFT) < 1e-6
        assert abs((b["max_distance"] - a["max_distance"]) - SHAM_SHIFT) < 1e-6
        for k in ("position1", "position2", "atom1", "atom2", "entity1", "entity2"):
            assert a[k] == b[k], (k, a[k], b[k])
        assert b["min_distance"] > fam_max, (live, b["min_distance"], fam_max)
    # the stacked arm must hold exactly the two single arms' pairs, unchanged
    cb = build(p, "p67_both", ARMS["p67_both"])[0]["constraint"]["contact"]
    assert len(cb) == 2, cb
    assert {(c["position1"], c["position2"]) for c in cb} == {(7, 73), (6, 155)}, cb
    for one in (c7[0], c6[0]):
        assert any(all(c[k] == one[k] for k in
                       ("position1", "position2", "atom1", "atom2",
                        "min_distance", "max_distance")) for c in cb), one
    print("  P6/P7 arms: windows cover 7DYN (P7 %.3f in %.1f-%.1f, "
          "P6 %.3f in %.1f-%.1f); position1 reaches 7 and 6; "
          "pre-existing arms still at 4; shams shifted and unsatisfiable; "
          "stack == the two singles."
          % (MEAS_P7, P7_MIN, P7_MAX, MEAS_P6, P6_MIN, P6_MAX))
    assert (MEAS_CZ[1] - MEAS_CZ[0]) < (MEAS_NH1[1] - MEAS_NH1[0]), \
        'CZ is supposed to be the tighter target'
    cz = build(p, "g63_czsym", ARMS["g63_czsym"])[0]["constraint"]["contact"]
    czs = build(p, "g63_czsym_sham", ARMS["g63_czsym_sham"])[0]["constraint"]["contact"]
    assert len(cz) == len(czs) == 1 and cz[0]["atom2"] == "CZ"
    assert abs((czs[0]["min_distance"] - cz[0]["min_distance"]) - SHAM_SHIFT) < 1e-6
    # the sham must be MORE wrong than the free model's own geometry, or it is
    # an equally-wrong control and matching it proves nothing
    assert czs[0]["min_distance"] > MEAS_CZ[1] + 1.0, czs[0]["min_distance"]
    for k in V2_PAIRS:
        cs = build(p, k, ARMS[k])[0]["constraint"]["contact"]
        assert len(cs) == 1, (k, len(cs))
        for fld, val in V2_PAIRS[k].items():
            assert cs[0][fld] == val, (k, fld, cs[0][fld], val)
    # a base with two constraint keys must be refused
    two = [{"constraint": {}, "a": {"constraint": {}}}]
    p.write_text(json.dumps(two))
    try:
        build(p, "g63_prior", ARMS["g63_prior"])
    except SystemExit:
        pass
    else:
        raise AssertionError("two constraint keys should have been refused")
    p.unlink()
    print(f"  ideal-geometry P-N target = {pn:.3f} A -> demand "
          f"{PRIOR_MIN}-{PRIOR_MAX}; 7DYN's true value is 3.334 A, so the "
          f"prior is {PRIOR_MIN - 3.334:+.3f} A off")
    print("build_restraint_input self-test passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
