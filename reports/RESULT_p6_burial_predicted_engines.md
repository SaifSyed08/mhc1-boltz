# Mol-1 and Protenix both place 7CIR's P6 in solvent where the crystal buries it, and neither reproduces the P4 burial direction

Computed 2026-12-11 with `scripts/pred_sasa_engines.py` on **already-generated**
predictions. No new inference. 150 structures: 5 engine arms x 2 chemistry arms
x 3 seeds x 5 samples.

Method identical to `scripts/pser_sasa.py` and `scripts/pred_sasa.py`, so these
numbers are comparable to `RESULT_sasa.md` and `RESULT_epr_p6_burial.md`:
burial = 1 - SASA(residue, in complex) / SASA(residue, peptide alone),
Lee-Richards, probe 1.4 A, 100 slices, explicit radii, shared SER/SEP atom set
`{N, CA, C, O, CB, OG}`.

## Scope, verified before any number

7CIR is **SEP at P4**; **P6 is SER in both arms**. So P6 measures the remote
effect of P4 phosphorylation on an unmodified residue -- the same quantity as
the EPR table, where P6 was SER in all seven records.

Every one of the 150 structures passed the scope checks: peptide chain found by
length (not by name), 10 residues, 6 atoms scored, P6 = SER everywhere, P4 = SEP
in `mod` and SER in `nomod`, peptide sequence identical within each arm. The two
arms are genuinely different inputs and the modification round-tripped into both
engines' output.

## The result that matters is absolute, not differential

| | P6 burial |
|---|---:|
| **crystal 7CIR** (SER, B/meanB = 1.01, best-determined P6 in the family) | **0.944** |
| Mol-1 `cf0_msa`, nomod | 0.006 |
| Mol-1 `cf0_msa`, mod | 0.060 |
| Protenix base default + MSA, nomod | 0.055 |
| Protenix base default + MSA, mod | 0.119 |
| Protenix mini-ESM, nomod | 0.090 |
| Protenix mini-ESM, mod | 0.261 |

The crystal buries P6 almost completely. **Every MSA-enabled engine places it
essentially in solvent** -- 0.006 to 0.26 against 0.944. That miss is roughly
**5x the largest mod-nomod delta** found anywhere in this table, so the
differential question is being asked about a residue neither engine has put in
the right place to begin with.

*(This read "17x" until audit, 2026-12-11. 17x was the largest miss divided by
Mol-1's own and SMALLEST delta, 0.938/0.054. Against the largest delta in the
table -- mini-ESM's 0.171 -- it is 0.938/0.171 = 5.5x. The conclusion is
unchanged; the multiplier was about 3x too high and used the wrong denominator.)*

### The MSA-free Protenix arms look closer and must not be quoted

| arm | P6 mod | P6 nomod | sd | min | max |
|---|---:|---:|---:|---:|---:|
| Protenix base default, no MSA | 0.802 | 0.592 | 0.15 / 0.34 | 0.000 | 1.000 |
| Protenix base 20250630, no MSA | 0.750 | 0.820 | 0.32 / 0.27 | 0.102 | 1.000 |

Their means sit near the crystal's 0.944, but they span the entire scale from 0
to 1 with sd 0.15-0.34. A mean that lands near the truth while the samples cover
every possible value is not accuracy. This is consistent with
`RESULT_protenix_msafree_fails.md` and these two arms are excluded from every
conclusion below.

## The positive control fails in every engine

P4 is where the chemistry is. If P4 burial does not respond, the comparison is
inert and the P6 number means nothing.

**Crystals say phosphorylation buries P4, and the EPR family is what carries
that claim.** The matched Zhao pair -- same peptide, SER vs SEP at P4 -- is
7CIQ 0.333 -> 7CIR 0.353, **+0.020**. The EPR family replicates the direction on
an independent scaffold and allele: SEP 0.432/0.453/0.459 against SER
0.283/0.385, **+0.05 to +0.18**. Every SEP record exceeds every SER record there.

**The Zhao pair is not independent corroboration.** Its +0.020 is on the
shared-atom basis; on an all-atom basis the same pair is 0.333 -> 0.288, i.e.
**-0.045**, the opposite sign. The shared-atom basis is the correct one here
because it is the basis the predictions are scored on, so the comparison is
internally consistent -- but a direction that flips under the other defensible
atom set at this magnitude is a tie-breaker, not evidence. The EPR table, where
min(SEP) 0.432 exceeds max(SER) 0.385 across five records, is the load-bearing
support. (Found by audit, 2026-12-11.)

**Predictions, P4, mod - nomod:**

| engine | delta | per-seed mod | per-seed nomod |
|---|---:|---|---|
| Mol-1 `cf0_msa` | **-0.033** | 0.338 / 0.353 / 0.336 | 0.386 / 0.371 / 0.371 |
| Protenix base default + MSA | -0.004 | 0.417 / 0.426 / 0.433 | 0.431 / 0.426 / 0.432 |
| Protenix mini-ESM | -0.020 | 0.420 / 0.385 / 0.367 | 0.413 / 0.409 / 0.410 |

Not one engine reproduces the crystal's direction. Mol-1's **-0.033 is
seed-consistent 3/3** -- every mod seed below every nomod seed, against
within-arm sd of 0.013 and 0.010 -- so it is not noise, and it points the **wrong
way**: Mol-1 makes P4 *less* buried when phosphorylated, where both crystal
families make it more buried.

## P6, the differential question as asked

| engine | mod | nomod | delta | per-seed mod | per-seed nomod |
|---|---:|---:|---:|---|---|
| Mol-1 `cf0_msa` | 0.060 | 0.006 | +0.054 | 0.082 / 0.053 / 0.044 | 0.004 / 0.005 / 0.009 |
| Protenix base default + MSA | 0.119 | 0.055 | +0.064 | 0.129 / 0.054 / 0.174 | 0.045 / 0.055 / 0.064 |
| Protenix mini-ESM | 0.261 | 0.090 | +0.171 | 0.212 / 0.342 / 0.231 | 0.103 / 0.073 / 0.094 |

All three MSA-enabled engines move P6 in the **same direction**: phosphorylating
P4 makes P6 *slightly more buried*. Mol-1 and mini-ESM are seed-consistent 3/3;
Protenix+MSA is 2/3 (seed 2 overlaps).

**Two reasons not to lead on this.** First, by the conservative criterion the
script applies -- the delta must exceed the widest within-arm range -- **none of
these is resolvable**, and the script says so for all five engines at both
positions. *(Caveat on that criterion, 2026-12-11: a range is not a valid
yardstick, because its expectation grows without bound with n -- about 2.33 sd
at n=5, 3.49 at n=15, 6.47 at n=1000 -- while the standard error of the mean
shrinks. At n=15 it is roughly 13x too wide, and it gets MORE conservative the
more data you collect, which no sound test does. It should be replaced with a
per-seed paired test. Until that is run, "not resolvable" here means "not
resolvable by an over-strict rule", which is weaker than it sounds.)* Second, the mod arms are markedly more variable than the nomod arms
(Mol-1 sd 0.046 vs 0.008; mini-ESM 0.295 vs 0.108), so "mod is more buried" is
partly "mod is less determined."

On the criterion established in `scripts/mod_direction.py` -- sign stability
across seeds -- the direction is consistent. On magnitude it is inside the noise.
Both statements are true and the weaker one governs.

## The crystals cannot grade this either

P6 burial across the Zhao crystals: 7CIQ 0.536, 7CIR 0.944, **7DYN 0.109**.

**7DYN is 0.109, not 0.043** (corrected 2026-12-11). 0.043 comes from
`pser_sasa.py:182`, which drops SEP's own P/O1P/O2P/O3P from the system
entirely; `pred_sasa.py:114` keeps them as occluders over OG and returns 0.109.
`RESULT_sasa.md:105-155` had already diagnosed exactly this and concluded
verbatim "Quote the dump figures." The 0.043 here contradicted this project's
own resolved position. **The swing is 0.944 -> 0.109 = -0.835, not -0.90.**

**7CIS is excluded: it is register-shifted, not merely uncertain.** Superposing
on chain-A CA 1-180 (Kabsch RMSD 0.19 A) puts 7CIS's P6 CA **2.61 A from 7CIR's
P7** and **0.51 A from 7DYN's P7 (PRO)**, against 4.03 A from 7DYN's own P6.
From index 6 onward 7CIS is shifted by +1, so its "P6" is not the same position
as everyone else's. Its former entry of 0.285 is withdrawn from every
comparison. **Dropping it leaves the separation resting on a single pair.**

**The two records with unmodified P6 differ by 0.41** (7CIQ 0.536 vs 7CIR
0.944), which is half the entire phosphorylation swing -- and 7CIQ vs 7CIR
differ **only at P4**. So roughly half the headline magnitude is reachable
without touching P6 at all, and at n=1 per cell the P6-specific share is not
identified.

**The B-factor caveat was overstated and is corrected.** The 2.71 figure was
computed over all SEP atoms including the phosphate, which this table does not
measure. On the six atoms burial actually scores, 7DYN is **1.85x** mean B --
below the 2.0 threshold this report's own method applies. The P6 CA excursion
between 7CIR and 7DYN is ~6.8 A, roughly 9x coordinate precision at these
resolutions. **The eversion is real**; the earlier caveat was too strong in that
direction.

**A confound to state rather than hide:** the two exposed-P6 structures are also
the two lowest-resolution ones (1.59 / 1.81 A buried vs 2.00 / 2.10 A exposed),
perfectly rank-correlated with the claimed burial order. This does not explain a
6.8 A displacement, but it is the first thing a crystallographer will ask.

This is the same conclusion `RESULT_mol1_signed_direction.md` reached by a
different route: the deposited structures disagree with each other by more than
the effect being graded. It holds for burial as well as for conformer identity.

## What this supports and what it does not

**Supported.** Neither engine places P6 where the crystal does, by an order of
magnitude. Neither reproduces the crystal P4 burial direction, and Mol-1 gets it
seed-consistently backwards. The MSA-free Protenix arms are unusable for burial.

**Not supported.** That phosphorylation does or does not change P6 burial in
these engines. All three MSA arms agree in sign and none clears its own noise.

**Tested, and it does not rescue the ratio objection.** Burial's denominator is
conformation-dependent -- SASA(peptide alone) is not constant across arms, so a
residue swinging out of the groove changes its own reference, and burial is a
ratio of two moving quantities. That is a real weakness of the observable, so it
was checked directly on the load-bearing pair: the **raw complex-state** SASA of
P6's six atoms is **3.74 A^2 in 7CIR against 88.89 A^2 in 7DYN**. The numerator
carries the entire effect and the ratio is not what produces it. The objection
is therefore noted and **dismissed for this pair specifically** -- it may still
bite elsewhere, so quote raw complex SASA alongside burial wherever the
denominator could be doing work. (Checked by audit, 2026-12-11.)

**Still not addressed.** Whether burial is the right observable in general. A
contact census is more robust where it is available: MHC/b2m heavy atoms within
8 A of P6's side chain, with nearest approach, is **7CIQ 91 / 4.45 A, 7CIR 108 /
3.57 A, 7DYN 10 / 6.34 A**. That is a count and a distance, immune to both the
denominator objection and the B-factor objection.

**CORRECTED: 91 / 108 / 10 are PAIR counts, not atoms.** Each is the number of
(MHC atom, P6 side-chain atom) pairs within 8 A, so an MHC atom near two P6
atoms is counted twice. The **unique MHC/b2m atoms** are **52 / 67 / 6**. The
sentence above should read "pairs", not "atoms".

This changes the attribution ratio. On pairs the P4-only change moves P6's
neighbourhood by 17 (91->108) against 98 for P6 phosphorylation (108->10), which
is the ~6x originally quoted. **On unique atoms it is 15 (52->67) against 61
(67->6), i.e. 4.1x.** Quote **4.1x**: the unique-atom count is the one that
means what the sentence claims. The qualitative conclusion -- the P6-specific
effect dominates the remote effect by several fold -- is unchanged.
