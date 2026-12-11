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
positions. Second, the mod arms are markedly more variable than the nomod arms
(Mol-1 sd 0.046 vs 0.008; mini-ESM 0.295 vs 0.108), so "mod is more buried" is
partly "mod is less determined."

On the criterion established in `scripts/mod_direction.py` -- sign stability
across seeds -- the direction is consistent. On magnitude it is inside the noise.
Both statements are true and the weaker one governs.

## The crystals cannot grade this either

P6 burial across the four Zhao crystals: 7CIQ 0.536, 7CIR 0.944, 7DYN 0.043,
7CIS 0.285.

**The two records with unmodified P6 differ by 0.41** (7CIQ 0.536 vs 7CIR 0.944),
which is comparable to the entire claimed phosphorylation effect
(0.944 -> 0.043). And both P6-phosphorylated records carry B/meanB of 2.71 and
2.05, so their exposed side chains are the worst-determined atoms in the family.

This is the same conclusion `RESULT_mol1_signed_direction.md` reached by a
different route: the deposited structures disagree with each other by more than
the effect being graded. It holds for burial as well as for conformer identity.

## What this supports and what it does not

**Supported.** Neither engine places P6 where the crystal does, by an order of
magnitude. Neither reproduces the crystal P4 burial direction, and Mol-1 gets it
seed-consistently backwards. The MSA-free Protenix arms are unusable for burial.

**Not supported.** That phosphorylation does or does not change P6 burial in
these engines. All three MSA arms agree in sign and none clears its own noise.

**Not addressed.** Whether burial is the right observable at all. The denominator
is conformation-dependent -- SASA(peptide alone) is not constant across arms, so
a residue that swings out of the groove changes its own reference. Burial is a
ratio of two quantities that both move.
