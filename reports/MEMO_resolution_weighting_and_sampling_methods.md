# MEMO for Monday: Ernest's two suggestions, tested

Date: 2026-12-18. Author: saifsyed08. Not sent to anyone.

## 1. Resolution-weighted RMSD — the premise is right, the inference is not

Ernest: *"If some part of the peptide has very bad resolution we can ignore it in RMSD
calculation. For 7CIQ we can def see that the anchor positions are well defined."*

**The premise is correct.** In 7CIQ the anchors are the best-ordered residues in the
peptide: p1 B=11.0, p2 B=10.6, p10 B=21.1, against p8 B=47.1.

**But per-residue deviation and B-factor are the same variable here.** Correlation
between per-residue state deviation and the higher of the two CA B-factors:

| pair | corr(deviation, B) | mean dev, well-resolved half | mean dev, poorly-resolved half |
|---|---:|---:|---:|
| 7CIQ/7CIR | **+0.778** | 0.17 Å | 2.32 Å |
| 7CIQ/7DYN | **+0.871** | 0.33 Å | 2.74 Å |
| 4NNY/4NNX | **+0.839** | 0.29 Å | 2.32 Å |
| 3FQT/3FQU | **+0.941** | — | — |

7CIQ/7CIR per residue: p1 0.09, p2 0.07, p3 0.15, p4 0.18, **p5 1.04, p6 1.80,
p7 4.56, p8 2.69, p9 1.51**, p10 0.38. The anchors are well resolved *and do not move*.
The whole state change sits at p5–p9, which are exactly the high-B residues.

**Restricting RMSD to well-resolved residues restricts it to the residues that do not
change state.** **CORRECTED 2026-12-18:** an earlier version of this memo said 7CIQ/7CIR
"would fall from 1.84 Å to ≈0.15 Å". **0.15 was eyeballed, not computed**, and no
threshold produces it — I had also conflated the MEAN per-residue deviation (0.17 Å)
with the RMS, and RMSD is a root-mean-square. Computed properly, over the same ten
residues (all-ten RMS 1.867 Å here against the benchmark's 1.843, so the frame agrees):

| filter | residues kept | RMSD |
|---|---|---:|
| none | all 10 | **1.867 Å** |
| B(CA) < 40 | 1–7, 9, 10 | 1.751 Å |
| B(CA) < 35 | 1–5, 10 | 0.464 Å |
| B(CA) < 25 (= better-resolved half) | 1, 2, 3, 4, 10 | **0.206 Å** |
| B(CA) < 20 | 1, 2, 3 | 0.109 Å |

So the effect is **threshold-dependent and that matters for how the point is made**: a
mild filter barely changes anything (1.84 → 1.75), because it still keeps p7 and p8.
A filter strict enough to actually "ignore badly resolved residues" collapses it to
0.11–0.21 Å. The filter removes the phenomenon, not the noise — but only once it is
strict enough to be worth calling a filter.

This is not a confound to be corrected away. A residue sampling two conformations
*refines with a high B-factor*. "Badly resolved" and "the residue that changes state"
are the same observation in this system.

### The salvageable version — and it changes a conclusion

Do not exclude; **compare model error against the per-position crystallographic
uncertainty.** Atomic displacement amplitude u = √(B/8π²) at the discriminating
positions:

| record | discriminating positions | mean B | RMS u | our best achieved error |
|---|---|---:|---:|---:|
| **7DYN** | 5–9 | 41.2 | **0.72 Å** | **0.351 Å — already below it** |
| 7CIR | 5–9 | 27.5 | 0.59 Å | 0.824 Å — above, by ~1.4× |
| 4NNX | 4–7 | 26.2 | 0.58 Å | — |
| 3FQU | 4–5 | 38.3 | 0.70 Å | — |

So on 7DYN we may already be at the floor, and the remaining gap on 7CIR is roughly one
displacement amplitude. **Caveat: u from B is the atomic displacement amplitude, an
upper bound on model coordinate error rather than the coordinate error itself.** The
correct statistic is a DPI or Luzzati estimate; this is the order of magnitude, not the
number.

### A data-quality flag we did not have

**3FQU position 5 is SEP at occupancy 0.50, B(CA) 45.7, side-chain B 77.3.** The
phosphoserine in our *only* clean transfer pair is modelled at half occupancy. That is
a real caveat on every Q1/Q2 transfer number and it was not in the ledger.

## 2. Sampling methods — one is a direct match, one is already downgraded

**ConforMix** ([arXiv 2512.03312](https://arxiv.org/pdf/2512.03312), NeurIPS 2025)
steers diffusion sampling away from the dominant conformation at inference time with
classifier guidance, filtering and free-energy estimation, and **is implemented in
Boltz-1**, noting that default Boltz sampling usually recovers only one state. This is
the closest published match to our diagnosis — the basin is reachable (31/200) and the
failure is probability mass, not representation — and it needs no retraining.
**Caution:** our keyed-noise eval path explicitly refuses `fk_steering`, so a steering
method may collide with `BOLTZ_KEYED_NOISE` and that interaction has to be checked
before trusting any result from it.

**Pair-representation scaling**
([biorxiv 2026.01.23.701250](https://www.biorxiv.org/content/10.64898/2026.01.23.701250v2.full),
[PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC13580555/)) was already assessed in
`STRATEGY_four_fixes_assessed.md` as "cheap, low prior". That judgement now has
external support: across 86 two-state targets the mean TM-score gain was **+0.014 for
AF3 and +0.007 for Boltz-2**. They also report that scaling *after* the Pairformer
**narrows** the ensemble — placement matters, which sits well with our own finding that
the Pairformer carries the phospho signal. They apply AFsample-style dropout at 0.25 in
the Pairformer and MSA stacks during sampling, which is a cheaper thing to try first.

**Also relevant, not directly applicable:** CryoBoltz guides Boltz-1 to multiple states
using cryo-EM density ([arXiv 2605.09832](https://arxiv.org/pdf/2605.09832)) — we have
no maps, but the guidance machinery transfers; distance-restraint-guided diffusion for
Boltz-2 ([preprint](https://www.researchgate.net/publication/400338435_Distance-Restraint-Guided_Diffusion_Models_for_Sampling_Protein_Conformational_Changes_and_Ligand_Dissociation_Pathways));
`sampleworks`, which reports guidance **reduces but does not eliminate** training-set
bias ([link](https://thestacks.org/publications/sampleworks-release)); and a survey,
[arXiv 2509.17224](https://arxiv.org/pdf/2509.17224).

**Gap worth saying out loud on Monday: none of this literature addresses peptide-MHC.**
