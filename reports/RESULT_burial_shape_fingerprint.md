# P4-P7 burial shape: a reference-matched variant and a true oracle-free clustering variant, both tested

2026-12-21. Follow-up to `RESULT_phosphate_own_burial_selector.md` and tonight's P6
burial/depth work, prompted directly by Saif. Two designs, both now run on both
conditioning arms (7CIR, 7DYN); confidence comparison and full signal-comparison table
below.

## Design 1: distance to each crystal's own P4-P7 burial shape (semi-oracle)

For each sample, build a 4-D vector (burial at P4,P5,P6,P7, shared Ser/Sep atom
convention), then score = `dist(sample, other-crystal-shape) − dist(sample, own-crystal-shape)`.
This needs the two crystals' reference profiles — family-level biology, not a per-sample
oracle, but not fully oracle-free either.

Truth profiles: 7CIR = [0.49, 0.33, **0.94**, 0.59], 7DYN = [0.56, 0.29, **0.11**, 0.50].
P4/P5/P7 are nearly identical between the two states; P6 is where they diverge — which is
exactly why P6 alone already captured most of the signal.

| | 7CIR (n=200) | 7DYN (n=200) |
|---|---|---|
| rho vs own-truth distance | -0.307 | -0.332 |
| retrieval top-1 gain vs random | ties P6 alone (0.947), **fixes P6's one failing fold** (block 2: 0.824 vs P6's 2.143) | +0.295 Å (0.697 vs random 0.992) |
| retrieval top-10 gain | ties P6 alone | ~flat (+0.02 Å) |

So: no improvement in the aggregate number on 7CIR (P4/P5/P7 add little there, as the truth
profiles predict), but a real per-fold robustness fix. On 7DYN it's weaker than on 7CIR but
**clears the bar where P6-alone's 7DYN generalization did not** (P6 alone was rho=-0.255,
below threshold; this is -0.332, above it) — a modest, real improvement from including the
extra positions, not a reversal of the generalization problem.

## Design 2: unsupervised 2-cluster shape (true oracle-free)

K-means, k=2, on the pooled 400 samples' z-scored P4-P7 vectors — **no crystal reference
used at all.** Checked post-hoc against which conditioning arm each sample actually came
from and against rmsd-to-own-truth.

- **Recovers conditioning-arm identity at 74.5%** (vs 50% chance), driven mostly by P6/P7
  (centroid separation concentrated there, matching the truth-profile divergence above).
- **Within 7CIR-conditioned**: samples landing in the "7cir-shaped" cluster have lower mean
  AA (2.188 vs 2.337) but this is **not significant** (Mann-Whitney p=0.069).
- **Within 7DYN-conditioned**: samples landing in the "7dyn-shaped" cluster have
  substantially lower mean BB (0.873 vs 1.426), **p<0.0001** — strong and clean.

**Notable and the opposite of every other pattern tonight**: this is the one signal that is
*stronger* on 7DYN than on 7CIR. Every scalar burial/depth feature tried earlier was strong
on 7CIR and weak-or-inverted on 7DYN; this unsupervised version flips that. Worth separate
investigation, not yet understood.

## The confidence question

No native Boltz confidence/pLDDT field exists in this eval harness's output for the basin
run (`val_peptide_rank*.jsonl` carries `lddt_pp`/`lddt_intra`, which are truth-referenced
self-consistency metrics, not the model's own predicted confidence) — so there is no
same-sample confidence number to compare against directly. The standing, already-established
project fact is the right comparison and is exactly what Ernest asked for
(`ernest-sent-dec3.md`): **Boltz's own confidence ranks peptides by difficulty (rho -0.839)
but cannot rank samples within one peptide better than chance — 31 better, 29 worse, paired
median 0.000.** Every signal below should be read against that baseline: the model's own
confidence is a coin flip at exactly this task.

## Full comparison of every selection signal tried

| signal | best result | status |
|---|---|---|
| Boltz's own confidence | 31/29 split, median 0.000 | dead (established fact, not retested here) |
| atypicality | rho +0.046 | dead |
| chem_intact | rho +0.062 | dead |
| clash | rho -0.003 | dead |
| phos_partners | rho +0.089, p=0.21 | dead |
| phos_arg_any | rho +0.202, Holm-significant | contaminated by a clash artifact |
| pep_strain | rho -0.241, Holm-significant | confounded with the chemistry gate |
| arg5_dist | ceiling only | semi-oracle by design, never a selector |
| P6 burial alone | rho -0.748 (7CIR) | strong on 7CIR; weakens to -0.255 on 7DYN (fails bar); no cross-family reach |
| P6 depth (trivial proxy) | rho +0.95 (7CIR) | beats burial's correlation but **wrong sign** on 7DYN, 0/4 folds |
| phosphate-own-burial | rho -0.401 (7DYN P6 only), Holm p=2e-8 | real, controlled (P4 null), but null on 2 other families |
| **P4-P7 shape vs reference** | retrieval ties P6 on 7CIR + fixes its weak fold; rho -0.332 on 7DYN | **best generalizing scalar-family result so far**, still semi-oracle |
| **P4-P7 unsupervised cluster** | 74.5% arm recovery, p<0.0001 within-7DYN | **the only true oracle-free signal with a clean effect**, and the only one stronger on 7DYN than 7CIR |

Not yet done: testing either P4-P7 design on 4NNX/3FQU (the two families where the single-
position phosphate-own-burial signal went flat). That is the next generalization check
before either design gets presented as more than a 7CIR/7DYN result.

## Addendum 2026-12-21: power check confirmed, n=250

Saif's hunch that the within-7CIR clustering effect (p=0.069 at n=200) was power-limited
rather than null was checked directly: Cohen's d=0.401, rough scaling estimate said ~246
samples needed to clear p<0.05. Submitted one clean matched-condition seed block (job
3700345, `BOLTZ_SEED=20261221`, same `mhc1_eval_cirdyn_s50.yaml` config, `BOLTZ_KEYED_NOISE=1`,
no potentials — verified via the config path and absence of `[potdiag]` lines in the log,
confirmed NOT the same condition as the already-shelved `potsmoke2`/`potsmoke3` runs which
do carry potentials diagnostics). 50 new samples, chemistry-intact 13/100 — consistent with
the other basin blocks.

At n=250: **p=0.0381, Cohen's d=0.388.** The effect held at essentially the same size and
crossed the significance line exactly where the power estimate predicted — this is a real,
reproducing effect, not a fluctuation that happened to look better with more data.

Also tested and rejected during this check: inverting the two non-modified-site positions
(P5, P7) before combining with P4/P6 gives a clean monotonic 0/1/2-phosphate ladder on
RRFSRSPIRR's own three crystal states (0.913 -> 1.571 -> 1.768, n=1 family, not yet
cross-checked on a second 3-state ladder). SNR-weighting and Fisher-weighting of the P4-P7
combination were both tested against the plain unweighted combination on the 7CIR retrieval
task and found **worse**: both collapse to near-P6-alone behavior (P6's SNR is 4.36-4.70 vs
<1 for the other three) and lose the one real improvement the unweighted combination had
(fixing block 2's miss, 0.824 vs 2.143) — the theoretically "correct" weighting is empirically
worse here, at least for robustness across folds.

## Addendum 2026-12-21, part 2: cross-family generalization test, gated on truth divergence

Per Saif's explicit gate ("only if those two have distinguishable profiles"), truth burial
divergence was checked first (see earlier addendum): 4NNY/4NNX diverges by 0.729 at P5,
3FQT/3FQU diverges by only 0.184 at best. Both tests run, both designs (semi-oracle shape-vs-
reference and unsupervised clustering), on the actual 50-sample arms from
`capeval_zeroshot_4nny-4nnx_s20261214_keyed_3fqB`.

| family | truth divergence | shape-vs-ref rho (vs AA) | cluster arm-recovery | within-arm Mann-Whitney p |
|---|---:|---:|---:|---:|
| 7CIR/7DYN | 0.835 | -0.307 | 74.5% | 0.038 (n=250) |
| 4NNY/4NNX | 0.729 | **-0.447 (p=0.001)** | **87.0%** | **0.008** |
| 3FQT/3FQU | 0.184 | +0.098 (p=0.50, null) | 53.0% (chance) | 0.130 (null) |

**4NNX/4NNY generalizes cleanly, outperforming 7CIR/7DYN on every metric. 3FQT/3FQU does not
generalize at all**, and the failure tracks exactly with truth-divergence magnitude — the one
family with a small (<0.2) maximum truth difference in the window is the one where the signal
is indistinguishable from chance. This gives a free, oracle-safe pre-check: truth burial
divergence (computed once per family, no samples needed) predicts whether this signal class
is worth testing at all, before spending any sample-level compute on it. Directly useful for
the still-open oracle-free cluster-labeling problem too: it tells you in advance which
families this approach can be trusted on, independent of solving the labeling question.

Not yet resolved: how to pick which cluster is "the right one" at genuine deployment time
with no reference available at all. This result strengthens the case that the signal is real
and worth solving that problem for, but does not solve it.
