# P6 depth does not walk in as a bidirectional selector — the sign inverts, and even corrected it's weak

2026-12-21. Direct test requested: rank the 200 7DYN-conditioned samples (same basin-run
blocks, jobs 3684866-69) by LOW P6 depth, using the EXACT SAME frame/plane/normal fit on
the 7CIR-conditioned analysis (not refit — a genuine out-of-sample application, not a
second curve-fit), and report retrieval against random.

## The naive hypothesis fails outright

7CIR's crystal P6 depth is 6.475 Å; 7DYN's crystal P6 depth, same frame, same normal, is
**4.557 Å — lower**, as expected (7DYN's P6 is the exposed, evicted one). The natural
hypothesis was: rank 7DYN-conditioned samples by LOW depth, get a clean sign flip, walk in
with a bidirectional selector.

**That is not what the model's own samples show.** Spearman(P6 depth, rmsd-to-7DYN-truth)
on the 7DYN-conditioned samples = **+... no: -0.7578**, p=1.4e-38 — strong, but the WRONG
sign for the naive story. Within the model's own output distribution, **higher** depth
predicts **better** recovery of 7DYN, not lower. The crystal contrast (7DYN sits lower than
7CIR) does not carry over to how the model's samples are internally organized.

## Ranking by low depth, as asked: it does not flip cleanly — it is backward

| | best rmsd | random best-of-k | gain |
|---|---:|---:|---:|
| top-1 | 1.784 | 0.972 | **-0.813 Å** |
| top-5 | 1.395 | 0.574 | **-0.821 Å** |
| top-10 | 1.391 | 0.490 | **-0.901 Å** |

**0/4 folds beat their own random baseline.** Ranking by low P6 depth on 7DYN-conditioned
samples is worse than random, consistently, at every K and every fold. This is not "no
signal" — it is the wrong direction entirely.

## Ranking by HIGH depth instead (the empirically correct sign): real but weak, not a selector

| | best rmsd | random best-of-k | gain |
|---|---:|---:|---:|
| top-1 | 0.516 | 0.972 | +0.456 Å |
| top-5 | 0.516 | 0.574 | +0.059 Å |
| top-10 | 0.516 | 0.490 | **-0.026 Å** |

3/4 folds beat random at top-1, but the gain collapses by top-5 and reverses by top-10 —
nothing like 7CIR-conditioned's clean +1.287/+0.840/+0.764 across all three K with 4/4
folds. Even granting the correct sign after the fact, this does not reach selector quality.

## The answer to the question asked

**No — you do not walk in with a prospective bidirectional state selector.** The sign does
not flip cleanly from the 7CIR result; it inverts relative to the naive (crystal-based)
prediction, and even once that inversion is corrected for, the retrieval is weak and
inconsistent across folds, nothing like the strength seen on 7CIR-conditioned samples.
P6 depth/burial is, on the evidence collected tonight, **a real selector on 7CIR-conditioned
samples specifically, and not a general state-detection axis that transfers to the other
conditioning arm** — consistent with, and now sharpening, follow-up 2's finding that burial
itself only weakly and non-significantly-by-the-pre-registered-bar generalized to 7DYN
(rho dropped from -0.748 to -0.255). This result goes further: depth's sign on 7DYN
conditioning isn't just weaker, it's inverted from the naive prediction.
