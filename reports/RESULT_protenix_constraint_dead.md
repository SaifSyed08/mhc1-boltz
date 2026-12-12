# The Protenix constraint channel is dead, proved from the structures

2026-12-11. **Zero GPU** -- scored from predictions already on disk. This closes
an experiment that was voided three times; the earlier verdicts came from reading
the source, this one from the output.

## The test

`p6pin_real` and `p6pin_sham` are byte-identical inputs apart from the
`constraint` block, run on the same checkpoint
(`protenix_base_default_v1.0.0`) with the same seed. The sham is the real
restraint with **every window shifted +4 Å**. Six contact restraints, all at
peptide position 6.

If the channel works, the two must disagree on the pairs they name. Measured on
exactly those pairs:

| restrained pair | real demands | sham demands | free | **real** | **sham** |
|---|---|---|---:|---:|---:|
| P6 CB – Glu155 OE1 | 5.8–6.8 | 9.8–10.8 | 7.55 | **8.78** | **8.78** |
| P6 O2P – Arg62 NH2 | 6.6–7.6 | 10.6–11.6 | 11.50 | **14.21** | **13.94** |
| P6 CB – Glu155 CD | 6.8–7.8 | 10.8–11.8 | 8.29 | **9.09** | **9.10** |
| P6 OG – Arg62 NH2 | 6.8–7.8 | 10.8–11.8 | 10.76 | **13.05** | **12.90** |
| P6 CB – Glu155 NE2 | 7.0–8.0 | 11.0–12.0 | 8.20 | **8.66** | **8.67** |
| P6 OG – Glu155 OE1 | 7.1–8.1 | 11.1–12.1 | 7.51 | **7.85** | **8.04** |

n=10 per arm. **Real and sham agree to within 0.01–0.27 Å on every pair, while
their demands differ by 4 Å.** Restraints satisfied: **real 1/6, sham 0/6** --
and the single hit is coincidence, since sham misses the same pair.

**The restraint content is discarded.** Confirmed, from the output side, with a
sharp observable. Consistent with `embedders.py:413` returning
`z_constraint = None` and `configs_base.py:290` defaulting
`contact_embedder.enable: False`.

## The trap this exposes, which is worse than the dead channel

Real and sham are **not** equal to free. They differ systematically -- up to
**+2.71 Å** (P6 O2P–Arg62 NH2: free 11.50, constrained ~14.1) -- and the
differences far exceed the within-arm sd of ~0.4 Å.

**Merely having a `constraint` key present changes Protenix's output without its
content being honoured.** Nothing else differs: same seed, same MSAs, same
sequences, same modifications.

So the natural baseline is the wrong one:

> **A restraint experiment must compare constraint-present against
> constraint-present-with-different-content, never against the free arm.**
> Comparing against free credits a presence artefact as conditioning. That is
> precisely how this experiment was voided the first time.

`scripts/score_restraint.py` now implements this: its gate measures the forcing
control against the **real-content** arm, not free, and refuses to report the
real arm's result unless the forcing control deforms the structure.

## A finding worth more than the dead channel

The free arms place the **P4** phosphate far from Glu63, exactly as Boltz-1 does:

| model | P4 phosphate – Glu63 OE | n |
|---|---:|---:|
| crystal 7DYN | **4.47 Å** | 1 |
| Boltz-1 `prune` | 8.17 ± 0.35 | 20 |
| Protenix `p6pin_free` | 9.12 ± 0.29 | 10 |
| Protenix `zhao` (free) | 9.03 ± 0.30 | 45 |

**Two independent architectures, trained independently, both refuse to bring the
P4 phosphate near Glu63's carboxylate -- by +3.7 to +4.7 Å, across 75 samples,
with per-arm sd ≈ 0.3 Å.** This is a convergent failure mode, not a quirk of our
pinned Boltz-1, which makes it considerably more interesting than a single-model
defect. See `RESULT_p4_glu63_refusal.md` for the Boltz-1 side, where the Arg62
salt bridge *is* formed correctly in 20/20 while Glu63 is missed in 20/20.

Mechanism still unresolved: charge and side-chain reach are collinear across the
P4 chemistry arms, and the isosteric test (ASN/ASP, GLN/GLU) is running.

## Not claimed

- The presence artefact is **not** explained. It could be feature-tensor shape,
  RNG consumption, or a token-count change. It is documented, not diagnosed.
- One record, one checkpoint for the restraint test.
- `protenix_base_constraint_v0.5.0` is **untested** -- it is the only checkpoint
  that enables the embedder, now downloaded, and job 3671190 is the first run.
  Nothing here says conditioning fails on *that* model.
- Not independently audited.
