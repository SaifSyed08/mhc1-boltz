# Phosphorylating position 6 moves position 6 the right way; every mimic moves it the wrong way

> **TWO UPDATES, 2026-12-12.** (1) The OXT confound flagged below is now
> **controlled and the result survives** — see "The OXT control" at the end.
> (2) **Every chem run in this report, including this one, was made in
> SINGLE-SEQUENCE MODE with no MSA.** Boltz logs
> `"Found explicit empty MSA ... will run these in single sequence mode. Keep in
> mind that the model predictions will be suboptimal"` for all of
> 3672142/3/4/5 and 3673680/1/3673737. Every arm is equally MSA-free, so the
> between-arm contrasts are internally valid, but this is a **different regime
> from all the restraint work**, which verified `N_msa 12424`. Any slide using
> these numbers must say "in single-sequence mode".

2026-12-12. **Zero GPU** — the n=20 data for all 14 arms was already on the
cluster and had never been scored. An adversarial audit of
`scripts/chem_truth_direction.py` found it before I submitted a job that would
have bought n=15 of arms I already held at n=20.

## What was already on disk

`runs/chem_intervention_n20/pre` (9 arms) and `runs/chem_intervention_p6n20/pre`
(6 arms), **n=20 each**, seed 20261208, `predict` preset, typing off,
200 steps, recycling 3. The two `none` sets are **byte-identical**
(md5 `f9e2942…`), so one joint table over the 14 distinct arms is valid.

## The estimand, and the statistic — which is not the one I pre-registered

`t` = pep(7DYN) − pep(7CIQ), the crystal's own response to phosphorylation:
**|t| = 7.316 Å** over 10 CA, of which **5.608 Å is at position 6** (77% of
|t|² is residues 6–7). `r` = pepmean(arm) − pepmean(`none`). Groove-180 frame.

Readout: **`r · t̂` at position 6, in Å** — a signed distance, tested against
the 95th percentile of |proj| from the arm's **own within-arm residuals**
resampled at the same n.

**The cosine is withdrawn as a statistic, at every dimension.** Two reasons:

1. **It cannot be improved by more samples.** A cosine is scale-free, so
   averaging more samples shrinks the noise *magnitude* and leaves its
   *direction* distribution alone. Resampling one residual pool at k = 5 / 20 /
   1000 gives |cos|₉₅ = 0.567 / 0.577 / 0.582 while |proj|₉₅ falls
   0.402 → 0.197 → 0.028 Å. I had pre-registered a cosine threshold and a run
   to "triple n" — the one thing that could not have helped it.
2. **At a single position it is not a statistic at all.** The vector is
   3-dimensional, so for an isotropic direction cos θ is uniform on [−1,1],
   |cos| is uniform on [0,1], and **its 95th percentile is 0.95 by
   construction** (400k draws: mean 0.501, 95th 0.950). A per-residue cosine of
   +0.91 sits *below* its own null. The audit recommended leading with exactly
   that number; it is not usable, and this is the one place I disagree with it.

The isotropic 30-dim threshold of 0.355 the script used to print was also
**too lenient by about half**: rebuilt from real residuals it is 0.52–0.58.
`matched_null()` now builds it, and the script says so where it prints it.

## The result, n=20, all 14 arms

| arm | position 6 | proj₆ (Å) | null₉₅ | % of 5.608 Å | samples positive |
|---|---|---:|---:|---:|---|
| **`sep6`** | SEP | **+1.310** | 0.194 | **23.4%** | **20/20** |
| **`sep4_sep6`** | SEP | **+1.206** | 0.217 | **21.5%** | **20/20** |
| `ala4_ala6` | ALA | +0.554 | 0.277 | 9.9% | 19/20 |
| `ala6` | ALA | −0.289 | 0.281 | — | 4/20 |
| `glu6` | GLU | −0.289 | 0.665 | — | 14/20 |
| `asp6` | ASP | −0.511 | 0.211 | — | 0/20 |
| `asn6` | ASN | −1.417 | 0.511 | — | 0/20 |
| `asp4_asp6` | ASP | −0.013 | 0.563 | — | — |

`none` against itself, split-half: **−0.035 Å**. Permutation p (20 000 label
shuffles): `sep6` and `sep4_sep6` **5e-05**, `asp6`/`asn6` 5e-05 the wrong way,
`ala6` 0.0495, `glu6` 0.398.

**The two phosphate arms are the only ones above +0.6 Å, they are 2.4× the best
non-phosphate arm, and every one of their 40 samples individually points the
right way** (`sep6` +0.58…+2.00, `sep4_sep6` +0.54…+1.86). Against that,
`none`'s own split-half is 0.035 Å.

So the model is **not** chemically blind at position 6. It moves the backbone
~23% of the way toward the crystal's phospho conformer, reproducibly.

## What this kills

- **Phosphomimetics are dead at position 6 as well as position 4.** ASP, GLU
  and ASN at position 6 all move it the **wrong way**, two of them
  significantly (`asp6` 0/20 samples positive, `asn6` 0/20). The carboxylate
  is not a usable stand-in for the phosphate in this model — at either site.
- **`asp4` is a flat zero at adequate n**: cos −0.027, proj −0.034, p=0.41.
  At n=5 it had looked like a small negative. `glu4` is wrong-way and
  significant. The P4 phosphomimetic route is closed.
- **`ala4_ala6`'s positive projection at n=5 was noise.** It was +0.319 Å on
  the full axis at n=5 and is **−0.055 Å at n=20**. This is the second time on
  these exact arms that n=5 → n=20 reversed a headline.

## What it does not establish, and the control now running

**The confound is real and it is specific.** The two arms carrying the signal
are **exactly** the two with a spurious internal OXT on residue 6 and a C6–N7
bond stretched to 1.46–1.59 Å (n=20: `sep6` 12/180 bonds out of range,
`sep4_sep6` 37/180; all 10 non-phospho arms have **zero**). The OXT sits 2.07 Å
from N7 — right where the signal is. Potentials were off, so nothing in the
data on disk can separate the two.

`ala4_ala6` reaching +0.554 Å with no defect shows a positive position-6 motion
is *achievable* without it. That breaks a perfect correlation; it does not
clear the confound.

**Jobs 3673680 / 3673681** are the control: 13 arms, n=20, potentials **on**,
one seed, differing **only** in `BOLTZ_PARENT_TYPING` (`prune` vs `off`).
`prune` drops the OXT while keeping per-atom tokenisation at 10 tokens, so the
arms stay comparable. Two conditions at one seed rather than two seeds, so a
change is attributable to the typing and not to n, potentials and typing at
once. `ala4` and `tpo4` were added — without them `asp4`/`glu4`/`sep4` have no
minimal-substitution comparator and there is no SEP-vs-TPO check.

**Pre-registered, before it reads out:** `sep6`'s proj₆ stays positive and above
its matched null. It is +1.310 Å against 0.194 now. **If pruning the OXT
collapses it, the signal was the defect.**

## Also not established

- One peptide family, one checkpoint, one seed. The seed replication is still
  owed; it is cheap and was deliberately traded for the attribution control.
- `sep6` has **no matching deposit** — 7DYN carries SEP at both 4 and 6, so the
  30-dim axis is the crystal's response to *double* phosphorylation and is not
  that arm's ground truth. The **position-6** readout survives this because the
  crystal's position-6 displacement is attributable to the position-6
  phosphate, and that is where all the signal is. It does not fully dissolve:
  7CIR (SEP4 only) still moves CA6 by 1.71 Å, so position 4 influences
  position 6 in the crystal too. The clean experiment needs a SEP6-only
  deposit, which does not exist.
- The five single-P6 arms are **not independent**: their response vectors are
  mutually parallel (cos(`ala6`,`asp6`) = +1.00, `asn6` +0.96, `glu6` +0.84),
  and |r| is 6.9–8.0 Å for three of them against `sep6`'s 3.1 — those are pose
  shifts, not nudges. Treat the ladder as ~1–2 effective comparisons, not five.
  The defensible version is one bit: of the five single-P6 arms only the
  phosphate is positive, p = 1/32 = 0.031 **if** `sep6` was the designated
  hypothesis in advance, which it was.

## Reproduce

```
.venv/bin/python -I scripts/chem_truth_direction.py \
    --root ~/work/ls6-pull/chem_n20/chem_intervention_p6n20 \
    --crystals ~/work/structures
```

## The OXT control: the signal survives, and the flag is verified by what it did NOT change

The confound was that the only two arms with a positive signal (`sep6`,
`sep4_sep6`) were also the only two carrying a spurious internal OXT on residue
6. Jobs **3673680** (`BOLTZ_PARENT_TYPING=prune`, which removes the OXT *and*
retypes) and **3673681** (`=off`, which keeps the OXT and does not retype), one
seed, 20 samples per arm, 13 arms. Projection on the crystal's own P4+P6
displacement, bootstrap 95% CI:

| arm | site | `prune` (OXT removed) | `off` (OXT kept) |
|---|---|---|---|
| **`sep6`** | P4+P6 | **[+0.912, +1.151]** | **[+0.942, +1.199]** |
| **`sep4_sep6`** | P4+P6 | **[+0.301, +0.772]** | **[+0.489, +0.975]** |
| `asp6` | P4+P6 | [−1.399, −1.014] | [−1.399, −1.014] |
| `asn6` | P4+P6 | [−2.669, −1.861] | [−2.669, −1.861] |
| `ala6` | P4+P6 | [−1.563, −0.975] | [−1.563, −0.975] |
| `glu6` | P4+P6 | [−1.030, +0.071] | [−1.030, +0.071] |

**`sep6` stays positive with the OXT removed** (CI excludes zero in both), so
the signal is not an artifact of the extra oxygen. Magnitude is a little below
the n=20 figure of +1.310 Å — midpoints ≈ +1.03 and +1.07 — and every mimic is
still wrong-way.

**The flag is validated by what it left alone.** `BOLTZ_PARENT_TYPING` should
affect *only* phospho residues. Across the two conditions, the nine
non-phospho arms (`ala4`, `ala6`, `asn6`, `asp4`, `asp6`, `glu4`, `glu6`,
`ala4_ala6`) are **bit-identical**, while exactly the four phospho arms
(`sep4`, `sep4_sep6`, `sep6`, `tpo4`) move. That is the behaviour the flag
claims, and it is the kind of check that would have caught a flag doing nothing.

Still outstanding: **3673737** (`off` + `BOLTZ_DROP_LEAVING_ATOMS=1`) is the
only condition that removes the OXT *without* retyping, which is the clean
isolation. The two conditions above agree, so it is a confirmation rather than
a decider.

### A silent-failure note

`chem_truth_direction.py` printed **nothing and exited 0** when pointed at a
crystal directory that does not exist, and again when one deposit was missing it
printed a single `!!` line and exited 0. On the cluster the crystals live in
`data/`, not the script's default `~/work/structures`. A scorer that finds no
input should fail loudly, not return success.
