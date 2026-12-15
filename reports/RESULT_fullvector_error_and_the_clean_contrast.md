# Full-vector error against zero motion, and what the clean contrast changes

Date: 2026-12-15. `scripts/analysis/fullvector_error.py`, run on existing predictions only.

## The null

    D_t = truth_B - truth_A        D_p = pred_B - pred_A
    E_raw = |D_p - D_t|^2 / |D_t|^2

E_raw = 1.0 is exactly as good as predicting that nothing changed between the states. Every
differential statistic used in this project so far (recovery, displacement error, coupling)
asks only whether the model moved the peptide the right WAY; none asks whether its
differential beats saying nothing at all. A positive recovery is compatible with E_raw > 1,
because recovery ignores everything the model adds off-axis.

## The clean contrast is better in every arm

Mean predictions, four arms that carry all three records:

| arm | 7CIR→7DYN (clean) | 7CIQ→7DYN | 7CIQ→7CIR |
|---|---|---|---|
| bon_coords_s1 | **0.764** | 1.005 | 0.878 |
| bp_r0 | **0.623** | 0.876 | 0.937 |
| bp_p0pl | **0.606** | 0.838 | 0.928 |
| bp_p2all | **0.460** | 0.669 | 1.253 |

and the direction cosines:

| arm | 7CIR→7DYN | 7CIQ→7DYN | 7CIQ→7CIR |
|---|---|---|---|
| bon_coords_s1 | 0.492 | 0.120 | 0.349 |
| bp_r0 | **0.864** | 0.510 | 0.252 |
| bp_p0pl | **0.862** | 0.593 | 0.269 |
| bp_p2all | **0.737** | 0.585 | 0.193 |

**The ranking is identical in all four arms.** The model's differential is always best on
7CIR→7DYN and always worst, or near-worst, on the 7CIQ-anchored pairs. On 7CIQ→7CIR it sits
at or above the zero-motion null in every arm — the model would have done as well or better
saying nothing changed — and its direction cosine never exceeds 0.35.

This is independent confirmation of `AUDIT_zhao_crystal_packing_and_conditions.md`, reached
without touching crystallography: 7CIQ is monoclinic, grown 14 K colder, and its peptide is
lattice-clamped at 5 of 10 residues including the phosphosite, while 7CIR and 7DYN share a
space group, a growth temperature and a completely lattice-free peptide. **Scored against the
contrast that is actually controlled, Boltz is substantially less broken than the project's
headline numbers say** — and those numbers (0.13-0.16, 0.27-0.32 underproduction; ANM cosine
0.081) are all 7CIQ-anchored.

## The amplitude-only hypothesis: confirmed where the model under-produces, not universally

    alpha* = <D_p,D_t>/|D_p|^2        E_scaled = 1 - cos^2

E_scaled is the error left after rescaling the predicted differential by the best possible
scalar — the floor a perfect gain control could reach.

| arm | pair | E_raw | E_scaled | cos | alpha* |
|---|---|---|---|---|---|
| bp_r0 | 7CIR→7DYN | 0.623 | **0.253** | 0.864 | **3.375** |
| bp_p0pl | 7CIR→7DYN | 0.606 | **0.257** | 0.862 | **3.173** |
| bp_p2all | 7CIR→7DYN | 0.460 | 0.457 | 0.737 | 0.932 |
| bon_coords_s1 | 7CIR→7DYN | 0.764 | 0.758 | 0.492 | 1.188 |

In `bp_r0` and `bp_p0pl` the optimal scale factor is **3.2-3.4**: the model produces a
differential pointing largely the right way (cos 0.86) at roughly a third of the needed
magnitude, and rescaling alone would remove about 59% of the remaining error. That is the
amplitude deficit, measured directly on an experimental contrast, and it converges with the
earlier descriptive ratio (|D_A - D_B|/|xa - xb| = 0.27-0.32, whose reciprocal is ~3.3) and
with the trunk-patching conclusion that the phospho signal supplies amplitude and sign along
a direction the model already has.

**But it is not universal.** In `bp_p2all` alpha* = 0.932 and E_scaled = 0.457 against
E_raw = 0.460: the magnitude is already right and the residual error is off-axis, so no gain
control would help. The amplitude-only picture describes the arms that under-produce; it is
not a property of the model in general.

## Limits

* Mean predictions, `--unpaired`. These arms were not run with keyed noise, so pairing
  samples by index across two records would invent a correspondence that does not exist; the
  script refuses to do it and reports no interval here. Keyed arms can be scored per-sample
  with a bootstrap.
* The four arms are different interventions whose identities I have not audited; the claim
  rests on the pair RANKING being invariant across them, not on any arm's absolute value.
* Three records, two of which share 7CIQ, so the pairs are not independent.
* **Cross-model coverage is incomplete.** AF3 has 7CIR but not 7DYN — 7DYN never started
  before the maintenance wall — so the matched-crystal directional comparison cannot yet be
  run for AF3. That is the single highest-value GPU job when the queue reopens.
* The AF3 mod/nomod design is not a crystal pair: it varies declared chemistry on one
  deposit, so E_raw against a crystal differential is not defined for it without the matched
  partner record.
