# Replication plan: seeds and independent peptide families

Written before the whole-residue arms were scored, so the design cannot be chosen to fit them.
Runs only if the residue projection clears its pre-registered criteria (scripts/ls6_resid_pilot.slurm).

## 1. Seeds (cheap, decisive about noise)
The entire guidance line rests on ONE keyed-noise seed (20261208). Repeat the winning arm and its
w=0 reference at two further seeds. Keyed noise is matched between the two members of a pair at
equal sample count, so a new seed is a genuinely independent draw of the whole 50-sample ensemble.
Report each seed's ungated projection separately, never pooled: three agreeing seeds is the claim,
a pooled mean is not.

## 2. Independent peptide families -- what is actually available
Polymer chain composition per deposit (gemmi, waters and ligands removed), which is what decides
whether the two members of a pair can be atom-matched at all:

| pair | peptide | regime | released | chains A / B | guidable |
|---|---|---|---|---|---|
| 7ciq/7cir | RRFSRSPIRR | responsive 1.84 | post-cutoff | 276,100,10 / 276,100,10 | yes (in use) |
| 7ciq/7dyn | RRFSRSPIRR | responsive 2.31 | post-cutoff | 276,100,10 / 276,99,10 | yes (in use) |
| 4nny/4nnx | RQASLSISV | responsive 1.70 | TRAINING | 274,99,9 / same | yes (in use) |
| 3fqt/3fqu | GLLGSPVRA | marginal 0.76 | TRAINING | 275,98,9 / same | yes, not yet run |
| 4no0/4no2 | RQASIELPSMAV | responsive 2.54 | TRAINING | **276,99,12,192** / 274,99,12 | NO -- see below |
| 7rzd/7rzj, 7s7d/7s79, 7s8f/7s8a | EPRSPSHSM etc | controls | post-cutoff | matched | yes |

**The honest limit: every post-cutoff RESPONSIVE pair in the benchmark is the same peptide family
(RRFSRSPIRR, 7CI/7DYN).** Replication across families is therefore replication on TRAINING families
(RQASLSISV, GLLGSPVRA), which tests whether the mechanism generalises across sequences but CANNOT
re-establish the post-cutoff claim. Any report must say both halves.

**4no0/4no2 (the largest displacement, 2.54 A) is refused by the shared-atom guard because 4no0
carries a fourth 192-residue polymer chain that 4no2 lacks**, so real atoms of the partner have no
counterpart in the guided record and the partner denoiser cannot be evaluated on the guided
record's coordinates. The guard is right. Enabling it means re-featurising 4no0 from an input that
drops chain D, i.e. re-running the partner arm; that is input preparation, not crystal information,
but it changes a reference and so is a separate, labelled job -- not folded into a replication run.
(Note 7ciq/7dyn differs in deposited b2m length and IS guided, so deposit composition is a
necessary-not-sufficient screen; the feature-level atom keys decide.)

## 3. Order
1. two extra seeds on the winning arm + its w=0 reference, same 5 records;
2. 3fqt/3fqu added as a second family (needs its partner features cached);
3. 4no0/4no2: **REINSTATED 2026-12-14** as a separately reported sensitivity analysis.
   The cancellation reasoned from a confound that Mohammed et al. explicitly address
   (LILRB1 was a crystallisation chaperone binding outside the peptide-binding platform;
   [DOI 10.18632/oncotarget.16952](https://doi.org/10.18632/oncotarget.16952)). The
   input-composition mismatch is real and is why the pair is reported on its own line
   rather than pooled. See RESULT_4no_sensitivity_analysis.md.
