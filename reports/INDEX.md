# Report index, grouped by question

`../STATUS.md` (the owner's own status file, created during this work) is deliberately not indexed.

Built 2026-12-11 by reading each file's first ~22 lines (where banners live) plus targeted greps. Companion: `INDEX_CONFLICTS.md` (duplicates, numeric contradictions, un-bannered refuted claims). Paths are relative to `reports/` unless prefixed (`../`). All 74 markdown files in the repo (excluding .venv/.pytest_cache) are listed once. Line numbers below refer to the file named.

Flags: LIVE, CORRECTED, RETRACTED, SUPERSEDED, VOID, INFRA. A flag in parentheses is a judgement of mine where the file has no banner; the reason is in the row. "Unread body" means I only read the head, so the flag rests on the head plus grep.

Groups 1-10 are in the requested order. I added group 11 (dataset, splits, metric validity) and group 12 (reranking, best-of-N, retrieval) because ~12 files fit none of the ten.

## 1. Burial / solvent accessibility at the modified position

Two conventions exist for P6 burial of 7DYN: 0.043 (`pser_sasa.py`, drops SEP's own phosphate atoms) and **0.109** (`pred_sasa.py`, keeps them as occluders). `RESULT_sasa.md:147` rules "Quote the dump figures", i.e. 0.109. See INDEX_CONFLICTS (b)1.

| file | what it concluded | flag |
|---|---|---|
| RESULT_sasa.md | Crystal P6 burial across the four Zhao deposits (7CIQ 0.536, 7CIR 0.944, 7DYN 0.043, 7CIS 0.285 on the mmCIF script); phospho vs unphospho separates. Mid-file (l.105) CORRECTION: pipeline convention gives 7DYN 0.109, 7CIS 0.309, and `:147` says quote those. Lines 1-104 and 158-226 still print the old numbers; **no top-of-file banner**. | CORRECTED (banner missing at top) |
| RESULT_pred_sasa.md | Pretrained and fine-tuned Boltz-1 place P6 as one default conformer; prediction tracks the dump truth (7DYN 0.109 vs 0.114). Still treats 7CIS truth 0.309 as valid (l.19, 40, 45) though 7CIS is register-shifted (see epr_p6_burial:14). | LIVE (7CIS rows stale) |
| RESULT_p6_burial_predicted_engines.md | Mol-1 and Protenix both put 7CIR's P6 in solvent where the crystal buries it, and neither reproduces the P4 burial direction. Self-corrects 7DYN 0.043 to 0.109 at l.126-133. | LIVE |
| RESULT_p6_per_deposit.md | Per-deposit P6 burial with spread: phospho-vs-unphospho claim holds only among the 10-mers and on n=1 exposed structure. Convention note at l.11-20 (0.109, swing -0.835). | CORRECTED |
| RESULT_epr_p6_burial.md | The EPR family A/B split is a P6 burial split (A 0.809-0.822, B 0.563-0.698), and P4 chemistry does not predict the cluster. Banner at l.9-15: quote 0.109 not 0.043; 7CIS 0.285 withdrawn. | CORRECTED |
| RESULT_epr_p6_samestate.md | Same-state P6 control: burial spread among 5 SER-at-P6 EPR deposits (0.258) exceeds the Zhao cross-state gap (0.251), so "withdraw the burial claim" (l.96-97). The 0.251 comparator is built on the withdrawn 7CIS 0.285 and the 0.043 convention; corrected gap is 0.427 (p6_per_deposit:50). | LIVE for the 0.258 spread; the conclusion needs re-derivation (CONFLICTS (b)3) |
| RESULT_ciq_cir_anomaly.md | The 7CIQ/7CIR accuracy gap under Protenix is the deposits disagreeing (1.84-2.97 A in peptide centre; P6 worst at 6.77 A 7CIR vs 7DYN), not model failure. | LIVE |

## 2. Parent typing and modified-residue identity

| file | what it concluded | flag |
|---|---|---|
| RESULT_typing_four_arms.md | Four arms (off, prune, treatment, sham): the atom set (leaving atoms) causes the backbone pathology (OXT 60/60 to 0/60, CA-C 59/60 to 1/60); correct typing removes the broken C-N bond (41/60 to 1/60); wrong typing (sham) causes clashes (24/60). | LIVE |
| RESULT_typing_arms.md | Three typing arms: two channels (geometry vs identity) cleanly separated. Headline reframed by the fourth arm (`RESULT_typing_four_arms.md:3`). No banner in this file. | SUPERSEDED by RESULT_typing_four_arms.md |
| RESULT_typing_accuracy_arms.md | Typing changes what the peptide metric measures; no accuracy effect survives scope matching. First-version "typing makes peptide worse, -0.14 A" is retracted in the body (RETRACTION section, l.~137); cause was `peptide_rmsd.py:192` dropping the unresolved CA. | CORRECTED |
| RESULT_chem_intervention.md | At P4 Boltz-1 discriminates standard substitutions (ASP p=0.004) but not phosphate vs Ala (p=0.20, 0.14); mechanism is that SEP/TPO/PTR are not in `const.tokens`. Rewritten after audit; three supporting claims refuted (l.4-8, l.100-112). | CORRECTED |
| RESULT_ptm_census.md | CCD census: how many modified residues the model vocabulary can name (Boltz-1/2, Chai-1 name ~1 of 1,817 non-standard peptide-linking residues, per mol1_responds:54). Reads the dictionary, not predictions. | LIVE |
| RESULT_available_ptm_records.md | Inventory: 35 genuine PTM records across 1,084 deposits (SEP 18, CSO 6, FME 6, CIR 5) vs the 5 used in cross-engine tests. | LIVE |
| UPSTREAM_PROPOSAL_modified_residue_identity.md | Proposal to retype modified residues by parent in Boltz. CORRECTED banner: "120/120 internal OXT" is true of v1.0.0 only; current Boltz drops it (PR #93/#349); CA-C attribution later settled by typing_four_arms. | CORRECTED |

## 3. Geometry (bonds, angles, phosphate internals)

| file | what it concluded | flag |
|---|---|---|
| RESULT_geometry_n20.md | n=20 geometry audit of SEP/TPO peptides under v1.0.0 (internal OXT, stretched CA-C, broken C-N). Banner: OXT result is version-scoped; CA-C attribution "not yet attributable" (answered later by typing_four_arms:25). | CORRECTED |
| RESULT_rigid_group_test.md | "Boltz-1 builds a chemically perfect phosphate" is not a finding: ideal internal geometry is copied from the CCD reference, so accuracy cannot distinguish; tested by variance. | RETRACTED (retracts the earlier claim; the test itself stands) |
| RESULT_phosphate_placement.md | Model places phosphopeptide backbones well and phosphates badly (CA-only metric hides this; modified-atom and P-atom RMSD far larger). | LIVE |
| RESULT_physics_recognition.md | A physics-style criterion (steric clash; second criterion) cannot recognise the experimental pose; clash criterion failed its own control (unmodified 7CIQ clashes equally) and the claim is withdrawn in-body. Unread body past l.22. | CORRECTED (in-body withdrawal, no banner) |

## 4. The EPR structure family

(Seven HLA-B*07 `EPRSPSHSM` deposits, P4 chemistry SER/SEP/E7P/OSE. The two burial files are indexed in group 1.)

| file | what it concluded | flag |
|---|---|---|
| RESULT_epr_family.md | Pretrained emits one conformation (cluster A, 21/21 per sample at 275 CA) whatever the P4 chemistry; deposited A/B separate by 0.81 A; fine-tune learns a wrong rule. Carries FRAME WARNING (l.14-20: 180 vs 275 CA, +/-0.3 A) and sec. 8 audit; sec. 1/7 CIs refuted by AUDIT_estimand_sweep. | CORRECTED |
| RESULT_epr_ladder_p4.md | Across SER/SEP/OSE the pretrained model gets the P4 burial direction right but captures ~55% of the crystal effect (+0.24 vs +0.44); all six scorable records too exposed. Banner: run had parent typing OFF (res_type UNK). "Error floor ~0.10" is in burial units. | CORRECTED |

## 5. Conformer collapse / one answer per sequence / basin behaviour

| file | what it concluded | flag |
|---|---|---|
| RESULT_basin_collapse.md | Model emits one conformation per sequence; **only the RRFSRSPIRR family (n=3) is a genuine failure**. KRAS rows are correct behaviour (identical inputs), generality claim withdrawn (l.161-203). Correct release dates at l.225-235. | CORRECTED |
| RESULT_conformer_collapse_msa_depth.md | Boltz-1 collapses onto the 7DYN conformer in the RRFSRSPIRR family (17/18 samples) at both full and query-only MHC depth. Headline already corrected at l.3-7 (depth arm cannot vary the peptide MSA); title still says "whatever record it is given". Uses the same 3 deposits as basin_collapse. | CORRECTED |

(Also relevant: RESULT_epr_family.md sec. 3, group 4, is the independent second family for the same claim.)

## 6. Error floors, run-to-run variation, noise

| file | what it concluded | flag |
|---|---|---|
| RESULT_deposited_floor.md | Crystal-vs-crystal disagreement: for same-groove records the irreducible floor is mean 0.450 A over 26 val records, ~56% of the ~0.80 A mean error. First-version headline (floor 0.655 = model median 0.656) withdrawn at l.74-100. 27% of the 26 are EPR (l.147). | CORRECTED |
| RESULT_run_to_run.md | Same checkpoint run twice differs: per-record median abs delta 0.162 (pretrained) / 0.064 (fine-tune); top-1 medians 0.083 / 0.027. **This is sampler/rerun noise, not crystal variation.** WARNING (l.1-7): "72 peptide clusters" cannot be reproduced (69 is correct); CIs unverified. | CORRECTED |
| ls6/BASELINE_ls6.md | Laptop vs A100 reproduction: lDDT agrees within 0.0016, so the empirical lDDT noise floor is about +/-0.002. | LIVE |

(Burial-scale "floor" figures 0.102 and 0.059 live in RESULT_epr_ladder_p4.md:85, group 4. Not RMSD.)

## 7. Restraints and steering

| file | what it concluded | flag |
|---|---|---|
| RESULT_pocket_magnitude.md | Pocket-conditioning arms (plain, pseudoseq, oracle, sparse4, central4): paired medians within +/-0.02 A; magnitude distribution shows no arm moves things reliably. Blind rewrite of a lost script. | LIVE |
| TEMPLATES.md | Boltz-1 v1.0.0 has no template pathway at all (grep finds none); templates cannot be a data-only task. | LIVE |

## 8. Fine-tuning rounds and training

| file | what it concluded | flag |
|---|---|---|
| t4/RESULT_epoch0.md | One Kaggle T4 epoch: lDDT +0.0013 (inside noise), RMSD -0.417 / best -1.288 (later judged suspect, see finetune). | LIVE (RMSD claim doubtful; unread past head) |
| ls6/RESULT_finetune.md | LS6 run 1 (~80 steps): lDDT flat (0.8843 to 0.8821) against +/-0.002; RMSD moved 3.05 to 2.64 and "is suspect". | SUPERSEDED by ls6/RESULT_round2.md (control + resume closes the RMSD question; unread body) |
| ls6/RESULT_round2.md | Control, resumed frozen run, unfrozen run. Banner l.3-6: unfrozen row is epoch 0 only; "-0.0067" gone by step 20; "132 s/batch" wrong (31.5 s). | CORRECTED (by RESULT_round3.md) |
| ls6/RESULT_round3.md | Unfrozen run, 47 h, 40 steps: finishes flat (+0.0013 vs control, inside +/-0.002). | LIVE |
| ls6/RESULT_round4.md | Steps 43 to 153 on 3 GPUs: structures flat, distogram learning. | LIVE |
| ls6/RESULT_round5.md | Batch 9 vs 129, four arms: small consistent gain, b9 3e-4 best. | LIVE |
| ls6/RESULT_eval99.md | All 99 val records: pretrained median 0.80 A already near MHC-Fine's endpoint; step153 0.75 A. Scored against real complex (822e470). | LIVE |
| ls6/RESULT_eval_round5_msa.md | Held-out eval of Round 5 + MSA depth: b9 3e-4 is a small real gain; carries a "Corrected 2026-12-03" note on peptide overlap (l.~11-16). p-values upper bounds. | CORRECTED |
| ls6/RESULT_round6.md | Training the MSA away (taper, abrupt): pretrained 0.847 full MSA vs 1.119 query-only; abrupt fine-tune recovers most of the loss. | LIVE |
| ls6/RESULT_seed2.md | Retraining both Round 6 arms: arm ordering does not survive; training-seed variation is larger than the arm gaps. | LIVE |
| ls6/MHCFINE_COMPARISON.md | Why MHC-Fine moved 1.59 to 0.66 A and this fine-tune did not: templates, +2 Evoformer blocks, 8-GPU batch 8, alpha1/alpha2 only. | LIVE |
| RESULT_msa_enabled_baseline.md | The matched-depth gain (-0.25 to -0.31) is vs an MSA-denied pretrained; vs full-MSA pretrained it is 0.03-0.08 A, inside the 0.171 A run-to-run spread. Refutes RESULT_triage sec. 2 "no comparison excludes zero". | LIVE |
| RESULT_leakage_strata.md | Fine-tune gain is flat (-34% to -50%) across train-similarity strata, so not memorisation. | LIVE (gain figures use the MSA-denied baseline; see CONFLICTS (b)9) |
| RESULT_cutoff_transfer.md | Pretrained Boltz-1 does not transfer past its cutoff; fine-tune does. Banner: training-window explanation WITHDRAWN (records split on deposit date; by release date 0 of 99 are inside the window); the measured deposition-boundary gap stands. | RETRACTED (in part) |
| RESULT_pretraining_cutoff.md | Claimed 70 of 99 validation records are inside the pretraining window of every model. Same banner: WITHDRAWN; the true number is 0 by release date. | RETRACTED |
| MSA_ANALYSIS.md | The peptide MSA is depth 1 for every sampled record (181/181); MHC heavy chain median depth 11,172 (answers Ernest's "shrink the MSA" idea). | LIVE |
| ls6/RESULT_triage.md | Tail of the 99 records and a scoring gap. Section-2 table carries `REFUTED 2026-12-08` banner (l.118-130): 70-vs-69 clusters, estimand mismatch. | CORRECTED |

## 9. Other engines (Protenix, Mol-1, AlphaFold3)

| file | what it concluded | flag |
|---|---|---|
| RESULT_protenix_msafree_fails.md | Single-sequence `protenix_base` cannot fold MHC-I (groove fit 15-18 A); all 480 structures unusable; design error. | VOID |
| RESULT_protenix_two_family_gated.md | On arms that pass the fold gate (mini-ESM only, 0.21/0.40 A), Protenix barely responds to the phosphate (ratios ~1.1-1.4). Reuses the same four-row failure table as protenix_msafree_fails. | LIVE |
| RESULT_crossmodel_miniesm.md | Not a Boltz bug: a second AF3-style model (mini-ESM) folds the groove better (0.21 A) yet barely reads the phosphate. | LIVE |
| RESULT_engine_response_ordering.md | Mol-1 >= Protenix base >= mini-ESM in response to phosphate on 5/5 records; Mol-1 moves 2.3-10.9x noise. Retracts the framing "no engine handles PTMs", not a number. | LIVE |
| RESULT_mol1_responds_but_not_correctly.md | Mol-1 responds but not systematically correctly. Banner: superseded and partly vindicated by mol1_signed_direction (7CIR excluded; 7RZJ/7S8A/7S8E byte-identical). l.54 still asserts "Boltz-class models ignore the modification". | SUPERSEDED by RESULT_mol1_signed_direction.md |
| RESULT_mol1_signed_direction.md | Mol-1 has a phosphate switch (8 distinct inputs, 5 sign-stable); crystals cannot say whether it is right (deposits differ 0.74-0.89 A). First headline (5 toward / 5 away) retracted. | CORRECTED |

(P6 burial from Mol-1/Protenix is in RESULT_p6_burial_predicted_engines.md, group 1.)

## 10. Infrastructure, access, plans, audits

| file | what it concluded | flag |
|---|---|---|
| ../GOAL.md | Defines "done": median peptide CA RMSD <= 0.66 A on a peptide-sequence split, no MSA at inference, < 5 of 99 above 2.0 A; status table l.48-50 (0.728 / 0.744, not met). | INFRA |
| ../README.md | Repo layout and pipeline for MHC-I dataset preparation (stage 1 of the brief). Head only read. | INFRA |
| ASSIGNMENT_TASKS.md | Brief-by-brief task tracker (DONE/PARTIAL/BLOCKED/TODO). | INFRA |
| MILESTONE_SUMMARY.md | Sample counts and splits: 1515 listed, 1296 usable, 1084 written; train 914 / val 99 / test 71. | INFRA |
| BASELINE.md | Pretrained baseline on 30-sample subset; do not report `val/lddt` (cannot exceed 0.385 on this dataset). | INFRA |
| GPU_REQUIREMENTS.md | Memory measurements: 8 GB laptop cannot fine-tune; 16 GB is the threshold. | INFRA |
| CLOUD_GPU.md | Free Colab/Kaggle fallback for the fine-tune (written when TACC looked unavailable). | INFRA |
| TACC_LS6.md | Lonestar6 access, allocation, MFA constraint, job setup. | INFRA |
| UPSTREAM_PATCHES.md | Every change to the vendored Boltz-1 v1.0.0 checkout, incl. sec. 8 scoring fix and sec. 13 OXT cause (CCD leaving atoms). | INFRA |
| BOLTZ_V2_FINDINGS.md | Defects in upstream Boltz v2.2.1 (e.g. confidence training trains on nothing under `symmetry_correction`); 8 filed upstream. | INFRA |
| LITERATURE_phospho_prediction.md | What is published (Ramasamy et al. 2026 and others) and what is left; read the papers, do not cite from this file. | INFRA |
| PLAN_recovery.md | Post-machine-loss recovery plan and ground rules (never compute on a crystal and describe it as a prediction property). | INFRA |
| PLAN_round6.md | Ernest's 2026-10-12 asks: triage hard peptides, templates, train the MSA away. | INFRA |
| AUDIT_2026-10-09_round5.md | Auditor findings on Round 5 code; CRITICAL-1 (swapped-chain truth) fixed in 822e470. | INFRA |
| AUDIT_estimand_sweep.md | Every bootstrap CI vs the estimand beside it: `clustered_tests.py` defective, fixed; clustered CI is wider and farther from zero. | INFRA |

## 11. (added) Dataset, splits, leakage and metric validity

| file | what it concluded | flag |
|---|---|---|
| RESULT_dataset_structure.md | What the splits contain: 96.5% / 97.0% of train / val in 4 / 3 MHC clusters. Sec. 0 CORRECTION (2026-12-07): earlier cluster counts ignored `valid`. Still prints +0.248 style tables without the estimand fix flagged by AUDIT_estimand_sweep. | CORRECTED |
| RESULT_metric_blind_spot.md | The default CA-only peptide metric is blind to modified residues: 86/99 records have none so the median change is exactly 0, but on 7CIS it understates error by +0.31-0.35 A; 7CIS is a 9-mer. Corrects an earlier same-day conclusion. | CORRECTED |
| TRIAGE_peptides.md | First-pass improve / difficult / drop triage of the 99 validation peptides (14 carry a modified residue; 11 are at or below 1.2 A). | LIVE (first pass, "to be checked in PyMOL") |

## 12. (added) Reranking, best-of-N, retrieval, register signals

| file | what it concluded | flag |
|---|---|---|
| RESULT_reranker_ceiling.md | A perfect reranker over the 3 existing samples buys 0.110 A median; 7CIR goes 1.98 to 1.82, not to ~1.1. Retraction of the earlier "right pose is in the distribution" claim. | LIVE |
| RESULT_bestofn.md | Over 100 samples per record the correct phosphopeptide pose is not in the distribution; DeepRank is the wrong tool. Answers the question reranker_ceiling left open. | LIVE |
| RESULT_rerank_downside.md | A reranker costs 2.16x more than it buys (median downside 1.137 A vs upside 0.617 A; unfavourable on 88/99); model confidence is blind to why. | LIVE |
| RESULT_interface_rerank.md | Truth-free interface features for reranking: first result negative; PRELIMINARY, only 12 predictions with coordinates and truth. | LIVE (PRELIMINARY) |
| RESULT_retrieval_baseline.md | Model beats honest sequence retrieval (0.869 vs 2.102 A) but an unachievable retrieval oracle (0.567 A) beats the model on 75 of 93 records. | LIVE |
| RESULT_anchor_envelope.md | Anchor-pocket envelope detects register error (positive control, 9/9) but does not rank near-native poses; a gate, not a score. | LIVE |
