# Duplicates, numeric contradictions, and un-bannered refuted claims

Companion to `INDEX.md`. Built 2026-12-11 from reads of each file's head plus greps. All paths relative to `reports/`; `file:line` throughout. Where I did not read a whole file I say so. No status summary here by design.

Counts: **12 duplicate sets (a), 9 numeric contradictions (b), 8 un-bannered refuted claims (c).**

---
## (a) DUPLICATE QUESTIONS

### A1. "Irreducible error floor" trio. They do NOT measure the same thing, and do not agree on size because they are different quantities.
| file:line | claim | unit / what it is |
|---|---|---|
| RESULT_deposited_floor.md:62 | corrected floor, mean over 26 same-groove val records = **0.450 A** (~56% of the ~0.80 A mean error, l.66-67); median family floor 0.337 A (l.50, table row); EPR-only floor **0.3921 A** (l.149); record-weighted 0.536 A (l.53) | crystal-vs-crystal peptide CA RMSD, groove frame |
| RESULT_run_to_run.md:44-47 | same checkpoint run twice: top-1 median shift **0.083** (pretrained) / **0.027** (fine-tune); per-record median abs delta **0.162 / 0.064** | sampler/rerun noise. **Not crystal variation.** It is a model-side noise measure |
| RESULT_epr_ladder_p4.md:84-85, 100-101 | "the error floor": two SER crystals differ by **0.102**, three SEP crystals span **0.059**; "errors 0.13-0.39 against a floor of ~0.10" | **P4 burial fraction (0-1)**, not Angstroms |
Verdict: the three "floors" are an RMSD (A), a rerun-noise statistic (A), and a burial difference (dimensionless). Numbers 0.450 / 0.162 / 0.102 cannot be compared or merged. Best authority for the crystal-to-crystal floor: **RESULT_deposited_floor.md** (post-audit, l.75-105). Best authority for sampler noise: **RESULT_run_to_run.md**, but its CIs are unverified (l.1-7). The ladder's "floor" should be renamed "burial spread". Related: RESULT_epr_family.md:294-298 (sec. 8) warns the floor result and EPR results are not independent corroboration (27% of the floor set is EPR, deposited_floor:147).

### A2. One-answer-per-sequence trio
| file:line | claim |
|---|---|
| RESULT_basin_collapse.md:1,160-203 | "One answer per sequence", but after correction **only RRFSRSPIRR (n=3) is a genuine failure**; KRAS rows are "correct behaviour, not collapse" (l.188); generality withdrawn (l.203). |
| RESULT_conformer_collapse_msa_depth.md:1,143-149 | "collapses onto one conformer whatever record it is given" (title); "17 of 18" samples land on a non-own conformer, "answer is collapse" (l.145-149). Same three deposits (7CIQ/7CIR/7DYN, l.198). |
| RESULT_epr_family.md:105-137 | "Pretrained emits one conformation, and chemistry does nothing"; n=7 in a second, independent groove (l.134). |
Verdict: basin_collapse and conformer_collapse are the **same n=3 family on the same dumps** (conformer_collapse.md, "dumps already on disk", l.~9). They are one observation, not two. Its title overreaches against basin_collapse:203 ("generality claim withdrawn"). **RESULT_epr_family.md is the better authority** for generality (independent family, n=7), but its sec. 8 audit and FRAME WARNING (l.14-20) apply. RESULT_basin_collapse.md is the better authority for what does not generalise (KRAS).

### A3. Four files on the EPR family
RESULT_epr_family.md (conformation, A/B clusters, 0.81 A separation, :54), RESULT_epr_p6_burial.md (A/B split = P6 burial; A 0.809-0.822, B 0.563-0.698, l.26-31), RESULT_epr_p6_samestate.md (same-state P6 burial spread 0.258, l.33, 44), RESULT_epr_ladder_p4.md (P4 burial; model gets sign right, 55% magnitude, l.80-92). They answer different questions about one set of seven deposits (conformation, P6 burial, P6 control, P4 burial). Genuine overlap: epr_p6_burial and epr_p6_samestate both tabulate P6 burial for the same five records (0.821 / 0.822 / 0.698 / 0.660 / 0.563 in both). Authority: epr_p6_burial for the seven-record table; epr_p6_samestate adds only the geometry comparison and the (stale) comparator (see (b)3). Tension, not duplication: epr_family:105,134-137 says chemistry "does nothing"/"output does not move"; epr_ladder_p4:88-92 says the same pretrained model moves P4 burial +0.24 (SER to SEP). Different observables (backbone conformation vs P4 SASA) and the ladder run had typing OFF (ladder:7-15); I could not establish whether epr_family's arm used typing. Unsure; do not quote both without scoping.

### A4. Burial quartet (RESULT_sasa / pred_sasa / p6_burial_predicted_engines / p6_per_deposit), two conventions
Yes, two conventions. Convention 1 (`pser_sasa.py:152`, SEP's own phosphate atoms dropped): 7DYN **0.043**, 7CIS 0.285 (sasa.md:39-40). Convention 2 (`pred_sasa.py:114`, phosphate kept as occluder): 7DYN **0.109**, 7CIS 0.309 (pred_sasa.md:19, 39-40). Adjudication: RESULT_sasa.md:105-147 ("Quote the dump figures", l.147). Authority: **RESULT_sasa.md:105-147** for the ruling; **RESULT_p6_per_deposit.md:11-20, 32** for the cleanest statement; the prediction files (pred_sasa, p6_burial_predicted_engines) are on convention 2 and are consistent with each other. Also in this cluster: epr_p6_burial and epr_p6_samestate (group 1) and ciq_cir_anomaly:5.

### A5. Typing arms (RESULT_typing_arms / typing_four_arms / typing_accuracy_arms)
typing_arms.md:6-20 reports three arms (off 41/60 broken C-N etc.); typing_four_arms.md:3 says it "supersedes the conclusion of RESULT_typing_arms.md", same jobs 3666139/40/41 plus 3666774. The off/treatment/sham counts are identical (OXT 60/60, 0/60, 0/60). Authority: **RESULT_typing_four_arms.md**. typing_accuracy_arms.md is a different question (accuracy, not geometry) and stands separately.

### A6. Mol-1 response trio
engine_response_ordering.md:3 (Mol-1 moves 2.3-10.9x noise on 5 records), mol1_responds_but_not_correctly.md:3-10 (banner: superseded), mol1_signed_direction.md:8-20 (first headline retracted; 7RZJ/7S8A/7S8E are one byte-identical input). Authority: **mol1_signed_direction.md** for direction/counting rules; engine_response_ordering for the magnitude ordering. Caution: engine_response_ordering counts "five independent records" (l.19) but 7RZJ/7S7D/7S8A/7S8E overlap in input per signed_direction:14-20; it does not carry that caveat.

### A7. Protenix arm validity
protenix_msafree_fails.md:6-12 and protenix_two_family_gated.md:6-12 print the same four failing rows (17.28 / 15.34 / 17.54 / 18.50 A). Authority: protenix_two_family_gated (adds the passing mini-ESM arms). msafree_fails is the VOID record; keep it only as provenance.

### A8. Deposit-date retraction twins
RESULT_cutoff_transfer.md:1-15 and RESULT_pretraining_cutoff.md:1-15 carry byte-identical banners. cutoff_transfer's measured deposition-boundary gap stands (banner l.11-13); pretraining_cutoff's title (l.20, "70 of our 99 ... inside the pretraining window") is false by release date (0 of 99). Authority for correct dates: RESULT_basin_collapse.md:225-233 (released 2022-03-09, Boltz-1 cutoff 2021-09-30).

### A9. OXT / backbone-geometry attribution (geometry_n20 / UPSTREAM_PROPOSAL / typing_four_arms / UPSTREAM_PATCHES sec. 13)
geometry_n20.md:1-22 and UPSTREAM_PROPOSAL...md:1-22 carry the same banner and the same table (internal OXT 120/120 vs 0/240, proposal:128). Banner says CA-C is "not yet attributable"; typing_four_arms.md:25 later says the pathology is "*entirely* the leaving atoms" (CA-C 59/60 to 1/60 by atom set alone). Authority: **typing_four_arms.md** for attribution. The two older banners are stale on CA-C. UPSTREAM_PATCHES.md:573-592 gives the CCD cause.

### A10. Fine-tune vs baseline gain (RESULT_triage sec. 2 / epr_family sec. 1,7 / msa_enabled_baseline / cutoff_transfer / dataset_structure / leakage_strata)
All quote the fine-tune gain against an MSA-denied (query-only) pretrained baseline: epr_family.md:53-54 (-0.253 / -0.248), cutoff_transfer.md:38,43,65 (-0.316), leakage_strata (34-50%). msa_enabled_baseline.md:9-12 re-bases to the full-MSA pretrained (median 0.8472) and gets 0.03-0.08 A. Authority: **RESULT_msa_enabled_baseline.md**. See (b)9, (c)5.

### A11. Reranker series
reranker_ceiling.md (oracle over N=3 buys 0.110 A median, l.~1-45), bestofn.md (oracle over 100 samples, pose absent, l.1-4,14-20), rerank_downside.md (cost side), interface_rerank.md (truth-free features, preliminary), anchor_envelope.md. bestofn.md:14-17 explicitly closes reranker_ceiling's open question ("Do not commit to DeepRank before best-of-N returns", reranker_ceiling.md:85; quoted at bestofn.md:17). Complementary, not contradictory. Authority: bestofn for "is the pose generated", rerank_downside for downside.

### A12. LS6 early rounds (RESULT_finetune / round2 / round3)
finetune.md:1-12 (run 1: RMSD moved 3.05 to 2.64, "suspect"); round2.md:3-6 (banner: corrected by round3; unfrozen row was epoch 0 only); round3.md:1-8 (whole run, flat). Authority: **round3** for the unfrozen run, round2 for the control (0.8858) and resumed frozen run. I did not read finetune.md/round2.md beyond the head, so the SUPERSEDED flag on finetune is inferred.

---
## (b) NUMERIC CONTRADICTIONS

### B1. P6 burial of 7DYN: 0.043 vs 0.109 (VERIFIED)
Ruling confirmed: **RESULT_sasa.md:105-147** concludes "the 0.11 figure reproduces exactly, 0.109" (l.108), mechanism at l.121-139 (pser_sasa drops the target residue's own phosphate; pred_sasa keeps it), and **l.147: "Quote the dump figures."** The shared-atom range is "0.94 to 0.11 on the pipeline's convention, and 0.94 to 0.04 on the mmCIF script's" (l.145-146).
Files still quoting **0.043 for 7DYN P6 burial**:
- **RESULT_sasa.md:39** (table, above the correction, no banner), :118 (shown as the superseded column), :165 (inside the "Superseded: the original non-reproduction claim" section from l.158), :203, :207 (headline contrast "7CIR 0.944 against 7DYN 0.043"), :216 ("0.043 is not a measurement of a determined position"). Lines 39-49 and 203-216 are uncorrected in place; only the section at 158 is labelled superseded.
- **RESULT_epr_p6_burial.md:9** (regression check; banner at :10 says quote 0.109). Legitimate as labelled.
- **RESULT_p6_per_deposit.md:11** (regression check) and :32 ("0.109 (0.043 on the pser_sasa convention)"). Legitimate as labelled.
- **RESULT_p6_burial_predicted_engines.md:128-133** quotes 0.043 only to correct it.
Files quoting **0.109** as the 7DYN figure: pred_sasa.md:19, 39, 45; epr_p6_burial.md:10, 85; p6_burial_predicted_engines.md:126; p6_per_deposit.md:18-20, 47, 50.
**0.043 legitimately meaning something else** (not P6 burial): RESULT_pocket_magnitude.md:33 (oracle arm paired median -0.043); RESULT_msa_enabled_baseline.md:89 (-0.0434 CI bound); ls6/RESULT_eval_round5_msa.md:30 and ls6/RESULT_round5.md:50 (delta in A); ls6/RESULT_triage.md:275 (-0.043 paired delta). Similarly 0.109 appears as a CI bound in AUDIT_estimand_sweep.md:92 and RESULT_epr_family.md:69 ([-0.781, -0.109]) and 0.1098 in RESULT_leakage_strata.md:77 and RESULT_msa_enabled_baseline.md:89 -- all unrelated. No hits for 0.043/0.109 in `../README.md` or `../GOAL.md`.

### B2. 7CIS P6 burial: 0.285 vs 0.309 vs "withdrawn"
0.285 (RESULT_sasa.md:40, 43, 119, 168, 202); 0.309 (RESULT_pred_sasa.md:19, 40, 45; sasa.md:119 "dump truth"); WITHDRAWN as register-shifted by +1 (RESULT_epr_p6_burial.md:14; RESULT_p6_burial_predicted_engines.md:135-139; RESULT_p6_per_deposit.md:33). pred_sasa.md:45-46 still uses 7CIS's 0.309 as a validated truth ("truth 0.309, prediction 0.336, both inside 0.03") with no banner. Both values are the same register-shifted residue.

### B3. Zhao cross-state P6 burial gap: 0.251 vs 0.427
0.251 = 0.536 - 0.285 (RESULT_sasa.md:49; RESULT_epr_p6_samestate.md:43, 96-97). After the 7DYN fix and the 7CIS withdrawal: **0.427** (RESULT_p6_per_deposit.md:50, on n=1 exposed structure). samestate:96-97 concludes "control spread 0.258 against a claimed gap of 0.251. Withdraw it." With the corrected comparator the gap (0.427) is *larger* than the control (0.258), so the logic of "this kills the burial claim" (samestate:36-48) no longer follows as written. The same-state spread 0.258 itself is unaffected.

### B4. Run-to-run per-record median |delta|: 0.162 vs 0.171 (and 0.064 vs 0.081)
RESULT_run_to_run.md:46 (0.162 pretrained, 0.064 fine-tune); RESULT_epr_family.md:30 (quotes 0.162, max 4.211, "previously unseeded") then :38-39 (**0.171** pretrained, **0.081** fine-tune, "independent runs at a different seed"). epr_family.md:390 notes 0.171 is an upper bound mixing seed and settings. Downstream: 0.171 is used as "the" noise level in RESULT_msa_enabled_baseline.md:20,110, AUDIT_estimand_sweep.md:80, RESULT_cutoff_transfer.md:85, ls6/RESULT_triage.md:130, and compared to a *median paired effect* (0.03-0.08). The two statistics are different estimands (per-record median absolute rerun difference vs median of signed per-record effect), and 0.171 is not from run_to_run.md's own measurement (0.162). I could not locate where 0.171 is computed.

### B5. "Floor" values (see A1): 0.450 / 0.337 / 0.536 / 0.3921 / 0.083 / 0.162 / ~0.10 / +-0.002 lDDT (ls6/BASELINE_ls6.md; ls6/RESULT_finetune.md:~13) / "0.05 A detection floor" (../GOAL.md:106). Not contradictory in themselves, but a reader searching "floor" gets seven incommensurable numbers. Also stale: the withdrawn "floor 0.655 = model median 0.656" (deposited_floor.md:77-78); 0.656 still appears as a legitimate value in dataset_structure.md:84-85, 143 and ls6/RESULT_round6.md:143.

### B6. Peptide clusters over the 99 records: 72 vs 70 vs 69
72: RESULT_run_to_run.md:69 (unreproducible per its own WARNING l.1-7); 70: ls6/RESULT_triage.md:121 (from `seq.replace("X","?")`, splitting EPRXPSHSM from EPRSPSHSM; refuted banner); **69: correct** (run_to_run.md:5-8; triage.md:121). RESULT_epr_family.md:424 cites run_to_run's "72". Clean held-out set size also differs: 51/42 (triage original) vs 50/41 (triage banner l.121-123; epr_family.md:54).

### B7. Pretrained Boltz-1 median peptide RMSD with full MSA: 0.80 vs 0.847 (vs 0.819, 0.789)
0.80 "median, all 3 samples per structure (the number to compare)" (ls6/RESULT_eval99.md:20, 43); 0.847 "per-record mean over 3 samples, median" (ls6/RESULT_round6.md:21; RESULT_msa_enabled_baseline.md:11; RESULT_dataset_structure.md:140, 177); 0.819 top-1 (round6.md:21; dataset_structure.md:140); 0.789 on the held-out 69 (../GOAL.md:33; dataset_structure.md:140 "clean 91"). Same checkpoint, same 99 records. The 0.80 vs 0.847 gap (0.047 A) is larger than several effects discussed; eval99.md ran at code 822e470 and is probably a pooled rather than per-record-mean median, but I did not verify. Treat as unreconciled.

### B8. Validation peptides carrying a modified residue: 14 vs 13
14: ls6/RESULT_triage.md:26, TRIAGE_peptides.md:18, ls6/MHCFINE_COMPARISON.md:48, AUDIT_2026-10-09_round5.md:181. 13 (99 - 86): RESULT_metric_blind_spot.md:10, 67, 148 ("86 of 99 records carry no modified residue"). Different detection rules are plausible (X in sequence vs `is_standard == False`); not reconciled in any file.

### B9. Size of the fine-tuning gain: -0.25 to -0.31 A vs 0.03-0.08 A
Same effect, different baselines, both in RESULT_msa_enabled_baseline.md:9-12. Files still quoting the larger figure unqualified: RESULT_epr_family.md:53-54, 266 (-0.311), 333; RESULT_cutoff_transfer.md:38,43,65; RESULT_retrieval_baseline.md:161; RESULT_leakage_strata.md (34-50%, all strata at "matched alignment depth", l.~15-17). msa_enabled_baseline.md:113 itself says "Do not say ... quote -0.25 A".

---
## (c) CLAIMS LATER WORK REFUTED, WITH NO BANNER ON THE ORIGINAL

1. **RESULT_sasa.md:39-49** "phosphorylated P6 separates perfectly from unphosphorylated; gap 0.251; 7DYN 0.043, 7CIS 0.285". Refuted by its own l.105-147 (7DYN 0.109), by epr_p6_burial:14 (7CIS withdrawn), by p6_per_deposit:50. No top banner; the correction sits mid-file.
2. **RESULT_epr_p6_samestate.md:43, 96-97** "gap of 0.251 ... Withdraw it." Comparator uses withdrawn 7CIS 0.285; corrected 0.427 (p6_per_deposit.md:50). No banner.
3. **RESULT_pred_sasa.md:19, 40, 45-46** validates against a 7CIS truth (0.309) that is register-shifted and withdrawn elsewhere (epr_p6_burial.md:14). No banner.
4. **RESULT_typing_arms.md** (whole conclusion, "two channels cleanly separated") reframed by RESULT_typing_four_arms.md:3. No banner in typing_arms.
5. **RESULT_epr_family.md:53-54, 266, 333; RESULT_cutoff_transfer.md:38-65; RESULT_leakage_strata.md** present the fine-tune gain against the MSA-denied baseline. Refuted as a general gain by RESULT_msa_enabled_baseline.md:9-12. epr_family has other banners, but none on this point; cutoff_transfer's banner is about the date interpretation only. Also RESULT_dataset_structure.md:84 (+0.248 etc.): AUDIT_estimand_sweep.md:48-50 lists dataset_structure as affected by the defective clustered CI; I found no estimand correction in it (grep for "estimand" returns nothing).
6. **RESULT_geometry_n20.md and UPSTREAM_PROPOSAL_modified_residue_identity.md banners** still say CA-C is "not yet attributable" (geometry_n20:17-22). typing_four_arms.md:25 later attributes it to the leaving atoms. The banner is stale in the other direction.
7. **RESULT_mol1_responds_but_not_correctly.md:54** still asserts "Boltz-class models ignore the modification" and the mol1 n is overstated (banner at l.3 covers the n, not l.54). Also **RESULT_engine_response_ordering.md** "five independent records" without the byte-identical-input caveat (mol1_signed_direction.md:14-20). protenix_two_family_gated.md title says Protenix "ignores the modification"; engine_response_ordering.md:3 warns against "no engine handles PTMs" style framing.
8. **RESULT_conformer_collapse_msa_depth.md:1** title "whatever record it is given" vs RESULT_basin_collapse.md:188-203 (one family only; KRAS identical-input cases are correct behaviour). The in-file banner (l.3-7) corrects only the MSA-depth half.

Items I considered and did NOT list: ls6/RESULT_triage.md sec. 2 (banner present, l.118), RESULT_pretraining_cutoff.md / RESULT_cutoff_transfer.md date claim (banner present), RESULT_run_to_run.md 72 clusters (banner present), RESULT_deposited_floor.md first-version headline (withdrawn in l.5-8), RESULT_typing_accuracy_arms.md first headline (RETRACTION l.11).

Not checked: the full bodies of ls6/RESULT_round4.md, round5.md, eval99.md, finetune.md, t4/RESULT_epoch0.md, README.md, GPU/CLOUD/TACC docs and most of the `scripts/` references. Flags for those rest on heads plus greps.
