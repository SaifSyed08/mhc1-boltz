# Does the phosphopeptide error persist across models? Yes, but not uniformly — and "persists" undersells what's already known

2026-12-22. Synthesis of results already on disk (`RESULT_af3_responds_on_one_record_not_the_other.md`,
`RESULT_protenix_two_family_gated.md`, `RESULT_engine_response_ordering.md`,
`RESULT_mol1_signed_direction.md`, `RESULT_ptm_census.md`) into one answer to the actual
question asked, because no existing file puts all four engines in the same table. No new
compute; this is a correctness pass on an old framing ("Across AF3, ..., Boltz-2, and
Protenix, the phosphopeptide error persists") that this synthesis shows is an overclaim in
one direction and an undersell in another.


**Correction, 2026-12-22, post-audit:** two errors in the first version, both caught by an independent audit, not by me. (1) The CCD-census row was labeled "Boltz-2 v2.2.1" -- the cited report actually ran against `main`, not the tagged release; relabeled. (2) "2 marginal (1.07-1.39x)" for Protenix mini-ESM took the min/max across all 5 modified records and mislabeled it as the 2-marginal subset's own range; the source report's own verdict column marks 1.07 as "no chemical response", and the 2 records actually marked "marginal" span 1.24-1.39x. Fixed below.

## The honest table

"Responds" = mod-vs-nomod distance exceeds the engine's own within-arm sampler noise
(yardstick records, unmodified in both arms, calibrate the noise band). All rows below are
on arms that pass the groove fold-gate (invalid arms excluded; see each source report).

| engine | MSA | response to phosphate | source |
|---|---|---|---|
| Boltz-1 v1.0.0 | yes | **no residue-level identity** — SEP/TPO/PTR not in `const.tokens` (1/1,817 named); phosphate ATOMS are still tokenized individually with full attention + own reference conformer (see note below) | `RESULT_ptm_census.md`, `RESULT_chem_intervention.md` |
| Boltz-2 (`main`) | yes | **no residue-level identity**, same vocabulary gap as Boltz-1 (static code census only, run against `main` — not the tagged v2.2.1 release; see caveat) | `RESULT_ptm_census.md` |
| Chai-1 | yes | **no residue-level identity**, same census | `RESULT_ptm_census.md` |
| Protenix mini-ESM | no | barely — 3/5 modified records inside the yardstick noise band (one of those at 1.07x), 2 marginal (1.24-1.39x) | `RESULT_protenix_two_family_gated.md` |
| Protenix base | yes | marginal-to-real, 1.21-5.35x noise on 5/5 records | `RESULT_engine_response_ordering.md` |
| AF3 | yes | **family-dependent**: responds on 7S8A (1.33x, CI entirely above noise) but NOT on 7CIR (1.08x, CI overlaps noise) | `RESULT_af3_responds_on_one_record_not_the_other.md` |
| Mol-1 | yes | strongest responder, 2.3-10.9x noise, 5/5 records; has a real, mostly sign-stable phosphate switch (5/8 distinct inputs) | `RESULT_engine_response_ordering.md`, `RESULT_mol1_signed_direction.md` |

## Correction: Boltz/Boltz-2/Chai-1 are not actually "blind" -- the phosphate IS represented, just not as a residue

**"Blind" overclaims what the vocabulary gap means, and this project already corrected this once (`RESULT_chem_intervention.md` section 11, verified against upstream source, not inferred from behavior).** `tokenize/boltz.py` branches on `res["is_standard"]`; the non-standard branch (SEP/TPO/PTR all land here) emits **one token per atom**, each with its own reference conformer, matching AF3's published per-atom scheme for modified residues. So the phosphorus and its oxygens ARE in the input, each gets its own token, and each gets full attention like any other atom token. What is actually missing is narrower: residue-level identity (`res_type` is the generic `unk` id, not a SEP-specific one), the local frame, and backbone connectivity -- not "nothing to read," as talks and earlier summaries (including the first draft of this table) have put it.

**What's still genuinely unresolved:** whether that atom-level representation actually gets USED downstream to discriminate chemistry. The same report found SEP vs. TPO -- which differ only by a CG2 methyl and do carry distinct reference conformers -- non-discriminated in a fine-tuning probe (p=0.298, cosine similarity 0.937->0.975). That null is *consistent with* "the vocabulary gap matters downstream too" but equally consistent with "the information is there but undertrained," and those two explanations were explicitly NOT separated. Don't let "no residue-level identity" collapse back into "blind" in anything Ernest-facing.

## What this actually says

**"Universal blindness" is false, and was already retracted once on disk** (`RESULT_engine_response_ordering.md`: "Every claim of the form 'no engine handles modified residues' is wrong as stated"). Mol-1 clearly reacts to the phosphate, by a lot. So "the error persists across every engine" is not quite true as a blanket claim.

**But "responds" is not "responds correctly," and that's the open half.** `RESULT_mol1_signed_direction.md` found Mol-1's switch is real (5 of 8 tested inputs sign-stable) but **the crystals themselves can't settle which direction is right** — repeat deposits of the same chemistry disagree by 0.74-0.89 Å, which is the same order of magnitude as the signal being judged. So "Mol-1 handles PTMs" cannot be said either; only "Mol-1 is not blind to them," which is a different, weaker, and more defensible claim.

**Boltz-1/Boltz-2/Chai-1's blindness has an identified, specific mechanism** that the other three engines don't obviously share: the modified-residue token (SEP/TPO/PTR) is simply absent from the vocabulary those three models were built against (1 of 1,817 non-standard peptide-linking CCD codes named, per the census). Protenix, AF3 and Mol-1 all show *some* response, which is consistent with their input pipelines actually representing the modification in some form — this project has not independently verified how, just observed that something downstream of input notices.

**MSA availability is a real confound, already caught once.** Protenix mini-ESM (no MSA) looked uniformly insensitive; the *same* Protenix model with an MSA is marginal-to-real. Don't compare MSA-free to MSA-enabled arms across engines without saying so.

**AF3's family-dependence likely isn't a flaw unique to AF3** — it may reflect that the crystal's own phosphorylation-driven displacement is small for the EPR family machinery vs large for others (the same family-dependence shows up in Boltz's own failure-to-move numbers project-wide). Not independently re-checked here; flagged as a hypothesis, not re-derived.

## What was not tested, honestly

The user's original draft said "Across AF3, OpenDDE-v2, Boltz-2, and Protenix." Two of those four
are not backed by anything real:
- **Boltz-2**: the only work done on it is a static code-defect audit (`BOLTZ_V2_FINDINGS.md`,
  reading the v2.2.1 source for bugs) — it has never actually been run for a phospho-response
  test. The vocabulary-blindness row above is inferred from the CCD census, which reads the
  model's dictionary, not a prediction. **No Boltz-2 inference has been run this project.**
- **"OpenDDE-v2"**: corrected -- Saif confirms this is a real model served through ColabFold-cuda, not an unidentified term. My earlier "not found anywhere" was wrong; I searched this repo and the literature but never checked ColabFold-cuda's own model list. It falls under the same deferred-install status as ESMFold2 and BioEmu2 below: named, real, but not run this session.
- **ColabFold-cuda itself** (the actual tool named in your 3 links, which runs AF2/AF3-family,
  ESMFold2, BioEmu2, and OpenDDE-v2 as native binaries) was never installed this session. It was
  explicitly scoped as a bigger lift and deferred once already (and accepted); this synthesis instead
  reuses AF3/Protenix/Mol-1 results that already existed on disk from earlier sessions, which
  answer the same underlying question without the new install. ESMFold2, BioEmu2, and OpenDDE-v2
  specifically remain untested.
- A from-scratch Boltz-2 *inference* run (not just the static audit) was investigated for
  feasibility this session: no vendored v2.2.1 checkout or weights exist on LS6 any more (the
  November audit used a clone that's since been cleaned up), and the environment's pip mirror
  only resolves the `boltz` package up to 0.4.1 — not Boltz-2's own versioning. Getting it running
  would need a fresh source clone plus a weights download, not attempted given the above already
  answers the actual question this bullet was meant to support.

## The honest one-line version for Ernest

"Across AF3, Protenix, and a third engine (Mol-1), the phosphopeptide signal is *not*
uniformly ignored like it is in Boltz — one engine (Mol-1) clearly reacts to it, though we
can't yet tell if its reaction points the right way, since the crystals themselves disagree
by about as much as the signal we'd be judging. Boltz/Boltz-2/Chai-1 don't have a dedicated
token for the modified residue, but the phosphate atoms themselves ARE represented, individually,
with full attention -- what's missing is residue-level identity, not the atoms. Haven't run
Boltz-2 itself yet; OpenDDE-v2 (via ColabFold-cuda) also remains untested."
