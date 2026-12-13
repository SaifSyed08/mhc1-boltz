"""PARENT-RESIDUE TYPING: the design document for the local Boltz-1 patch.

Referenced by src/boltz/data/const.py and src/boltz/data/parse/schema.py, which
pointed at this file for three commits while it did not exist. Written
2026-12-12, after the hypothesis it tests was finally verified in source.

THE OBSERVATION THIS EXISTS FOR
-------------------------------
Boltz-1's protein token vocabulary (const.py `tokens`) has 33 entries: <pad>,
the gap, the 20 standard amino acids, UNK, and the nucleic acids. THERE IS NO
PHOSPHO TOKEN. Trace what therefore happens to a phosphoserine:

  schema.py, modifications loop   seq[idx] = "SEP"
  parse_polymer                   if res_corrected not in ref_res:  -> taken
  parse_ccd_residue               type = const.unk_token_ids["PROTEIN"]

So the residue-identity channel reports **UNK -- unknown amino acid**. Every
modified residue, phospho or not, collapses to the same token. All phosphate
information must arrive through the reference-conformer atom features.

WHY THAT IS THE LIKELY ROOT CAUSE
---------------------------------
`reports/RESULT_it_is_not_insensitive.md` measured the per-position peptide
backbone response to each input state, against a within-state sampling floor of
0.093 A:

    sep6   (phosphorylate position 6)        0.701 A
    ala6   (DELETE the side chain)           1.736 A
    asp6   (ordinary acidic substitution)    1.793 A
    asn6                                     1.864 A
    crystal 7DYN vs 7CIQ, same sequence      1.523 A

The model is not short of sensitivity at position 6: an ordinary substitution
moves the peptide 2.5x further than phosphorylation does, and further than
reality does. ALA, ASP and ASN are trained tokens with learned conformational
priors. SEP is UNK. The pattern is what an untokenized modification looks like,
and it also explains the mimic results -- a mimic swaps in a STRONG wrong prior,
which is why every mimic moves the peptide confidently in the WRONG direction
while `sep6` moves it weakly in the right one.

THE INTERVENTION, AND WHY IT NEEDS NO RETRAINING
------------------------------------------------
If the defect is a missing token, the cheapest repair is to spend an existing
one: declare the modified residue as its PARENT standard amino acid, so it takes
the standard-residue branch and receives a real N/CA/C frame and SER's learned
backbone prior, while KEEPING the phosphate atoms in its reference conformer.
No new vocabulary entry, no gradient step.

    _PT_TREATMENT = {"SEP": "SER", "TPO": "THR", "PTR": "TYR"}

THE FOUR ARMS, set by BOLTZ_PARENT_TYPING
-----------------------------------------
    off        stock: UNK typing, full CCD atom list (includes the spurious
               leaving atoms -- boltz issue #94, fixed upstream in PR #93 on
               2025-05-09, after this vendored v1.0.0 checkout)
    prune      UNK typing, curated atom list. ISOLATES THE ATOM CHANNEL.
    treatment  typed as the parent, curated atom list.
    sham       typed as TRP, curated atom list. NEGATIVE CONTROL FOR IDENTITY.

The decomposition is the point. `treatment` changes two things at once relative
to `off` (identity and atoms), so it alone cannot say which did the work.
`prune` holds identity at UNK and changes only atoms; `treatment` minus `prune`
is then attributable to identity alone. `sham` guards against "any declared
identity helps" by declaring a deliberately wrong one.

WHY THE ATOM LISTS ARE HARDCODED RATHER THAN DERIVED
----------------------------------------------------
PARENT_TYPING_REF_ATOMS declares the heavy atoms to keep, in frame order, so
indices 0/1/2 resolve to N/CA/C. They are the CCD heavy atoms MINUS the leaving
atoms (for SEP/TPO/PTR exactly OXT, H2, HXT). Checked against the CCD cache on
2026-12-11: SEP 11 heavy atoms, TPO 12, PTR 17. schema.py RAISES if a declared
name is absent from the CCD entry, because dropping it silently would build the
residue one atom short with no error anywhere -- the exact class of failure this
patch exists to remove.

THE DANGEROUS PART, NAMED SO IT IS NOT FORGOTTEN
------------------------------------------------
`bonds` and all six constraint families are built against positions in the
UNFILTERED CCD atom order, before this patch drops OXT and re-sorts. Every one
of those indices is therefore stale afterwards: for SEP, old index 2 meant CB
and now means C, and the top index runs past the residue's new atom count.
Because the parser later makes them absolute by adding atom_idx, AN OVERFLOW
DOES NOT RAISE -- it silently lands on another residue's atom. Any change to
this patch must re-verify the remap.

PRE-REGISTERED PREDICTIONS, written before `treatment` and `sham` ever ran
-------------------------------------------------------------------------
  1. treatment > prune on the phospho arms, if identity is the defect.
  2. sham should NOT beat prune. If TRP typing helps as much as SER typing,
     then what matters is merely HAVING a standard token, not having the right
     one -- a different and weaker claim, and one worth knowing.
  3. The non-phospho arms must be BIT-IDENTICAL across all four modes. They
     were already verified identical between `off` and `prune`, twice. A
     difference here means the flag is reaching code it should not.
  4. If treatment moves peptide Calpha RMSD -- which NOTHING in this project
     has yet moved, including an oracle restraint -- that is the first real
     result on the goal metric and the one to report.

WHAT THIS CANNOT SHOW
---------------------
The chem runs execute in SINGLE-SEQUENCE mode: Boltz logs "Found explicit empty
MSA ... predictions will be suboptimal". All arms equally, so between-arm
contrasts hold, but this is a different regime from the restraint work, which
verified N_msa 12424. Any figure from these runs must say "single-sequence mode".
Parent typing is also a REPAIR, not a solution: SER's prior is not a
phosphoserine's. It tests whether the missing token is the bottleneck. If it is,
the real fix is a trained token for each modification, and this patch is the
evidence that would justify the cost.
