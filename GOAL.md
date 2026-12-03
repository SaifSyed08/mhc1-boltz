# What this project is trying to do, and how we will know it is done

Written 2026-12-02. Until today no file in this repository said what number, on
what set, would count as finished. That absence is why three months of work can
read as a walk rather than a march, so this file plants the post. It is meant to
be argued with and revised, not treated as settled.

## The target

**Median peptide Ca RMSD at or below 0.66 A, on a validation split made by
peptide sequence, with no MSA at inference, and fewer than 5 of the 99 records
above 2.0 A.**

All four parts have to hold at once. Three of them are not measurable today.

## Where each number comes from, and what is wrong with it

**0.66 A** is MHC-Fine's published median (Glukhov et al., *Biophys J*
123:2902-2909, 2024), down from 1.59 A for its AlphaFold-Multimer v2.2 base
model. It is measured on MHC-Fine's own test set, not ours, so it is a target
and **not** a comparison. Any sentence that puts our number next to theirs as a
head-to-head is wrong until the sets are reconciled. Reconciling them is itself
a piece of work nobody has scoped.

**Split by peptide sequence** because the current split does not. 99 records are
70 distinct peptides; the 69 records called held out are 51 sequences, 9 of which
the checkpoint selection also saw, over 18 records. 42 clean peptides remain.
See `reports/ls6/RESULT_triage.md` section 2. Until the split is redone by
sequence, no comparison on the held-out set means what it says.

**No MSA at inference** because that is the point of the project. The practical
claim is that the alignment search leaves the pipeline. It also has to be stated
honestly: pretrained Boltz-1 with its full 2048-row MSA sits at 0.789 A on the
held-out 69 and 0.847 A on all 99, and the fine-tuned checkpoints match it
rather than beat it.

**Fewer than 5 records above 2.0 A** because a median cannot see failure.
Pretrained with its MSA fails 9 of 99; the four fine-tuned checkpoints fail 7 to
8. Fine-tuning has not meaningfully changed the tail, and "removes catastrophic
failures" was retracted for that reason. Five is a judgement call, chosen
because the four persistent failures span three peptides and two of those are a
curation question rather than a modelling one.

## Where we are against it

| part of the target | now | met? |
|---|---|---|
| median at or below 0.66 A | 0.728 A held-out 69, 0.744 A all 99 (abrupt run 1) | no |
| split by peptide sequence | split by record; no sequence-level split exists | not measurable |
| no MSA at inference | yes, all four checkpoints are query-only | yes |
| fewer than 5 records above 2.0 A | 8 of 99 (abrupt), 7 of 99 (b9) | no |

## What has to happen before the target can even be measured

In order. The first three are prerequisites, not improvements: none of them is
expected to move the median, and all of them have to land before the median
means anything.

1. **Re-split by peptide sequence and re-select checkpoints.** Needs retraining.
   This is the blocking item for every comparison in the project.
2. **Decide the modified-residue scoring policy** and write it down. 14 of 99
   records are scored on a truncated peptide and six of the 99 are the same
   phosphopeptide, so the convention is not cosmetic and it will not match
   anyone else's published numbers. Also stop reading `pep_len` as a residue
   count; `scripts/round6_lengths.py:5` still does.
3. **Audit the curation filter against all 99 by a rule fixed in advance.** 7t5m
   is a 20-residue interleukin-27 receptor fragment in a set meant to hold
   8 to 11mers, so the filter is leaky and other records may be mislabelled.
   Write the rule before looking at which records it excludes.
4. **Then try the levers that could actually move the number.** Templates and
   pocket constraints are the two Ernest asked for on 2026-10-12 and the two
   MHC-Fine called crucial to its own convergence. Only one is still open.

   **Pocket conditioning has been tried and it failed.** `RESULT_round6.md` §5,
   all 99, paired against pretrained: the NetMHCpan pseudo-sequence is a wash
   (46/99, p = 0.55) and an **oracle** pocket, the heavy-chain residues within
   6 A of the true peptide, is also a wash (57/99, p = 0.16). A plain run through
   the same code path reproduces the baseline median exactly, so the harness is
   not the problem. Perfect information about where the peptide sits does not
   move the structure. The one caveat is distribution: training marks about 4
   pocket tokens and these marked 34 and 43.

   **Templates are untried because Boltz-1 has no template pathway.** See
   `reports/TEMPLATES.md`: one match for the word in the whole upstream tree, in
   a comment about a YAML file. No featurizer, no field in `data/types.py`, no
   module on `Boltz1`, and no weights for any of it in `boltz1_conf.ckpt`. The
   `template_id` on every one of our 6,168 chains is a copy of `msa_id` that
   nothing reads. So "add templates" is two different projects: thread the query
   peptide onto a deposited same-length peptide backbone and feed that, which is
   small, or move to Boltz-2, which has real template conditioning and a cheaper
   trunk, which is a change of model, checkpoint and data format.

   **Gradual MSA removal is also closed**, and not for lack of trying it: the
   Round 6 taper arm (2048 to 512 to 128 to 32 to 8 to 1) sits 0.006 A from the
   plain full-MSA fine-tune at p = 0.84 once both draws are pooled. Upstream's
   featurizer already samples a random MSA depth from 1 to `max_seqs` per
   training sample, so the plain arm trains against shallow alignments on its
   own and the curriculum has nothing left to teach.

   Everything since Round 6 has been validation, which subtracts claims and adds
   no capability.

## What is explicitly not the goal

* **Ranking the training recipes.** Two independent runs put the arms 0.014 A
  apart with the sign flipping, against a 0.05 A detection floor. This
  experiment cannot rank them and more draws will not help; more runs would.
* **Best-of-N sample selection.** Boltz's confidence ranks peptides by
  difficulty (rho -0.839, AUC 0.93 to 0.94 for flagging records above 2.0 A) but
  cannot pick the better sample inside a record (paired median 0.000 A). It is a
  triage signal, not a selection rule.
* **A mechanism for the central-bulge failures.** Interesting, and it is the one
  piece of real structural biology in the project, but it does not move the
  median. Keep it, scope it, do not let it become the project.
* **TCR work.** Deliberately out of scope until the pMHC number is settled.

## Constraints

The compute allocation (TACC Lonestar6, project MCB26003) has roughly 78,584
service units left and expires **2027-01-08**. Unused units do not roll over.
Item 1 above needs retraining, so it is the one that has to be budgeted against
that date.

## How to revise this file

If the target turns out to be the wrong one, change it here first and say why,
before running the experiment that would have embarrassed it. The one thing not
to do is leave it unwritten again.
