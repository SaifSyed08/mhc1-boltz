# The Protenix arm is invalid as run: single-sequence Protenix cannot fold MHC-I

Job 3660583, COMPLETED, rc=0, 34 minutes, 480 structures across four arms.
Every structure is unusable, and the reason is a design error of mine rather
than a defect in Protenix.

## The measurement

Protenix predictions superposed on the deposit over the 180 alpha1/alpha2 CA.
This is the **frame**, not the peptide -- it asks only whether the groove was
built, before any question about what sits in it. A correctly folded MHC fits
under about 2 A.

| model | family | n | median fit | best fit |
|---|---|---|---|---|
| `protenix_base_default_v1.0.0` | zhao | 120 | **17.28 A** | 12.82 |
| `protenix_base_default_v1.0.0` | epr | 120 | **15.34 A** | 10.77 |
| `protenix_base_20250630_v1.0.0` | zhao | 120 | **17.54 A** | 12.72 |
| `protenix_base_20250630_v1.0.0` | epr | 120 | **18.50 A** | 14.00 |

Uniform across both checkpoints and both families. The best single structure of
480 is 10.77 A. Nothing here is a prediction of an MHC.

## It is not a scoring bug, and the checks that establish that

The first scores I computed were 21-28 A peptide RMSD, which is the signature of
a correspondence bug, so none of this was reported until the following were
ruled out:

1. **The Kabsch implementation is exact.** `scripts/structio.py` self-test
   returns `rmsd=1.67e-15` on a rigid-body move at `GROOVE_180` and `1.03e-15`
   at `HEAVY_CHAIN`.
2. **Residue correspondence is sound.** `dep["groove_pos"]` for 7CIQ is
   contiguous `0..179`, so the `p+1` map onto Protenix's sequential 1-276
   numbering is correct, and all 180 frame CA are matched with none dropped.
3. **The yardstick fails without any deposit involved.** Two samples of a
   *byte-identical* input disagree on the frame alone, with no reference and no
   residue numbering entering the comparison. **Of 6960 same-input sample
   pairs, 0 are under 2 A**; the median is **16.24 A** (min 3.97, max 27.56),
   and per unmodified record it runs 13.5-18.7 A. Boltz-1 on the same
   measurement sits at median **0.115 A**. Two samples of one input cannot be
   16 A apart if the comparison is working, and they cannot be if the model is.

   *Corrected 2026-12-09 after audit.* This check originally quoted "17.28 A",
   which is not a same-input number at all -- it is the zhao/default frame fit
   **against the deposit**, copied from the wrong cell of the table above. The
   correct same-input figure for 7CIQ/default is 13.54 A. The error made the
   check look like it had been computed when it had been transcribed, which is
   worse than a wrong number.
4. **The structures are individually well-formed.** Consecutive CA-CA median
   3.77 A (ideal 3.8), min 2.82, max 3.82; radius of gyration 18.6-21.7 A for a
   276-residue domain. These are proper protein geometries that are simply the
   wrong protein geometry -- which is why the failure is invisible in any
   per-structure sanity check and only appears against a reference.
5. **The input is correct.** `runs/protenix/inputs/zhao.json` for 7ciq_mod holds
   the 276-residue HLA heavy chain, 100-residue beta-2 microglobulin and the
   10-mer `RRFSRSPIRR`. Protenix parsed it as `N_asym 3, N_token 386`
   (276+100+10), which is right.

## The actual cause, and it is my design error

The run passed `--use_msa false`, and the log confirms `N_msa 1` -- a single
sequence. I chose that because our compute nodes have no outbound network, and
because MSA-free "matches our regime."

**Matching our regime is precisely what makes the comparison invalid.** Our
pipeline is MSA-free because Boltz-1 tolerates single-sequence inference on this
family. Protenix base does not, and the accurate statement of why is narrower
than the one this report first made:

> The base checkpoints were run **outside their default configuration**, with
> neither of the two evidence channels upstream provides -- an MSA, or an
> ESM/ISM language-model embedding with the matching checkpoint -- and upstream
> explicitly warns that this degrades performance significantly.

That warning fires in our own run, from `runner/msa_search.py:243`: *"you set not
using msa, in this mode, if you do not use esm feature, model performance might
degrade significantly."* We supplied neither.

`--use_msa false` **is** a supported mode, so the earlier wording "never trained
to operate that way" was wrong as written. In protenix 2.0.0
(`runner/batch_inference.py:836-858`) the default-parameters block sets
`use_msa = False` only for `protenix_mini_esm_v0.5.0` and
`protenix_mini_ism_v0.5.0`; for both base checkpoints the default is MSA **on**.
AF3-style base checkpoints generally do see MSA masking during training, so
"never trained for it" is not established. The cause is well-supported and
plausible. It is not demonstrated, and the difference matters in a room with
Dima in it.

Either way it is not an architecture comparison at a matched cutoff: it compares
one model in its default configuration against another outside its own, and the
second fails at the first step, which is folding the protein.

So the arm answers nothing about the chemistry question. **It was never going to**,
and I should have caught that when choosing the flag rather than after
480 structures.

## The one thing worth keeping

The 2025-06-30 checkpoint has every structure in this set inside its training
window -- deposition dates 2020-07-08 to 2021-09-17, confirmed -- and **still
cannot fold them single-sequence** (median 17.54 A zhao, 18.50 A epr, in fact
slightly *worse* than the cutoff-matched checkpoint's 17.28 / 15.34).

**Stated at the strength it supports:** that checkpoint cannot reach these
complexes from sequence alone *in an unsupported configuration*. That is
thinner than "memorisation does not substitute for the MSA", which is how this
report first put it -- a model deprived of the input channel it expects failing
is weak evidence about what it has memorised. Worth one sentence in the room,
not a claim.

## What a valid version requires

Two routes, and the cheap one was missed first time.

**Cheaper: a checkpoint built for this.** `protenix_mini_esm_v0.5.0` and
`protenix_mini_ism_v0.5.0` are purpose-built MSA-free checkpoints -- they are the
two for which upstream's own default is `use_msa = False`. They need an ESM
weight download on a login node, **not an MSA retrieval pipeline**. Caveats to
state before promising anything: they are *mini* models at cycle=4/step=5 and
version 0.5.0, so they are neither cutoff-matched to Boltz-1 nor
capacity-matched. They cannot answer "is the gap architecture or data access",
but they *can* answer the question topic-3 question 1 actually asks -- whether a
non-Boltz model reads phosphorylation at all.

**Proper: precomputed MSAs** for the heavy chain and beta-2 microglobulin,
staged to `$WORK` because inference nodes have no network. That is the only
route to a cutoff-matched comparison, and it is a retrieval pipeline rather than
a flag change.

Until one exists, **there is no cross-model number**, and the benchmark slide
should say the harness is built and the comparison not yet run, which is what it
now says.

## Three things the audit added

**Nothing folds -- it is not a domain-packing error.** Best sample per record:
alpha1 (0-89) 6.6-14.0 A, alpha2 (90-179) 6.0-16.6 A, alpha3 (180-275)
3.5-14.2 A, full heavy chain 12.1-23.3 A, b2m 2.7-4.3 A. Boltz-1 on the same
measurement: 0.27 / 0.24 / 0.53 / 0.47 / 0.35 A. Beta-2 microglobulin -- a
100-residue Ig fold, the easiest target present -- is the only chain that comes
close to recognisable, and it is still unusable. Iterative outlier-rejection
alignment gets 28-55 residues under ~2.5 A: fragments, not folds. TM-score
0.13-0.38.

**Secondary structure is roughly right; tertiary packing is not.** Helices land
near where they belong (61-93 and 134-174 against the deposit's 57-87 and
137-175). That is what a single-sequence folding failure looks like, and it
explains why every per-structure check passed.

**The radius-of-gyration range above is wrong.** Measured over all 480:
**17.68-26.90 A**, median 19.73, not the 18.6-21.7 A quoted from three files.
The Boltz prediction's heavy chain is 23.30 A, so the Protenix outputs are
*over-collapsed* globules rather than merely different ones.

## The control that should have come first

Boltz-1 predictions scored through the **identical** path -- same `load_record`,
same `p+1` map, same Kabsch, same 180-CA frame -- give **0.263-0.814 A**
(median 0.769), 180/180 CA matched every time, TM 0.983-0.997, sampler spread
0.076-0.140 A. The `none` arm hits 0.26-0.29 A.

That validates the deposit loader, the numbering, the frame and the Kabsch
end-to-end, and it is what makes "a correctly folded MHC fits under about 2 A"
an empirical statement rather than an assertion. **It takes two minutes and it
belongs before the conclusion, not after the audit.** `scripts/fold_fit_gate.py`
exists so that it does.

## A label trap for the next reader

`scripts/protenix_score.py::acc_vs_deposit` prints **peptide** RMSD under the
heading "ACCURACY vs deposit" (25-26 A here). `scripts/fold_fit_gate.py` prints
the **frame** fit (15-18 A). The table in this report is the frame fit and came
from the gate. Two scripts print different quantities under similar labels, in a
repo whose own `structio.py` docstring already records that this class of
confusion produced two wrong conclusions.

---

Protenix should not be described as bad at MHC-I on this evidence. It was run
outside its default configuration, without the evidence channel it expects, by
me.
