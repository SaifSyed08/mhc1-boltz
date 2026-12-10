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
   *byte-identical* input are **17.28 A** apart on the frame after
   superposition. Two samples of the same input cannot be 17 A apart if the
   comparison is working; they also cannot be if the model is working.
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
family; Protenix base was never trained to operate that way. Running it
single-sequence is not an architecture comparison at a matched cutoff. It
compares one model inside its trained regime against another outside its own,
and the second one fails at the first step, which is folding the protein.

So the arm answers nothing about the chemistry question. **It was never going to**,
and I should have caught that when choosing the flag rather than after
480 structures.

## The one thing worth keeping

The 2025-06-30 checkpoint has every structure in this set inside its training
window and **still cannot fold them single-sequence** (median 17.54 A, zhao).
Memorisation does not substitute for the MSA: whatever that model retains about
these exact complexes is not reachable from sequence alone. That is a real
observation and it sharpens why our MSA-free result rests on Boltz-1
specifically rather than on AF3-style models generally.

## What a valid version requires

Precomputed MSAs for the heavy chain and beta-2 microglobulin, staged to `$WORK`
because inference nodes have no network. That is not a flag change; it is a
retrieval pipeline. Until it exists, **there is no cross-model number**, and the
benchmark slide should say the harness is built and the comparison not yet run,
which is what it now says.

Protenix should not be described as bad at MHC-I on this evidence. It was run
outside the regime it was trained for, by me.
