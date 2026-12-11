# The three typing arms: two channels, cleanly separated

    python3 scripts/geometry_audit.py --chain C \
      runs/chem_typing_{off,treatment,sham}/pre/{sep4,sep4_sep6,tpo4}

Jobs 3666139/40/41, all COMPLETED. 20 samples per arm, `pre` checkpoint,
`--no_potentials`. `off` reproduces the committed n=20 table cell for cell, so
the shim is a verified no-op when disabled.

| arm | files | C-N | OXT | CA-C | clash | worst clash |
|---|---:|---:|---:|---:|---:|---:|
| off / sep4 | 20 | 13/20 | **20/20** | **20/20** | 0 | -- |
| off / sep4_sep6 | 20 | 17/20 | **20/20** | **19/20** | 0 | -- |
| off / tpo4 | 20 | 11/20 | **20/20** | **20/20** | 2/20 | 1.83 |
| treatment / sep4 | 20 | 0 | **0** | **0** | **0** | -- |
| treatment / sep4_sep6 | 20 | 1/20 | **0** | **0** | **0** | -- |
| treatment / tpo4 | 20 | 0 | **0** | **0** | **0** | -- |
| sham / sep4 | 20 | 0 | 0 | 0 | **3/20** | 1.51 |
| sham / sep4_sep6 | 20 | 1/20 | 0 | 0 | **19/20** | 1.28 |
| sham / tpo4 | 20 | 0 | 0 | 0 | **2/20** | 2.08 |

Pooled: OXT **60/60 off, 0/60 treatment, 0/60 sham**. CA-C **59/60, 0/60,
0/60**. Clashes **2/60, 0/60, 24/60**.

## What this settles

**1. The backbone-geometry pathology is entirely the atom set, not the
identity.** Treatment and sham are *identical* on OXT, CA-C and C-N — all
zero — and they differ only in `res_type`. Both prune the leaving atoms. So
pruning alone removes the spurious internal OXT, the stretched CA-C and the
out-of-range peptide bonds.

This confirms the prediction that **the CA-C stretch is downstream of the
leaving-atom bug**, and it means the CA-C finding collapses into upstream
boltz issue #94 (opened 2024-12-06 with a poly-Ala + SEP reproducer), fixed in
PR #93 (merged 2025-05-09) and generalised in PR #349. Current Boltz already
passes `drop_leaving_atoms=True` unconditionally at `schema.py:852`. **The
geometry result is a reproduction of a fixed 19-month-old bug on a pinned
v1.0.0 checkout. It is not a finding and must not be presented as one.**

**2. Residue identity shows up in steric packing, and only there.** With the
atom lists byte-identical between the two typed arms, typing the residue as
TRP instead of its parent produces **24/60 samples with heavy-atom clashes
(worst 1.28 Å) against 0/60 for the correct parent**. `sep4_sep6`, the arm
with two modified residues, goes to 19/20.

That is a clean identity-only signal: same atoms, same count, same order, same
seed, same sampler, one string different. It is the one thing in this
experiment that the leaving-atom fix does not explain, and it is the direction
worth pursuing.

## What it does not settle

The sham arm is a *wrong* identity, not a missing one. Showing that TRP-typing
is worse than SER-typing does not show that SER-typing beats `UNK`-typing,
because `off` differs from both in atom set as well. **The missing arm is still
prune-only: drop the leaving atoms and leave the residue typed `UNK`.** That
isolates identity against the status quo and is the arm that decides whether
parent typing buys anything over what upstream already ships.

No accuracy endpoint here. These are designed substitutions on one scaffold
with no crystal, so this measures chemistry only. The accuracy arm needs
`scripts/retype_processed.py` (written, not run) because the eval path loads
preprocessed npz and never calls the schema parser.
