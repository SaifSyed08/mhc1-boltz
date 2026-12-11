# Mol-1 moves when told about a PTM, in no particular direction

**Status:** result, gated. n = 10 distinct modified records, 5 of them new in
this run. Supersedes the n = 5 version of the same claim in
`RESULT_mol1_responds_but_not_correctly.md`, which it agrees with.

**Run:** LS6 job 3667148, `FAMS='cf0 cf1' USE_MSA=true INPUT_SUFFIX=_msa
OUT_TAG=_msa`, COMPLETED 01:15:58, exit 0:0. 270 structures (9 records x 2 arms
x 3 seeds x 5 samples), 0 ERR files.

## The gate, first

Nothing below means anything if the groove is wrong, so:

```
model                              fam          n  median    best
mol1                               cf0_msa     150    0.19    0.13
mol1                               cf1_msa     120    0.36    0.31
mol1                               epr          0       -       -  <- NO SCORABLE STRUCTURES (0 file(s) found)
mol1                               epr_msa     120    0.39    0.32
mol1                               zhao         0       -       -  <- NO SCORABLE STRUCTURES (0 file(s) found)
mol1                               zhao_msa     120    0.21    0.16
```

0.19–0.39 Å over the 180 α1/α2 CA, against a measured ~0.8 Å baseline for
Boltz-1 through the same code path. The grooves are right.

`epr` and `zhao` are the known single-sequence Mol-1 failures (an `ERR` file and
nothing else). They now print a row saying so. Before this run they printed
nothing at all, and a missing row is indistinguishable from a family that was
never submitted — the same silent-pass defect the prefix fix removed one level
up. The gate also no longer carries its own copy of the family names; it imports
`FAMILIES` from `protenix_build_inputs.py`, because the reason `cf0`/`cf1` were
invisible to it is that they had been declared in the builder and nowhere else.

## The result

`scripts/mod_direction.py`, signed: `delta = median RMSD(nomod) − median
RMSD(mod)` against the deposit, peptide CA, 180-CA frame. Positive means
declaring the modification moved the peptide **toward** the crystal.

```
family    record  chem     nomod      mod    delta    noise |d|/noise
cf0_msa   3b6s    cir      1.580    1.594   -0.014    0.156     0.1
cf0_msa   3dtx    cir      0.356    0.272   +0.084    0.133     0.6
cf0_msa   7cir    sep      2.903    2.933   -0.030    0.212     0.1
cf0_msa   7cis    sep      0.723    0.913   -0.190    0.124     1.5
cf0_msa   7dyn    sep      0.913    0.746   +0.168    0.142     1.2
cf1_msa   7rzj    sep      1.002    0.364   +0.638    0.102     6.2
cf1_msa   7s7f    sep      0.564    0.506   +0.058    0.293     0.2
cf1_msa   7s8a    sep      0.372    0.962   -0.590    0.105     5.6
cf1_msa   7s8e    sep      0.289    0.953   -0.664    0.118     5.6
epr_msa   7rzd    none     0.990    0.982   +0.007    0.127     0.1
epr_msa   7s79    sep      1.042    0.372   +0.670    0.114     5.9
epr_msa   7s8a    sep      0.361    0.963   -0.602    0.105     5.7
epr_msa   7s8f    none     0.338    0.322   +0.015    0.113     0.1
zhao_msa  7ciq    none     2.680    2.683   -0.002    0.105     0.0
zhao_msa  7cir    sep      2.897    2.841   +0.056    0.230     0.2
zhao_msa  7cis    sep      0.712    0.903   -0.191    0.123     1.5
zhao_msa  7dyn    sep      0.924    0.724   +0.200    0.140     1.4

DISTINCT MODIFIED RECORDS: 10
  moved toward the crystal : 5
  moved away from it       : 5
  median delta             : +0.022 A
  mean |delta|             : 0.311 A
  cir  n=2  median +0.035 A  mean |delta| 0.049 A
  sep  n=8  median +0.014 A  mean |delta| 0.376 A
```

**The modification moves the peptide, and the movement has no preferred
direction.** Four records move by more than 5× the sampling spread — 7RZJ
+0.638, 7S79 +0.670, 7S8A −0.590, 7S8E −0.664 — and two of those four are
improvements and two are equal-sized regressions. Across all ten, 5 toward and 5
away, median +0.022 Å.

This is why the unsigned response ratio is the wrong headline on its own.
`protenix_score.py` scores 7S8E at ratio 10.04, "RESPONDS to chemistry"; the
response is a 0.66 Å move away from the crystal. Noticing and using are
different claims, and only the second one is interesting.

## The three controls that make the null readable

**1. The measurement is precise to ~0.015 Å.** 7CIQ, 7RZD and 7S8F carry no
modification, so their `mod` and `nomod` inputs are byte-identical and delta is
pure pipeline noise: −0.002, +0.007, +0.015 Å. The ±0.6 Å swings are therefore
real and the null direction is not a precision artifact.

**2. The staged alignments reproduce the generated ones.** Five records were run
in two families. In `cf1`/`cf0` their MSAs were copied from a byte-identical
chain by `scripts/stage_msa_from_match.py`; in `epr`/`zhao` they were generated
for those records directly.

| record | staged | generated | noise |
|---|---|---|---|
| 7S8A | −0.590 (cf1) | −0.602 (epr) | 0.105 |
| 7CIS | −0.190 (cf0) | −0.191 (zhao) | 0.123 |
| 7DYN | +0.168 (cf0) | +0.200 (zhao) | 0.141 |
| 7CIR | −0.030 (cf0) | +0.056 (zhao) | 0.221 |

Three agree to 0.001–0.032 Å. 7CIR's sign flips, but both values are well
inside its own 0.22 Å sampling spread — it is an unresolved zero, not a
disagreement. The staging is sound, which is what made these five records
free.

**3. The grooves were gated before any of this was computed**, not after the
numbers looked plausible. That ordering is the whole lesson of
`RESULT_engine_response_ordering.md`.

## Citrulline

The mechanism question was whether citrullination moves Mol-1 the opposite way
from phosphorylation. It does not. It barely moves it at all: 3B6S and 3DTX give
mean |delta| 0.049 Å against 0.376 Å for the eight phospho records, and response
ratios of 1.21 and 1.70 against 2.3–11.3.

**This is reported with its confound stated, not as a clean contrast.** The two
chemistries are not perturbations of comparable size. SEP adds a phosphate —
four atoms and two negative charges onto a small polar side chain. CIR
substitutes one NH₂ for a carbonyl oxygen on an arginine: it deletes a positive
charge at nearly constant volume. A smaller response to the smaller input change
is partly expected on input-delta grounds alone, so the honest reading is
**response magnitude tracks the size of the chemical perturbation**, not
"the model understands phosphate and ignores citrulline". n = 2 either way.

The test that would separate these is CIR against a *charge-matched* control:
Arg→Gln deletes the same positive charge with a smaller side chain, and
Arg→Lys keeps the charge. `cir5` has three more records (3B3I, 3FT2, 3HCV)
waiting on heavy-chain alignments.

## Accuracy, in passing

Two records are badly predicted in both arms and are not evidence about
chemistry at all: 7CIQ at 2.68 Å and 7CIR at 2.84–2.93 Å, with the groove fit
fine in both. Whatever is wrong there is upstream of the modification, since the
unmodified 7CIQ arm is just as wrong as the modified one.

## Reproduce

```
python3 -I scripts/fold_fit_gate.py --validate          # check the gate itself
python3 -I scripts/fold_fit_gate.py --root runs/mol1    # then the arms
python3 -I scripts/protenix_score.py  --root runs/mol1  # unsigned response
python3 -I scripts/mod_direction.py   --root runs/mol1  # signed direction
```
