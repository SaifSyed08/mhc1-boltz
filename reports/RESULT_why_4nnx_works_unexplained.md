# Why 4NNY/4NNX works and 4NO0/4NO2 fails: every explanation I can measure is null

Saif asked for a comparison of phosphosite burial, steric environment,
hydrogen-bond networks, peptide flexibility and electrostatics. All measured from
the deposited structures. **None of them separates the two cases.**

## 1. The phosphosite environments are nearly identical

| measure | **4NNX** (captured, cos 0.743) | **4NO2** (failed, cos 0.162) |
|---|---|---|
| phosphate O with an MHC atom <4.5 Å | 2 of 3 | **2 of 3** |
| MHC atoms within 4.5 Å of the group | 6 | **6** |
| H-bond candidates <3.5 Å | 2 — Lys66:NZ 2.99, Arg65:NH2 3.07 | **2 — Lys66:NZ 3.06, Arg65:NH2 3.22** |
| cationic groups <6 Å | 9 | 8 |
| anionic groups <6 Å | 1 | 1 |
| steric shell, MHC atoms <8 Å | 34 | **35** |

Same allele, same P4 phosphoserine, the same Lys66/Arg65 pair at the same
distances, the same burial and the same packing density. **Burial, sterics,
hydrogen bonding and electrostatics are all ruled out as explanations.** They are
not merely weak discriminators here — they are the same number.

And the failing case has the *larger* crystal displacement (8.80 vs 5.09 Å), so
"the change was too small to see" is ruled out too.

## 2. My replacement hypothesis was refuted by its own test

The one thing that *did* differ was the shape of the displacement field:

| | 4NNX | 4NO2 |
|---|---|---|
| peptide | 9-mer | 12-mer |
| top-3 residues' share of squared displacement | 0.91 | 0.74 |
| coherence (vector sum / sum of magnitudes) | 0.803 | 0.693 |
| residues moving >1 Å | 4 | 8 |

That suggested: *the model captures local, coherent changes and misses those
distributed across an unanchored central bulge.* Tested on all nine pairs:

| pair | len | \|dxtal\| | conc | coherence | span>1Å | **cos** |
|---|---:|---:|---:|---:|---:|---:|
| 4nny/4nnx | 9 | 5.09 | 0.91 | 0.803 | 4 | **0.743** |
| 7ciq/7cir | 10 | 5.83 | 0.91 | 0.715 | 5 | 0.162 |
| 4no0/4no2 | 12 | 8.80 | 0.74 | 0.693 | 8 | 0.162 |
| 7ciq/7dyn | 10 | 7.32 | 0.93 | 0.585 | 5 | 0.081 |
| 3fqt/3fqu | 9 | 2.26 | **0.97** | **0.873** | 2 | **0.014** |

**Refuted.** `3fqt/3fqu` is the most concentrated (0.97) and most coherent
(0.873) field in the set and its cosine is 0.014 — dead. `7ciq/7cir` and
`7ciq/7dyn` match 4NNX's concentration (0.91, 0.93 vs 0.91) and fail. Among the
five pairs with a real crystal change, concentration correlates with cosine at
**−0.667** — the opposite of the hypothesis — and coherence at **−0.051**.

The healthy-looking correlations over all nine (|dxtal| +0.787, span +0.751) are
an artifact: they are produced entirely by the four pairs whose crystal change is
at or below the 0.287–0.870 Å crystal-form floor, where there is no direction to
capture. Dropping those, which must be dropped, leaves +0.205 and +0.289.

## 3. The honest conclusion

**I cannot explain why 4NNY/4NNX works, and the most parsimonious reading is that
it does not mean anything.** One success in nine, with a phosphosite environment
indistinguishable from the clearest failure, and with no displacement-field
property that separates it from three other pairs that fail.

**So no theory should be built on this pair**, and the earlier note that "the one
pair the model captures is the one the literature calls the large-effect case"
should be read as a coincidence until something explains it. The project has
already spent a week over-explaining one deposit; 4NNX is the same trap with a
different PDB code.

## What would actually settle it
* **More pairs.** Five informative pairs cannot distinguish a real effect from one
  lucky draw. Every class-I deposit with a resolved phosphate and an unmodified
  partner is eligible.
* **Repeat 4NNY/4NNX at another seed.** If cos 0.743 does not replicate, the
  question dissolves. This is one job and it should come before any explanation.
* **Per-residue cosine rather than whole-field.** A field-level cosine can be
  carried by one well-predicted residue; resolving it per position would say
  whether 4NNX is right everywhere or right once.
