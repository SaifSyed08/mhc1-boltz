# A paired phosphopeptide benchmark: 7DYN is one of the most state-sensitive cases, and half the family shows no change at all

Saif's point, which was right: *"you need more independent biological examples,
not increasingly elaborate explanations of 7DYN."* Every number in this project
came from one deposit. `scripts/build_phospho_benchmark.py` builds the
independent set — peptide sequences deposited **both phosphorylated and
unphosphorylated** — and stratifies it the two ways he asked for.

## The benchmark: 11 usable paired structures

Receptor superposed on α1+α2 Cα (≤180), peptide Cα compared, phosphate contacts
counted as MHC heavy atoms within 4.5 Å.

| pair | sequence | len | MHC fit | **pepCα change** | max | phosphate contacts |
|---|---|---:|---:|---:|---:|---|
| 7rzd/7rzj | EPRSPSHSM | 9 | 0.102 | **0.084** | 0.127 | P4: 2 |
| 5iek/5ieh | REFSKEPEL | 9 | 0.128 | **0.113** | 0.271 | P4: 3 |
| 7s7e/7s7f | LPASPAHQL | 9 | 0.139 | **0.143** | 0.220 | P4: 2 |
| 3fqw/3fqx | RVASPTSGV | 9 | 0.123 | **0.145** | 0.212 | P4: 1 |
| 7s8f/7s8a | EPRSPSHSM | 9 | 0.530 | **0.290** | 0.420 | P4: 2 |
| 4no5/4no3 | RQISQDVKL | 9 | 0.618 | **0.504** | 1.154 | P4: 3 |
| 3fqt/3fqu | GLLGSPVRA | 9 | 0.076 | 0.755 | 1.956 | P5: 0 |
| 4nny/4nnx | RQASLSISV | 9 | 0.209 | 1.698 | 3.726 | P4: 3 |
| 7ciq/7cir | RRFSRSPIRR | 10 | 0.271 | 1.843 | 4.670 | P4: 1 |
| **7ciq/7dyn** | **RRFSRSPIRR** | **10** | 0.283 | **2.314** | **5.608** | **P4: 4, P6: 0** |
| 4no0/4no2 | RQASIELPSMAV | 12 | 0.753 | **2.540** | 5.363 | P4: 3 |

## Three findings, and all three are about the project rather than the model

**1. 7DYN is one of the MOST state-sensitive cases available — rank 10 of 11.**
It is not a representative example of phosphopeptide presentation. We picked the
extreme and then explained it for a week.

**2. For six of eleven pairs, phosphorylation produces NO detectable
conformational change.** 0.084, 0.113, 0.143, 0.145, 0.290, 0.504 Å — all at or
below the **crystal-form floor of 0.287–0.870 Å** I measured from same-state
deposits. So in more than half the available biology, *there is nothing for a
model to get right or wrong.* "Phosphorylation changes the bound conformation"
is **false for the majority of this benchmark.**

That reframes the whole premise. The question is not "why can't the model see
phosphorylation" but **"which complexes are state-sensitive at all, and does the
model's error track that?"**

**3. 7DYN carries both extremes of burial in one structure.** Its P4 phosphate
is the **most buried** in the benchmark (4 MHC contacts, against a median of 2)
and its P6 phosphate is **completely exposed (0 contacts)** — and **P6 is the
site that carries the conformational response** (6.77 Å by the clean 7CIR→7DYN
reference). The buried site is pinned by the groove and barely moves; the
exposed site is free and moves most.

## The hypothesis this generates, which is testable on 11 systems instead of 1

> **Model error on a phosphosite should scale with its solvent exposure, and
> state-sensitivity should scale with it too. A buried phosphate is templated by
> the groove; an exposed one is underdetermined, and a co-folding model with no
> explicit solvent has nothing to place it against.**

Every ingredient is consistent with it already: P4 (4 contacts) has a
state-independent backbone; P6 (0 contacts) carries the response; the model's
phosphate error is at the exposed site; and 61% of the P4 phosphate's polar
contacts in the deposits are water — an observation I earlier tried and failed
to turn into a *causal* story about the model, which fits much better as a
statement about **which sites are underdetermined**.

**Cost to test: predict 11 complexes instead of 1.** That is roughly the compute
of two restraint arms, and it converts every claim in this project from n=1 to
n=11 with two pre-registered regressions (error vs exposure, error vs
sensitivity).

## Honest limits
- Burial is a crude count of MHC heavy atoms within 4.5 Å of the phosphate
  oxygens, not a real SASA calculation. A proper SASA would be better and is
  cheap to add.
- Several pairs are not single-variable: 4no0/4no2 is a 12-mer, 3fqt/3fqu
  phosphorylates P5 rather than P4, and the two EPR pairs share a sequence with
  each other, so they are not fully independent.
- Two pairs have mediocre receptor fits (4no0/4no2 0.753 Å, 7s8f/7s8a 0.530 Å),
  which inflates their apparent peptide change.
- **One pair excluded by a stated rule and the cause is unresolved**:
  3fqn/3fqr returns 23.4 Å with a 53.5 Å maximum while its receptor superposes
  to 0.106 Å and both peptides sit within 6 Å of their own heavy chain. Both
  gates I wrote pass it. 53 Å is wider than the groove, so it is not a
  conformational response, but I could not determine what it is.
- The decoder note, because it has now cost time twice: atom names in these
  `.npz` files are a **char-code array** (`ord(c) − 32`), not strings. Read as
  strings they silently yield an empty atom set and a meaningless 0.0 Å RMSD.
