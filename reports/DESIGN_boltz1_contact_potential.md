# DESIGN, NOT A RESULT: porting the restraint fix to Boltz-1 as a steering potential

2026-12-12. **Nothing here has been implemented or run.** This is the route
from the Protenix result to the project's own model, written down while the
interface is fresh so it is not re-derived later.

## Why it is needed

`RESULT_phosphate_is_controllable.md` shows the P4 phosphorus moves
2.725 → 1.659 Å when the conditioning channel is given contact distances, and
that **content** does it (`v2`−`sham` −0.778 Å, Holm 0.0028) rather than
presence (`null`−`free` +0.020 Å, p=0.88). That result is **Protenix**.

**Boltz-1 v1.0.0 has no user-facing distance restraint.** Verified by reading
the schema parser: every `*_constraints` field in
`boltz-src/src/boltz/data/parse/schema.py:64-129` is an *internal* term derived
from the molecule — RDKit bounds, chiral atom, stereo bond, planar bond/ring —
and none is reachable from the input YAML. `main.py` has no pocket or contact
input either. So the finding cannot be quoted as a Boltz-1 result, and the deck
must not imply it is.

## The route: a custom steering potential

Boltz-1 *does* carry inference-time guidance, in
`boltz-src/src/boltz/model/potentials/potentials.py`, and the framework is
composable and short. A flat-bottom distance restraint between two named atoms
is a natural member of it:

```python
class ContactRestraintPotential(FlatBottomPotential, DistancePotential):
    def compute_args(self, feats, parameters):
        pair_index = ...                      # 2 x N flat ATOM indices
        lower_bounds = ...                     # N
        upper_bounds = ...                     # N
        k = torch.ones_like(lower_bounds)
        return pair_index, (k, lower_bounds, upper_bounds), None
```

`DistancePotential.compute_variable` (line 122) already gives ‖r_ij‖ and its
analytic gradient, and `FlatBottomPotential.compute_energy` (line 100) already
implements exactly the asymmetric lower/upper penalty a min/max window needs.
`ConnectionsPotential` (line 207) is the five-line precedent to copy.
Registration is one entry in `get_potentials()` (line 317), which also fixes
`guidance_interval`, `guidance_weight` and `resampling_weight` per potential.

## The hard part, named so it is not discovered late

**Resolving "peptide position 4, atom P" and "chain A residue 62, atom NH1"
into flat atom indices in the padded batch.** The potential receives `feats`,
not the structure. The pieces are there but must be composed:

- `feats['ref_atom_name_chars']` — atom names, character-encoded. The only
  route to an atom NAME inside the model.
- `feats['atom_to_token']` — atom → token, so a token's `asym_id` and
  `residue_index` can be pushed down to its atoms (`VDWOverlapPotential`,
  line 216, does exactly this `bmm` to get a per-atom chain id).
- `feats['atom_pad_mask']` — padding must be excluded or an index lands in it.

Two traps this repo has already paid for apply directly:

1. **Never select an atom by index or atom order.** Boltz's `atom_center` for a
   SEP points at N rather than CA, so anything positional measures the wrong
   atom on precisely the records this is about (`scripts/structio.py`
   docstring). Select by decoded NAME.
2. **A modified residue's token count depends on `is_standard`**
   (`RESULT_typing_collapses_tokens.md`): a SEP is 10 tokens untyped and 1
   typed, and `atom_center`/`atom_disto` shift too. Any index arithmetic must
   therefore be computed from the live `feats`, never cached across arms, and
   the resolver must assert it found **exactly one** atom per name and refuse
   otherwise.

## Validation plan, before any science is read off it

- **A control that must reproduce upstream byte-for-byte.** With the potential
  registered but given an empty pair list, output must be md5-identical to a
  run without it at the same `BOLTZ_SEED`. The repo's own rule: validate a new
  code path with ONE job before fanning out, and pick the arm that is also a
  correctness check.
- **A forcing control that must deform the structure.** Demand a distance the
  pose can only satisfy by moving far, and confirm it moves. If a live channel
  ignores an impossible demand the silence means nothing — but it must not
  ignore a *satisfiable* extreme one. (`scripts/score_restraint.py` already
  implements this gate and refuses to report the real arm until it passes.)
- **Same-input-twice**, to separate the channel from sampler noise.
- **A sham arm** with the same atom pairs and a window 4 Å wrong, since the
  Protenix result shows presence alone buys nothing and only content moves the
  phosphate. Without the sham, "different inputs give different outputs" is
  circular — the trap that voided the earlier Protenix restraint result four
  times.
- `--no_potentials` must be **off**, i.e. potentials ON. It is the only consumer
  of `rdkit_bounds_constraints`, and leaving it on would disable the phosphoester
  bound alongside the new term (`RESULT_potentials_were_off.md`).

## Cost and declaration

A code change to `boltz-src`, so it needs a **new named patch state** —
`git -C boltz-src diff > patches/boltz-src-with-contact.expected.diff` — or
`ls6_unfrozen.slurm`'s guard kills every job in six seconds. Do not loosen the
guard; declare the state. Six jobs have already died there for want of a
declaration.

## Verdict on sequencing

**Not before the Mon 15 Dec presentation.** The Protenix result plus its
prospective arm is a complete story; a half-built, unaudited port of it is not,
and the deck rule for this talk is to present the topics that were set rather
than to swing. This is the first thing to build after it.
