#!/usr/bin/env python3
"""Build the chemical-conditioning intervention inputs.

THE QUESTION. Program point 3 asks why the model ignores phosphorylation, and
names three candidate causes: inadequate chemical conditioning, learned
structural priors that override it, or insufficient physical constraints. Those
three are indistinguishable from observational runs, because every deposited
record changes the chemistry AND the deposit at the same time. This is the
intervention that separates them.

Hold the MHC, the beta-2-microglobulin and the peptide BACKBONE SEQUENCE fixed.
Change only the chemistry at position 4 (and 6). Then compare PREDICTION AGAINST
PREDICTION, not prediction against deposit.

  * If every arm returns the same peptide conformation to within sampling noise,
    the chemistry input does nothing. The cause is conditioning, and the fix is
    an input or architecture change -- not more sampling and not a rescorer.
  * If the arms differ but in the wrong direction, the conditioning is read and
    then overridden by a learned prior. Different problem, different fix.
  * If the arms differ and track the deposits, the model is fine and our
    observational framing was wrong.

The ground truth never enters the comparison, so there is nothing to leak and no
floor to argue about. That is the point: this is the one experiment here whose
answer does not depend on how good the deposits are.

WHY THE PREDICTION PATH, NOT THE VALIDATION PATH. The alternative is to rewrite
data/processed/structures/*.npz in place -- change residues['res_type'] and
['name'], drop the four phosphate atoms, then reindex every atom_idx,
atom_center, atom_disto, chain atom_num, bond, connection, coord and ensemble
entry downstream. That is five chances to silently mis-featurize a record, and
Boltz would not complain: for a standard residue it looks the reference conformer
up by name and assumes canonical atom ORDER, so a wrong order produces a
plausible structure from scrambled coordinates. `boltz predict` takes
modifications as first-class input (data/parse/schema.py:871-884,
`modifications: [{position: N, ccd: CODE}]`) and builds the residue from the CCD
itself. Every arm then goes through one identical path, which is all a
prediction-vs-prediction comparison needs.

Sequences are read from data/chain_selection.json rather than typed here, so
there is no transcription step to get wrong.

THE ARMS, all on 7CIQ's unmodified 10-mer scaffold RRFSRSPIRR (P4 = SER,
P6 = SER):

  none        no modifications            matches 7CIQ's chemistry
  sep4        SEP at 4                    matches 7CIR's chemistry
  sep4_sep6   SEP at 4 and 6              matches 7DYN's chemistry
  asp4        ASP at 4                    phosphomimetic: the charge, no phosphate
  glu4        GLU at 4                    phosphomimetic, one carbon longer
  ala4        ALA at 4                    negative control: hydroxyl removed too
  tpo4        TPO at 4                    phosphothreonine at a serine position

asp4/glu4 are the informative pair. A phosphomimetic carries the formal charge
without the phosphate geometry, so if the model responds to sep4 but not to
asp4/glu4 it is keying on the CCD identity rather than on electrostatics, and if
it responds to neither the conditioning is inert. ala4 bounds how much ANY
substitution at position 4 moves the output, which is the control that makes a
null result interpretable -- without it, "nothing moved" could just mean position
4 never matters.

tpo4 puts phosphothreonine where a serine is. Chemically odd on purpose: it
shares the phosphate with SEP and differs in the CCD code and one methyl, so it
separates "a phosphate is present here" from "this exact residue code".

Usage:
    python3 scripts/chem_intervention_build.py --out data/chem_intervention
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

# The scaffold record. 7CIQ is the unmodified member of the family, so its
# peptide sequence is the one with no modification to undo.
SCAFFOLD = "7CIQ"

ARMS: dict[str, list[tuple[int, str]]] = {
    "none": [],
    "sep4": [(4, "SEP")],
    "sep4_sep6": [(4, "SEP"), (6, "SEP")],
    "asp4": [(4, "ASP")],
    "glu4": [(4, "GLU")],
    "ala4": [(4, "ALA")],
    "tpo4": [(4, "TPO")],
    # Arity control. sep4_sep6 is two phosphates but it is also two
    # substitutions, and the first run could not tell those apart (1.252 A,
    # 2.89x the sampler yardstick). ala4_ala6 is two substitutions with no
    # phosphate and no charge, so it isolates arity from chemistry: if it moves
    # as far as sep4_sep6 then the double-phosphate response is just a
    # double-substitution response.
    "ala4_ala6": [(4, "ALA"), (6, "ALA")],
    # Charge control at the second site, to check that position 6 behaves like
    # position 4 rather than being special.
    "asp4_asp6": [(4, "ASP"), (6, "ASP")],
}

# What each arm's chemistry corresponds to in the deposits, for the analysis
# step. None means no deposit has this chemistry.
ARM_DEPOSIT = {
    "none": "7ciq",
    "sep4": "7cir",
    "sep4_sep6": "7dyn",
    "asp4": None,
    "glu4": None,
    "ala4": None,
    "tpo4": None,
    "ala4_ala6": None,
    "asp4_asp6": None,
}


def build_yaml(mhc: str, b2m: str, peptide: str,
               mods: list[tuple[int, str]]) -> str:
    """One Boltz prediction input. Chains A (MHC), B (b2m), C (peptide).

    `msa: empty` puts every chain in single-sequence mode
    (data/parse/schema.py:833), which is the regime this whole project works in
    -- every peptide MSA in the dataset has depth 1 (reports/MSA_ANALYSIS.md),
    so an MSA for the heavy chain would make these runs incomparable with the
    matched-depth evaluations.
    """
    lines = ["version: 1", "sequences:"]
    for cid, seq in (("A", mhc), ("B", b2m)):
        lines += [f"  - protein:", f"      id: {cid}",
                  f"      sequence: {seq}", f"      msa: empty"]
    lines += ["  - protein:", "      id: C",
              f"      sequence: {peptide}", "      msa: empty"]
    if mods:
        lines.append("      modifications:")
        for pos, ccd in mods:
            # position is 1-indexed in the schema (schema.py:874 subtracts 1).
            lines += [f"        - position: {pos}", f"          ccd: {ccd}"]
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain-selection", default="data/chain_selection.json")
    ap.add_argument("--out", default="data/chem_intervention")
    ap.add_argument("--scaffold", default=SCAFFOLD)
    args = ap.parse_args()

    cs = json.loads(Path(args.chain_selection).read_text())
    rec = cs.get(args.scaffold) or cs.get(args.scaffold.lower())
    if rec is None:
        print(f"!! {args.scaffold} not in {args.chain_selection}")
        return 1

    chains = {c["role"]: c for c in rec["chains"]}
    mhc = chains["MHC_I_HEAVY"]["seq"]
    b2m = chains["B2M"]["seq"]
    peptide = chains["PEPTIDE"]["seq"]

    # The scaffold must be the UNMODIFIED member, or every arm inherits a
    # modification we did not ask for. chain_selection writes X for a
    # non-standard residue, so an X here means the wrong scaffold was picked.
    if "X" in peptide:
        print(f"!! {args.scaffold} peptide is {peptide}, which contains X -- "
              f"that is a modified residue, so this is not an unmodified "
              f"scaffold. Pick a record whose peptide_seq has no X.")
        return 1

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    manifest = {"scaffold": args.scaffold, "peptide": peptide,
                "mhc_len": len(mhc), "b2m_len": len(b2m), "arms": {}}

    print(f"scaffold {args.scaffold}: peptide {peptide} "
          f"({len(peptide)} res), MHC {len(mhc)}, b2m {len(b2m)}")
    for arm, mods in ARMS.items():
        for pos, ccd in mods:
            if not 1 <= pos <= len(peptide):
                print(f"!! arm {arm}: position {pos} outside the "
                      f"{len(peptide)}-residue peptide")
                return 1
            # Record what is being replaced, so a silently shifted register
            # shows up in the manifest rather than in the conclusions.
            print(f"   {arm}: position {pos} is {peptide[pos - 1]} -> {ccd}")
        fp = outdir / f"{arm}.yaml"
        fp.write_text(build_yaml(mhc, b2m, peptide, mods))
        manifest["arms"][arm] = {
            "modifications": [{"position": p, "ccd": c} for p, c in mods],
            "replaces": [peptide[p - 1] for p, _ in mods],
            "deposit_with_same_chemistry": ARM_DEPOSIT[arm],
            "yaml": str(fp),
        }
        if not mods:
            print(f"   {arm}: no modifications")

    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print(f"\nwrote {len(ARMS)} arms to {outdir}/ and {outdir}/manifest.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
