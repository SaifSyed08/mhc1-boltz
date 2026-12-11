#!/usr/bin/env python3
"""Emit distance restraints that pin peptide position 6 into its CRYSTAL pose.

PURPOSE. Everything measured so far says the predictors return a fixed position-6
burial regardless of whether position 6 carries a phosphate: the 7CIR/7DYN pair
shares one 10-mer (RRFSRSPIRR) and one allele and differs only at P6, the crystal
burial swings 0.944 -> 0.043, and the MSA-matched engines deliver 0.008-0.05 of
that swing with the wrong sign. The question is no longer whether they are
insensitive. It is WHY, and whether the correct structure is reachable at all.

So this script does not measure anything. It builds the restraints that FORCE the
answer, which is the only way to ask the three questions that separate the three
possible mechanisms:

  1. Under restraint, can the model reach the crystal P6 pose at all?
       no  -> the basin is inaccessible; conditioning is the wrong lever.
  2. Released, does it stay?
       no  -> the crystal pose is NOT a minimum of the learned landscape. This is
              a statement about what the model learned, not about its sampler.
       yes -> it IS a minimum, so the failure is selection: the sampler rarely
              initialises there and/or confidence misranks it. The fixable case.
  3. How does confidence compare, restrained vs free?
       If the model is MORE confident in the wrong pose, ranking cannot be the fix.

TWO OUTPUT FORMATS, because there are two instruments with different budgets.

  --format contact  Protenix's TRAINED constraint channel
                    (protenix/data/constraint/constraint_featurizer.py). The
                    model was trained with these, so it is an in-distribution
                    intervention and the model can "refuse". Trained contact sets
                    are sparse, so keep --max-pairs small (3-8). Emitting 200
                    restraints here would be far outside anything it saw.

  --format tfg      Protenix's TRAINING-FREE GUIDANCE (protenix/tfg/). A gradient
                    force applied during sampling, with a time-varying weight
                    Schedule -- so ramping the weight to zero IS the release test,
                    natively. A force does not care about distribution, so a large
                    restraint set is fine and "by any means necessary" lives here.

THE INTERPRETABILITY TRAP, stated because it decides whether the release test
means anything. A strong enough force moves atoms whatever the model believes, so
"it reached the pose" is not evidence by itself. What makes the release
informative is the CONTROL: the restraints are removed and sampling continues. If
the pose decays back to the collapsed conformer, the force was doing all the work
and the model never had a basin there. Hence --also-sham: the same number of
restraints, same strength, pinning P6 to a DECOY pose instead of the crystal one.
If the sham is retained as well as the real one, retention measures restraint
strength rather than anything the model learned, and the whole release test is
void. Run it. It is the cheapest arm here.

CHAIN AND NUMBERING. Chains are identified by matching the crystal's polymer
sequence against the entity sequences in the Protenix input JSON, never by chain
name -- hard-coding "A"/"C" is the same defect as a hard-coded family prefix, and
auth chain ids do not match entity order. Crystal residues are mapped to 1-based
entity sequence positions by that alignment, so a gap or a cloned construct
cannot silently shift the register. A mismatch is a hard error.

Protenix refuses a contact pair whose two ends are on the same chain
(constraint_featurizer.py:80), so every restraint here is peptide<->MHC or
peptide<->b2m. That is the right geometry anyway: what must be reproduced is
where the phosphate sits RELATIVE TO THE GROOVE.
"""
import argparse
import json
import pathlib
import sys

import gemmi
import numpy as np

# The side chain whose pose is in question. OG and CB are shared with SER so they
# exist in both arms; P/O1P/O2P/O3P are the phosphate and exist only when the
# residue is SEP. A restraint set referencing a missing atom is refused rather
# than silently dropped.
SEP_SIDECHAIN = ["CB", "OG", "P", "O1P", "O2P", "O3P"]
SER_SIDECHAIN = ["CB", "OG"]

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    # Modified residues map to their parent so the alignment against the entity
    # sequence succeeds; protenix_build_inputs.py sends the parent sequence and
    # declares the modification separately.
    "SEP": "S", "TPO": "T", "PTR": "Y", "CIR": "R", "FME": "M", "OSE": "S",
    "E7P": "S", "MSE": "M",
}


def one_letter(res_name):
    return THREE_TO_ONE.get(res_name.upper(), "X")


def chain_seq(chain):
    """One-letter sequence of a chain's polymer, and its residue objects."""
    residues = [r for r in chain if r.name.upper() in THREE_TO_ONE]
    return "".join(one_letter(r.name) for r in residues), residues


def match_chains(st, entity_seqs):
    """entity index (1-based) -> (chain, residues, offset into entity sequence).

    Matched by sequence containment, not by chain name. The crystal chain is
    usually a subsequence of the construct sent to the model (disordered termini
    are absent), so the crystal sequence must be FOUND INSIDE the entity
    sequence and the offset recorded, or the residue numbering shifts.
    """
    out = {}
    for ent_i, ent_seq in enumerate(entity_seqs, start=1):
        best = None
        for model in st:
            for chain in model:
                seq, residues = chain_seq(chain)
                if len(seq) < 5:
                    continue
                off = ent_seq.find(seq)
                if off >= 0:
                    cand = (len(seq), chain, residues, off)
                    if best is None or cand[0] > best[0]:
                        best = cand
            break  # first model only
        if best is None:
            # Fall back to the longest common-length chain, then report honestly.
            raise SystemExit(
                f"ERROR: entity {ent_i} (length {len(ent_seq)}) matched no crystal "
                f"chain by sequence containment. Refusing to guess a chain by name "
                f"or by length: a wrong chain assignment would put every restraint "
                f"on the wrong atoms and the run would look like a result.")
        _, chain, residues, off = best
        out[ent_i] = (chain, residues, off)
    return out


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--record", default="7dyn")
    ap.add_argument("--struct-dir",
                    default=str(pathlib.Path.home() / "work" / "structures"))
    ap.add_argument("--input-json", required=True,
                    help="the Protenix input JSON holding this record's job, "
                         "so entity order and sequences come from the same "
                         "source the model will be given")
    ap.add_argument("--job", required=True, help='e.g. "7dyn_mod"')
    ap.add_argument("--position", type=int, default=6,
                    help="1-based peptide position to pin")
    ap.add_argument("--peptide-entity", type=int, default=3)
    ap.add_argument("--cutoff", type=float, default=8.0,
                    help="only pair side-chain atoms with partner atoms within "
                         "this crystal distance")
    ap.add_argument("--max-pairs", type=int, default=6,
                    help="keep the N shortest-distance pairs. Small for the "
                         "trained contact channel, large for TFG.")
    ap.add_argument("--tol", type=float, default=0.5,
                    help="half-width of the distance window around the observed "
                         "crystal distance")
    ap.add_argument("--format", choices=("contact", "tfg"), default="contact")
    ap.add_argument("--also-sham", action="store_true",
                    help="additionally emit a decoy restraint set of the same "
                         "size and strength. See the docstring: without this the "
                         "release test cannot distinguish a learned basin from "
                         "a strong force.")
    ap.add_argument("--out", default="-")
    args = ap.parse_args()

    jobs = json.loads(pathlib.Path(args.input_json).read_text())
    if isinstance(jobs, dict):
        jobs = [jobs]
    job = next((j for j in jobs if j.get("name") == args.job), None)
    if job is None:
        raise SystemExit(f"ERROR: no job named {args.job} in {args.input_json}. "
                         f"Have: {[j.get('name') for j in jobs]}")
    entity_seqs = [list(s.values())[0]["sequence"] for s in job["sequences"]]

    path = pathlib.Path(args.struct_dir) / f"{args.record.lower()}.cif"
    if not path.is_file():
        raise SystemExit(f"ERROR: no crystal at {path}")
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()

    matched = match_chains(st, entity_seqs)
    pep_chain, pep_res, pep_off = matched[args.peptide_entity]

    # The pinned residue, located by ENTITY position so it agrees with what the
    # model is handed, not by crystal auth numbering.
    want_idx = args.position - 1 - pep_off
    if not (0 <= want_idx < len(pep_res)):
        raise SystemExit(
            f"ERROR: peptide position {args.position} is outside the crystal's "
            f"observed range (entity offset {pep_off}, {len(pep_res)} residues "
            f"present). The residue is unresolved; there is no crystal pose to "
            f"pin it to.")
    target = pep_res[want_idx]
    want_atoms = SEP_SIDECHAIN if target.name.upper() == "SEP" else SER_SIDECHAIN
    present = {a.name for a in target}
    missing = [a for a in want_atoms if a not in present]
    if missing:
        raise SystemExit(
            f"ERROR: {args.record} position {args.position} is {target.name} but "
            f"is missing {missing}. Either the register is wrong or the side "
            f"chain is unmodelled. Refusing either way.")

    print(f"# {args.record} entity{args.peptide_entity} position {args.position} "
          f"= {target.name} (crystal {pep_chain.name}/{target.seqid.num}), "
          f"pinning atoms {want_atoms}", file=sys.stderr)

    # Candidate partners: every atom of every OTHER entity. Protenix refuses
    # same-chain pairs, and the groove is what the pose must be relative to.
    pairs = []
    for ent_i, (chain, residues, off) in sorted(matched.items()):
        if ent_i == args.peptide_entity:
            continue
        for ri, res in enumerate(residues):
            ent_pos = ri + 1 + off
            for atom in res:
                for aname in want_atoms:
                    a = target.find_atom(aname, "*")
                    if a is None:
                        continue
                    d = a.pos.dist(atom.pos)
                    if d <= args.cutoff:
                        pairs.append({
                            "d": round(d, 3),
                            "pep_atom": aname,
                            "entity2": ent_i, "position2": ent_pos,
                            "atom2": atom.name, "res2": res.name,
                        })
    pairs.sort(key=lambda p: p["d"])
    kept = pairs[: args.max_pairs]
    if not kept:
        raise SystemExit(
            f"ERROR: no partner atom within {args.cutoff} A of position "
            f"{args.position}'s side chain. In the crystal this residue is "
            f"solvent-exposed, which is the whole point -- raise --cutoff, and "
            f"note that a restraint set built only from long distances carries "
            f"little information about the pose.")

    print(f"# {len(pairs)} candidate pairs within {args.cutoff} A, keeping "
          f"{len(kept)} shortest ({kept[0]['d']}-{kept[-1]['d']} A)",
          file=sys.stderr)

    def to_contact(ps, shift=0.0):
        out = []
        for p in ps:
            d = p["d"] + shift
            out.append({
                "entity1": args.peptide_entity, "copy1": 1,
                "position1": args.position, "atom1": p["pep_atom"],
                "entity2": p["entity2"], "copy2": 1,
                "position2": p["position2"], "atom2": p["atom2"],
                "min_distance": round(max(0.0, d - args.tol), 3),
                "max_distance": round(d + args.tol, 3),
            })
        return out

    if args.format == "contact":
        doc = {"real": {"contact": to_contact(kept)}}
        if args.also_sham:
            # The decoy: same pairs, same count, same window width, but every
            # target distance pushed out by 4 A. That is a pose the crystal does
            # NOT have, so retention of the sham measures force, not learning.
            doc["sham"] = {"contact": to_contact(kept, shift=4.0)}
    else:
        idx, lo, hi = [], [], []
        for p in kept:
            idx.append([f"{args.peptide_entity}:{args.position}:{p['pep_atom']}",
                        f"{p['entity2']}:{p['position2']}:{p['atom2']}"])
            lo.append(round(max(0.0, p["d"] - args.tol), 3))
            hi.append(round(p["d"] + args.tol, 3))
        doc = {"real": {"pairs": idx, "lower": lo, "upper": hi}}
        if args.also_sham:
            doc["sham"] = {"pairs": idx,
                           "lower": [round(x + 4.0, 3) for x in lo],
                           "upper": [round(x + 4.0, 3) for x in hi]}

    doc["_provenance"] = {
        "record": args.record, "job": args.job, "position": args.position,
        "residue": target.name, "atoms_pinned": want_atoms,
        "cutoff": args.cutoff, "tol": args.tol, "max_pairs": args.max_pairs,
        "candidates_within_cutoff": len(pairs),
        "kept_distance_range": [kept[0]["d"], kept[-1]["d"]],
        "entity_offsets": {str(k): v[2] for k, v in matched.items()},
        "note": "distances are the OBSERVED crystal distances; restraints are "
                "windows around them. sham shifts every target out by 4 A and "
                "exists so retention can be told apart from applied force.",
    }
    text = json.dumps(doc, indent=2) + "\n"
    if args.out == "-":
        sys.stdout.write(text)
    else:
        pathlib.Path(args.out).write_text(text)
        print(f"# wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
