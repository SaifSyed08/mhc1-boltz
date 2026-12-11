#!/usr/bin/env python3
"""Build Protenix / Mol-1 input JSON for the two phospho families.

WHY THIS EXISTS. Ernest asked for a three-model benchmark. Everything so far has
gone deeper into one model. This is the first non-Boltz arm.

WHY PROTENIX FIRST, not Mol-1. Both are Apache-2.0, both install without any
weights application, and their input-format docs are textually identical because
Mol-1 is a Protenix derivative. The deciding factor is that Protenix publishes a
model whose training cutoff is **2021-09-30 -- the same date as Boltz-1 and
AlphaFold 3**. A benchmark against a model with a different cutoff would confound
architecture with data access, and every structure in both families we present
was deposited before that date (reports/RESULT_pretraining_cutoff.md). Mol-1 does
not state a cutoff in its README, so it goes second, as a robustness arm.

THE ARMS, per record:

  mod      the real chemistry, modifications declared via CCD codes
  nomod    the SAME input with the modifications stripped

`nomod` is the control that makes this a cross-model test of the actual finding
rather than a leaderboard entry. Our claim is that Boltz-1 predicts the
phosphorylated and unphosphorylated structures of the same peptide the same way.
Running both arms through a second architecture asks whether that is a property
of Boltz or a property of the whole AF3-style family. Either answer is
publishable and they point to different papers.

MSA. `--use_msa false` is the matched-depth arm, which is the regime our
fine-tune works in, and it also sidesteps the fact that Protenix pulls MSAs from
the public ColabFold MMseqs2 service -- LS6 compute nodes have no outbound
network, so an MSA-enabled arm needs the search run on a login node first.

CHAIN ORDER IS LOAD-BEARING. Entries are emitted MHC, then beta-2-microglobulin,
then peptide, so the output chains come out A / B / C and match the convention
scripts/structio.py scores with (mhc_chain="A", pep_chain="C").

Positions are 1-based, matching Protenix's `ptmPosition`, and are read from the
npz residue names rather than typed here, so there is no transcription step to
get wrong. Verified against the deposits: 7CIR SEP4; 7DYN SEP4+SEP6; 7CIS SEP4+
SEP6 at length 9; 7S79 E7P4; 7S8A SEP4; 7CIQ / 7RZD / 7S8F unmodified.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

STD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
          "THR TRP TYR VAL".split())

# The two families. Kept explicit so the set under test is auditable, and
# ordered so that each family's unmodified member comes first.
ZHAO = ["7CIQ", "7CIR", "7DYN", "7CIS"]     # HLA-B*27:05, RRFSRSPIRR
EPR = ["7RZD", "7S8F", "7S8A", "7S79"]      # HLA-B*07,    EPRSPSHSM
# Expansion families, 2026-12-11. Every record below was verified three ways
# before being listed: the modified residue carries is_standard == False, it
# sits on the PEPTIDE chain (polymer chain of <= 15 residues, not the heavy
# chain), and the record has an entry in data/chain_selection.json. CSO is
# deliberately absent: all 6 of its records carry the modification on the
# heavy chain, which is a different experiment.
#
# Why this exists: every cross-engine claim rested on 5 modified records, and
# the 2-helped-2-hurt split in RESULT_mol1_responds_but_not_correctly.md
# cannot be sharpened by better analysis, only by more records.
SEP18 = ["3bgm", "3bh8", "3bh9", "3bhb", "3fqr", "3fqu", "3fqx", "4nnx",
         "4no2", "4no3", "5ieh", "7cir", "7cis", "7dyn", "7rzj", "7s7f",
         "7s8a", "7s8e"]

# Citrulline. Chemically OPPOSITE to phosphorylation -- citrullination deletes
# a positive charge from arginine where phosphorylation adds negative charge.
# So this tests mechanism rather than only enlarging n: an engine that responds
# to phosphate because it has learned "phosphate near Arg65/Lys66" should
# behave differently here, and predictably so.
CIR5 = ["3b3i", "3b6s", "3dtx", "3ft2", "3hcv"]

# N-formylmethionine, a third chemistry and a neutral one.
FME6 = ["1mhc", "7lfi", "7lfj", "7lfk", "7lfl", "7lfm"]

# Records runnable RIGHT NOW, grouped by which existing ColabFold alignment
# their heavy chain matches exactly. Grouping by alignment rather than by
# chemistry is deliberate: the MSA injection step is per-chain, so this is the
# unit that can actually be wired without generating anything new.
#
# The 29-record expansion needs 6 more heavy-chain alignments (data/msa holds
# only 2 of the 29 as _a.npz; the other 18 "_c" files are the peptide chain
# alone, which is one sequence -- the query -- and carries no information).
# These 9 need nothing.
#
# CF0 = data/assets/msa_colabfold/chain0_len276. Carries the FIRST CITRULLINE
# records this project has ever run (3b6s, 3dtx): citrullination DELETES a
# positive charge from arginine where phosphorylation ADDS negative charge, so
# it tests whether a response is chemistry or phosphate pattern-matching.
CF0 = ["3b6s", "3dtx", "7cir", "7cis", "7dyn"]

# CF1 = data/assets/msa_colabfold/chain1_len275. 7rzj, 7s7f and 7s8e are new
# phosphoserine records; 7s8a is already in the tested set and is retained
# deliberately as a continuity check against the published ratio.
CF1 = ["7rzj", "7s7f", "7s8a", "7s8e"]

FAMILIES = {"zhao": ZHAO, "epr": EPR,
            "sep18": SEP18, "cir5": CIR5, "fme6": FME6,
            "cf0": CF0, "cf1": CF1}


def _s(x) -> str:
    return x.decode() if isinstance(x, bytes) else str(x)


def peptide_residues(rid: str, sel: dict, struct_dir: Path) -> list[str]:
    """The peptide chain's residue names, in order, from the npz."""
    d = np.load(struct_dir / f"{rid.lower()}.npz", allow_pickle=True)
    want = sel["selected_peptide"]
    chains, residues = d["chains"], d["residues"]
    for ci in range(len(chains)):
        if _s(chains["name"][ci]) == want:
            c = chains[ci]
            start, n = int(c["res_idx"]), int(c["res_num"])
            return [_s(residues["name"][k]) for k in range(start, start + n)]
    raise KeyError(f"{rid}: peptide chain {want!r} not in npz")


def build(rid: str, sel_all: dict, struct_dir: Path, *, with_mods: bool) -> dict:
    sel = sel_all[rid.upper()]
    names = peptide_residues(rid, sel, struct_dir)
    mods = [{"ptmType": f"CCD_{nm}", "ptmPosition": i + 1}
            for i, nm in enumerate(names) if nm not in STD]

    pep = sel["peptide_seq"]
    if len(pep) != len(names):
        raise ValueError(f"{rid}: peptide_seq is {len(pep)} but npz has "
                         f"{len(names)} residues")
    # peptide_seq writes modified residues as X. Protenix wants the PARENT
    # standard letter plus a modification entry, so substitute the parent.
    # Parents read from the CCD itself (data/assets/mol1/common/components.cif,
    # _chem_comp.mon_nstd_parent_comp_id) rather than recalled, since picking
    # the wrong parent is precisely the failure this project is about. All are
    # type "L-PEPTIDE LINKING". Verified 2026-12-11: SEP->SER, CIR->ARG,
    # FME->MET.
    parent = {"SEP": "S", "TPO": "T", "PTR": "Y", "E7P": "S", "OSE": "S",
              "CIR": "R",    # citrulline <- arginine; DELETES a positive charge
              "FME": "M"}    # N-formylmethionine <- methionine
    seq = list(pep)
    for i, nm in enumerate(names):
        if nm not in STD:
            if nm not in parent:
                raise ValueError(f"{rid}: no parent residue known for {nm}; "
                                 f"add it rather than guessing")
            seq[i] = parent[nm]
    if "X" in seq:
        raise ValueError(f"{rid}: unresolved X in peptide after substitution")
    pep_seq = "".join(seq)

    b2m = next((c["seq"] for c in sel["chains"] if c["role"] == "B2M"), None)
    if b2m is None:
        raise ValueError(f"{rid}: no B2M chain")

    chains = [
        {"proteinChain": {"sequence": sel["mhc_seq"], "count": 1}},
        {"proteinChain": {"sequence": b2m, "count": 1}},
        {"proteinChain": {"sequence": pep_seq, "count": 1}},
    ]
    if with_mods and mods:
        chains[2]["proteinChain"]["modifications"] = mods

    arm = "mod" if with_mods else "nomod"
    return {
        "name": f"{rid.lower()}_{arm}",
        "sequences": chains,
        # recorded for the audit trail; Protenix ignores unknown top-level keys
        "_provenance": {
            "record": rid.upper(),
            "arm": arm,
            "peptide_deposited": pep,
            "peptide_sent": pep_seq,
            "residue_names": names,
            "modifications_declared": mods if with_mods else [],
            "chain_order": "A=MHC, B=B2M, C=peptide",
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="runs/protenix/inputs")
    ap.add_argument("--structures", default="data/processed/structures")
    ap.add_argument("--selection", default="data/chain_selection.json")
    ap.add_argument("--families", default="zhao,epr")
    a = ap.parse_args()

    sel_all = json.loads(Path(a.selection).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    struct_dir = Path(a.structures)

    wrote, skipped = [], []
    for fam in a.families.split(","):
        fam = fam.strip()
        if fam not in FAMILIES:
            raise SystemExit(f"unknown family {fam!r}; have {list(FAMILIES)}")
        jobs = []
        for rid in FAMILIES[fam]:
            if not (struct_dir / f"{rid.lower()}.npz").exists():
                skipped.append(f"{rid} (no npz)")
                continue
            for with_mods in (True, False):
                try:
                    jobs.append(build(rid, sel_all, struct_dir,
                                      with_mods=with_mods))
                except (ValueError, KeyError) as e:
                    skipped.append(f"{rid} {'mod' if with_mods else 'nomod'}: {e}")
        if not jobs:
            continue
        f = out / f"{fam}.json"
        f.write_text(json.dumps(jobs, indent=2))
        wrote.append((f, jobs))

    for f, jobs in wrote:
        print(f"\n{f}  ({len(jobs)} jobs)")
        print(f"  {'job':<16} {'peptide':<12} modifications")
        for j in jobs:
            pr = j["_provenance"]
            m = ", ".join(f"{d['ptmType'][4:]}@{d['ptmPosition']}"
                          for d in pr["modifications_declared"]) or "-"
            print(f"  {j['name']:<16} {pr['peptide_sent']:<12} {m}")
    if skipped:
        print("\nskipped:")
        for s in skipped:
            print(f"  !! {s}")

    # The whole experiment turns on the mod/nomod pair differing ONLY in the
    # modification list. Check that here rather than trusting it.
    print()
    for f, jobs in wrote:
        by = {}
        for j in jobs:
            by.setdefault(j["_provenance"]["record"], {})[
                j["_provenance"]["arm"]] = j
        for rid, pair in by.items():
            if len(pair) != 2:
                continue
            m, n = pair["mod"], pair["nomod"]
            ms = [c["proteinChain"]["sequence"] for c in m["sequences"]]
            ns = [c["proteinChain"]["sequence"] for c in n["sequences"]]
            same_seq = ms == ns
            m_has = "modifications" in m["sequences"][2]["proteinChain"]
            n_has = "modifications" in n["sequences"][2]["proteinChain"]
            ok = same_seq and not n_has
            tag = "OK" if ok else "!! MISMATCH"
            print(f"  pair check {rid}: sequences identical={same_seq} "
                  f"mod-arm declares={m_has} nomod-arm declares={n_has}  {tag}")
            if not ok:
                return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
