#!/usr/bin/env python3
"""Emit the atom correspondence between the two chemical states of each family.

FOUNDATION FOR DIFFERENTIAL SUPERVISION. Teaching Boltz to reproduce the
experimentally observed difference between two states requires computing
(predicted_B - predicted_A) and comparing it with (truth_B - truth_A). Neither
difference is defined until two things exist:

  1. AN ATOM CORRESPONDENCE. The states do not share an atom list. A deposited
     SEP carries N CA CB OG C O P O1P O2P O3P while SER carries N CA CB OG C O,
     so the phosphate atoms have no partner and the shared atoms sit at different
     indices in the two records. The difference is defined only on atoms present
     in BOTH, matched by (chain, residue position, atom name).

  2. A COMMON FRAME. The two crystals are deposited in different frames, and an
     earlier version of the scoring code compared them without accounting for
     that -- which produced a 48 A "peptide change" for 4no0/4no2 and, worse,
     believable numbers for pairs whose crystals happened to share a frame. This
     script emits the MHC groove atoms needed to construct that frame at training
     time, rather than leaving it to be rediscovered.

INDEX SPACE. Indices are in the order the model sees atoms: the npz atom order
restricted to chains kept by remove_invalid_chains(), i.e. the same remap that
score_phosbench.py uses and that its order_ok() check validated against real
structure dumps on every record. Padding is appended after the real atoms, so
these indices stay valid under pad_to_max_atoms. 4no0 is the case that makes the
remap necessary: 4706 atoms in the npz, 3170 kept, and the chain dropped is a
second 195-residue protein.

CROPPING. The training config sets max_tokens 512 against a maximum of 494 tokens
and max_atoms 3904 against ~3188, so no record is cropped and correspondence
computed here survives to the training step. IF EITHER LIMIT IS LOWERED, THIS
FILE BECOMES WRONG SILENTLY -- the assertion below fails loudly instead.

Output: data/processed/family_pairs.json
"""
from __future__ import annotations

import json
import os
import sys
from collections import defaultdict

import numpy as np

NPZ = "data/processed/structures/%s.npz"
GROOVE = 180
PH = ("SEP", "TPO", "PTR")
MAX_TOKENS_ASSUMED = 512
MAX_ATOMS_ASSUMED = 3904

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEP": "S", "TPO": "T", "PTR": "Y",
}


def name_of(v):
    """Atom names are a CHAR-CODE array (ord(c) - 32, zero-terminated).

    Reading them as strings yields empty sets and has cost this project time
    twice, so the decode lives in one place.
    """
    return "".join(chr(int(c) + 32) for c in v if int(c)).strip()


class Topo:
    """Per-record topology in the model's atom index space."""

    def __init__(self, pid):
        self.pid = pid
        d = np.load(NPZ % pid, allow_pickle=True)
        self.res, self.ch = d["residues"], d["chains"]
        at = d["atoms"]
        self.an = [name_of(v) for v in at["name"]]
        self.rn = [n.decode() if isinstance(n, bytes) else str(n)
                   for n in self.res["name"]]
        mask = np.asarray(d["mask"]).astype(bool)
        self.remap = np.full(len(self.an), -1, dtype=np.int64)
        k = 0
        self.kept = []
        for i, c in enumerate(self.ch):
            if not mask[i]:
                continue
            a0, n = int(c["atom_idx"]), int(c["atom_num"])
            self.remap[a0:a0 + n] = np.arange(k, k + n)
            k += n
            self.kept.append(i)
        self.n_kept = k
        if k > MAX_ATOMS_ASSUMED:
            raise SystemExit(
                f"!! {pid}: {k} atoms exceeds the assumed max_atoms "
                f"{MAX_ATOMS_ASSUMED}; correspondence would be cropped")

    def _chain(self, peptide):
        """The peptide chain, or the MHC heavy chain, among kept chains."""
        cands = []
        for i in self.kept:
            c = self.ch[i]
            if int(c["mol_type"]) != 0:
                continue
            cands.append((int(c["res_num"]), int(c["res_idx"]), i))
        if not cands:
            return None
        cands.sort()
        return cands[0] if peptide else cands[-1]

    def seq(self, peptide):
        got = self._chain(peptide)
        if got is None:
            return None
        rn, ri, _ = got
        return "".join(AA3.get(self.rn[ri + k], "X") for k in range(rn))

    def atom_table(self):
        """{(chain_kept_rank, residue position in chain, atom name): model idx}"""
        out = {}
        for rank, i in enumerate(self.kept):
            c = self.ch[i]
            ri, rnum = int(c["res_idx"]), int(c["res_num"])
            for k in range(rnum):
                r = self.res[ri + k]
                a0, an = int(r["atom_idx"]), int(r["atom_num"])
                for j in range(a0, a0 + an):
                    m = int(self.remap[j])
                    if m >= 0:
                        out[(rank, k, self.an[j])] = m
        return out

    def peptide_span(self):
        got = self._chain(True)
        if got is None:
            return None
        rn, ri, i = got
        return rn, ri, self.kept.index(i)

    def groove_ca(self):
        """{heavy-chain position: model atom index of its CA}, capped at 180."""
        got = self._chain(False)
        if got is None:
            return {}
        rn, ri, i = got
        rank = self.kept.index(i)
        tbl = self.atom_table()
        return {k: tbl[(rank, k, "CA")]
                for k in range(min(rn, GROOVE))
                if (rank, k, "CA") in tbl}

    def phospho_positions(self):
        got = self._chain(True)
        if got is None:
            return []
        rn, ri, _ = got
        return [k for k in range(rn) if self.rn[ri + k] in PH]


def main():
    ids = sys.argv[1:]
    if not ids:
        mp = "data/processed/phosbench21_only.txt"
        if not os.path.exists(mp):
            print(f"usage: build_pair_correspondence.py <ids...>   "
                  f"(or create {mp})")
            return 2
        ids = [l.strip() for l in open(mp) if l.strip()]
    print(__doc__)
    print(f"  {len(ids)} records requested\n")

    topo = {}
    for pid in ids:
        if not os.path.exists(NPZ % pid):
            print(f"  {pid}: no npz, skipped")
            continue
        try:
            topo[pid] = Topo(pid)
        except SystemExit as e:
            print(f"  {e}")
            return 1

    fam = defaultdict(list)
    for pid, t in sorted(topo.items()):
        ps, ms = t.seq(True), t.seq(False)
        if not ps or not ms:
            print(f"  {pid}: no peptide or heavy chain, skipped")
            continue
        fam[(ps, ms[:GROOVE])].append(pid)

    out = {"families": [], "note": (
        "Atom indices are in the model's atom order: npz order restricted to "
        "chains kept by remove_invalid_chains(). Valid only while max_tokens "
        f"={MAX_TOKENS_ASSUMED} and max_atoms={MAX_ATOMS_ASSUMED} crop nothing.")}

    nfam = npair = 0
    for (ps, _), members in sorted(fam.items(), key=lambda x: -len(x[1])):
        if len(members) < 2:
            print(f"  singleton family, unusable for paired supervision: "
                  f"{members[0]} ({ps})")
            continue
        nfam += 1
        print("=" * 72)
        print(f"  FAMILY {ps}   {' '.join(members)}")
        gm = {m: topo[m].groove_ca() for m in members}
        shared_pos = set(gm[members[0]])
        for m in members[1:]:
            shared_pos &= set(gm[m])
        shared_pos = sorted(shared_pos)
        print(f"    {len(shared_pos)} groove CA shared by all members")
        if len(shared_pos) < 120:
            print("    too few for a stable common frame, family skipped")
            continue

        fentry = {
            "peptide": ps,
            "members": members,
            "phospho_positions": {m: topo[m].phospho_positions()
                                  for m in members},
            "groove_frame": {m: [gm[m][p] for p in shared_pos]
                             for m in members},
            "pairs": [],
        }
        tbl = {m: topo[m].atom_table() for m in members}
        for a in range(len(members)):
            for b in range(a + 1, len(members)):
                ma, mb = members[a], members[b]
                pa, pb = topo[ma].peptide_span(), topo[mb].peptide_span()
                keys = sorted(set(tbl[ma]) & set(tbl[mb]))
                pep_keys = [k for k in keys if k[0] == pa[2]]
                ia = [tbl[ma][k] for k in keys]
                ib = [tbl[mb][k] for k in keys]
                pia = [tbl[ma][k] for k in pep_keys]
                pib = [tbl[mb][k] for k in pep_keys]
                only_a = sorted(set(tbl[ma]) - set(tbl[mb]))
                only_b = sorted(set(tbl[mb]) - set(tbl[ma]))
                print(f"    {ma}/{mb}: {len(keys)} shared atoms "
                      f"({len(pep_keys)} in the peptide); "
                      f"{len(only_a)} only in {ma}, {len(only_b)} only in {mb}")
                for tag, lst in ((ma, only_a), (mb, only_b)):
                    if lst:
                        brief = ", ".join(f"{k[2]}@{k[1] + 1}" for k in lst[:8])
                        print(f"      unmatched in {tag}: {brief}"
                              + (" ..." if len(lst) > 8 else ""))
                if len(pep_keys) < 8:
                    print("      too few shared peptide atoms, pair skipped")
                    continue
                fentry["pairs"].append({
                    "a": ma, "b": mb,
                    "shared_a": ia, "shared_b": ib,
                    "peptide_shared_a": pia, "peptide_shared_b": pib,
                })
                npair += 1
        if fentry["pairs"]:
            out["families"].append(fentry)
        print()

    dst = "data/processed/family_pairs.json"
    with open(dst, "w") as f:
        json.dump(out, f, indent=1)
    print("=" * 72)
    print(f"  {nfam} multi-member families, {npair} usable state pairs "
          f"-> {dst}")
    print()
    print("  Leave-one-family-out folds available: "
          f"{len(out['families'])}")
    for fe in out["families"]:
        print(f"    hold out {fe['peptide']:<14s} "
              f"({' '.join(fe['members'])}) -> train on the other "
              f"{len(out['families']) - 1}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
