#!/usr/bin/env python3
"""Label each phospho / non-phospho pair responsive, control or marginal from ITS OWN coordinates.

"Paired" in the source table means same protein and site, not "the conformation changed".
This computes whether it did, the way the MHC set was labelled:

  1. map each chain's residues onto UniProt numbering with the SIFTS segments shipped in the
     same archive (pdb_chain_uniprot.csv), keep CA atoms present in BOTH structures;
  2. superpose on the common CAs that are FAR (> FAR A) from the phosphosite, in structure 1
     (so a local rearrangement cannot pull the frame it is measured in);
  3. report the RMS CA displacement within NEAR A of the site (the local response) and the
     RMS of the far set after the fit (the null: crystal form, construct, resolution).

CLASS (heuristic thresholds, stated so they can be argued with, taken from the MHC work where
the crystal-form floor on peptide CA is 0.287-0.870 A):
    local_rms <= 0.9 A and local_rms <= 2 * far_rms + 0.3   -> control   (no rearrangement)
    local_rms >= 2.0 A and local_rms >= 3 * far_rms         -> responsive
    otherwise                                               -> marginal
Pairs with fewer than MIN_NEAR local CAs, a missing site, or any mapping refusal are written
with class `unscorable` and the reason, never dropped silently.

    python3 scripts/ft_label_pairs.py data/processed/ft_pairs_best69.json <cif_dir> <out_csv>

Residue numbering comes from PDBe's per-entry SIFTS mapping (cached next to the structures),
keyed on the mmCIF `label_seq` index: the bundled pdb_chain_uniprot.csv was found to be missing
entries and to carry `None` for segment starts, so it is not used.
"""
import csv
import json
import sys
from pathlib import Path

import gemmi
import numpy as np

FAR, NEAR, MIN_NEAR, MIN_FAR = 12.0, 8.0, 5, 30


def sifts_segments(pdb, cache_dir):
    """[(chain, accession, label_seq_start, label_seq_end, unp_start)] from PDBe, cached."""
    f = Path(cache_dir) / "sifts" / f"{pdb}.json"
    f.parent.mkdir(parents=True, exist_ok=True)
    if not f.exists():
        import urllib.request
        import time
        urllib.request.urlretrieve(f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb}", f)
        time.sleep(0.3)
    d = json.load(open(f))[pdb]["UniProt"]
    out = []
    for acc, v in d.items():
        for m in v["mappings"]:
            out.append((m["chain_id"], acc, m["start"]["residue_number"], m["end"]["residue_number"], m["unp_start"]))
    return out


def ca_by_uniprot(cif, pdb, chain, cache_dir, acc):
    segs = [s for s in sifts_segments(pdb, cache_dir) if s[0] == chain and s[1] == acc]
    if not segs:
        raise ValueError(f"{pdb}: no SIFTS mapping of chain {chain} to {acc}")
    st = gemmi.read_structure(str(cif))
    ch = next((c for c in st[0] if c.name == chain), None)
    if ch is None:
        raise ValueError(f"{pdb}: no chain {chain}")
    out = {}
    for res in ch:
        ls = res.label_seq
        if ls is None:
            continue
        for _c, _a, b, e, u in segs:
            if b is not None and e is not None and b <= ls <= e:
                a = res.find_atom("CA", "*")
                if a is not None:
                    out[u + (ls - b)] = np.array([a.pos.x, a.pos.y, a.pos.z])
                break
    return out


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, pc, qc


def main():
    pairs = json.load(open(sys.argv[1]))
    cif_dir, out = Path(sys.argv[2]), sys.argv[3]
    rows = []
    for p in pairs:
        r = dict(ACC_ID=p["ACC_ID"], pdb1=p["PDBID_1"], chain1=p["CHAINID_1"], pdb2=p["PDBID_2"],
                 chain2=p["CHAINID_2"], residue=p["MODRES_1"], site=p["newpos_1"], seen=p["_cls"],
                 res1=p["Resolution_1"], res2=p["Resolution_2"], n_common="", n_near="", local_rms="",
                 far_rms="", cls="unscorable", reason="")
        try:
            site = int(str(p["newpos_1"]).split(",")[0])
            a = ca_by_uniprot(cif_dir / f"{p['PDBID_1'].lower()}.cif", p["PDBID_1"].lower(), p["CHAINID_1"], cif_dir, p["ACC_ID"])
            b = ca_by_uniprot(cif_dir / f"{p['PDBID_2'].lower()}.cif", p["PDBID_2"].lower(), p["CHAINID_2"], cif_dir, p["ACC_ID"])
            common = sorted(set(a) & set(b))
            if not common:
                raise ValueError("no CA positions in common after UniProt mapping")
            if site not in a:
                raise ValueError("the phosphosite CA is missing in structure 1")
            A = np.array([a[i] for i in common]); B = np.array([b[i] for i in common])
            dist = np.linalg.norm(A - a[site], axis=1)
            far, near = dist > FAR, dist <= NEAR
            r["n_common"], r["n_near"] = len(common), int(near.sum())
            if far.sum() < MIN_FAR or near.sum() < MIN_NEAR:
                raise ValueError(f"too few CAs: far {int(far.sum())}, near {int(near.sum())}")
            R, pc, qc = kabsch(B[far], A[far])           # B onto A, on the far set only
            Bf = (B - pc) @ R.T + qc
            d = np.linalg.norm(Bf - A, axis=1)
            local, farr = float(np.sqrt((d[near] ** 2).mean())), float(np.sqrt((d[far] ** 2).mean()))
            r["local_rms"], r["far_rms"] = round(local, 3), round(farr, 3)
            if local <= 0.9 and local <= 2 * farr + 0.3:
                r["cls"] = "control"
            elif local >= 2.0 and local >= 3 * farr:
                r["cls"] = "responsive"
            else:
                r["cls"] = "marginal"
        except Exception as e:
            r["reason"] = str(e)[:120]
        rows.append(r)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("class x seen:", dict(Counter((r["cls"], r["seen"]) for r in rows)))
    print("unscorable reasons:", dict(Counter(r["reason"][:50] for r in rows if r["cls"] == "unscorable")))


if __name__ == "__main__":
    main()
