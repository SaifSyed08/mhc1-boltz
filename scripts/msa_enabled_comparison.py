"""Final: fine-tune vs pretrained WITH FULL MSA, correct clustering, BOTH estimands.

Clustering: RCSB canonical one-letter peptide sequence, which already collapses
SEP->S, OSE->S, QM8->L and DPN->F. The ONLY genuine modification it leaves as X
is E7P in 7S79, so that one is mapped to its parent S by hand. (The other two X
records are 7WT3, a myristoyl lipid, and 6ZKY, a ligand-like residue -- not
peptides carrying a modification, so they stay distinct.) That takes the count
from 70 to 69 and, because 7S8A is in subset30 and shares EPRSPSHSM, moves 7S79
out of the clean held-out set: 19 removed, 50 records.

BOTH estimands are reported, because reports/ls6/RESULT_triage.md section 2 says
"cluster-bootstrap CIs on the paired median" while printing a clustered median,
and the second audit showed that mismatch is what made the EPR result look
marginal. Here it decides whether "no comparison excludes zero on the clean set"
survives.
"""
import json, glob, random, statistics as st, sys
from pathlib import Path
sys.path.insert(0, "scripts")
from claim_checks import check_comparable, check_row, check_estimand, ClaimError

meta = json.loads(Path("data/rcsb_meta.json").read_text())
csel = json.loads(Path("data/chain_selection.json").read_text())
SUB = set(Path("data/processed/subset30_ids.txt").read_text().split())
# E7P is a phosphoserine-type modification of SER; RCSB has no canonical letter.
HAND = {"7s79": "EPRSPSHSM"}

def canon(rid):
    if rid.lower() in HAND:
        return HAND[rid.lower()]
    e, sel = meta.get(rid.upper()), csel.get(rid.upper())
    pc = next((c for c in sel["chains"] if c["name"] == sel["selected_peptide"]), None)
    eid = str(pc.get("rcsb_entity_id", ""))
    for pe in e.get("polymer_entities", []):
        if str(pe["rcsb_polymer_entity_container_identifiers"]["entity_id"]) == eid:
            return pe["entity_poly"]["pdbx_seq_one_letter_code_can"]
    return None

def rows(tag, metric="pep_rmsd"):
    o = {}
    for f in sorted(glob.glob(f"runs/eval_val99/{tag}/val_peptide_rank*.jsonl")):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                if not r.get("sanity") and r.get(metric) is not None:
                    o[r["record_id"]] = st.fmean(r[metric])
    return o

PRE = rows("pretrained")
pepmap = {r: canon(r) for r in PRE}
print(f"pretrained + FULL 2048-row MSA: {len(PRE)} records, "
      f"median {st.median(PRE.values()):.4f}, mean {st.fmean(PRE.values()):.4f}")
print(f"peptide clusters (canonical, E7P->S): {len(set(pepmap.values()))}")
sub_peps = {pepmap[r] for r in PRE if r in SUB}
heldout = [r for r in PRE if r not in SUB]
clean = [r for r in heldout if pepmap[r] not in sub_peps]
print(f"all 99 = {len(PRE)} rec | held-out = {len(heldout)} rec | "
      f"clean held-out = {len(clean)} rec "
      f"({len(set(heldout)-set(clean))} removed)\n")

def byp(diff, keys):
    d = {}
    for k in keys:
        d.setdefault(pepmap[k], []).append(diff[k])
    return d

def stats(diff, keys, seed=20261208, draws=20000):
    g = byp(diff, keys)
    pk, rng = list(g), random.Random(seed)
    clus = st.median([st.fmean(v) for v in g.values()])
    pool = st.median([diff[k] for k in keys])
    bc, bp = [], []
    for _ in range(draws):
        pick = [g[rng.choice(pk)] for _ in pk]
        bc.append(st.median([st.fmean(v) for v in pick]))
        bp.append(st.median([x for v in pick for x in v]))
    bc.sort(); bp.sort()
    lo = int(0.025 * draws); hi = int(0.975 * draws)
    return clus, (bc[lo], bc[hi]), pool, (bp[lo], bp[hi]), len(pk)

FT = {"abrupt run1": "abrupt_last_d1", "abrupt run1b": "abrupt_d1_r2",
      "abrupt run2": "abrupt_s2", "abrupt run2b": "abrupt_s2_r2",
      "b9 run1": "b9_3e-4_last_d1", "b9 run1b": "b9_3e-4_d1_r2",
      "b9 run2": "b9_s2", "b9 run2b": "b9_s2_r2", "taper": "taper_last_d1"}

tally = {"clustered": [0, 0], "pooled": [0, 0]}
for label, tag in FT.items():
    F = rows(tag)
    shared = sorted(set(PRE) & set(F))
    if len(shared) < 90:
        continue
    diff = {k: F[k] - PRE[k] for k in shared}
    print(f"{label:<13} ({tag})   negative = fine-tune better")
    for nm, keys in (("all 99", shared),
                     ("held-out", [k for k in shared if k not in SUB]),
                     ("clean held-out", [k for k in clean if k in shared])):
        c, cci, p, pci, npep = stats(diff, keys)
        check_row(npep, npep, label=f"{label} {nm}")
        check_estimand("clustered median", "clustered median", label=f"{label} {nm}")
        ec = "EXCL" if cci[1] < 0 else "cont"
        ep = "EXCL" if pci[1] < 0 else "cont"
        if nm == "clean held-out":
            tally["clustered"][0 if ec == "EXCL" else 1] += 1
            tally["pooled"][0 if ep == "EXCL" else 1] += 1
        print(f"   {nm:<15} {len(keys):>3} rec /{npep:>3} pep | "
              f"CLUSTERED {c:+.4f} CI [{cci[0]:+.4f},{cci[1]:+.4f}] {ec} | "
              f"pooled-rec {p:+.4f} CI [{pci[0]:+.4f},{pci[1]:+.4f}] {ep}")
    print()
print(f"CLEAN HELD-OUT TALLY  clustered median estimand: "
      f"{tally['clustered'][0]} exclude 0, {tally['clustered'][1]} contain 0")
print(f"                      pooled-record estimand  : "
      f"{tally['pooled'][0]} exclude 0, {tally['pooled'][1]} contain 0")
