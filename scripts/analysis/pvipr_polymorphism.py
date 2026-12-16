#!/usr/bin/env python3
"""Crystal differentials, lattice contacts and state clustering for a set of
MHC-I deposits that share a peptide sequence.

Written for the citrulline families returned by scripts/analysis/ptm_pair_census.py
(RRKWRRWHL, 13 deposits; VLRDDLLEA, 2 deposits), but it takes any CIFs.

Frame convention matches scripts/score_state_contrast.py: superposition is on
heavy-chain CA 1..180 (the groove) ONLY; the peptide is never fitted to itself,
so a reported peptide RMSD is a real differential in a common frame and not a
shape comparison.

Usage:  python -I pvipr_polymorphism.py <cif> [<cif> ...]
Reports, per shared peptide sequence:
  * every pairwise peptide CA RMSD with the groove-fit residual beside it
  * the per-residue deviation profile for the largest and smallest pair
  * which MHC heavy-chain positions, if any, separate the conformational
    clusters -- the check that decides whether the split has a sequence cause
  * peptide residues in contact with a crystallographic symmetry image
"""
import sys, itertools
import numpy as np
import gemmi

AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
MODPAR = {"CIR": "ARG", "MSE": "MET", "SEP": "SER", "TPO": "THR", "PTR": "TYR", "CSO": "CYS"}
C1 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
      "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
      "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
GROOVE_MAX = 180          # matches GROOVE in scripts/score_phosbench.py
MIN_GROOVE = 100          # refuse a pair rather than fit through too few atoms
FIT_MAX = 1.0             # same guard value as score_state_contrast.py
LATTICE_CUTOFF = 4.0      # fixed before looking, as in AUDIT_zhao_crystal_packing_and_conditions.md
SAME_STATE = 0.8          # cluster threshold; the observed gap is 0.56 -> 1.52, so this is not tuned


def load(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    return st


def polymer_chains(st):
    out = []
    for ch in st[0]:
        res = [r for r in ch if r.name in AA3 or r.name in MODPAR]
        if len(res) >= 5:
            out.append((ch.name, res))
    return out


def ca_map(res, lo=None, hi=None):
    d = {}
    for r in res:
        if lo is not None and not (lo <= r.seqid.num <= hi):
            continue
        a = r.find_atom("CA", "*")
        if a is not None:
            d[r.seqid.num] = np.array([a.pos.x, a.pos.y, a.pos.z])
    return d


def kabsch(P, Q):
    """Rotation+translation mapping P onto Q."""
    cp, cq = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - cp).T @ (Q - cq))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, cq - R @ cp


def lattice_contacts(st, pep_chain, cutoff=LATTICE_CUTOFF):
    ns = gemmi.NeighborSearch(st, 5.0, 0).populate()
    cs = gemmi.ContactSearch(cutoff)
    cs.ignore = gemmi.ContactSearch.Ignore.SameChain
    hit = set()
    for h in cs.find_contacts(ns):
        if h.image_idx == 0:            # image 0 is the asymmetric unit itself
            continue
        for cra in (h.partner1, h.partner2):
            if cra.chain.name == pep_chain:
                hit.add((cra.residue.seqid.num, cra.residue.name))
    return sorted(hit)


def read(path):
    pid = path.split("/")[-1].split(".")[0].lower()
    st = load(path)
    chains = polymer_chains(st)
    if not chains:
        raise RuntimeError(f"{pid}: no protein polymer chain")
    heavy = max(chains, key=lambda t: len(t[1]))
    peps = [t for t in chains if 7 <= len(t[1]) <= 16 and t[0] != heavy[0]]
    if not peps:
        raise RuntimeError(f"{pid}: no peptide-length chain beside heavy chain {heavy[0]}")
    pep = min(peps, key=lambda t: len(t[1]))
    return pid, {
        "sg": str(st.spacegroup_hm), "resol": st.resolution,
        "heavy_ch": heavy[0], "pep_ch": pep[0], "n_pep_chains": len(peps),
        "pep_seq": "".join(C1.get(MODPAR.get(r.name, r.name), "X") for r in pep[1]),
        "pep_mods": sorted({r.name for r in pep[1] if r.name in MODPAR}),
        "heavy_ca": ca_map(heavy[1], 1, GROOVE_MAX),
        "heavy_seq": {r.seqid.num: C1.get(MODPAR.get(r.name, r.name), "X") for r in heavy[1]},
        "pep_ca": ca_map(pep[1]),
        "pep_names": {r.seqid.num: r.name for r in pep[1]},
        "lattice": lattice_contacts(st, pep[0]),
        "all_pep_ca": {n: ca_map(r) for n, r in peps},
    }


def differential(ra, rb):
    """Peptide CA RMSD of b expressed in a's groove frame. Returns None on a bad fit."""
    shared = sorted(set(ra["heavy_ca"]) & set(rb["heavy_ca"]))
    if len(shared) < MIN_GROOVE:
        return None, f"only {len(shared)} shared groove CA (< {MIN_GROOVE})", None, None
    P = np.array([rb["heavy_ca"][k] for k in shared])
    Q = np.array([ra["heavy_ca"][k] for k in shared])
    R, t = kabsch(P, Q)
    fit = float(np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1).mean()))
    if fit > FIT_MAX:
        return None, f"groove fit {fit:.3f} > {FIT_MAX}", fit, None
    ps = sorted(set(ra["pep_ca"]) & set(rb["pep_ca"]))
    if len(ps) < 5:
        return None, f"only {len(ps)} shared peptide CA", fit, None
    A = np.array([rb["pep_ca"][k] for k in ps]) @ R.T + t
    B = np.array([ra["pep_ca"][k] for k in ps])
    dev = np.sqrt(((A - B) ** 2).sum(1))
    return float(np.sqrt((dev ** 2).mean())), None, fit, (ps, dev)


def main(paths):
    recs = {}
    for p in paths:
        pid, r = read(p)
        recs[pid] = r

    print("=" * 108)
    print("DEPOSIT INVENTORY   (lattice = peptide residues within %.1f A of a symmetry image)" % LATTICE_CUTOFF)
    print(f"{'pdb':6} {'spacegroup':14} {'resol':>5} {'hv':>3} {'pep':>4} {'ncopy':>5} "
          f"{'mods':8} {'sequence':16} {'lattice':>8}  positions")
    for pid, r in sorted(recs.items()):
        lat = ",".join(str(n) for n, _ in r["lattice"]) or "-"
        print(f"{pid:6} {r['sg'][:14]:14} {r['resol']:5.2f} {r['heavy_ch']:>3} {r['pep_ch']:>4} "
              f"{r['n_pep_chains']:5d} {','.join(r['pep_mods']) or '-':8} {r['pep_seq']:16} "
              f"{len(r['lattice'])}/{len(r['pep_ca']):<6} [{lat}]")

    # multi-copy sanity: if a deposit has >1 peptide copy they had better agree
    print()
    print("ASU COPY CHECK (a split inside one deposit would invalidate the between-deposit split)")
    any_multi = False
    for pid, r in sorted(recs.items()):
        ks = sorted(r["all_pep_ca"])
        for x, y in itertools.combinations(ks, 2):
            any_multi = True
            sh = sorted(set(r["all_pep_ca"][x]) & set(r["all_pep_ca"][y]))
            A = np.array([r["all_pep_ca"][x][k] for k in sh])
            B = np.array([r["all_pep_ca"][y][k] for k in sh])
            R, t = kabsch(A, B)
            print(f"  {pid} copies {x}/{y}: shape RMSD {np.sqrt((((A @ R.T + t) - B) ** 2).sum(1).mean()):.3f} A")
    if not any_multi:
        print("  every deposit has exactly one peptide copy")

    groups = {}
    for pid, r in recs.items():
        groups.setdefault(r["pep_seq"], []).append(pid)

    for s, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if len(members) < 2:
            print(f"\n--- {s}: only {len(members)} deposit, no differential possible")
            continue
        members = sorted(members)
        print()
        print("=" * 108)
        print(f"FAMILY {s}  ({len(members)} deposits).  Superposition: groove CA 1..{GROOVE_MAX} only.")
        print(f"{'A':6} {'B':6} {'modA':5} {'modB':5} {'nGroove':>7} {'fit':>6} {'nPep':>4} {'RMSD':>7}  class")
        vals = {}
        for a, b in itertools.combinations(members, 2):
            rms, why, fit, prof = differential(recs[a], recs[b])
            ma = "CIR" if "CIR" in recs[a]["pep_mods"] else "-"
            mb = "CIR" if "CIR" in recs[b]["pep_mods"] else "-"
            cls = "MOD-vs-UNMOD" if ma != mb else ("MOD-vs-MOD" if ma == "CIR" else "UNMOD-vs-UNMOD")
            if rms is None:
                print(f"{a:6} {b:6} {ma:5} {mb:5}  REFUSED: {why}")
                continue
            ng = len(set(recs[a]['heavy_ca']) & set(recs[b]['heavy_ca']))
            print(f"{a:6} {b:6} {ma:5} {mb:5} {ng:7d} {fit:6.3f} {len(prof[0]):4d} {rms:7.3f}  {cls}")
            vals[(a, b)] = (rms, prof)

        if not vals:
            continue

        # single-link clustering at SAME_STATE; report the gap so the threshold is auditable
        srt = sorted(v[0] for v in vals.values())
        below = [x for x in srt if x < SAME_STATE]
        above = [x for x in srt if x >= SAME_STATE]
        print()
        print(f"  largest 'same state' {max(below) if below else float('nan'):.3f} A | "
              f"smallest 'different state' {min(above) if above else float('nan'):.3f} A  "
              f"(threshold {SAME_STATE}; a narrow gap means the clustering is NOT safe)")
        if not above:
            print("  ONE STATE ONLY: no pair exceeds the threshold. No conformational contrast here.")
            continue

        parent = {m: m for m in members}
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]; x = parent[x]
            return x
        for (a, b), (rms, _) in vals.items():
            if rms < SAME_STATE:
                parent[find(a)] = find(b)
        clusters = {}
        for m in members:
            clusters.setdefault(find(m), []).append(m)
        clusters = sorted(clusters.values(), key=lambda c: -len(c))
        for i, c in enumerate(clusters, 1):
            nmod = sum(1 for m in c if "CIR" in recs[m]["pep_mods"])
            print(f"  state {i}: {sorted(c)}   ({nmod} modified, {len(c) - nmod} unmodified)")
        if len(clusters) < 2:
            continue

        bigpair = max(vals.items(), key=lambda kv: kv[1][0])
        smallpair = min(vals.items(), key=lambda kv: kv[1][0])
        for label, ((a, b), (rms, prof)) in (("LARGEST", bigpair), ("SMALLEST", smallpair)):
            ps, dev = prof
            print()
            print(f"  {label} differential {a} vs {b}  RMSD {rms:.3f} A")
            print("    position : " + " ".join(f"{k:5d}" for k in ps))
            print("    Ca dev A : " + " ".join(f"{x:5.2f}" for x in dev))
            print("    residue  : " + " ".join(f"{recs[a]['pep_names'].get(k,'?')[:5]:>5}" for k in ps))

        # does ANY heavy-chain position separate the clusters?
        print()
        print("  DOES THE MHC SEQUENCE EXPLAIN THE SPLIT?")
        common = set.intersection(*[set(recs[m]["heavy_seq"]) for m in members])
        variable, separating = [], []
        for pos in sorted(common):
            v = {m: recs[m]["heavy_seq"][pos] for m in members}
            if len(set(v.values())) == 1:
                continue
            variable.append(pos)
            sets = [{v[m] for m in c} for c in clusters]
            if all(not (sets[i] & sets[j]) for i in range(len(sets)) for j in range(i + 1, len(sets))):
                separating.append(pos)
            print(f"    pos {pos:4d}: " + "  ".join(f"{m}={v[m]}" for m in members)
                  + ("   <-- SEPARATES" if pos in separating else ""))
        print(f"    variable heavy-chain positions: {len(variable)}; "
              f"positions that separate the states: {len(separating)}")
        if not separating:
            print("    NO heavy-chain position separates the states: the split has no cause in")
            print("    the MHC sequence. Covariates NOT examined here: b2m, ions, ligands,")
            print("    cryoprotectant, pH, soak, temperature.")

    print()
    print("Superposition is on the groove CA only; the peptide is never fitted to itself.")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
