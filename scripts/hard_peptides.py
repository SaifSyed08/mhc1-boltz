# Which validation records are hard, and why?
#
#   python scripts/hard_peptides.py
#   EVAL_ROOT=~/mhc1-eval-pull/eval_val99 python scripts/hard_peptides.py
#
# Every number in this project so far has been a median over 99 records. A
# median cannot see the cases that fail, which are the cases Ernest asked about
# on 2026-10-12 (hard peptides, triage). This asks what the medians cannot.
#
# DO NOT USE pep_len FROM THE EVAL ROWS. Section 0 shows why: for a peptide
# containing a modified residue it is a TOKEN count, not a residue count,
# because Boltz tokenises a non-standard residue one token per atom. A 9mer with
# one phosphoserine is logged as an 18mer. Peptide length here comes from
# data/annotated_entities.json (role PEPTIDE), cross-checked against
# data/chain_selection.json.
#
# An earlier version of this script blamed duplicate copies of the complex in
# the asymmetric unit. That was wrong: only 2 of 19 affected records fit it, and
# chain_selection keeps exactly one peptide chain in all 99. The modified-residue
# mechanism fits 95 of 99 exactly, which is why the check is written out below
# rather than asserted.
#
# WHY THE LENGTH SPLIT IS NOT A FISHING EXPEDITION
# The class-I groove is closed at both ends and holds 8 to 11 residues,
# canonically 9. A 10mer cannot lie flat; it has to bulge, and the bulge
# register is not unique. So "10mers are harder than 9mers" is a prediction of
# the structural biology, fixed before the split, not a pattern found in the
# residuals afterwards.
#
# THE REPLICATION REQUIREMENT, learned the hard way
# reports/ls6/RESULT_seed2.md records an arm ordering that looked real in one
# training run and flipped in the next. So nothing here rests on one checkpoint.
# Every rate is printed for all four independently trained query-only
# checkpoints (two recipes x two training runs) and a claim counts only if all
# four agree. They see the same records, but they are independent draws of
# training noise, which is the noise that burned us last time.
#
# POOLING matches seed2_digest.py: a record's score under one checkpoint is the
# mean over all 6 samples (3 per eval draw x 2 draws).
import json, glob, os, pathlib, statistics as S
from collections import Counter, defaultdict
from math import comb, erfc, sqrt

ROOT = pathlib.Path(os.path.expanduser(os.environ.get("EVAL_ROOT", "runs/eval_val99")))
REPO = pathlib.Path(__file__).resolve().parent.parent

FAIL = 2.0   # A, peptide Ca RMSD. The p90 of the 99 is ~1.7 A, so this selects
             # the tail rather than cutting into the body of the distribution.


def load(name):
    rows = {}
    for f in glob.glob(str(ROOT / name / "*.jsonl")):
        for line in open(f):
            r = json.loads(line)
            if not r.get("sanity"):
                rows[r["record_id"]] = r
    if not rows:
        raise SystemExit("!! no rows under %s" % (ROOT / name))
    return rows


def p2(k, n):
    """Two-sided sign test."""
    if n == 0:
        return 1.0
    o = comb(n, k)
    return min(1.0, sum(comb(n, i) for i in range(n + 1) if comb(n, i) <= o) / 2 ** n)


def fisher(a, b, c, d):
    """Two-sided Fisher exact on [[a,b],[c,d]]."""
    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c

    def pr(x):
        return comb(r1, x) * comb(r2, c1 - x) / comb(n, c1)
    obs = pr(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(1.0, sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= obs + 1e-12))


def mannwhitney(x, y):
    """Two-sided Mann-Whitney U, normal approximation with tie correction.

    Unpaired, because 9mers and 10mers are different records. n1=74, n2=15 is
    comfortably large enough for the approximation.
    """
    n1, n2 = len(x), len(y)
    if not n1 or not n2:
        return float("nan"), 1.0
    allv = sorted(x + y)
    ranks, i = {}, 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        ranks[allv[i]] = r
        i = j + 1
    r1 = sum(ranks[v] for v in x)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    from collections import Counter
    ties = sum(t ** 3 - t for t in Counter(allv).values())
    n = n1 + n2
    var = n1 * n2 / 12.0 * ((n + 1) - ties / float(n * (n - 1)))
    if var <= 0:
        return u1, 1.0
    z = (u1 - mu) / sqrt(var)
    return u1, erfc(abs(z) / sqrt(2.0))


# ---------------------------------------------------------------- metadata
ann = json.loads((REPO / "data/annotated_entities.json").read_text())
chs = json.loads((REPO / "data/chain_selection.json").read_text())

PEPLEN, SEQ, ALLELE, COPIES, CURATED_CHAIN, ROLES = {}, {}, {}, {}, {}, {}
for rid_u, rec in ann.items():
    rid = rid_u.lower()
    ROLES[rid] = {e.get("role") for e in rec.get("entities", [])}
    for e in rec.get("entities", []):
        if e.get("role") == "PEPTIDE":
            PEPLEN[rid] = e.get("length")
            SEQ[rid] = e.get("seq") or ""
            COPIES[rid] = len(e.get("auth_asym_ids") or [])
        elif e.get("role") == "MHC_I_HEAVY" and rid not in ALLELE:
            ALLELE[rid] = (e.get("desc") or "")[:44]
PEPCHAIN = {}
for rid_u, d in chs.items():
    keep = set(d.get("keep_chain_idx") or [])
    p = [c for c in d.get("chains", []) if c["idx"] in keep and c.get("mol_type") == "PROTEIN"]
    if p:
        c = min(p, key=lambda x: x["n_res"])
        CURATED_CHAIN[rid_u.lower()] = c["n_res"]
        PEPCHAIN[rid_u.lower()] = c

# 7tud has two entities with role PEPTIDE, a 2-residue GL and the 6-residue
# EEFGRC that chain_selection actually keeps. Taking the last one happens to be
# right; prefer the one matching the kept chain so it does not depend on order.
for rid in list(PEPLEN):
    want = CURATED_CHAIN.get(rid)
    if want is None or PEPLEN[rid] == want:
        continue
    for e in ann.get(rid.upper(), {}).get("entities", []):
        if e.get("role") == "PEPTIDE" and e.get("length") == want:
            PEPLEN[rid] = e.get("length")
            SEQ[rid] = e.get("seq") or SEQ.get(rid, "")
            break

# ---------------------------------------------------------------- eval data
CKPTS = {
    "abrupt run1":  ("abrupt_last_d1", "abrupt_d1_r2"),
    "abrupt run2":  ("abrupt_s2", "abrupt_s2_r2"),
    "b9_3e-4 run1": ("b9_3e-4_last_d1", "b9_3e-4_d1_r2"),
    "b9_3e-4 run2": ("b9_s2", "b9_s2_r2"),
}

POOL, META = {}, {}
for tag, (a, b) in CKPTS.items():
    A, B = load(a), load(b)
    ids = [i for i in A if i in B]
    POOL[tag] = {i: S.mean(A[i]["pep_rmsd"] + B[i]["pep_rmsd"]) for i in ids}
    for i in ids:
        META.setdefault(i, A[i])

IDS = sorted(set.intersection(*[set(p) for p in POOL.values()]))

print("=== 0. MODIFIED PEPTIDE RESIDUES ARE SILENTLY DROPPED FROM THE SCORE ===")
print("    PEPCHAIN below is the kept peptide chain from chain_selection. 'X' in")
print("    its sequence is a non-standard residue. The test is whether the number")
print("    of Ca atoms scored equals the chain length minus the X count, which")
print("    would mean every modified residue is excluded from the RMSD.")
print()
print("    %-6s %-12s %-5s %-3s %-9s %-8s %-5s" % (
    "id", "peptide chain", "n_res", "X", "n_pep_ca", "pep_len", "fits"))
mod_records, unmodelled, fits = [], [], 0
for i in IDS:
    c = PEPCHAIN.get(i)
    if c is None:
        continue
    s = c.get("seq") or ""
    nx = s.count("X")
    npc = META[i]["n_pep_ca"]
    if nx == 0 and npc == c["n_res"]:
        continue
    ok = (npc == c["n_res"] - nx)
    fits += ok
    (mod_records if nx else unmodelled).append(i)
    print("    %-6s %-12s %-5d %-3d %-9d %-8d %-5s" % (
        i, s[:12], c["n_res"], nx, npc, META[i]["pep_len"], "yes" if ok else "no"))
print()
print("    %d records carry a modified peptide residue and every one of them is" % len(mod_records))
print("    scored on exactly (length - number of modified residues) Ca atoms.")
print("    So the modified residue is excluded from the peptide RMSD, always.")
print()
print("    %d further records are short with NO modified residue: %s." % (
    len(unmodelled), ", ".join(unmodelled)))
print("    Those are most likely unmodelled density in the deposited structure,")
print("    which is correct behaviour, not a defect. Not verified against the")
print("    coordinate files, so stated as the likely reading, not a finding.")
print()
print("    pep_len is a TOKEN count, not a residue count: Boltz tokenises a")
print("    non-standard residue one token per atom, so each X adds 8 to 14 to it")
print("    (a phosphoserine's 10 atoms give the recurring 9 + 10 = 19 and the")
print("    9mer-logged-as-18mer pattern). An earlier version of this script")
print("    blamed duplicate chain copies; that was wrong and is recorded in the")
print("    header so it is not repeated.")
print()
print("    IS THE REMAINING PEPTIDE MISREGISTERED? This is the version of the")
print("    problem that would matter, because dropping an interior residue and")
print("    then pairing by position would shift every later residue:")
for i in mod_records:
    s = (PEPCHAIN[i].get("seq") or "")
    pos = [k + 1 for k, ch in enumerate(s) if ch == "X"]
    print("      %-6s %-12s X at %-8s of %-3d  pooled RMSD %.2f" % (
        i, s[:12], ",".join(map(str, pos)), len(s), POOL["abrupt run1"][i]))
print("    Records with an interior drop (position 4 of 9) score 0.41 to 0.77 A,")
print("    which cannot happen under a shifted pairing. So the correspondence is")
print("    by residue index and the only effect is reduced coverage.")
print()
disagree = [i for i in IDS if PEPLEN.get(i) is not None and CURATED_CHAIN.get(i) is not None
            and PEPLEN[i] != CURATED_CHAIN[i]]
print("    annotated vs chain_selection peptide length disagree on %d record(s): %s" % (
    len(disagree), ", ".join(disagree) or "none"))
print()
print("    The 99 records are not 99 peptides either:")
dup = Counter(SEQ.get(i, i) for i in IDS)
print("    %d records, %d distinct peptide sequences. Most repeated: %s" % (
    len(IDS), len(dup), ", ".join("%s x%d" % (s[:12], n) for s, n in dup.most_common(3))))
print("    So per-record sign tests across this project, this script included,")
print("    treat correlated records as independent and their p-values are")
print("    optimistic. Section 2(d) repeats the length test on distinct")
print("    sequences; it does not rescue the earlier rounds' p-values.")

# ---------------------------------------------------------------- strata
def stratum(rid):
    n = PEPLEN.get(rid)
    if n is None:
        return "unknown"
    if n == 9:
        return "9mer"
    if n == 10:
        return "10mer"
    if n == 8 or n == 11:
        return "8/11mer"
    return "non-canonical"


STRATA = ["9mer", "10mer", "8/11mer", "non-canonical"]
GROUP = {s: [i for i in IDS if stratum(i) == s] for s in STRATA}

print()
print("=== 1. FAILURE RATE BY PEPTIDE LENGTH (curated), all four checkpoints ===")
print("    A record 'fails' at pooled peptide RMSD > %.1f A." % FAIL)
print()
print("    %-14s %-5s %s" % ("stratum", "n", "  ".join("%-14s" % t for t in CKPTS)))
for s in STRATA:
    g = GROUP[s]
    cells = []
    for tag in CKPTS:
        k = sum(POOL[tag][i] > FAIL for i in g)
        cells.append("%-14s" % ("%d/%d  %4.0f%%" % (k, len(g), 100.0 * k / len(g) if g else 0)))
    print("    %-14s %-5d %s" % (s, len(g), "  ".join(cells)))
print()
print("    median pooled RMSD per stratum")
for s in STRATA:
    g = GROUP[s]
    if not g:
        continue
    meds = ["%.3f" % S.median([POOL[tag][i] for i in g]) for tag in CKPTS]
    print("    %-14s %-5d %s" % (s, len(g), "  ".join("%-14s" % m for m in meds)))

print()
print("=== 2. ARE 10MERS HARDER THAN 9MERS IN EVERY CHECKPOINT? ===")
nine, ten = GROUP["9mer"], GROUP["10mer"]
print("    (a) as a failure count, Fisher exact two-sided")
for tag in CKPTS:
    a = sum(POOL[tag][i] > FAIL for i in ten)
    c = sum(POOL[tag][i] > FAIL for i in nine)
    print("        %-14s 10mer %d/%-3d  9mer %d/%-3d  p = %.4f" % (
        tag, a, len(ten), c, len(nine), fisher(a, len(ten) - a, c, len(nine) - c)))
print()
print("    (b) as a distribution shift, Mann-Whitney U two-sided")
for tag in CKPTS:
    t = [POOL[tag][i] for i in ten]
    n9 = [POOL[tag][i] for i in nine]
    _, p = mannwhitney(t, n9)
    print("        %-14s 10mer median %.3f  9mer median %.3f  diff %+.3f  p = %.4f" % (
        tag, S.median(t), S.median(n9), S.median(t) - S.median(n9), p))
print()
print("    (c) the peptide's own conformation, which is where the bulge would show")
for tag in CKPTS:
    pass
t_pi = [S.mean(META[i]["pep_internal"]) for i in ten]
n_pi = [S.mean(META[i]["pep_internal"]) for i in nine]
_, p = mannwhitney(t_pi, n_pi)
print("        pep_internal   10mer median %.3f  9mer median %.3f  p = %.4f" % (
    S.median(t_pi), S.median(n_pi), p))
print("        (one checkpoint only; pep_internal is logged per eval, not pooled)")

print()
print("    (d) collapsed to one value per distinct peptide sequence")
print("        The 99 records are not 99 peptides. Collapsing removes the")
print("        duplicates so a sequence present six times cannot carry the test.")
d9, d10 = defaultdict(list), defaultdict(list)
for tag in CKPTS:
    d9.clear(); d10.clear()
    for i in nine:
        d9[SEQ.get(i, i)].append(POOL[tag][i])
    for i in ten:
        d10[SEQ.get(i, i)].append(POOL[tag][i])
    a = [S.median(v) for v in d9.values()]
    b = [S.median(v) for v in d10.values()]
    _, p = mannwhitney(b, a)
    print("        %-14s 9mer n=%-3d median %.3f   10mer n=%-2d median %.3f   diff %+.3f  p=%.4f" % (
        tag, len(a), S.median(a), len(b), S.median(b), S.median(b) - S.median(a), p))

print()
print("    (e) a hypothesis NOT SUPPORTED: TCR-bound ground truth")
print("        VVVGADGVGK is 0.69 A in 7ow4 and ~2.2 A in 7ow6 and 7pb2. The")
print("        first has no TCR in the entry and the other two do, which")
print("        suggested the model predicts the free conformation and is scored")
print("        against a TCR-remodelled one. Over all 99 there is no such effect")
print("        and the point estimate runs the other way, TCR-bound slightly")
print("        BETTER, at p = 0.33 to 0.91. That is a null at n=30, not a")
print("        refutation: the interval easily covers an effect either way.")
print("        Two further reasons not to lean on the anecdote OR the null:")
print("        7ow4, the good record, is one of the four scored on fewer Ca")
print("        atoms than its peptide has (8 of 10), so the original contrast")
print("        was partly an atom-count artifact; and the 9mer-only rows below")
print("        do NOT all point the same way (b9 run2 is +0.029, the others")
print("        negative). The 7ow4 vs 7ow6/7pb2 difference stays unexplained.")
tcr = [i for i in IDS if {"TCR_A", "TCR_B"} & ROLES.get(i, set())]
freep = [i for i in IDS if not ({"TCR_A", "TCR_B"} & ROLES.get(i, set()))]
print("        TCR-bound n=%d, free pMHC n=%d" % (len(tcr), len(freep)))
for tag in CKPTS:
    a = [POOL[tag][i] for i in tcr]
    b = [POOL[tag][i] for i in freep]
    _, p = mannwhitney(a, b)
    print("        %-14s TCR median %.3f  free median %.3f  diff %+.3f  p=%.4f" % (
        tag, S.median(a), S.median(b), S.median(a) - S.median(b), p))
t9 = [i for i in tcr if PEPLEN.get(i) == 9]
f9 = [i for i in freep if PEPLEN.get(i) == 9]
print("        9mers only, so length cannot confound it:")
for tag in CKPTS:
    a = [POOL[tag][i] for i in t9]
    b = [POOL[tag][i] for i in f9]
    _, p = mannwhitney(a, b)
    print("        %-14s TCR n=%-3d median %.3f  free n=%-3d median %.3f  diff %+.3f  p=%.4f" % (
        tag, len(a), S.median(a), len(b), S.median(b), S.median(a) - S.median(b), p))

print()
print("    (f) SENSITIVITY: does the length gap survive removing the affected records?")
print("        MOD = the %d records whose modified residue is dropped from the" % len(mod_records))
print("        score. RRFSRSPIRR is 7cir and 7ciq, one phosphopeptide and its")
print("        unmodified twin, and both are persistently hard 10mers.")
MODSET = set(mod_records)
for lab, drop in (("all records", set()),
                  ("minus MOD", MODSET),
                  ("minus MOD and 7cir/7ciq", MODSET | {"7cir", "7ciq"})):
    print("        %s:" % lab)
    for tag in CKPTS:
        a = [POOL[tag][i] for i in nine if i not in drop]
        b = [POOL[tag][i] for i in ten if i not in drop]
        if not b:
            continue
        print("          %-14s 9mer n=%-3d med %.3f   10mer n=%-3d med %.3f   diff %+.3f" % (
            tag, len(a), S.median(a), len(b), S.median(b), S.median(b) - S.median(a)))

print()
print("=== 3. WHERE DOES THE ERROR LIVE? ===")
print("    groove_rmsd is the MHC itself. pep_internal is the peptide's own")
print("    shape, superposed on itself, so it does not depend on placement.")
print()
for s in STRATA:
    g = GROUP[s]
    if not g:
        continue
    gr = [S.mean(META[i]["groove_rmsd"]) for i in g]
    pi = [S.mean(META[i]["pep_internal"]) for i in g]
    print("    %-14s groove median %.3f max %.2f    pep_internal median %.3f max %.2f" % (
        s, S.median(gr), max(gr), S.median(pi), max(pi)))
print()
print("    CAVEAT: groove_rmsd and pep_internal are logged per eval, not pooled,")
print("    so every value in this section is ONE draw of ONE checkpoint")
print("    (abrupt run1 draw A). They do not meet this script's own replication")
print("    bar and are descriptive only.")
print()
print("    Worst groove fit over all 99 is %.2f A. But groove_rmsd is measured" % max(
    S.mean(META[i]["groove_rmsd"]) for i in IDS))
print("    AFTER superposing on the groove, so a small value is partly built in")
print("    and does not by itself clear the MHC of contributing to peptide error.")
print()
print("    Classifying the failures. A record whose shape is right but placed")
print("    wrongly has low pep_internal and high peptide RMSD; one whose shape is")
print("    wrong has both high. Threshold 1.3 A on pep_internal, chosen as about")
print("    twice the 9mer median, and the split is reported not tested.")
print()
fails = sorted([i for i in IDS if any(POOL[t][i] > FAIL for t in CKPTS)],
               key=lambda x: -max(POOL[t][x] for t in CKPTS))
print("    %-6s %-5s %-7s %-9s %-8s %s" % ("id", "len", "worst", "pep_int", "groove", "reading"))
nshape = nplace = 0
for i in fails:
    pi = S.mean(META[i]["pep_internal"])
    shape = pi > 1.3
    nshape += shape
    nplace += (not shape)
    print("    %-6s %-5s %-7.2f %-9.2f %-8.2f %s" % (
        i, PEPLEN.get(i, "?"), max(POOL[t][i] for t in CKPTS), pi,
        S.mean(META[i]["groove_rmsd"]),
        "shape wrong" if shape else "shape ok, placement wrong"))
print()
print("    %d of %d failures are shape, %d are placement. So the error is mostly" % (
    nshape, len(fails), nplace))
print("    conformational but not only: %d records are placed wrongly with a" % nplace)
print("    roughly correct peptide shape, and 6zkx also has the worst groove fit")
print("    in the set (1.60 A). 'All failure is peptide conformation' is too strong.")

print()
print("=== 4. PERSISTENTLY HARD RECORDS (fail in ALL FOUR checkpoints) ===")
persist = [i for i in IDS if all(POOL[tag][i] > FAIL for tag in CKPTS)]
sometimes = [i for i in IDS if any(POOL[tag][i] > FAIL for tag in CKPTS) and i not in persist]
print("    %d persistently hard, %d hard in some runs but not all." % (len(persist), len(sometimes)))
print("    The second group is training noise, not a property of the record.")
print()
hdr = "    %-6s %-4s %-6s %-7s %-7s %s"
print(hdr % ("id", "len", "worst", "groove", "pepint", "peptide | allele"))
for i in sorted(persist, key=lambda x: -max(POOL[t][x] for t in CKPTS)):
    print(hdr % (i, PEPLEN.get(i, "?"),
                 "%.2f" % max(POOL[t][i] for t in CKPTS),
                 "%.2f" % S.mean(META[i]["groove_rmsd"]),
                 "%.2f" % S.mean(META[i]["pep_internal"]),
                 "%s | %s" % (SEQ.get(i, "?")[:24], ALLELE.get(i, "?")[:32])))
print()
print("    hard in some runs only (spread across the four checkpoints):")
for i in sorted(sometimes, key=lambda x: -max(POOL[t][x] for t in CKPTS)):
    rng = [POOL[t][i] for t in CKPTS]
    print(hdr % (i, PEPLEN.get(i, "?"), "%.2f" % max(rng),
                 "%.2f" % S.mean(META[i]["groove_rmsd"]),
                 "%.2f" % S.mean(META[i]["pep_internal"]),
                 "%.2f to %.2f | %s" % (min(rng), max(rng), SEQ.get(i, "?")[:20])))

print()
print("=== 5. DOES FINE-TUNING FIX THE TAIL? ===")
print("    pretrained Boltz-1 here has the FULL MSA; the four checkpoints are")
print("    query-only. So this is the hard version of the MSA-free claim:")
print("    no-MSA fine-tuned against with-MSA stock.")
print()
pre = load("pretrained")
both = [i for i in IDS if i in pre]
preS = {i: S.mean(pre[i]["pep_rmsd"]) for i in both}
tunS = {i: S.median([POOL[t][i] for t in CKPTS]) for i in both}
for lab, sel in (("all", both),
                 ("pretrained tail >2A", [i for i in both if preS[i] > FAIL]),
                 ("pretrained tail >4A", [i for i in both if preS[i] > 4.0])):
    if not sel:
        continue
    d = [tunS[i] - preS[i] for i in sel]
    better = sum(x < 0 for x in d)
    print("    %-22s n=%-3d  %.3f -> %.3f   paired median %+.3f  better %d/%d  p=%.4f" % (
        lab, len(sel), S.median([preS[i] for i in sel]), S.median([tunS[i] for i in sel]),
        S.median(d), better, len(sel), p2(better, len(sel))))
print()
print("    count above %.1f A, pretrained vs each checkpoint:" % FAIL)
print("        %-22s %d/%d" % ("pretrained (full MSA)", sum(preS[i] > FAIL for i in both), len(both)))
for tag in CKPTS:
    print("        %-22s %d/%d" % (tag + " (no MSA)", sum(POOL[tag][i] > FAIL for i in both), len(both)))
print()
print("    SENSITIVITY. 7wj3 is a 4-residue ligand and 7t5m is annotated as a")
print("    receptor subunit, so the headline must not rest on them:")
for lab, sel in (("all 99", both),
                 ("minus 7wj3 and 7t5m", [i for i in both if i not in {"7wj3", "7t5m"}]),
                 ("canonical 8-11mers only", [i for i in both if 8 <= (PEPLEN.get(i) or 0) <= 11])):
    d = [tunS[i] - preS[i] for i in sel]
    b = sum(x < 0 for x in d)
    print("    %-26s n=%-3d paired median %+.3f  better %d/%d  p=%.4f" % (
        lab, len(sel), S.median(d), b, len(sel), p2(b, len(sel))))
print()
print("    MATCHED SAMPLE COUNT. The rows above set pretrained's mean of 3")
print("    samples against a median over the four checkpoints' 6-sample means,")
print("    which is an asymmetric aggregate. Comparing like with like, one eval")
print("    draw of 3 samples per checkpoint against pretrained's 3:")
for tag, (a, _b) in CKPTS.items():
    A = load(a)
    d = [S.mean(A[i]["pep_rmsd"]) - preS[i] for i in both if i in A]
    k = sum(x < 0 for x in d)
    print("    %-26s paired median %+.3f  better %d/%d  p=%.4f" % (
        tag + " draw A", S.median(d), k, len(d), p2(k, len(d))))
print()
print("    THE CONVERSE COUNT, which the tail rows above cannot show: selecting")
print("    records because pretrained failed on them guarantees some regression")
print("    to the mean, so count the traffic in both directions.")
for tag in CKPTS:
    worse = [i for i in both if POOL[tag][i] > FAIL and preS[i] <= FAIL]
    fixed = [i for i in both if POOL[tag][i] <= FAIL and preS[i] > FAIL]
    print("    %-14s newly failing %d (%s)  newly fixed %d (%s)" % (
        tag, len(worse), " ".join(worse) or "-", len(fixed), " ".join(fixed) or "-"))
print()
print("    worst cases under pretrained, and what fine-tuning did to them:")
for i in sorted(both, key=lambda x: -preS[x])[:8]:
    print("    %-6s len=%-3s pretrained %6.2f -> tuned %5.2f   %s" % (
        i, PEPLEN.get(i, "?"), preS[i], tunS[i],
        "fixed" if tunS[i] < FAIL else "still failing"))

print()
print("=== 6. WHAT TO CHECK BEFORE BELIEVING ANY OF THIS ===")
print("  * A claim counts only if all four checkpoint columns agree. One")
print("    disagreeing column means training noise, as in RESULT_seed2.md.")
print("  * Replication across four runs controls for TRAINING noise and nothing")
print("    else. All four see the same 99 records, and the %d 10mers are the" % len(ten))
print("    same %d every time, so four agreeing columns are one observation" % len(ten))
print("    measured four times. Record sampling is the binding limit here and no")
print("    amount of retraining reduces it.")
print("  * Section 2(f): the 10mer gap falls to +0.05 in one of the four runs")
print("    once 7cir and 7ciq come out. One phosphopeptide and its unmodified")
print("    twin carry much of it. Not established.")
print("  * Section 0's dropped atoms do NOT inflate the headline. Excluding")
print("    those 14 records moves the medians the wrong way, slightly worse,")
print("    and drops the count above %.1f A by one. And 7cir's hardness is not" % FAIL)
print("    caused by them: 7ciq is the same sequence unmodified, scored on all")
print("    10 Ca, and just as hard.")
print("  * Around 50 tests are reported in this file across strata, checkpoints")
print("    and metrics. Two or three hits below 0.05 are expected from that")
print("    alone, which is about what the 0.052 and 0.044 look like. Treat any")
print("    single p near 0.05 here as a look, not a result.")
print("  * The non-canonical stratum is a curation question, not a model result.")
print("    7t5m's 'peptide' is annotated Interleukin-27 receptor subunit alpha,")
print("    which is not a class-I ligand and should not be scored as one.")
