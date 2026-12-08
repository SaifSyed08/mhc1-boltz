"""Ceiling check on the leakage strata.

The gain being SMALLER on records similar to training could mean two things:
  (a) the fine-tune's advantage is not memorisation (the good reading), or
  (b) those records are already near the irreducible floor for BOTH models, so
      there is no room to improve and the small difference is a ceiling effect
      that says nothing about leakage.

(b) is the honest alternative and it is cheap to rule in or out: print the
ABSOLUTE error of each model per stratum, not just the difference.
"""
import glob, json, statistics as st, sys
from pathlib import Path
sys.path.insert(0, "scripts")
from leakage_strata import canon_peptide, groove_seq, identity, rows, load_meta, GROOVE_LEN

meta, csel = load_meta()
val = [l.strip() for l in Path("data/processed/validation_ids.txt").read_text().split() if l.strip()]
train = [l.strip() for l in Path("data/processed/train_ids.txt").read_text().split() if l.strip()]
tr_peps = [p for p in (canon_peptide(r, meta, csel) for r in train) if p]
tr_grooves = [g for g in (groove_seq(r, csel) for r in train) if g]
tps, tgs = set(tr_peps), set(tr_grooves)

info = {}
for r in val:
    p, g = canon_peptide(r, meta, csel), groove_seq(r, csel)
    if not p or not g: continue
    info[r.lower()] = {
        "exact": p in tps,
        "mx": max((identity(p, q) for q in tr_peps), default=0.0),
        "gseen": (g in tgs) or any(identity(g, q) >= 0.99 for q in tr_grooves)}

ids = sorted(info)
STRATA = [
    ("peptide exactly in training", lambda v: v["exact"]),
    ("peptide NOT in training",     lambda v: not v["exact"]),
    ("max pep id >= 0.80",          lambda v: v["mx"] >= 0.8),
    ("max pep id < 0.60",           lambda v: v["mx"] < 0.6),
    ("groove seen in training",     lambda v: v["gseen"]),
    ("groove NOT seen",             lambda v: not v["gseen"]),
]
for label, ft_tag, pre_tag in (
        ("MATCHED DEPTH (abrupt_mr vs pre_mr)", "abrupt_mr", "pre_mr"),
        ("MSA-ENABLED (abrupt_last_d1 vs pretrained)", "abrupt_last_d1", "pretrained")):
    F, P = rows(ft_tag), rows(pre_tag)
    shared = sorted(set(F) & set(P) & set(info))
    print("=" * 86)
    print(f" {label}  --  ABSOLUTE error per stratum, {len(shared)} records")
    print("=" * 86)
    print(f" {'stratum':<32} {'n':>3} {'pretrained':>11} {'fine-tune':>11} {'diff':>9} {'% of pre':>9}")
    for name, pred in STRATA:
        ks = [k for k in shared if pred(info[k])]
        if not ks: continue
        pm = st.median([P[k] for k in ks]); fm = st.median([F[k] for k in ks])
        note = "" if len(ks) >= 8 else "  (too few)"
        print(f" {name:<32} {len(ks):>3} {pm:>11.4f} {fm:>11.4f} "
              f"{fm-pm:>+9.4f} {100*(fm-pm)/pm:>8.1f}%{note}")
    print()
