#!/usr/bin/env python3
"""Does the fine-tuning gain concentrate in records the model has already seen?

THE QUESTION. The fine-tune's advantage over pretrained has survived every test
so far, but none of those tests asked WHERE the advantage lives. If it sits
almost entirely on validation records whose peptide or whose MHC groove also
appears in the training set, then it is memorisation showing up as accuracy and
the result does not generalise. If it is flat across strata, it is real learning.

This is the test that can kill the fine-tuning result outright, so it is worth
running before anything goes in a talk rather than after.

TWO AXES, both computed from sequence only, no structures needed:

  max_pep_id     the highest peptide sequence identity between this validation
                 record's peptide and ANY training record's peptide. Identity is
                 positional over the shorter sequence, on CANONICAL one-letter
                 sequences (so SEP counts as S -- a phosphopeptide and its
                 unmodified twin are the same peptide for leakage purposes,
                 which is the whole point).
  groove_seen    whether this record's alpha1/alpha2 (first 180 residues of the
                 heavy chain) appears in training, exactly or at >= 0.99
                 identity. This is an allele-level axis: classical class I
                 grooves are highly similar, so most records will be "seen" and
                 the informative comparison is the handful that are not.

WHY BOTH. Peptide identity and groove identity leak differently. A novel peptide
in a familiar groove tests whether the model learned peptide conformation; a
familiar peptide in a novel groove tests whether it learned placement. The
project's "clean held-out" filter only removes SELECTION leakage (records sharing
a peptide with subset30, the checkpoint-selection set) and says nothing about
TRAINING leakage, which is what this measures.

TWO COMPARISONS, because they have different baselines and the handicap matters
(reports/RESULT_msa_enabled_baseline.md):

  matched depth    fine-tune vs pretrained ALSO denied its MSA. The -0.25 A
                   headline comparison.
  MSA-enabled      fine-tune vs pretrained using its full 2048-row MSA. The
                   0.03-0.08 A comparison, and the one that matters for a claim
                   about beating upstream.

Every stratified difference is a paired per-record median within the stratum,
with the record count printed, because a stratum of three records supports
nothing and the point of this script is to see that rather than hide it.

Run on LS6, from the repo root:
    python3 -I scripts/leakage_strata.py
"""

from __future__ import annotations

import glob
import json
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, "scripts")
from claim_checks import ClaimError, check_comparable  # noqa: E402

GROOVE_LEN = 180
# E7P has no canonical one-letter code in the RCSB entity record; it is a
# phosphoserine-type modification of SER. Every other modified residue in this
# dataset (SEP, OSE, QM8, DPN) is already collapsed by the canonical sequence.
HAND = {"7s79": "EPRSPSHSM"}


def load_meta():
    meta = json.loads(Path("data/rcsb_meta.json").read_text())
    csel = json.loads(Path("data/chain_selection.json").read_text())
    return meta, csel


def canon_peptide(rid, meta, csel):
    if rid.lower() in HAND:
        return HAND[rid.lower()]
    e = meta.get(rid.upper())
    sel = csel.get(rid.upper())
    if e is None or sel is None:
        return None
    pc = next((c for c in sel["chains"]
               if c["name"] == sel["selected_peptide"]), None)
    if pc is None:
        return None
    eid = str(pc.get("rcsb_entity_id", ""))
    for pe in e.get("polymer_entities", []):
        if str(pe["rcsb_polymer_entity_container_identifiers"]["entity_id"]) == eid:
            return pe["entity_poly"]["pdbx_seq_one_letter_code_can"]
    return None


def groove_seq(rid, csel):
    sel = csel.get(rid.upper())
    return sel["mhc_seq"][:GROOVE_LEN] if sel else None


def identity(a: str, b: str) -> float:
    """Positional identity over the shorter sequence. X never matches itself."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0
    return sum(1 for i in range(n) if a[i] == b[i] and a[i] != "X") / n


def rows(tag, metric="pep_rmsd"):
    o = {}
    for f in sorted(glob.glob(f"runs/eval_val99/{tag}/val_peptide_rank*.jsonl")):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                if not r.get("sanity") and r.get(metric) is not None:
                    o[r["record_id"]] = st.fmean(r[metric])
    return o


def report(label, diff, strata, keyname):
    print(f"\n  {label}")
    print(f"    {'stratum':<34} {'n':>3}  {'median diff':>12}  "
          f"{'mean diff':>10}  {'better':>8}")
    for name, keys in strata:
        ks = [k for k in keys if k in diff]
        if not ks:
            continue
        d = [diff[k] for k in ks]
        nb = sum(1 for x in d if x < 0)
        flag = "" if len(ks) >= 8 else "   <- too few to read"
        print(f"    {name:<34} {len(ks):>3}  {st.median(d):>+12.4f}  "
              f"{st.fmean(d):>+10.4f}  {nb:>4}/{len(ks):<3}{flag}")


def main() -> int:
    meta, csel = load_meta()
    val = [l.strip() for l in
           Path("data/processed/validation_ids.txt").read_text().split() if l.strip()]
    train = [l.strip() for l in
             Path("data/processed/train_ids.txt").read_text().split() if l.strip()]

    tr_peps, tr_grooves = [], []
    for r in train:
        p = canon_peptide(r, meta, csel)
        g = groove_seq(r, csel)
        if p:
            tr_peps.append(p)
        if g:
            tr_grooves.append(g)
    tr_pep_set = set(tr_peps)
    tr_groove_set = set(tr_grooves)
    print(f"training: {len(tr_peps)} peptides ({len(tr_pep_set)} distinct), "
          f"{len(tr_groove_set)} distinct grooves")

    info = {}
    for r in val:
        p = canon_peptide(r, meta, csel)
        g = groove_seq(r, csel)
        if not p or not g:
            print(f"  !! skipping {r}: no canonical peptide or groove")
            continue
        exact = p in tr_pep_set
        mx = max((identity(p, q) for q in tr_peps), default=0.0)
        gseen = (g in tr_groove_set) or any(identity(g, q) >= 0.99
                                            for q in tr_grooves)
        info[r.lower()] = {"pep": p, "max_pep_id": mx,
                           "exact_pep_in_train": exact, "groove_seen": gseen}

    n_exact = sum(1 for v in info.values() if v["exact_pep_in_train"])
    n_gseen = sum(1 for v in info.values() if v["groove_seen"])
    print(f"validation: {len(info)} records | peptide EXACTLY in training: "
          f"{n_exact} | groove seen: {n_gseen}")
    ids = sorted(info)
    print("  max peptide identity to training, distribution:")
    for lo, hi, lbl in ((1.0, 1.01, "exactly 1.00"), (0.8, 1.0, "0.80-1.00"),
                        (0.6, 0.8, "0.60-0.80"), (0.4, 0.6, "0.40-0.60"),
                        (0.0, 0.4, "under 0.40")):
        n = sum(1 for k in ids if lo <= info[k]["max_pep_id"] < hi)
        print(f"    {lbl:<14} {n:>3}")

    strata_pep = [
        ("peptide exactly in training", [k for k in ids
                                         if info[k]["exact_pep_in_train"]]),
        ("peptide NOT in training", [k for k in ids
                                     if not info[k]["exact_pep_in_train"]]),
        ("max pep id >= 0.80", [k for k in ids if info[k]["max_pep_id"] >= 0.8]),
        ("max pep id 0.60-0.80", [k for k in ids
                                  if 0.6 <= info[k]["max_pep_id"] < 0.8]),
        ("max pep id < 0.60", [k for k in ids if info[k]["max_pep_id"] < 0.6]),
    ]
    strata_groove = [
        ("groove seen in training", [k for k in ids if info[k]["groove_seen"]]),
        ("groove NOT seen", [k for k in ids if not info[k]["groove_seen"]]),
    ]

    COMPARISONS = [
        ("MATCHED DEPTH  (abrupt_mr - pre_mr)", "abrupt_mr", "pre_mr"),
        ("MATCHED DEPTH  (conf_abrupt1 - conf_pre)", "conf_abrupt1", "conf_pre"),
        ("MSA-ENABLED    (abrupt_last_d1 - pretrained)",
         "abrupt_last_d1", "pretrained"),
        ("MSA-ENABLED    (abrupt_s2 - pretrained)", "abrupt_s2", "pretrained"),
    ]
    for label, ft_tag, pre_tag in COMPARISONS:
        F, P = rows(ft_tag), rows(pre_tag)
        shared = sorted(set(F) & set(P) & set(info))
        if len(shared) < 50:
            print(f"\n  {label}: only {len(shared)} shared records, skipping")
            continue
        try:
            check_comparable({k: P[k] for k in shared}, {k: F[k] for k in shared},
                             left_name=pre_tag, right_name=ft_tag,
                             left_stat="median", right_stat="median")
        except ClaimError as e:
            print(f"\n  !! {label}: {e}")
            continue
        diff = {k: F[k] - P[k] for k in shared}
        print("\n" + "=" * 78)
        print(f" {label}   negative = fine-tune better, {len(shared)} records")
        print("=" * 78)
        report("by PEPTIDE leakage", diff, strata_pep, "pep")
        report("by GROOVE leakage", diff, strata_groove, "groove")
        allk = [k for k in shared]
        print(f"\n    {'ALL':<34} {len(allk):>3}  "
              f"{st.median([diff[k] for k in allk]):>+12.4f}  "
              f"{st.fmean([diff[k] for k in allk]):>+10.4f}")

    print("\n HOW TO READ THIS. If the gain is much larger in 'peptide exactly in"
          "\n training' than in 'peptide NOT in training', the fine-tuning result is"
          "\n memorisation and does not generalise. If the two strata agree within"
          "\n their counts, it survives. Strata under 8 records are marked and should"
          "\n not be read as evidence either way.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
