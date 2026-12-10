"""Stratify the fine-tuning gain by DEPOSITION date against 2021-09-30.

!! CORRECTED 2026-12-10. READ THIS BEFORE QUOTING ANY NUMBER BELOW. !!

This script splits on `deposit_date` (see `dep()`), and that is NOT the
criterion Boltz-1, AlphaFold3 or Protenix-base use. They filter the PDB by
RELEASE date. Measured over data/processed/validation_ids.txt (n=99):

    deposit_date  <= 2021-09-30 :  70
    initial_release_date <= 2021-09-30 :   0

All 70 "pre-cutoff" records were deposited before the cutoff and released
after it. 7CIQ/7CIR/7CIS were deposited 2020-07-08 and released 2022-03-09;
7S79/7RZD/7S8F/7S8A were released 2022-11-02. By the release-date criterion
**zero** of the 99 validation records are inside any of these models'
training windows, and the phospho records sit in Boltz-1's VALIDATION window
(2021-09-30 to 2023-01-13), which reports/RESULT_basin_collapse.md:231 already
stated correctly and which contradicted this file.

So the following are all WRONG and must not be repeated:
  - "70 of 99 validation records are inside the pretraining window"
  - "only 29 records are genuinely unseen"
  - "7CIQ and 7CIR are in Boltz-1's training set / it has seen the answer"

The split is deliberately NOT changed to release date. The stratification it
produces is a real and reproducible effect -- pretrained degrades on
later-deposited records while the fine-tune is flat -- and re-splitting would
discard that measurement rather than correct it. What has to change is the
INTERPRETATION: this measures a transfer gap across a deposition boundary,
with no training-window claim attached to it. A deposition boundary may still
correlate with something real (subject matter, method, era), but it is not
evidence of memorisation and cannot be described as one.

"Held-out" in this project means "held out from OUR fine-tuning", and nothing
more.
"""
import glob, json, statistics as st, pathlib
REPO = pathlib.Path(".")
CUT = "2021-09-30"
meta = json.loads((REPO/"data/rcsb_meta.json").read_text())
def dep(rid):
    e = meta.get(rid.upper()) or {}
    a = e.get("rcsb_accession_info") or {}
    d = a.get("deposit_date") or a.get("initial_release_date")
    return d[:10] if d else None

def rows(tag, metric="pep_rmsd"):
    o = {}
    for f in sorted(glob.glob(f"runs/eval_val99/{tag}/val_peptide_rank*.jsonl")):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                if not r.get("sanity") and r.get(metric) is not None:
                    o[r["record_id"]] = st.fmean(r[metric])
    return o

for label, ft, pre in (
        ("MATCHED DEPTH  abrupt_mr vs pre_mr", "abrupt_mr", "pre_mr"),
        ("MATCHED DEPTH  conf_abrupt1 vs conf_pre", "conf_abrupt1", "conf_pre"),
        ("MSA-ENABLED    abrupt_last_d1 vs pretrained", "abrupt_last_d1", "pretrained")):
    F, P = rows(ft), rows(pre)
    sh = sorted(set(F) & set(P))
    post = [k for k in sh if (dep(k) or "9") > CUT]
    pren = [k for k in sh if (dep(k) or "9") <= CUT]
    print("=" * 84)
    print(f" {label}   ({len(sh)} records)")
    print("=" * 84)
    print(f" {'stratum':<40} {'n':>3} {'pre':>8} {'ft':>8} {'diff':>9} {'rel':>8}")
    for nm, ks in (("POST-cutoff (genuinely unseen by all)", post),
                   ("PRE-cutoff (in everyone's training)", pren),
                   ("ALL", sh)):
        if not ks: continue
        pm, fm = st.median([P[k] for k in ks]), st.median([F[k] for k in ks])
        nb = sum(1 for k in ks if F[k] < P[k])
        print(f" {nm:<40} {len(ks):>3} {pm:>8.4f} {fm:>8.4f} {fm-pm:>+9.4f} "
              f"{100*(fm-pm)/pm:>7.1f}%   better {nb}/{len(ks)}")
    print()
