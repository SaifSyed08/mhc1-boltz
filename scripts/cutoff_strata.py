"""Stratify the fine-tuning gain by whether the record predates the SHARED
2021-09-30 pretraining cutoff of Boltz-1, AlphaFold3 and Protenix-base.

"Held-out" in this project has meant "held out from OUR fine-tuning". It does
NOT mean the pretrained model never saw the structure. 70 of 99 validation
records were deposited before 2021-09-30 and are therefore inside the
pretraining window of every model we would benchmark.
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
