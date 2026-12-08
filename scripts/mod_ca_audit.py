#!/usr/bin/env python3
"""Does the default peptide metric lose the atoms the phospho question is about?

`pep_rmsd` selects peptide CA atoms through Boltz's frame machinery. Modified
residues (SEP, TPO, PTR, E7P, OSE) are tokenized per atom and contribute NO CA
token (featurizer.py:748/:773), and `atom_center` points at N rather than CA for
SEP -- so the default metric silently drops one CA per modified residue.
`pep_rmsd_all` (src/peptide_rmsd.py) selects CA by atom NAME, which is the only
correct route, and has been logged on five evals without being used.

The 99-record median difference between the two is EXACTLY +0.000 A, which was
once read as "the exclusion is cosmetic". It is not: 86 of 99 records carry no
modified residue, so on 87% of the set the two metrics are identical by
construction. This script prints the difference GROUPED BY how many CA atoms the
default metric drops, which is the only grouping in which the question has an
answer. See reports/RESULT_metric_blind_spot.md.

Run on LS6, from the repo root:
    python3 -I scripts/mod_ca_audit.py [run_tag ...]
"""

import json
import statistics as st
import sys
from collections import defaultdict
from glob import glob

DEFAULT_TAGS = ("pre_mr", "abrupt_mr", "taper_mr", "b9_mr")
# The phosphopeptide family. 7CIS is a 9-mer (RCSB entity RRFSRSPIR), not a
# truncated 10-mer, so it is confounded by length as well as chemistry.
FAMILY = ("7ciq", "7cir", "7cis", "7dyn")


def load(tag):
    """record_id -> row, for rows that actually carry pep_rmsd_all."""
    out = {}
    for fp in sorted(glob(f"runs/eval_val99/{tag}/val_peptide_rank*.jsonl")):
        for line in open(fp):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("sanity") or r.get("pep_rmsd_all") is None:
                continue
            out[r["record_id"]] = r
    return out


def main(tags):
    hdr = "  {:<6} {:>4} {:>8} {:>8} {:>8} {:>9} {:>8}".format(
        "rec", "nCA", "nCA_all", "dropped", "mean", "mean_all", "delta")
    rc = 0
    for tag in tags:
        d = load(tag)
        if not d:
            print(f"{tag} -- no rows carrying pep_rmsd_all")
            continue
        print("=" * 72)
        print(f"{tag}: {len(d)} records carry pep_rmsd_all")
        print(hdr)
        for k in FAMILY:
            if k not in d:
                continue
            r = d[k]
            m, ma = st.fmean(r["pep_rmsd"]), st.fmean(r["pep_rmsd_all"])
            print("  {:<6} {:>4} {:>8} {:>8} {:>8.3f} {:>9.3f} {:>+8.3f}".format(
                k, r["n_pep_ca"], r["n_pep_ca_all"],
                r["n_pep_ca_all"] - r["n_pep_ca"], m, ma, ma - m))

        g = defaultdict(list)
        for r in d.values():
            g[r["n_pep_ca_all"] - r["n_pep_ca"]].append(
                st.fmean(r["pep_rmsd_all"]) - st.fmean(r["pep_rmsd"]))
        print("  -- delta (by-name minus default), grouped by CAs the default drops --")
        for k in sorted(g):
            v = g[k]
            print("     dropped {}: n={:<3} median {:+.3f}  mean {:+.3f}  max {:+.3f}".format(
                k, len(v), st.median(v), st.fmean(v), max(v)))
        allv = [x for v in g.values() for x in v]
        print("     ALL {}: median {:+.3f}  mean {:+.3f}".format(
            len(allv), st.median(allv), st.fmean(allv)))

        # The guard. A zero aggregate licenses nothing if the treated subgroup
        # is small and its own effect is not zero.
        treated = [x for k, v in g.items() if k > 0 for x in v]
        if treated and abs(st.median(allv)) < 0.01 <= abs(st.median(treated)):
            print("     !! the all-record median is ~0 while the {} records with a "
                  "modified\n        residue have median {:+.3f}. Do not report the "
                  "aggregate as 'no effect'.".format(len(treated), st.median(treated)))
            rc = max(rc, 0)   # informational, not a failure
    return rc


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:] or list(DEFAULT_TAGS)))
