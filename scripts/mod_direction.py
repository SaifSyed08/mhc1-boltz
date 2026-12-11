"""Does declaring the modification move the peptide TOWARD the crystal?

This is the question protenix_score.py cannot answer. Its chemical-response
block measures the DISTANCE between the mod and nomod predictions and compares
it with sampler noise. A large ratio there says the model noticed the
modification. It says nothing about whether noticing helped, because a distance
is unsigned: moving 1.2 A toward the deposit and moving 1.2 A away from it give
the same ratio and the same verdict line, "RESPONDS to chemistry".

So this script takes the sign. For each record,

    delta = median RMSD(nomod arm) - median RMSD(mod arm)

against the same deposit, in the same 180 alpha1/alpha2 CA frame. Positive
means declaring the modification brought the peptide closer to the crystal;
negative means it pushed it away.

WHAT THE FIRST VERSION GOT WRONG, and why this file is now four times as long
----------------------------------------------------------------------------
The first version printed one row per record-family and a 5-toward/5-away
headline. An independent audit took that apart, and three of its findings are
structural rather than cosmetic. Each is now a block of OUTPUT rather than a
caveat in prose, because a caveat in prose does not survive being quoted.

1. ROWS ARE NOT EXPERIMENTS. 7RZJ, 7S8A and 7S8E have byte-identical inputs --
   same heavy chain, same B2M, same peptide EPRSPSHSM, same CCD_SEP at position
   4, and the same MSA files. Their mod predictions sit 0.09-0.11 A apart, i.e.
   at sampler noise. They are one experiment scored against three crystals.
   Counting them as three records inflated n and, worse, supplied all of the
   ">5x noise" evidence in the table. The INPUT IDENTITY block below groups jobs
   by a hash of their sequences and modifications, and the aggregate collapses
   each group to one observation.

2. THE DEPOSITS DISAGREE WITH EACH OTHER BY THE SIZE OF THE EFFECT. The six
   EPRSPSHSM crystals fall into two conformational classes 0.74-0.89 A apart,
   and class membership is UNCORRELATED with phosphorylation (class A: 7RZD
   unmodified, 7RZJ SEP, 7S79 E7P; class B: 7S8F unmodified, 7S8A SEP, 7S8E
   SEP). Mol-1's mod-vs-nomod move is 1.16 A and lands mod in class A and nomod
   in class B. So the SIGN of delta for those records is set by which PDB entry
   you happen to score against, not by the model. The DEPOSIT SPREAD block
   prints that matrix for every group of records sharing a peptide sequence, so
   a record whose sign the deposits cannot adjudicate is visible as such.

3. A SIGN THAT DOES NOT SURVIVE A SEED IS NOT A SIGN. Recomputing delta per
   seed, 3B6S, 7CIR and 7S7F change sign between seeds. The first version's
   unmodified "yardstick" records were used to claim a ~0.015 A precision bound;
   per seed those same records range over 0.019, 0.025 and 0.107 A. The bound
   was the coincidental agreement of three point estimates. Each row now carries
   its per-seed deltas and a stability verdict, and the aggregate reports the
   count over sign-stable records separately.

4. The dedup across families used to be `setdefault`, which silently preferred
   the alphabetically first family -- cf0 over zhao, cf1 over epr, i.e. the
   match-staged MSA over the directly generated one. 7CIR alone flips the
   headline between 5/5 and 6/4 that way. Both choices are now printed.

WHAT THE DUAL-FAMILY RECORDS ACTUALLY MEASURE. 7S8A, 7CIR, 7CIS and 7DYN were
run in two families. Their MSA files are BYTE-IDENTICAL between families, because
stage_msa_from_match.py copies an alignment only on exact sequence match -- the
staged file IS the generated file. These pairs therefore measure run-to-run
reproducibility of the sampler under identical input in two separate SLURM jobs.
They are not a check on staging provenance; there is no provenance difference to
check. Staging correctness rests on that script's own byte-equality assertion.

CHEMISTRY GROUPING. Phosphorylation (SEP/TPO/PTR) adds a phosphate. E7P is a
phosphonate analogue of phosphoserine and is tracked SEPARATELY, because calling
it SEP -- which the first version did -- hides the result that Mol-1 predicts the
two identically. Citrullination (CIR) substitutes one NH2 for a carbonyl oxygen
on an arginine, deleting a positive charge at near-constant volume.

Usage:
    python3 -I scripts/mod_direction.py --root runs/mol1
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, "scripts")
from structio import kabsch_apply  # noqa: E402
from protenix_score import (acc_vs_deposit, collect, deposit, pred_ca,  # noqa
                            pred_vs_pred)

# Records whose only modification is on the peptide, by chemistry. A record not
# named here is reported as "?" AND counted in a warning, rather than being
# silently dropped from the denominator.
CHEM = {
    "cir": {"3b3i", "3b6s", "3dtx", "3ft2", "3hcv"},
    "sep": {"3bgm", "3bh8", "3bh9", "3bhb", "3fqr", "3fqu", "3fqx", "4nnx",
            "4no2", "4no3", "5ieh", "7cir", "7cis", "7dyn", "7rzj", "7s7f",
            "7s8a", "7s8e"},
    "e7p": {"7s79"},          # phosphonate analogue, NOT phosphoserine
    "fme": {"1mhc", "7lfi", "7lfj", "7lfk", "7lfl", "7lfm"},
}
UNMODIFIED = {"7ciq", "7rzd", "7s8f"}
SEED_RE = re.compile(r"seed_(\d+)")


def chem_of(rid: str) -> str:
    if rid in UNMODIFIED:
        return "none"
    for k, v in CHEM.items():
        if rid in v:
            return k
    return "?"


def input_signature(inputs_dir: Path) -> dict[str, str]:
    """job name -> hash of its sequences and modifications alone.

    Name, arm label and MSA paths are excluded on purpose: two jobs that differ
    only in those are the SAME experiment run twice.
    """
    sig: dict[str, str] = {}
    if not inputs_dir.is_dir():
        return sig
    for f in sorted(inputs_dir.glob("*.json")):
        try:
            jobs = json.loads(f.read_text())
        except Exception:
            continue
        if not isinstance(jobs, list):
            continue
        for job in jobs:
            parts = []
            for s in job.get("sequences", []):
                for kind, body in s.items():
                    parts.append((kind, body.get("sequence"),
                                  json.dumps(body.get("modifications"),
                                             sort_keys=True)))
            h = hashlib.md5(
                json.dumps(sorted(map(str, parts))).encode()).hexdigest()[:12]
            sig[f"{f.stem}/{job.get('name')}"] = h
    return sig


def deposit_spread(recs: list[str], sel_all: dict, struct_dir: Path):
    """Peptide CA RMSD between DEPOSITS of records sharing a peptide sequence.

    If two crystals of the same peptide differ by as much as the model's
    mod-vs-nomod move, they cannot adjudicate the direction of that move.
    """
    loaded = {}
    for r in recs:
        try:
            loaded[r] = deposit(r, sel_all, struct_dir)
        except Exception:
            pass
    groups: dict[tuple, list[str]] = defaultdict(list)
    for r, d in loaded.items():
        if d is None:
            continue
        groups[(len(d["pep_ca"]), str(d.get("pep_seq", "")))].append(r)
    out = []
    for key, members in sorted(groups.items()):
        if len(members) < 2:
            continue
        mat = {}
        for a, b in itertools.combinations(sorted(members), 2):
            da, db = loaded[a], loaded[b]
            ga, gb = np.array(da["groove_ca"]), np.array(db["groove_ca"])
            pa, pb = np.array(da["pep_ca"]), np.array(db["pep_ca"])
            n, m = min(len(ga), len(gb)), min(len(pa), len(pb))
            mv = kabsch_apply(ga[:n], gb[:n], pa[:m])
            mat[(a, b)] = float(np.sqrt(((mv - pb[:m]) ** 2).sum(1).mean()))
        out.append((key, sorted(members), mat))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/mol1")
    ap.add_argument("--structures", default="data/processed/structures")
    ap.add_argument("--selection", default="data/chain_selection.json")
    ap.add_argument("--inputs", default="runs/protenix/inputs",
                    help="where the built job JSONs live, for input hashing")
    a = ap.parse_args()

    sel_all = json.loads(Path(a.selection).read_text())
    struct_dir = Path(a.structures)
    found = collect(Path(a.root))
    if not found:
        print(f"!! no predictions under {a.root}")
        return 1
    sigs = input_signature(Path(a.inputs))
    if not sigs:
        print(f"!! no job JSONs under {a.inputs}: cannot tell which arms share "
              f"an input, so the aggregate below would count one experiment "
              f"several times. Refusing to print it.")
        return 2

    rows = []
    print("Signed effect of declaring the modification, peptide CA RMSD vs "
          "deposit")
    print("delta > 0: the modification moved the peptide TOWARD the crystal.")
    print("sig: hash of the INPUT (sequences + modifications only). Rows "
          "sharing a sig")
    print("     pair are the SAME experiment and count once in the "
          "aggregate.\n")
    print("%-9s %-7s %-5s %8s %8s %8s %8s %7s  %-13s %-22s %s"
          % ("family", "record", "chem", "nomod", "mod", "delta", "noise",
             "|d|/nz", "sig mod/nomod", "per-seed delta", "sign"))
    for fam, jobs in sorted(found.items()):
        loaded: dict[str, list] = {}
        seeds: dict[str, list[str]] = {}
        for name, paths in sorted(jobs.items()):
            try:
                loaded[name] = [pred_ca(p) for p in paths]
                seeds[name] = [(SEED_RE.search(str(p)).group(1)
                                if SEED_RE.search(str(p)) else "?")
                               for p in paths]
            except ValueError as e:
                print(f"  !! {fam}/{name}: {e}")
        for rid in sorted({n.rsplit("_", 1)[0] for n in loaded}):
            mn, nn = f"{rid}_mod", f"{rid}_nomod"
            m, n = loaded.get(mn), loaded.get(nn)
            if not m or not n:
                continue
            try:
                dep = deposit(rid, sel_all, struct_dir)
            except Exception as e:
                print(f"  !! {fam}/{rid}: deposit: {e}")
                continue
            if dep is None:
                print(f"  !! {fam}/{rid}: no deposit")
                continue

            def rmsds(grp):
                out = []
                for pr in grp:
                    try:
                        out.append(acc_vs_deposit(pr, dep)[0])
                    except ValueError:
                        out.append(None)
                return out

            rm, rn = rmsds(m), rmsds(n)
            if not any(v is not None for v in rm) or \
               not any(v is not None for v in rn):
                print(f"  !! {fam}/{rid}: not scorable against the deposit")
                continue
            acc_mod = st.median([v for v in rm if v is not None])
            acc_nomod = st.median([v for v in rn if v is not None])
            delta = acc_nomod - acc_mod

            # Per-seed delta: a sign that does not survive a change of random
            # seed is not a sign, and the 15-structure median hides that.
            per_seed = {}
            for tag, grp, vals in (("mod", mn, rm), ("nomod", nn, rn)):
                by = defaultdict(list)
                for s, v in zip(seeds[grp], vals):
                    if v is not None:
                        by[s].append(v)
                per_seed[tag] = {s: st.median(v) for s, v in by.items()}
            common = sorted(set(per_seed["mod"]) & set(per_seed["nomod"]))
            sd = [per_seed["nomod"][s] - per_seed["mod"][s] for s in common]
            stable = ("yes" if sd and all(x > 0 for x in sd) else
                      "yes" if sd and all(x < 0 for x in sd) else
                      "NO" if sd else "?")

            within = []
            for grp in (m, n):
                for x, y in itertools.combinations(range(len(grp)), 2):
                    try:
                        within.append(pred_vs_pred(grp[x], grp[y]))
                    except ValueError:
                        pass
            noise = st.median(within) if within else float("nan")
            sm = sigs.get(f"{fam}/{mn}", "?")
            sn = sigs.get(f"{fam}/{nn}", "?")
            rows.append(dict(fam=fam, rid=rid, chem=chem_of(rid), delta=delta,
                             noise=noise, sig=(sm, sn), stable=stable,
                             per_seed=sd, mod=acc_mod, nomod=acc_nomod))
            print("%-9s %-7s %-5s %8.3f %8.3f %+8.3f %8.3f %7.1f  %-13s %-22s %s"
                  % (fam, rid, chem_of(rid), acc_nomod, acc_mod, delta, noise,
                     abs(delta) / noise if noise == noise else 0.0,
                     f"{sm[:6]}/{sn[:6]}",
                     " ".join("%+.3f" % x for x in sd), stable))

    mods = [r for r in rows if r["chem"] not in ("none", "?")]
    unk = sorted({r["rid"] for r in rows if r["chem"] == "?"})
    ctrl = [r for r in rows if r["chem"] == "none"]
    if unk:
        print("\n!! %d record(s) have no chemistry label and are EXCLUDED "
              "from the aggregate: %s. Add them to CHEM." % (len(unk),
                                                             ", ".join(unk)))
    if not mods:
        return 0

    # ---- precision, from the controls, per seed rather than per 15-sample ----
    if ctrl:
        print("\nPRECISION, from the unmodified controls (mod and nomod "
              "declare the same")
        print("sequences and point at byte-identical MSA files, so delta is "
              "pipeline noise):")
        for r in sorted(ctrl, key=lambda r: r["rid"]):
            rng = (max(r["per_seed"]) - min(r["per_seed"])) if r["per_seed"] \
                else float("nan")
            print("  %-6s 15-sample %+0.3f   per-seed %s   range %.3f"
                  % (r["rid"], r["delta"],
                     " ".join("%+.3f" % x for x in r["per_seed"]), rng))
        rngs = [max(r["per_seed"]) - min(r["per_seed"]) for r in ctrl
                if r["per_seed"]]
        if rngs:
            print("  -> precision is RECORD-DEPENDENT: seed-to-seed range "
                  "%.3f-%.3f A." % (min(rngs), max(rngs)))
            print("     A delta below ~%.2f A is not resolved. Quoting a "
                  "single bound was wrong." % max(rngs))

    # ---- independent experiments, by input signature -----------------------
    bysig: dict[tuple, list[dict]] = defaultdict(list)
    for r in mods:
        bysig[r["sig"]].append(r)
    print("\nINPUT IDENTITY: %d modified rows -> %d distinct experiments."
          % (len(mods), len(bysig)))
    for sig, grp in sorted(bysig.items(), key=lambda kv: -len(kv[1])):
        if len(grp) > 1:
            print("  %s/%s  n=%d  %s"
                  % (sig[0][:6], sig[1][:6], len(grp),
                     " ".join("%s/%s(%+.3f)" % (r["fam"], r["rid"], r["delta"])
                              for r in grp)))
            print("      ^ one input, several deposits: the SIGN here is a "
                  "property of which")
            print("        crystal was chosen, not of the model.")

    # ---- deposit spread, for records sharing a peptide ----------------------
    allrec = sorted({r["rid"] for r in rows})
    spread = deposit_spread(allrec, sel_all, struct_dir)
    if spread:
        print("\nDEPOSIT SPREAD: peptide CA RMSD between CRYSTALS of records "
              "sharing a")
        print("peptide. Where this is as large as the model's move, the "
              "deposits cannot")
        print("adjudicate the direction of that move.")
        for key, members, mat in spread:
            print("  peptide length %d, %d records: %s"
                  % (key[0], len(members), " ".join(members)))
            for (x, y), v in sorted(mat.items(), key=lambda kv: -kv[1]):
                print("    %-5s vs %-5s %6.3f  (%s / %s)"
                      % (x, y, v, chem_of(x), chem_of(y)))

    # ---- the tally, every defensible way -----------------------------------
    def tally(label, deltas):
        if not deltas:
            return
        b = sum(1 for d in deltas if d > 0)
        w = sum(1 for d in deltas if d < 0)
        print("  %-38s n=%-3d toward=%-3d away=%-3d median %+0.3f"
              % (label, len(deltas), b, w, st.median(deltas)))

    print("\nTALLY, under every defensible counting rule. If these disagree, "
          "the")
    print("headline is an artefact of the rule and not a result.")
    byrid: dict[str, list[dict]] = defaultdict(list)
    for r in mods:
        byrid[r["rid"]].append(r)
    first = [sorted(v, key=lambda r: r["fam"])[0]["delta"]
             for v in byrid.values()]
    last = [sorted(v, key=lambda r: r["fam"])[-1]["delta"]
            for v in byrid.values()]
    avg = [st.mean([r["delta"] for r in v]) for v in byrid.values()]
    tally("one row per record, first family", first)
    tally("one row per record, last family", last)
    tally("one row per record, families averaged", avg)
    collapsed = [st.mean([r["delta"] for r in grp])
                 for grp in bysig.values()]
    tally("one row per distinct INPUT", collapsed)
    stable_d = [r["delta"] for r in mods if r["stable"] == "yes"]
    tally("sign-stable rows only", stable_d)
    stable_sig = [st.mean([r["delta"] for r in grp])
                  for grp in bysig.values()
                  if all(r["stable"] == "yes" for r in grp)]
    tally("distinct INPUT and sign-stable", stable_sig)

    print("\nBY CHEMISTRY, one row per distinct input:")
    bychem: dict[str, list[float]] = defaultdict(list)
    for grp in bysig.values():
        bychem[grp[0]["chem"]].append(st.mean([r["delta"] for r in grp]))
    for chem in sorted(bychem):
        sub = bychem[chem]
        print("  %-4s n=%d  median %+.3f A  mean |delta| %.3f A"
              % (chem, len(sub), st.median(sub),
                 sum(abs(d) for d in sub) / len(sub)))

    print("\nHOW TO READ THIS. A sign test on n of this size can only detect a "
          "near-total")
    print("directional preference: a perfect split needs n>=6 to clear p=0.05, "
          "and at")
    print("n=10 a 5/5 split gives p=1.0 with a 95% CI on p(toward) of about "
          "[0.24, 0.76].")
    print("So the honest statement is 'no directional preference is detectable "
          "at this n',")
    print("NOT 'the movement has no preferred direction'. Read the INPUT "
          "IDENTITY and")
    print("DEPOSIT SPREAD blocks before quoting any tally line.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
