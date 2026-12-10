#!/usr/bin/env python3
"""What distinguishes the records that GAIN from more sampling?

reports/RESULT_bestofn.md found the sampling-vs-scoring answer is
record-dependent: 8 of 99 pretrained records gain over 1 A going from K=3 to
K=100 (7wj3 gains 9.46 A) while the phosphopeptides gain almost nothing. If
that split can be predicted in ADVANCE, a rescorer can be pointed at the
records it would actually help, which is the usable form of Ernest's DeepRank
question.

Everything here is already on disk. No inference.

Candidate predictors, and why each might work:
  k1        -- best-of-1 RMSD. A record that is already at 0.3 A has no room
               to gain, so some of the correlation is pure headroom and has to
               be separated from anything interesting.
  spread    -- within-record spread of the 100 samples. This is the honest
               predictor: a wide distribution is one where sampling explores,
               and exploring is what a reranker exploits. Needs no deposit.
  pep_len   -- longer peptides bulge and have more conformational freedom.
  resolution, B-factors -- a poorly determined target may just be noisy.
"""
from __future__ import annotations
import json, pathlib, statistics as st, sys

SCRATCH = sys.argv[1] if len(sys.argv) > 1 else "bon.json"
REPO = pathlib.Path(__file__).resolve().parent.parent


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for t in range(i, j + 1):
                r[order[t]] = avg
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    n = len(xs)
    mx, my = st.fmean(rx), st.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = sum((a - mx) ** 2 for a in rx) ** 0.5
    dy = sum((b - my) ** 2 for b in ry) ** 0.5
    return num / (dx * dy) if dx and dy else 0.0


def main() -> int:
    d = json.load(open(SCRATCH))
    meta = json.loads((REPO / "data/rcsb_meta.json").read_text())

    for arm in ("bon_pre", "bon_abrupt1"):
        if arm not in d:
            continue
        per = d[arm]["per_record"]
        recs = sorted(per)
        gain, k1, k100, plen, reso = [], [], [], [], []
        for r in recs:
            c = per[r]
            a, b = float(c["3"]), float(c["100"])
            gain.append(a - b)
            k1.append(float(c["1"]))
            k100.append(b)
            e = meta.get(r.upper()) or {}
            seqs = [((pe.get("entity_poly") or {}).get(
                "pdbx_seq_one_letter_code_can") or "")
                for pe in (e.get("polymer_entities") or [])]
            seqs = [s for s in seqs if 5 <= len(s) <= 30]
            plen.append(len(min(seqs, key=len)) if seqs else 0)
            rr = ((e.get("rcsb_entry_info") or {}).get(
                "resolution_combined") or [None])[0]
            reso.append(float(rr) if rr else 0.0)

        print("=" * 72)
        print(f" {arm}: what predicts the gain from K=3 to K=100?  n={len(recs)}")
        print("=" * 72)
        for name, v in (("best-of-1 RMSD (headroom)", k1),
                        ("peptide length", plen),
                        ("resolution", reso)):
            ok = [(x, g) for x, g in zip(v, gain) if x]
            if len(ok) > 5:
                print(f"  Spearman(gain, {name:<26}) = "
                      f"{spearman([x for x, _ in ok], [g for _, g in ok]):+.3f}"
                      f"   n={len(ok)}")

        order = sorted(range(len(recs)), key=lambda i: -gain[i])
        print(f"\n  {'record':<8}{'gain':>7}{'K=1':>7}{'K=100':>7}{'pep':>5}{'res':>6}")
        for i in order[:10]:
            print(f"  {recs[i]:<8}{gain[i]:>7.2f}{k1[i]:>7.2f}{k100[i]:>7.2f}"
                  f"{plen[i]:>5}{reso[i]:>6.2f}")
        print(f"  {'...':<8}")
        for i in order[-5:]:
            print(f"  {recs[i]:<8}{gain[i]:>7.2f}{k1[i]:>7.2f}{k100[i]:>7.2f}"
                  f"{plen[i]:>5}{reso[i]:>6.2f}")

        # The headroom question, stated as a rate rather than an absolute gain.
        print("\n  gain as a FRACTION of best-of-1, which removes headroom:")
        frac = [g / x for g, x in zip(gain, k1) if x > 0]
        fr = [(recs[i], gain[i] / k1[i]) for i in range(len(recs)) if k1[i] > 0]
        fr.sort(key=lambda t: -t[1])
        print(f"    median {st.median(frac):.3f}   "
              f"top: " + ", ".join(f"{r} {f:.2f}" for r, f in fr[:5]))
        print(f"    Spearman(fractional gain, best-of-1) = "
              f"{spearman([k1[i] for i in range(len(recs)) if k1[i] > 0], [f for _, f in sorted(fr, key=lambda t: recs.index(t[0]))]):+.3f}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
