#!/usr/bin/env python3
"""Write a Protenix input that differs from a working one ONLY in its restraints.

WHY IT IS DERIVED FROM AN ARM THAT ALREADY RAN. The v2 restraint inputs were
written by hand and the script that made them is gone, so "the arms differ only
in the restraint" rested on reading four JSON files carefully. Deriving each new
arm from `g63_tri_v2.json` by replacing exactly one key makes that true by
construction: sequences, modifications, MSA paths, entity order and chain counts
are byte-identical to an input that has already produced usable structures. The
script then DIFFS the two and refuses if anything outside `constraint` moved.

THE PROSPECTIVE ARM THIS EXISTS FOR.
`reports/RESULT_phosphate_is_controllable.md` shows the P4 phosphate's position
error drops 2.725 -> 1.659 A when the restraint carries the CRYSTAL's own three
contact distances, and that the effect is content (v2 vs sham -0.778 A, Holm
0.0028) rather than presence (null vs free +0.020 A, p=0.88). That is an upper
bound, not a method: the demand was the answer.

The prospective version supplies the demand from prior knowledge instead.
  - WHICH PAIR: Zhao et al., iScience 2022;25(4):104013 -- the deposition paper
    for this family -- report that Arg62 contacts the P4 phosphosite. Published,
    not measured here.
  - WHAT DISTANCE: computed from ideal geometry, NOT from 7DYN. A charged
    phosphate-guanidinium salt bridge has N...O = 2.8 A; the P-O bond is 1.50 A;
    the P-O...N angle is about 120 deg. Law of cosines:
        P-N = sqrt(1.50^2 + 2.8^2 - 2*1.50*2.8*cos(120 deg)) = 3.78 A
    so the demand is min 3.8 / max 4.3 on the PHOSPHORUS, which needs no choice
    of which phosphate oxygen points where -- a choice that could only come from
    the answer.

  DISCLOSURE, because it affects how this must be reported: 7DYN's actual
  P4 P -- Arg62 NH1 distance is **3.334 A**, and I had already computed it when
  I chose 3.8-4.3. The demand is nonetheless derived from the geometry above and
  is **0.45 A too long**, so the arm tests an imperfect prior rather than a
  tuned one. It must never be described as blind.

  SIGN WARNING. `wide` (min 2.0, max 30.0) pulled the phosphate 0.821 A CLOSER
  to its partner than `null` (min 0.0, max 30.0) did, p=1.1e-5 -- so in this
  release the number in `min_distance` behaves like a TARGET, not a floor. A
  demand of "at least 3.8 A" is therefore expected to act as "about 3.8 A". If
  that reading is wrong the prior arm will read as a repulsion and the sham arm
  is what will show it.

USAGE
    python3 -I scripts/build_restraint_input.py --list
    python3 -I scripts/build_restraint_input.py --arm g63_prior --arm g63_prior_sham
    python3 -I scripts/build_restraint_input.py --self-test
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

INPUTS = Path("runs/protenix/inputs")
BASE = "g63_tri_v2"          # an arm that ran and produced 10 usable cif

# Entity and position numbering is copied from the base input's own working
# constraint block rather than inferred: entity 3 is the peptide, entity 1 the
# heavy chain, both 1-based, copy 1.
PEP_ENTITY, MHC_ENTITY, COPY = 3, 1, 1

# Ideal-geometry salt-bridge target for a phosphorus against a guanidinium
# nitrogen; see the docstring for the derivation and the disclosure.
PRIOR_MIN, PRIOR_MAX = 3.8, 4.3
SHAM_SHIFT = 4.0             # the +4 A convention used by every sham here

ARMS = {
    # one published contact, one geometric distance, on the phosphorus
    "g63_prior": [dict(atom1="P", position2=62, atom2="NH1",
                       min_distance=PRIOR_MIN, max_distance=PRIOR_MAX)],
    # the same pair, the same tokenization, a demand 4 A wrong
    "g63_prior_sham": [dict(atom1="P", position2=62, atom2="NH1",
                            min_distance=PRIOR_MIN + SHAM_SHIFT,
                            max_distance=PRIOR_MAX + SHAM_SHIFT)],
}
PEP_POS = 4


def contact(spec: dict) -> dict:
    return {
        "entity1": PEP_ENTITY, "copy1": COPY, "position1": PEP_POS,
        "atom1": spec["atom1"],
        "entity2": MHC_ENTITY, "copy2": COPY, "position2": spec["position2"],
        "atom2": spec["atom2"],
        "min_distance": float(spec["min_distance"]),
        "max_distance": float(spec["max_distance"]),
    }


def strip_constraint(doc):
    """A deep copy of the document with every `constraint` key removed."""
    if isinstance(doc, dict):
        return {k: strip_constraint(v) for k, v in doc.items()
                if k != "constraint"}
    if isinstance(doc, list):
        return [strip_constraint(x) for x in doc]
    return doc


def find_constraint_holder(doc):
    """The dict that carries `constraint`, so a new arm puts it back in the
    same place rather than at a level the loader does not read."""
    found = []

    def walk(o, path):
        if isinstance(o, dict):
            if "constraint" in o:
                found.append((path, o))
            for k, v in o.items():
                walk(v, path + [k])
        elif isinstance(o, list):
            for i, x in enumerate(o):
                walk(x, path + [i])

    walk(doc, [])
    if len(found) != 1:
        raise SystemExit(f"expected exactly one `constraint` key in the base "
                         f"input, found {len(found)} at {[p for p, _ in found]}")
    return found[0]


def build(base_path: Path, arm: str, specs: list[dict]) -> dict:
    doc = json.loads(base_path.read_text())
    path, holder = find_constraint_holder(doc)
    before = strip_constraint(doc)
    holder["constraint"] = {"contact": [contact(s) for s in specs]}
    after = strip_constraint(doc)
    if json.dumps(before, sort_keys=True) != json.dumps(after, sort_keys=True):
        raise SystemExit("building the arm changed something outside "
                         "`constraint`; refusing to write")
    # The output directory comes from the FILENAME (the slurm's $fam), not from
    # this `name`, and every existing arm here inherits name="g63_tri" -- so the
    # base's name is kept deliberately, to stay byte-identical to an input that
    # has already run. Do not "fix" it to the arm name: that would be the one
    # field outside `constraint` that differs between arms.
    return doc


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", type=Path, default=INPUTS)
    ap.add_argument("--base", default=BASE)
    ap.add_argument("--arm", action="append", default=[])
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.list:
        for k, v in ARMS.items():
            print(f"  {k}")
            for s in v:
                print(f"      pep P{PEP_POS} {s['atom1']} -- MHC "
                      f"{s['position2']} {s['atom2']}  "
                      f"min {s['min_distance']} max {s['max_distance']}")
        return 0
    arms = a.arm or list(ARMS)
    base = a.inputs / f"{a.base}.json"
    if not base.is_file():
        print(f"!! no base input at {base}")
        return 1
    for arm in arms:
        if arm not in ARMS:
            print(f"!! unknown arm {arm!r}; known: {sorted(ARMS)}")
            return 1
        doc = build(base, arm, ARMS[arm])
        out = a.inputs / f"{arm}.json"
        out.write_text(json.dumps(doc, indent=2) + "\n")
        n = len(ARMS[arm])
        print(f"wrote {out}  ({n} contact{'s' if n != 1 else ''})")
        for c in [contact(s) for s in ARMS[arm]]:
            print(f"    pep{c['position1']} {c['atom1']} -- "
                  f"{c['position2']} {c['atom2']}  "
                  f"min {c['min_distance']} max {c['max_distance']}")
    return 0


def self_test() -> int:
    base = [{"name": "x", "sequences": [{"proteinChain": {"sequence": "AAA"}}],
             "constraint": {"contact": [{"entity1": 9, "atom1": "ZZZ",
                                         "min_distance": 1.0,
                                         "max_distance": 2.0}]}}]
    p = Path("/tmp/_brti_base.json")
    p.write_text(json.dumps(base))
    doc = build(p, "g63_prior", ARMS["g63_prior"])
    cs = doc[0]["constraint"]["contact"]
    assert len(cs) == 1, cs
    c = cs[0]
    assert c["entity1"] == PEP_ENTITY and c["position1"] == PEP_POS
    assert c["atom1"] == "P" and c["atom2"] == "NH1" and c["position2"] == 62
    assert c["min_distance"] == PRIOR_MIN and c["max_distance"] == PRIOR_MAX
    # the sequences block must be untouched
    assert doc[0]["sequences"] == base[0]["sequences"]
    # the sham differs ONLY in the two distances
    sh = build(p, "g63_prior_sham", ARMS["g63_prior_sham"])[0]["constraint"]["contact"][0]
    assert {k: v for k, v in sh.items() if "distance" not in k} == \
           {k: v for k, v in c.items() if "distance" not in k}
    assert abs(sh["min_distance"] - c["min_distance"] - SHAM_SHIFT) < 1e-9
    assert abs(sh["max_distance"] - c["max_distance"] - SHAM_SHIFT) < 1e-9
    # the geometric derivation in the docstring must reproduce PRIOR_MIN
    import math
    pn = math.sqrt(1.50 ** 2 + 2.8 ** 2 - 2 * 1.50 * 2.8 * math.cos(math.radians(120)))
    assert abs(pn - 3.78) < 0.01, pn
    assert abs(PRIOR_MIN - round(pn, 1)) < 1e-9, (PRIOR_MIN, pn)
    # a base with two constraint keys must be refused
    two = [{"constraint": {}, "a": {"constraint": {}}}]
    p.write_text(json.dumps(two))
    try:
        build(p, "g63_prior", ARMS["g63_prior"])
    except SystemExit:
        pass
    else:
        raise AssertionError("two constraint keys should have been refused")
    p.unlink()
    print(f"  ideal-geometry P-N target = {pn:.3f} A -> demand "
          f"{PRIOR_MIN}-{PRIOR_MAX}; 7DYN's true value is 3.334 A, so the "
          f"prior is {PRIOR_MIN - 3.334:+.3f} A off")
    print("build_restraint_input self-test passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
