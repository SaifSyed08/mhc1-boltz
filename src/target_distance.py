"""A literal "keep / force these two atoms at a given distance" restraint -- the exact
mechanism Ernest named on the 2026-12-15 call ("I want these 2 atoms or these 2 residues
to be so far from each other... you can pull things"), which
reports/RESULT_phosphate_is_controllable.md already showed moves the phosphate 42% closer
to the crystal on Protenix, but could not test on Boltz-1 because "Boltz-1 v1.0.0 exposes
no user-facing atom-pair distance restraint." This gives it one, through the SAME
guidance_update channel every other potential here uses (analytic gradient, no resampling,
keyed-noise safe -- verified by reading diffusion.py, same as src/afred_repulsion.py).

It reuses Boltz's own FlatBottomPotential + DistancePotential machinery (potentials.py)
rather than reimplementing the energy/gradient math, so the only new code is which atom
pairs and which bounds.

Inert unless BOLTZ_TD_PAIRS is set.

  BOLTZ_TD_PAIRS     "a1:b1,a2:b2,..."   required. GLOBAL atom indices (same convention as
                                         Boltz's own `connected_atom_index`), one pair per
                                         restraint.
  BOLTZ_TD_LOWER     "l1,l2,..."         lower bound in Angstrom, one value or one for every
                                         pair; empty slot ("") = no lower bound for that pair.
  BOLTZ_TD_UPPER     "u1,u2,..."         upper bound, same rule; empty = no upper bound.
                                         At least one of LOWER/UPPER must give a real bound.
  BOLTZ_TD_WEIGHT    float, default 0.3  guidance_weight (ConnectionsPotential uses 0.15;
                                         this is deliberately almost 2x it, since it is the
                                         thing actually under test tonight).
  BOLTZ_TD_INTERVAL  int,   default 1    guidance_interval.
  BOLTZ_TD_K         float, default 1.0  force constant (ConnectionsPotential uses 1.0).
"""
import os

import torch


def config_from_env():
    raw = os.environ.get("BOLTZ_TD_PAIRS", "")
    if not raw:
        return None

    pairs = []
    for tok in raw.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if ":" not in tok:
            raise ValueError(f"BOLTZ_TD_PAIRS entry {tok!r} is not 'atom1:atom2'")
        a, b = tok.split(":")
        a, b = int(a), int(b)
        if a == b:
            raise ValueError(f"BOLTZ_TD_PAIRS entry {tok!r} restrains an atom to itself")
        pairs.append((a, b))
    if not pairs:
        raise ValueError("BOLTZ_TD_PAIRS is set but parsed to zero pairs")

    def _bounds(var):
        raw_b = os.environ.get(var, "")
        if not raw_b:
            return [None] * len(pairs)
        vals = [v.strip() for v in raw_b.split(",")]
        if len(vals) == 1:
            vals = vals * len(pairs)
        if len(vals) != len(pairs):
            raise ValueError(
                f"{var} has {len(vals)} entries for {len(pairs)} BOLTZ_TD_PAIRS"
            )
        return [None if v == "" else float(v) for v in vals]

    lower = _bounds("BOLTZ_TD_LOWER")
    upper = _bounds("BOLTZ_TD_UPPER")
    for i, (lo, hi) in enumerate(zip(lower, upper)):
        if lo is None and hi is None:
            raise ValueError(f"pair {i} ({pairs[i]}) has neither a lower nor an upper bound")
        if lo is not None and hi is not None and lo >= hi:
            raise ValueError(f"pair {i} ({pairs[i]}): lower bound {lo} >= upper bound {hi}")

    weight = float(os.environ.get("BOLTZ_TD_WEIGHT", "0.3"))
    if weight <= 0:
        raise ValueError(f"BOLTZ_TD_WEIGHT must be > 0, got {weight}")
    interval = int(os.environ.get("BOLTZ_TD_INTERVAL", "1"))
    if interval < 1:
        raise ValueError(f"BOLTZ_TD_INTERVAL must be >= 1, got {interval}")
    k = float(os.environ.get("BOLTZ_TD_K", "1.0"))
    if k <= 0:
        raise ValueError(f"BOLTZ_TD_K must be > 0, got {k}")

    return dict(pairs=pairs, lower=lower, upper=upper, weight=weight, interval=interval, k=k)


def build(cfg):
    from boltz.model.potentials.potentials import DistancePotential, FlatBottomPotential

    class TargetDistancePotential(FlatBottomPotential, DistancePotential):
        def compute_args(self, feats, parameters):
            device = None
            for v in feats.values():
                if torch.is_tensor(v):
                    device = v.device
                    break
            idx0 = torch.tensor([p[0] for p in cfg["pairs"]], dtype=torch.long, device=device)
            idx1 = torch.tensor([p[1] for p in cfg["pairs"]], dtype=torch.long, device=device)
            pair_index = torch.stack([idx0, idx1], dim=0)
            n = pair_index.shape[1]
            lower = torch.tensor(
                [l if l is not None else float("-inf") for l in cfg["lower"]],
                dtype=torch.float32, device=device,
            )
            upper = torch.tensor(
                [u if u is not None else float("inf") for u in cfg["upper"]],
                dtype=torch.float32, device=device,
            )
            k = torch.full((n,), cfg["k"], dtype=torch.float32, device=device)
            return pair_index, (k, lower, upper), None

    return TargetDistancePotential(
        parameters={
            "guidance_interval": cfg["interval"],
            "guidance_weight": cfg["weight"],
            "resampling_weight": 0.0,
            "buffer": 0.0,
        }
    )


def self_test():
    """No Boltz import needed -- checks only the env parsing and its guards."""
    import os as _os

    for k in list(_os.environ):
        if k.startswith("BOLTZ_TD_"):
            del _os.environ[k]

    assert config_from_env() is None, "must be inert with no env set"

    _os.environ["BOLTZ_TD_PAIRS"] = "3126:511"
    try:
        config_from_env()
        raise AssertionError("must refuse: no bound given")
    except ValueError as e:
        assert "neither a lower nor an upper" in str(e)

    _os.environ["BOLTZ_TD_LOWER"] = "6.253"
    _os.environ["BOLTZ_TD_UPPER"] = "7.253"
    cfg = config_from_env()
    assert cfg["pairs"] == [(3126, 511)]
    assert cfg["lower"] == [6.253] and cfg["upper"] == [7.253]
    assert cfg["weight"] == 0.3 and cfg["interval"] == 1 and cfg["k"] == 1.0

    _os.environ["BOLTZ_TD_PAIRS"] = "3126:511,100:200"
    _os.environ["BOLTZ_TD_LOWER"] = "1.0,2.0,3.0"  # 3 values for 2 pairs -- must mismatch
    try:
        config_from_env()
        raise AssertionError("must refuse: bound count mismatch")
    except ValueError as e:
        assert "entries for" in str(e)

    _os.environ["BOLTZ_TD_LOWER"] = "6.253,1.0"
    _os.environ["BOLTZ_TD_UPPER"] = "7.253,2.0"
    cfg = config_from_env()
    assert len(cfg["pairs"]) == 2

    _os.environ["BOLTZ_TD_LOWER"] = ""
    _os.environ["BOLTZ_TD_UPPER"] = "2.0,1.0"  # lower(none) upper(2.0) fine; lower(none) upper(1.0) fine
    config_from_env()  # must not raise -- both pairs have an upper bound

    _os.environ["BOLTZ_TD_PAIRS"] = "5:5"
    _os.environ["BOLTZ_TD_LOWER"] = ""
    _os.environ["BOLTZ_TD_UPPER"] = "2.0"
    try:
        config_from_env()
        raise AssertionError("must refuse: atom restrained to itself")
    except ValueError as e:
        assert "itself" in str(e)

    for k in list(_os.environ):
        if k.startswith("BOLTZ_TD_"):
            del _os.environ[k]
    assert config_from_env() is None, "must be inert again after cleanup"

    print("[target_distance self-test] 6/6 PASS")


if __name__ == "__main__":
    self_test()
