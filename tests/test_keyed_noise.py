"""Tests for src/keyed_noise.py -- the five properties the fix rests on.

Run:  python3 -I tests/test_keyed_noise.py

Each test names the bug it would catch, per the standing rule that a self-check
which cannot fail is worse than none. The mutation tests at the bottom break the
implementation on purpose and REQUIRE the corresponding test to fail; a mutant
that survives means the test is vacuous.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

import keyed_noise as kn  # noqa: E402


# ---------------------------------------------------------------------------
# a synthetic peptide: one 9-residue chain, SER at residue 4, plus a receptor
# ---------------------------------------------------------------------------

SER_ATOMS = ["N", "CA", "C", "O", "CB", "OG"]
SEP_EXTRA = ["P", "O1P", "O2P", "O3P"]
BACKBONE = ["N", "CA", "C", "O", "CB"]


def _chars(name: str, width: int = 4) -> list[int]:
    """Atom name as character codes, the repo's convention: ord(c) - 32."""
    s = name.ljust(width)[:width]
    return [ord(ch) - 32 for ch in s]


def build(phos: bool):
    """Return (asym, resi, chars) for a small two-chain complex.

    Chain 0 is a 20-residue receptor, chain 1 a 9-residue peptide whose
    residue 4 is SER or SEP. The SEP form has exactly four more atoms, placed
    in the middle of the atom list -- which is what makes a positional RNG
    stream diverge for every atom after it.
    """
    asym, resi, chars = [], [], []
    for r in range(20):
        for a in BACKBONE:
            asym.append(0)
            resi.append(r)
            chars.append(_chars(a))
    for r in range(9):
        names = list(SER_ATOMS)
        if r == 3:                       # peptide position 4, 0-based
            names = names + (SEP_EXTRA if phos else [])
        for a in names:
            asym.append(1)
            resi.append(r)
            chars.append(_chars(a))
    return (
        np.array(asym, dtype=np.int64),
        np.array(resi, dtype=np.int64),
        np.array(chars, dtype=np.int64),
    )


def keys_for(phos: bool) -> np.ndarray:
    return kn.atom_keys_from_ids(*build(phos))


def labels_for(phos: bool) -> list[tuple[int, int, str]]:
    asym, resi, _ = build(phos)
    out, i = [], 0
    for r in range(20):
        for a in BACKBONE:
            out.append((0, r, a)); i += 1
    for r in range(9):
        names = list(SER_ATOMS) + (SEP_EXTRA if (phos and r == 3) else [])
        for a in names:
            out.append((1, r, a)); i += 1
    assert len(out) == len(asym)
    return out


# ---------------------------------------------------------------------------
# P1 determinism
# ---------------------------------------------------------------------------

def test_p1_deterministic():
    """Catches: any hidden dependence on global state, time, or call order."""
    k = keys_for(True)
    a = kn.keyed_normal(k, seed=20261213, stream=7, multiplicity=4)
    b = kn.keyed_normal(k, seed=20261213, stream=7, multiplicity=4)
    assert np.array_equal(a, b), "same inputs gave different noise"
    c = kn.keyed_normal(k, seed=20261213, stream=8, multiplicity=4)
    assert not np.array_equal(a, c), "different streams gave identical noise"
    d = kn.keyed_normal(k, seed=20261214, stream=7, multiplicity=4)
    assert not np.array_equal(a, d), "different seeds gave identical noise"
    assert not np.array_equal(a[0], a[1]), "two diffusion samples got identical noise"
    print("P1 deterministic                              ok")


# ---------------------------------------------------------------------------
# P2 order invariance
# ---------------------------------------------------------------------------

def test_p2_order_invariant():
    """Catches: keying on atom index. THE failure this module exists to prevent.

    Not vacuous: an implementation that ignores `keys` and returns
    `randn(len(keys))` fails this, and so does one that mixes in `arange`.
    """
    asym, resi, chars = build(True)
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(asym))

    k0 = kn.atom_keys_from_ids(asym, resi, chars)
    k1 = kn.atom_keys_from_ids(asym[perm], resi[perm], chars[perm])
    assert np.array_equal(k0[perm], k1), "keys did not follow the atoms under permutation"

    n0 = kn.keyed_normal(k0, seed=1, stream=2, multiplicity=3)
    n1 = kn.keyed_normal(k1, seed=1, stream=2, multiplicity=3)
    assert np.array_equal(n0[:, perm, :], n1), "noise did not follow the atoms"
    print("P2 order-invariant                            ok")


# ---------------------------------------------------------------------------
# P3 count invariance -- the point of the whole module
# ---------------------------------------------------------------------------

def test_p3_count_invariant():
    """Catches: a positional RNG stream.

    The SEP record has four atoms the SER record does not, inserted in the
    middle. Every atom the two share must receive bit-identical noise. Under
    upstream's `torch.randn(shape)` this test fails for ~40% of the atoms.
    """
    k_sep, k_ser = keys_for(True), keys_for(False)
    l_sep, l_ser = labels_for(True), labels_for(False)
    assert len(l_sep) - len(l_ser) == 4, "fixture is not a 4-atom difference"

    n_sep = kn.keyed_normal(k_sep, seed=99, stream=5, multiplicity=2)
    n_ser = kn.keyed_normal(k_ser, seed=99, stream=5, multiplicity=2)

    idx_sep = {lab: i for i, lab in enumerate(l_sep)}
    shared = [(idx_sep[lab], j) for j, lab in enumerate(l_ser)]
    assert len(shared) == len(l_ser), "every SER atom should exist in the SEP record"

    si = np.array([a for a, _ in shared])
    sj = np.array([b for _, b in shared])
    assert np.array_equal(n_sep[:, si, :], n_ser[:, sj, :]), (
        "shared atoms received different noise across the phospho/unphospho pair"
    )

    # And the four phosphate atoms are NOT silently duplicating a shared atom.
    extra = [i for i, lab in enumerate(l_sep) if lab not in set(l_ser)]
    assert len(extra) == 4
    for i in extra:
        assert not np.any(np.all(np.isclose(n_sep[:, si, :], n_sep[:, i : i + 1, :]), axis=(0, 2))), (
            "a phosphate atom's noise coincides with a shared atom's"
        )
    print("P3 count-invariant (shared atoms matched)     ok")


# ---------------------------------------------------------------------------
# P4 distribution
# ---------------------------------------------------------------------------

def test_p4_standard_normal():
    """Catches: a weak hash, a sign bug, or a uniform that never reaches (0,1).

    Checks the first four moments and a Kolmogorov-Smirnov statistic against
    the normal CDF, plus the absence of correlation between components and
    between consecutive streams.
    """
    k = keys_for(True)
    z = np.concatenate(
        [kn.keyed_normal(k, seed=4242, stream=s, multiplicity=8).ravel() for s in range(120)]
    )
    n = z.size
    assert n > 200_000, f"sample too small to test ({n})"

    mean, sd = z.mean(), z.std(ddof=1)
    assert abs(mean) < 5.0 / np.sqrt(n), f"mean {mean:.5f} off zero"
    assert abs(sd - 1.0) < 5.0 / np.sqrt(2 * n), f"sd {sd:.5f} off one"
    skew = float(((z - mean) ** 3).mean() / sd**3)
    kurt = float(((z - mean) ** 4).mean() / sd**4)
    assert abs(skew) < 0.02, f"skew {skew:.4f}"
    assert abs(kurt - 3.0) < 0.05, f"kurtosis {kurt:.4f}"

    # KS against the normal CDF, via an erf-based Phi (no scipy on this machine).
    import math

    s = np.sort(z[:: max(1, n // 50_000)])
    m = s.size
    phi = 0.5 * (1.0 + np.vectorize(math.erf)(s / np.sqrt(2.0)))
    d = max(np.abs(phi - np.arange(1, m + 1) / m).max(), np.abs(phi - np.arange(0, m) / m).max())
    crit = 1.63 / np.sqrt(m)          # ~1% level
    assert d < crit, f"KS D={d:.5f} exceeds {crit:.5f}: field is not standard normal"

    # Independence across components, samples and streams. The threshold is
    # 4/sqrt(n) -- the sampling s.d. of a correlation under the null is
    # 1/sqrt(n), so a fixed constant here would be an arbitrary bound that
    # either passes trivially or fails on noise. (It failed on noise once:
    # 0.01 against a 3,296-pair noise floor of 0.017.)
    a = kn.keyed_normal(k, seed=7, stream=1, multiplicity=64)
    b = kn.keyed_normal(k, seed=7, stream=2, multiplicity=64)
    pairs = [
        ("component 0 vs 1", a[..., 0].ravel(), a[..., 1].ravel()),
        ("component 0 vs 2", a[..., 0].ravel(), a[..., 2].ravel()),
        ("sample 0 vs 1", a[0].ravel(), a[1].ravel()),
        ("stream 1 vs 2", a.ravel(), b.ravel()),
    ]
    for label, x, y in pairs:
        r = float(np.corrcoef(x, y)[0, 1])
        lim = 4.0 / np.sqrt(x.size)
        assert abs(r) < lim, f"{label}: r={r:.5f} exceeds {lim:.5f} (n={x.size})"
    print(f"P4 standard normal (KS {d:.5f} < {crit:.5f})      ok")


# ---------------------------------------------------------------------------
# P5 collisions
# ---------------------------------------------------------------------------

def test_p5_collision_free():
    """Catches: a key that omits one of the three identity fields.

    Not vacuous: dropping atom name from the key makes every atom in a residue
    collide, and the second half of this test proves the detector fires.
    """
    for phos in (True, False):
        kn.assert_keys_unique(keys_for(phos), context=f"phos={phos}")

    asym, resi, chars = build(True)
    bad = kn.atom_keys_from_ids(asym, resi, np.zeros_like(chars))  # name erased
    try:
        kn.assert_keys_unique(bad, context="name-erased")
    except ValueError:
        print("P5 collision-free (and the detector fires)    ok")
        return
    raise AssertionError("collision detector did not fire on an all-colliding key set")


# ---------------------------------------------------------------------------
# mutation tests: break it on purpose, require the tests to notice
# ---------------------------------------------------------------------------

def _mutants():
    """(name, patch_fn, test_fn, what it breaks)."""

    def positional(keys, seed, stream, multiplicity=1, n_comp=3):
        """Upstream's behaviour: noise keyed on POSITION, not identity."""
        rng = np.random.default_rng((seed * 1_000_003 + stream) & 0xFFFFFFFF)
        return rng.standard_normal((multiplicity, len(keys), n_comp))

    def drop_component(keys, seed, stream, multiplicity=1, n_comp=3):
        """x, y and z share one draw -- noise along the diagonal only."""
        z = kn.keyed_normal(keys, seed, stream, multiplicity, 1)
        return np.repeat(z, n_comp, axis=2)

    def drop_sample(keys, seed, stream, multiplicity=1, n_comp=3):
        """Every diffusion sample gets the same noise."""
        z = kn.keyed_normal(keys, seed, stream, 1, n_comp)
        return np.repeat(z, multiplicity, axis=0)

    return [
        ("noise keyed on position", positional, [test_p2_order_invariant, test_p3_count_invariant]),
        ("components share a draw", drop_component, [test_p4_standard_normal]),
        ("samples share a draw", drop_sample, [test_p1_deterministic]),
    ]


def run_mutation_tests():
    real = kn.keyed_normal
    survivors = []
    for name, mutant, tests in _mutants():
        kn.keyed_normal = mutant
        caught = False
        for t in tests:
            try:
                t()
            except (AssertionError, ValueError, IndexError, KeyError):
                caught = True
                break
            except Exception:
                caught = True
                break
        kn.keyed_normal = real
        status = "caught" if caught else "SURVIVED"
        print(f"  mutant: {name:<28} {status}")
        if not caught:
            survivors.append(name)
    if survivors:
        raise AssertionError(
            "mutants survived, so the tests above license nothing: " + ", ".join(survivors)
        )


if __name__ == "__main__":
    test_p1_deterministic()
    test_p2_order_invariant()
    test_p3_count_invariant()
    test_p4_standard_normal()
    test_p5_collision_free()
    print("\nmutation tests (each must be caught):")
    run_mutation_tests()
    print("\nall properties hold and every mutant was caught")
