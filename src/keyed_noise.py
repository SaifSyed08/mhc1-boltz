"""Atom-identity-keyed diffusion noise.

WHY THIS EXISTS
---------------
Every state-contrast experiment in this project wants to ask: with the noise
held fixed, what does phosphorylation alone do to the sampled structure?
That question has been unanswerable, and the reason is recorded in
`reports/RETRACTION_selection_not_ruled_out.md` section 4:

    "Same seed is not matched noise when phosphorylation changes the atom
    count. The phospho peptide carries four extra atoms (P, O1P, O2P, O3P), so
    an identically seeded run consumes the RNG stream differently and the
    shared atoms do not receive the same noise."

Upstream draws noise as `torch.randn(shape)`, i.e. as a function of *position
in a stream*. Insert or delete one atom and every atom after it gets different
noise. So a paired phospho/unphospho run differs in two things at once -- the
chemistry and the entire noise field -- and the chemistry term is unrecoverable
underneath a per-record median run-to-run spread of 0.171 A.

This module makes the noise a pure function of **atom identity** instead:

    noise[sample, atom, component] = f(seed, stream, sample, atom_key, component)

where `atom_key` is a hash of (chain, residue index, atom name). Two runs that
share a seed then receive **bit-identical noise on every atom they share**,
whatever else differs -- atom count, atom order, residue identity at the
modified site, cropping. The four phosphate atoms get their own noise, drawn
from the same field, and nothing else moves.

With this plus keyed random augmentation, the *only* difference between a
phospho trajectory and its unphosphorylated counterfactual is the model's own
response to the chemistry. That is the controlled experiment.

PROPERTIES, each of which is asserted in tests/test_keyed_noise.py
------------------------------------------------------------------
  P1 deterministic      same keys + seed + stream -> bit-identical output
  P2 order-invariant    permuting the atoms permutes the noise identically;
                        the noise follows the atom, not the index
  P3 count-invariant    deleting atoms leaves every surviving atom's noise
                        unchanged  <-- this is the whole point
  P4 standard normal    the field is exactly N(0,1), uncorrelated across
                        atoms, components, samples and streams
  P5 collision-free     distinct atoms get distinct keys (else two atoms
                        would share a noise vector, silently)

CONSTRUCTION
------------
A 64-bit integer key per (seed, stream, sample, atom, component) is built by
repeated application of splitmix64, a well-tested finalizer with good
avalanche. The key is turned into two uniforms on the open interval (0,1) and
then into a standard normal by Box-Muller. Box-Muller is exact, not
approximate, which matters because the whole point is to compare two
trajectories quantitatively.

The arithmetic is done in numpy `uint64`, deliberately, not in torch: torch has
no unsigned 64-bit type and its right shift on int64 is *arithmetic*, so the
`z ^ (z >> 30)` steps of splitmix64 would be wrong for any key with the high
bit set and the hash would lose its avalanche on half the inputs. numpy uint64
wraps modularly and shifts logically, which is what the algorithm specifies.

Cost is negligible: a 3,200-atom record at multiplicity 10 needs 96,000 normals
per denoising step, about a millisecond.
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------------------
# splitmix64
# ---------------------------------------------------------------------------

_GOLDEN = np.uint64(0x9E3779B97F4A7C15)
_M1 = np.uint64(0xBF58476D1CE4E5B9)
_M2 = np.uint64(0x94D049BB133111EB)
_S30 = np.uint64(30)
_S27 = np.uint64(27)
_S31 = np.uint64(31)
_S11 = np.uint64(11)

# 2^-53, so that (h >> 11) * _TWO53 + half lands strictly inside (0, 1).
_TWO53 = np.float64(1.0) / np.float64(1 << 53)
_HALF53 = np.float64(0.5) / np.float64(1 << 53)


def _splitmix64(x: np.ndarray) -> np.ndarray:
    """The splitmix64 finalizer. `x` must already be uint64.

    The `errstate` is deliberate and load-bearing, not a nuisance suppression:
    splitmix64 is *defined* over the ring of integers modulo 2^64, so the add
    and both multiplies are required to wrap. numpy wraps uint64 correctly but
    reports it as an overflow for scalar operands, which would otherwise print
    three warnings per call. Silencing `over` here does not hide a bug in the
    arithmetic; property P4 in tests/test_keyed_noise.py is what establishes the
    arithmetic is right, and it would fail loudly if any of these steps were
    being truncated rather than wrapped.
    """
    with np.errstate(over="ignore"):
        z = (x + _GOLDEN).astype(np.uint64)
        z = ((z ^ (z >> _S30)) * _M1).astype(np.uint64)
        z = ((z ^ (z >> _S27)) * _M2).astype(np.uint64)
        return (z ^ (z >> _S31)).astype(np.uint64)


def _mix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Combine two uint64 streams. Non-commutative, so mix order is the key order."""
    return _splitmix64(np.bitwise_xor(a.astype(np.uint64), _splitmix64(b.astype(np.uint64))))


# ---------------------------------------------------------------------------
# atom keys
# ---------------------------------------------------------------------------

def atom_keys_from_ids(
    asym_id: np.ndarray,
    residue_index: np.ndarray,
    name_chars: np.ndarray,
) -> np.ndarray:
    """Build one uint64 key per atom from its identity.

    Parameters
    ----------
    asym_id       (N,) int   chain index of the atom's token
    residue_index (N,) int   residue index of the atom's token
    name_chars    (N, C) int the atom's name, as character codes

    The key depends on nothing but these three, so it is invariant to atom
    order, to how many atoms the record has, and to the residue's own identity
    (SER vs SEP) -- which is exactly what makes a phospho/unphospho pair
    comparable. Atom NAME is included because N, CA, C, O, CB and OG are named
    identically in SER and SEP and must therefore be matched; P, O1P, O2P and
    O3P exist only in SEP and correctly get keys of their own.
    """
    asym_id = np.asarray(asym_id, dtype=np.int64)
    residue_index = np.asarray(residue_index, dtype=np.int64)
    name_chars = np.asarray(name_chars, dtype=np.int64)
    if asym_id.ndim != 1 or residue_index.ndim != 1:
        raise ValueError("asym_id and residue_index must be 1-D, one entry per atom")
    if name_chars.ndim != 2 or name_chars.shape[0] != asym_id.shape[0]:
        raise ValueError(
            f"name_chars must be (N, C) with N={asym_id.shape[0]}, got {name_chars.shape}"
        )
    if residue_index.shape[0] != asym_id.shape[0]:
        raise ValueError("asym_id and residue_index must have the same length")
    if (asym_id < 0).any() or (residue_index < 0).any() or (name_chars < 0).any():
        raise ValueError("atom identity fields must be non-negative")

    key = np.full(asym_id.shape, np.uint64(0x243F6A8885A308D3), dtype=np.uint64)
    key = _mix(key, asym_id.astype(np.uint64))
    key = _mix(key, residue_index.astype(np.uint64))
    for c in range(name_chars.shape[1]):
        key = _mix(key, name_chars[:, c].astype(np.uint64))
    # Clear the top bit so a real atom's key can NEVER equal a padded slot's,
    # which carries that bit set. Making the two spaces disjoint by construction
    # rather than by a 1-in-2^63 argument costs one bit of a 64-bit key and
    # removes a failure mode that would be invisible if it ever occurred.
    return np.bitwise_and(key, np.uint64(0x7FFFFFFFFFFFFFFF))


def canonicalize_chain_ids(asym_id: np.ndarray, residue_index: np.ndarray):
    """Make chain and residue indices invariant to interleaved hetero chains.

    MEASURED, scripts/check_pair_coupling.py, 2026-12-13. Keying on the raw
    `asym_id` and `res_idx` couples 7ciq/7dyn at 1.000 but 7rzd/7rzj at only
    0.729, and the reason is not structural at all. The three protein chains
    that reach the model are identical in composition across the whole EPR
    family -- heavy 275 residues / 2255 atoms, b2m 100 / 836, peptide 9 -- but
    the deposits interleave different numbers of discarded water, ion and
    cryoprotectant chains between them:

        7rzd   7 chains, 3 kept   peptide asym=6,  res_idx=379
        7rzj   4 chains, 3 kept   peptide asym=2,  res_idx=375
        7s8f   8 chains, 3 kept   peptide asym=7,  res_idx=380
        7s8a  11 chains, 3 kept   peptide asym=10, res_idx=383
        7ciq   3 chains, 3 kept   peptide asym=2,  res_idx=376
        7dyn   3 chains, 3 kept   peptide asym=2,  res_idx=376

    So the raw indices carry deposition bookkeeping, and two records whose kept
    chains correspond exactly get different keys for every atom. 7ciq/7dyn
    coupled perfectly only because neither deposit happens to carry a hetero
    chain -- which is luck, not a property of the method.

    The fix is to key on position WITHIN the kept set rather than on the global
    index:

      * chain  -> the rank of its asym_id among the distinct asym_ids present.
                  Masked chains never reach the tokenizer (the tokenizer does
                  `chains = struct.chains[struct.mask]`), so the asym_ids in the
                  features are exactly the kept ones and ranking them recovers
                  heavy=0, b2m=1, peptide=2 for every record above.
      * residue -> its index measured from the first residue of its own chain,
                  which is invariant to how many hetero residues precede it.

    Deliberately NOT anchored on the first *resolved* residue: resolution
    differs between deposits of the same construct (7dyn's b2m resolves 99 of
    100, starting at offset 1, where 7ciq's resolves all 100), so a
    resolved-rank anchor would shift one member of a pair against the other and
    reintroduce the very problem it was meant to fix. Residue index from the
    chain start is a property of the construct, not of the diffraction.

    This stays a per-record computation -- no pair-level correspondence, no
    external file -- which is what keeps it out of the defect class recorded in
    reports/AUDIT_correspondence_defects.md. Whether a given pair actually
    corresponds is a separate question, answered per pair by
    scripts/check_pair_coupling.py rather than assumed here.
    """
    asym_id = np.asarray(asym_id, dtype=np.int64)
    residue_index = np.asarray(residue_index, dtype=np.int64)
    uniq = np.unique(asym_id)
    rank = np.searchsorted(uniq, asym_id)          # dense rank, order preserved
    first = np.zeros(uniq.shape[0], dtype=np.int64)
    for i, a in enumerate(uniq):
        first[i] = residue_index[asym_id == a].min()
    return rank, residue_index - first[rank]


def assert_keys_unique(keys: np.ndarray, context: str = "") -> None:
    """P5. Two atoms sharing a key would silently share a noise vector.

    This is not a formality. The atom name arrives as character codes taken
    modulo a bin count, so a name that wraps could in principle collide with
    another name in the same residue, and the failure would look like nothing
    at all -- two atoms moving together for no reason.
    """
    uniq, counts = np.unique(keys, return_counts=True)
    if uniq.shape[0] != keys.shape[0]:
        dup = uniq[counts > 1][:5]
        raise ValueError(
            f"keyed_noise: {keys.shape[0] - uniq.shape[0]} colliding atom keys "
            f"({context}); first colliding keys {[int(d) for d in dup]}. Two atoms "
            f"would receive identical noise. Refusing rather than producing numbers."
        )


# ---------------------------------------------------------------------------
# the noise field
# ---------------------------------------------------------------------------

def keyed_normal(
    keys: np.ndarray,
    seed: int,
    stream: int,
    multiplicity: int = 1,
    n_comp: int = 3,
) -> np.ndarray:
    """Standard normal noise of shape (multiplicity, len(keys), n_comp).

    `stream` separates independent draws within one trajectory: use a distinct
    value for the initial noise and for each denoising step. `multiplicity`
    indexes the diffusion samples, so sample i of two different runs shares a
    field while samples i and j of one run do not.
    """
    if multiplicity < 1 or n_comp < 1:
        raise ValueError("multiplicity and n_comp must be >= 1")
    keys = np.asarray(keys, dtype=np.uint64)

    base = _mix(
        np.uint64(np.uint64(seed) & np.uint64(0xFFFFFFFFFFFFFFFF)),
        np.uint64(np.uint64(stream) & np.uint64(0xFFFFFFFFFFFFFFFF)),
    )
    m = np.arange(multiplicity, dtype=np.uint64).reshape(multiplicity, 1, 1)
    k = keys.reshape(1, -1, 1)
    c = np.arange(n_comp, dtype=np.uint64).reshape(1, 1, n_comp)

    h = _mix(np.broadcast_to(base, (1, 1, 1)).astype(np.uint64), m)
    h = _mix(np.broadcast_to(h, (multiplicity, keys.shape[0], 1)).astype(np.uint64), k)
    h = _mix(np.broadcast_to(h, (multiplicity, keys.shape[0], n_comp)).astype(np.uint64), c)

    h2 = _splitmix64(h)
    u1 = (h >> _S11).astype(np.float64) * _TWO53 + _HALF53
    u2 = (h2 >> _S11).astype(np.float64) * _TWO53 + _HALF53
    return np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2)


def keyed_normal_flat(seed: int, stream: int, shape: tuple[int, ...]) -> np.ndarray:
    """Keyed normals that do NOT depend on atoms, for global quantities.

    Used for the per-step random augmentation (a whole-complex rotation and
    translation). Those must also match across a paired run, or the two
    trajectories are compared through different frames; keying them on
    (seed, stream) alone achieves that, since they carry no atom index.
    """
    n = int(np.prod(shape)) if len(shape) else 1
    idx = np.arange(n, dtype=np.uint64)
    base = _mix(np.uint64(np.uint64(seed)), np.uint64(np.uint64(stream) ^ np.uint64(0xA5A5A5A5)))
    h = _mix(np.broadcast_to(base, idx.shape).astype(np.uint64), idx)
    h2 = _splitmix64(h)
    u1 = (h >> _S11).astype(np.float64) * _TWO53 + _HALF53
    u2 = (h2 >> _S11).astype(np.float64) * _TWO53 + _HALF53
    z = np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2)
    return z.reshape(shape)


# ---------------------------------------------------------------------------
# feature extraction, for the sampler
# ---------------------------------------------------------------------------

def atom_keys_from_feats(feats, batch_index: int = 0) -> np.ndarray:
    """Derive per-atom keys from a Boltz feature dict.

    `atom_to_token` is one-hot (N_atoms, N_tokens); `asym_id` and
    `residue_index` are token-level; `ref_atom_name_chars` is one-hot over
    character bins, (N_atoms, n_name_chars, n_bins).

    PADDING. The batch is padded up to a multiple of 32 (3,188 real atoms ->
    3,200 here), and every padded slot maps to token 0 with a blank name, so all
    twelve would receive the SAME key and `assert_keys_unique` would refuse the
    run -- the guard firing correctly on a case that is not actually a problem,
    since upstream leaves pure noise in those slots and nothing ever reads them.
    Padded atoms are therefore keyed by index with a reserved high bit, which
    makes them distinct from each other and unable to collide with any real
    atom's key. `atom_pad_mask` is required rather than optional: inferring
    padding from a blank name would be a guess, and guessing about padding is
    precisely the silent scramble the basin patch's own guard exists to stop.
    """
    import torch  # local: this module must import without torch for the tests

    def _np(x):
        return x.detach().cpu().numpy() if isinstance(x, torch.Tensor) else np.asarray(x)

    a2t = _np(feats["atom_to_token"][batch_index])
    if a2t.ndim != 2:
        raise ValueError(f"atom_to_token must be one-hot (N_atoms, N_tokens), got {a2t.shape}")
    tok = a2t.argmax(axis=-1)

    asym = _np(feats["asym_id"][batch_index]).astype(np.int64)
    resi = _np(feats["residue_index"][batch_index]).astype(np.int64)

    chars = _np(feats["ref_atom_name_chars"][batch_index])
    if chars.ndim == 3:          # one-hot over bins
        chars = chars.argmax(axis=-1)
    chars = chars.astype(np.int64)
    if chars.ndim != 2:
        raise ValueError(
            f"ref_atom_name_chars must reduce to (N_atoms, n_chars), got {chars.shape}"
        )

    if tok.shape[0] != chars.shape[0]:
        raise ValueError(
            f"atom count disagrees between atom_to_token ({tok.shape[0]}) and "
            f"ref_atom_name_chars ({chars.shape[0]})"
        )
    if int(tok.max()) >= asym.shape[0]:
        raise ValueError(
            f"atom_to_token references token {int(tok.max())} but asym_id has "
            f"{asym.shape[0]} tokens"
        )

    if "atom_pad_mask" not in feats:
        raise KeyError(
            "keyed noise needs atom_pad_mask to tell padded slots from real "
            "atoms; refusing to infer padding from a blank atom name."
        )
    real = _np(feats["atom_pad_mask"][batch_index]).astype(bool).ravel()
    if real.shape[0] != tok.shape[0]:
        raise ValueError(
            f"atom_pad_mask has {real.shape[0]} entries against {tok.shape[0]} atoms"
        )

    # Canonicalise on the REAL atoms only: padded slots all point at token 0, so
    # letting them into the rank/first-residue reduction would drag the chain
    # ordinal and the per-chain residue origin off their true values.
    rank, rel = canonicalize_chain_ids(asym[tok[real]], resi[tok[real]])

    keys = np.empty(tok.shape[0], dtype=np.uint64)
    keys[real] = atom_keys_from_ids(rank, rel, chars[real])
    n_pad = int((~real).sum())
    if n_pad:
        # Reserved high bit: cannot collide with a real key, since the real keys
        # are splitmix64 outputs of a different construction and are checked for
        # uniqueness among themselves below.
        pad_idx = np.flatnonzero(~real).astype(np.uint64)
        keys[~real] = np.bitwise_or(
            _splitmix64(pad_idx ^ np.uint64(0xDEADBEEFCAFE)), np.uint64(1) << np.uint64(63)
        )
    assert_keys_unique(keys[real], context="real atoms")
    return keys
