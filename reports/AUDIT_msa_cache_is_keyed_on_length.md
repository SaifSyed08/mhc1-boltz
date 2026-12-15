# The ColabFold MSA cache is keyed on chain length, and that is not safe to reuse

Date: 2026-12-15. Arose while scoping what it would take to run the valid (MSA-enabled) AF3
arm on `sep18`, the family carrying 4nny/4nnx and 3fqt/3fqu.

## What is on disk

```
data/assets/msa_colabfold/
    chain0_len276/{query.fasta,msa.tar.gz}
    chain1_len275/{query.fasta,msa.tar.gz}
    chain2_len100/{query.fasta,msa.tar.gz}
```

Three alignments, 2.7 MB, fetched 2026-12-10. The directory name is the cache key:
`chain{index}_len{length}`.

## The fault

**A length is not an identity for a sequence.** `sep18`'s 36 jobs contain **five distinct
heavy-chain sequences**, and two of them are both 275 residues long:

```
  chain0 22d428d9 len 274  x 12  ->  MISS - needs fetch
  chain0 23e80104 len 275  x  8  ->  CACHE HIT chain0_len276's sibling, chain1_len275
  chain0 3a85980b len 276  x  6  ->  CACHE HIT chain0_len276
  chain0 91224f54 len 277  x  2  ->  MISS - needs fetch
  chain0 bfc5a393 len 275  x  8  ->  MISS - needs fetch       <-- ALSO length 275
  chain1 345128bf len  98  x  8  ->  MISS - needs fetch
  chain1 3c7486ad len  99  x  6  ->  MISS - needs fetch
  chain1 5b44026b len 100  x 22  ->  CACHE HIT chain2_len100
```

`bfc5a393` and `23e80104` are different alleles of the same length. A lookup keyed on
`chain0_len275` would hand `bfc5a393`'s eight jobs the alignment built for `23e80104` — the
wrong allele's evolutionary profile, silently, with no error, no warning, and a plausible
result. The failure would be invisible to the fold gate too, because a near-allele MSA still
folds an MHC fine; it would just quietly change the conditioning for a third of the family.

**The index half of the key is already wrong.** `sep18`'s *chain0* at length 275 matches the
cache entry named **`chain1`**_len275. So the index in the name does not describe the position
the alignment is used at, and only the length ever mattered. It happened to be harmless so far
because within `zhao`/`epr` the three sequences have three distinct lengths.

Nothing has been mis-scored: no `sep18` MSA run has been attempted. This is a hazard found
before use, not a result being retracted.

## What it actually costs to unblock the AF3 arm

**Five ColabFold fetches**, keyed by sequence, covering 100% of `sep18`:

| chain | sha1 | len | jobs |
|---|---|---|---|
| heavy | 22d428d9 | 274 | 12 |
| heavy | bfc5a393 | 275 | 8 |
| heavy | 91224f54 | 277 | 2 |
| b2m | 345128bf | 98 | 8 |
| b2m | 3c7486ad | 99 | 6 |

Not 36 fetches and not 18 — the alignments are per distinct chain SEQUENCE, and the peptide is
a single row in every regime here, so it never needs one. That is a small, well-defined
login-node task: ColabFold's MSA server needs outbound network, which compute nodes do not
have and the login node does.

## Required before that fetch

Key the cache on `sha1(sequence)`, not on `chain{i}_len{n}`. The length may stay in the
directory name for legibility, but it must not be what the lookup matches. Any lookup that
cannot find an exact sequence match must **fetch or fail**, never fall back to a
same-length entry.

## Standing rule this generalises to

Already recorded under principle 1 of the run-hygiene ledger, now broadened: *an identifier
assigned per record is not an identity across records* — and a derived property of a record
(its length, its token count, its residue span) is not an identity either. Key a cache on a
hash of the thing itself.
