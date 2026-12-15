# Phosphorylation is not a feature flag to Boltz: it re-tokenises the residue

Date: 2026-12-15. Verified on 4nny (unmodified) / 4nnx (phosphorylated) from the cached
features in `$WORK/ct_feats`, with `scripts/analysis/token_correspondence.py`.

## What the model actually sees

|  | 4nny | 4nnx |
|---|---|---|
| real tokens | 382 | **391** |
| real atoms | 3131 | **3135** |
| chains, in token order | 274 + 99 + 9 | 274 + 99 + **18** |

The peptide covers the same 9 residues in both states and goes from **9 tokens to 18**. The
atom count rises by exactly 4 — P, O1P, O2P, O3P. The correspondence resolves it:

```
[1:1    ] 381 tokens correspond one-to-one
[atomised] (chain#2, residue_index=3): 1 token in 4nny <-> 10 in 4nnx
[unmatched] 4nny: [376]   4nnx: [376..385]
[res_type] 0 of 381 paired tokens differ  (identical sequence outside the modification)
```

9 - 1 + 10 = 18. Boltz does not mark the modified residue with a flag on a residue token: it
**atom-tokenises it**, replacing the single SER token with ten tokens, one per SEP atom
(N CA CB OG C O P O1P O2P O3P). Everything else is byte-identical in `res_type`.

## Why this reframes the conditioning arms

The `mask`, `both` and `maskshift` arms added a per-token mask bit to tell the model which
residue was modified. The model already distinguishes that residue far more strongly than a
bit can: it changes the residue's **representational granularity**, from one residue token
to ten atom tokens, and the phosphate atoms are present in the atom features regardless.

This does not make the mask a bad idea, but it does change what a null from it would have
meant. "The mask adds nothing" is exactly what you would expect if the information the mask
carries is already present in a richer form. Together with
`RESULT_conditioning_was_never_live.md` — which shows the conditioning pathway was inert in
training and deleted at evaluation — the conditioning line of work has no evidence behind
it in either direction, and its motivating premise was weaker than assumed.

**The real question is therefore not whether the model KNOWS the residue is phosphorylated.
It plainly does, structurally, in its tokenisation. The question is why that knowledge does
not propagate into a state-dependent peptide conformation.** That is a question about the
trunk-to-diffusion pathway, which is what the splice and the patching experiments test.

## A bug this nearly caused, and the rule it generalises

The first version of the correspondence keyed tokens on `(asym_id, residue_index)`. That
reported only **282** of 382 tokens as corresponding, with a 99-token block "unmatched" in
*both* states. The cause:

```
4nny   asym 0: tok 0-273    asym 3: tok 274-372 (res 0..98)    asym 7: tok 373-381
4nnx   asym 0: tok 0-273    asym 4: tok 274-372 (res 0..98)    asym 7: tok 373-390
```

Beta-2-microglobulin is **asym_id 3 in one state and 4 in the other** — same chain, same
token range, same residues, different label. `asym_id` is a per-record label, not a
cross-record identity. Keying on it silently dropped a quarter of the complex, and because
the dropped block was contiguous and the script still "worked", nothing would have flagged it
downstream.

Keying on the **chain ordinal** — which chain this is, counting in model order among the
chains kept — gives 381 one-to-one pairs. That is precisely the key `BOLTZ_KEYED_NOISE`
already uses for atoms. The same bug, in the same project, one index space over.

**Standing rule: an identifier assigned per record is not an identity across records.**
Chain ordinal, residue position from the chain start, and atom name are; `asym_id`, chain
letter and any index into a padded tensor are not. Every cross-state correspondence must
state its key, and must close its accounting — pairs plus unmatched equals the token count
on each side — so that a key too weak to match shows up as unmatched rather than as silence.

## What this does not settle

* **One pair.** Verified on 4nny/4nnx only. The other families should be checked before the
  atom-tokenisation claim is stated generally, and the script takes `--pair` for that.
* **The phosphosite has no 1:1 partner.** Any patch acting "at the phosphosite" must declare
  a pooling rule over the ten atom tokens and control for it. This module deliberately
  returns the 1:1 block and the unmatched block separately rather than inventing one.
