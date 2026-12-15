# The bar the capacity test has to clear on 4nny/4nnx
Written before the arms land, so the bar is not chosen after seeing them.

Full-vector displacement RMSE, 4nny/4nnx, existing arms (A):

| arm | zero-motion | arm | |
|---|---|---|---|
| bp_r0 | 1.698 | 0.993 | better |
| bp_r2 | 1.698 | 0.944 | better |
| rep_resid_w2_s20261215_w0 | 1.698 | 1.015 | better |

**On this family the pretrained model is ALREADY GOOD: ~0.94-1.02 A against a zero-motion
baseline of 1.698.** 4nny/4nnx is the pair where guidance never swapped the cross-error matrix
and where both predictions sit closest to their own crystals.

So the capacity test's bar is NOT the zero-motion baseline, which is easy here. It is
**~0.94 A**, the unguided pretrained prediction. An arm that lands between 0.94 and 1.698 has
made the prediction WORSE while still beating "nothing moves", and reporting it as "beats
zero-motion" would be true and misleading at once.

Fine-tuning on a family the model already fits is a harder test than it first looks, and that
is the right test: if paired differential fine-tuning cannot improve a case the model nearly
gets, the mechanism is not doing what the diagnosis says it should
(`RESULT_the_model_underproduces_the_differential.md` -- the model produces 0.56-0.59 of the
4nnx differential, so there IS headroom to close).

`sweep_s2026121*` arms are absent from the table on purpose: they ran the sw2 config, which
dumps 7ciq/7cir/7dyn only, so they have no 4nny structures to score. The displacement script
now names that as a FileNotFoundError rather than printing a bare SKIP.

## Secondary, for the same arms
Per-state peptide RMSD after the groove fit is a different quantity from the above and must
not be compared to it: the capacity-test setup measured 2.371 A for 4nny/4nnx and 0.978 A for
3fqt/3fqu as the crystal-to-crystal peptide distances, which are properties of the deposits,
not of any prediction.
