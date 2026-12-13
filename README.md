# PPT compositions with intermediate mixing

This package gives a structural obstruction, **not** a counterexample to
antidegradability. It contains two results in arbitrary finite dimension:

1. **Composition.** Two PPT weighted-flip channels with bipartite flip
   graphs compose to an entanglement-breaking channel even with arbitrary
   unitary mixing within the parts between them. The proof gives a separable
   decomposition and allows more general intermediate CP maps. It does not
   require either channel to have a two-output extension.
2. **Sharp shareability.** When no active flip lies in a support triangle,
   extension to any number `k` of outputs is equivalent to a system of
   `k` positive two-by-two matrices per active edge and linear constraints.
   In the symmetric saturated regular case with unit diagonal, the exact
   weighted-degree cutoff is `1 + 1/floor(k/2)`. In particular it is 2 for
   both two and three outputs, but only 3/2 for four outputs.

`Proof.md` gives hypotheses, derivations, a cut criterion for irregular
weights and the formulas for all matrices. `log.md` records scope and checks.

## Reproduce

Run any of these commands with Python 3 from this directory:

```sh
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
```

The verifier constructs a rational dimension-12 example without data files.
It checks a full 1728-dimensional dual lift for an individual PPT channel
with score `-3/50`, a two-output extension at the exact threshold, and a
separable expansion for the rotated composition. It also checks the identity
and half-erasure controls. All arithmetic is integer or rational. The
finite computations illustrate the proofs; they do not establish them by
sampling. No general non-antidegradable or non-EB composition is claimed.
