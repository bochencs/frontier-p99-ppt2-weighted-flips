# Derivation and verification record

- Started from the two-marginal feasibility problem. Checked sign and
  normalization using the qubit identity and qubit-to-qutrit half erasure.
- Investigated weighted flips analytically. A proposed decomposition for
  unrestricted mixing omitted terms with exactly one flip. The result is
  restricted to mixing that eliminates those terms. No inference about
  other rotations follows from this restriction.
- Grouped the two-flip terms by an input and an output index. Fourth-root
  averaging produces the desired coherence and positive local terms;
  weighted Cauchy–Schwarz bounds their cost. Checked the resulting expansion
  against independent link contraction, including the diagonal contribution
  from the second channel and the zero-cost case.
- Derived the extension criterion by counting labels, not by assuming
  support on symmetric vectors. Chose the six-dimensional rational reflection
  because its absolute row sum is 7/3, above the two-copy cutoff. Rescaling
  by 6/7 reaches equality. The verifier checks both marginals of the explicit
  Gram sum there and uses sparse exact Schur complements for PSD tests.
- The results are analytic proofs corroborated by exact rational finite checks
  in `verify.py`. The unrestricted composition question of Problem 99 remains open.
