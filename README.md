# Dyadic current certificate

Compute exact path-load bounds for two equal-depth binary trees joined by
specified pairs of leaves. Use arbitrary integer or rational path weights.
No third-party dependencies.

```python
>>> from dyadic_current_certificate import link_certificate, symmetric_flow
>>> link_certificate(3, [(0, 4), (7, 3)])
(2, 12)
>>> resistance, leaves, weights = symmetric_flow(2, [0, 2])
>>> resistance.numerator, resistance.denominator
(2, 1)
>>> link_certificate(2, zip(leaves, leaves), weights) == (1, resistance)
True

```

Each path runs from one root to a left leaf and back from the corresponding
right leaf to the other root. Matching leaves have the same potential. A
weighted sum telescopes to the total mass times the root difference. The
Cauchy–Schwarz inequality then bounds the squared root difference divided by
total energy by the returned squared-load budget divided by squared mass.

For aligned links the second routine uses balanced series/parallel
reduction. Symmetry makes every joined node the same midpoint potential at
the energy minimizer, so this returns the exact effective resistance, not
merely an upper bound. The resistance and all unit path weights are
`Fraction` values. For unrelated links, the first routine verifies a proposed
flow but does not optimize it.

Tests: `python -m unittest discover` and `python -m doctest README.md`.
