# Scope of checks

The string is ideal, with fixed ends, equal point damping and all three lengths at least one fifth. A design changes with bandwidth. The objective is slowest modal amplitude decay including real poles. No rate for transients, total energy or a fixed infinite spectrum follows.

## Analytic checks requiring review

1. Hyperbolic transfer is entire in the spectral variable. The zero from using the derivative divided by frequency is structural. Retaining it would force an incorrect zero optimum. Repeated limiting cubic roots are allowed by the contour argument.
2. Vanishing and diverging damping ratios both give slow modes. Near a shared resonance one obtains a cubic, and for a partial resonance one obtains a proper principal submatrix. If the third phase is on the borderline of a pair estimate, multiplication of the frequency separates it while keeping the pair close and the frequency sublinear.
3. The lower-semicontinuity argument uses the closed slab. The reverse inequality only needs the open slab. Vertical stretching reconciles them. The external equidistribution input in Section 6 is needed for all sufficiently large bandwidths. An arbitrary vertical vector would give only a denominator multiple, so primitivity is checked in both arguments.
4. The planar packing estimate controls differences inside a unit layer. Distances outside a Euclidean disk alone fail to describe the actual low-rate set. Passing this packing estimate cannot verify a lower bound.

## Computation

A first floating-point search relaxed the length cutoff and truncated the set of lattice indices. Its role was to locate candidates. In particular a layered trial looked competitive until farther offsets were included. The final certificate enforces the correct simplex. A Schur complement bounds all remaining dangerous offsets. Rational input arithmetic controls that cut and the basis inversion. A shifted degree-six real polynomial and interval sign tests then give strict lower bounds. A separate calculation uses higher precision, a direct formula for a planar basis and complex roots of the scalar cubic. The finite-string examples also compare two exact polynomial constructions before root enclosure.

The value 3.7948363292530 describes the smallest rate in one finite test list. The complete lower bound claimed here is 3.7948. A general trial exceeding this bound does not by itself prove that the two optima differ. The sources in Section 13 motivate the physical problem and supply background results. We did not locate an earlier statement or resolution of this particular comparison. This finding is subject to the limitations of the literature search.
