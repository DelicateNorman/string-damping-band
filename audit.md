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

## Cylinder revision

The theorem for convex cylinders uses an open base and open slab. A critical lattice may touch their boundaries. Strict containment of the closed parabolic domain permits a small dilation. This supplies the strict exclusions used in Section 16. For the retuned values the two certified endpoints differ by 0.00000000002. Neither endpoint bounds the full unrestricted optimum from above.

The sign in the resultant test was checked against the product of the three shifted real parts and three squared pair factors. Only a strictly negative enclosure is used for exclusion. A second calculation used a 3 by 3 Bézout matrix and four-way subdivision. It found 13 and 16 final rectangles for the two designs. Direct complex root isolation over 3297 offsets each gave the smallest real parts near 3.79483632925299834 and 3.79488073355916815. The earlier point with rounded inputs is distinguishable from the retuned one. Remote offset checks are needed even when the three closest contacts appear balanced.

For the two auxiliary lattices in Section 17, a separate scalar root calculation used the larger tail cutoff 630. It examined 9801 and 9810 points up to sign, including the exceptions. The smallest external rates found were about 3.81988665 and 3.81191641. The two distinct midpoint values were about 3.93975860 and 4.67862750.

For Section 18 the four coordinates are shortest norm, area interpolation, boundary point and shear. Branch selection changes search time only. The initial endpoints and all dyadic splits are exact in binary64 up to the failure guard. All exclusion tests use ball arithmetic. Ties for shortest vector require no tie breaking. No small stencil is claimed to suffice universally. Exhaustion follows because every box has a successful test with one chosen vector. The independent perpendicular-basis parametrization used 290-bit balls, a different order of polynomial evaluation and coprime pairs through 6 in each coefficient. Its two trees had 23371 and 1016819 nodes. The results agree.

A single symmetric convex domain inside the forbidden set can fail even when all planar lattices have been excluded. This leaves open both the slab comparison at that design and the global comparison. We have no proof of a better unrestricted design.
