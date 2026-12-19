# A joint beta certificate without splitting the geometry

The method applies to strict data and a closed rectangle of physical beta
shapes. It requires a positive lower bound on the normalized stationary
weights at each fixed shape. The repeated positive recursion and raw
precision convention are those of betavertex34.md. Every numerical failure
returns control to the other bounds. Sample size and width thresholds,
the probe iteration count and the truncation cap only schedule work.

## All geometries relevant to the infimum

Write p=d/2, k=a+p, c=k+delta, and let S be the raw beta precision with
mean a/(a+delta). The tilted precision has density proportional to
s^(k-1) (1-s)^(delta-1) exp(-us) on (0,1). Its mean W increases with a,
decreases with delta and decreases with u, by monotone likelihood ratios.
Use the smallest a and largest delta to scale the lower normalized
stationary weights and the reverse corner for the upper endpoint k/c.
The shift b=1/(2 mean(w)) obeys c/(2k)<=b<=c/(2a), with both extrema
available by corners. Apply the simultaneous weight intersections of
betavertex34.md, using the indicated extreme shape corners. Every
minimizing geometry for every shape remains covered. Strict dispersion
ensures attainment and unrestricted stationarity in geometry, including
at boundary shapes.

For raw weighted scatter V=L L' and raw weighted location mu, put
B=inv(L), r=B mu. The entries of B on and below the diagonal and those
of r are free coordinates subject only to a positive diagonal. The
map from the positive weight box to these coordinates is enclosed by
interval evaluation of the augmented moment matrix, Schur complement,
Cholesky factorization and triangular inversion. The full search space
for this local proof has coordinates x=(a,delta,B,r). Each rectangle
containing two feasible points also contains their line segment.

## Validated score and Hessian

The total NLL is n p log(2 pi) - n sum_j log B_jj plus the sum of

    h(a,delta,u)=log Beta(a,delta)
       - log integral_0^1 s^(k-1)(1-s)^(delta-1) exp(-us) ds,

where u=||B x_i-r||^2/2. For F=(log S, log(1-S), -S), the first and
second derivatives of the log integral in (a,delta,u) equal the tilted
mean and covariance of F. Differentiation is justified on compact
positive shape sets by integrability of the squared endpoint logarithms.
The beta normalizer uses the digamma and trigamma functions with
trigamma(x)=HurwitzZeta(2,x). Both functions are enclosed by endpoint
evaluation using monotonicity. For the geometry apply the chain rule
with du=(B x_i-r)'(dB x_i-dr) and d2u=||dB x_i-dr||^2.

Expand exp(u(1-S)) and cancel the common factor exp(-u). The conditional
law given index j is Beta(k,delta+j). With z=c+j and y=delta+j, its
unnormalized index weight is

    R_j=(delta)_j u^j / [(c)_j j!],  R_0=1.

The conditional mean is (psi(k)-psi(z), psi(y)-psi(z), -k/z).
The upper triangle of the conditional covariance is

    C11=psi'(k)-psi'(z), C12=-psi'(z), C13=-y/z^2,
    C22=psi'(y)-psi'(z), C23=k/z^2, C33=k y/[z^2(z+1)].

These follow from differentiating the log beta integral and its mean.
The code sums R_j, R_j times the centered conditional mean g_j, and
R_j times C_j+g_j g_j'. A fixed reference for centering is the midpoint
of a conditional mean enclosure at an index near the upper radius.
It cancels exactly in the covariance formula. In particular it remains
fixed throughout one ball evaluation.

### A simultaneous tail bound

For the mathematical points being enclosed, 1<=k<=36, 1/32<=delta<=32
and the 9037 routine requires u<2048 (earlier modes use 800). For x,y>0 the decreasing trigamma
series yields psi'(x)<=1/x+1/x^2 and hence
0<=psi(x+y)-psi(x)<=log(1+y/x)+1/x. Therefore both log conditional
means have magnitude below 4096+j. Indeed the first is at most
33+j and the second at most 32*(36+1)=1184. The third is at most
one. Each covariance component is bounded by 1056 via the same
trigamma bound and Cauchy-Schwarz. The reference components are
bounded by 4096, since the reference index is below 2048 and 33+2048<4096. The midpoint
reference magnitudes are checked separately in the implementation.
Consequently each accumulated quantity at index j has magnitude at
most 8*(4096+j)^2 times R_j. If the first omitted index is N and
2u<N+1, subsequent weight ratios are <=1/2. Including the squared
factor gives a ratio below 3/4. Thus the single outward error

    32*(4096+N)^2 |R_N|

suffices for every sum before normalization. The bound holds at zero
radius as well. The stopping heuristic only decides when to add this
error. The cap remains 4200 terms. If it is reached without success the method declines.

## Final lower bound and witness

A finite projected Newton iteration proposes shape coordinates and
positive raw weights. Its numerical behavior never proves existence or
uniqueness. Recompute the weighted geometry at the stored fractions and
reprice the witness with the Kummer function and the augmented determinant.
The normalized weights equal the raw weights times (a+delta)/a exactly.
Call this feasible point x0. Enclose its score and enlarge the rectangle
of all relevant stationary geometries to include x0. On the resulting
box use interval Cholesky to verify the positive definiteness of the full
symmetric Hessian minus lambda I, where lambda=2^(-20). The check applies
to every point of the segment from x0 to any minimizer in the rectangle.

Set to zero a shape component of the score if x0 is at the corresponding
lower endpoint and the component is certified positive, or at the upper
endpoint and it is certified negative. These linear terms are nonnegative
in every permitted displacement. Endpoint membership is tracked by the
actual choice of exact input fraction. Call the remaining score g. Taylor's
formula along the segment and completion of the square give

    J(x*) >= J(x0) + g' (x*-x0) + lambda ||x*-x0||^2/2
          >= J(x0) - ||g||^2/(2 lambda).

Use the lower price and outward upper score penalty for the floor and the
upper price for the feasible endpoint. This bounds the whole beta rectangle
even if it is a superset of the shapes still eligible for a global tie.
Other families and all discarded shapes retain their prior certificates.
