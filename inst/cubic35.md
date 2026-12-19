# A third-order stopping rule for the remaining strict geometry

Let D=d+1 and suppose a strict cell still contains a minimizing geometry
at shape theta. All bounds need to retain such a point. A feasible price,
however, must always be correct, including in cells that contain no
minimizer. The tests below distinguish these uses.

## Radius and reference coordinates

Take the center location and lower triangular factor mu0,L0 in standardized
coordinates and z_i=L0^{-1}(x_i-mu0). Use coordinates E,b in which the
residual is (I+E)z_i-b. In particular, for a minimizing geometry mu,L
the displacement is E=L^{-1}(L0-L), b=L^{-1}(mu-mu0). The quantity
T in project35.md therefore gives ||(E,b)||^2 <= 2T. If 2T<=R^2
the true displacement is inside the radius R. The coordinates use the
Frobenius norm for the factor and Euclidean norm for location.

For the grouped chart choose rho=max(hi-lo)/(hi+lo) <= R/(8D).
Let L0,mu0 first denote the exact weighted center on the original data.
The 9034 weighted-Gaussian comparison implies

    ||[L0^{-1}L-I, L0^{-1}(mu-mu0)]||_F^2
           <= D^2 rho^2 / (2(1-rho)) <= (R/8)^2,

using mean(w)>=1/D and the nonnegative logarithm remainder. Choose a
dyadic reference and directly verify that its change in the same norm,
using the exact L0, is at most R/8. Changing to the inverse displacement
uses a matrix inverse of norm <=1/(1-R/8). The resulting displacement
is at most (R/4)/(1-R/8)<R. Increasing precision suffices for the
rounding check because the fixed-target weight floor is positive.

## A uniform third derivative

Take R<=1/8. Let l>0 be a common floor for the normalized stationary
weights, from a verified pin or the strict cutoff. At retained solutions
||z_i^*||^2 <= n/l by the diagonal projection bound on augmented leverage.
The inverse displacement shows 1+||z_i||^2 <= (1+n/l)/(1-R)^2.
Choose M>=8(1+n/l). The code rejects a cell if a center value exceeds
3M/4 and requires an upper bound M before using any model price.
These overlapping tests avoid an undecidable boundary.

For u=||(I+E)z_i-b||^2/2 on the ball of radius 3R, the first and second
derivatives have norms at most (11/8)M and M, and the third vanishes.
The first three moments of the posterior mean-one precision are at most
D, D(D+2) and D(D+2)(D+4). Indeed each successive ratio is nonincreasing
in u and at zero bounded by (a+p+j)/a, by UNIFORM.md. The magnitude of
h'' is bounded by the second moment. The magnitude of h''' is at most
twice the third, by bounding the positive and negative parts of the
absolute third central moment separately. The log determinant contributes
at most 2n/(1-3R)^3 to the third derivative. The chain rule thus gives
the following uniform Lipschitz constant for the Hessian in operator norm.

    L >= n [16 + 7 D(D+2)(D+4) M^3 + 5 D(D+2) M^2].

Choose M and L rounded up to powers of two. Choose the largest dyadic
power R<=1/8 with 16 L R^3<=epsilon. Use the cutoff when it improves
the quadratic threshold. These constants are deliberately conservative.

## A continuous correction that tolerates singular Hessians

In the following argument theta is fixed but arbitrary. Write J0,g,H
for the NLL, score and geometry Hessian at zero displacement. Put
tau=LR, P=H+5 tau I, and F(y)=J0+g'y+y'Py/2. At a minimizing displacement
x* of norm <=R, the score vanishes and the Hessian is positive semidefinite,
because geometry is unconstrained in a neighborhood. Therefore P>=4 tau I
and ||P x*+g||<=6 tau R by integrating the Hessian along the segment.
Hence y0=-P^{-1}g has norm at most 5R/2. Use instead

    y = -(P^2+tau^2 I)^{-1} P g .

This inverse exists even if P is indefinite or singular. When x* exists,
spectral comparison gives ||y||<=||y0|| and
||Py+g||<=tau ||y0||/4<=5 tau R/8. Thus F(y)-F(y0)<=25 tau R^2/512.
Taylor's inequality gives J(x*)>=F(x*)-3 tau R^2. Combining these facts,

    J(x*) >= F(y)-4 tau R^2 .

For every cell passing the M test, J(t)<=F(t) for every displacement
||t||<=3R, since all segment Hessians are at most H+3 tau I. The latter
statement needs no stationary solution. The native routine encloses
y over the entire remaining shape interval and can exclude it if
||y||>11R/4 throughout. Otherwise it tries a dyadic midpoint t of this
enclosure, verifies ||t||<=3R, and uses the upper endpoint of F(t) at
the nominal shape. In fact the interval evaluation encloses F(t) for
every shape in the box. Triangular solution in exact fractions gives
the feasible location mu0+L0(I+E)^{-1}b and factor L0(I+E)^{-1}.
The lower and upper calculations may both be inconclusive. No price or
exclusion follows from a failed inverse or an unsuccessful norm test.

## Consistency and depth

For radial g_j use r=1/(1+u), A_j=g_j/r^(a+p+j) in the mean-one
convention. The routine uses h=-log g_0, W=r A_1/A_0 and
h''=W(W-r A_2/A_1). The last ratio uses the same contour at d+2.
The contour and its proof in completion32.md and the 9032 derivation
depend on the exponent, not a sample of dimension d+2.
At each level keep the narrowest successful triple among an increasing
set of fixed dyadic grid levels. For fixed positive epsilon all parameter
and geometry limits stay in compact nonsingular sets. The fixed-rule
argument from 9032 applies to both ratios. As shapes shrink and working
precision increases the radii of all three enclosures tend to zero.
The regularized inverse remains nonsingular. Either the norm test
eventually excludes or the model witness is eventually accepted, and
the limiting width is at most 4LR^3<=epsilon/4. This conclusion also
holds at the norm thresholds because the tests overlap. With arbitrarily
large finite resources the search must therefore stop on this path.

For strict data M and L may be held fixed independent of tolerance.
Each of q=min(number of distinct rows,d(d+3)/2) axes needs at most
log2(1/R)+O_X(1) splits by the greedy argument in project35.md.
After the fixed grouped exponent phase, j arithmetic halvings yield
rho<=3/(2^(j+1)+3), so 2^j>=12D/R suffices there as well. Thus along
one path at a fixed target the geometry depth is at most

    (q/3) log2(1/epsilon) + O_X(1)   as epsilon decreases to zero.

This result allows singular minimizing Hessians. It counts neither
shape subdivisions nor all branches. It does not apply to critical
data, for which the older clipped proof is retained.
