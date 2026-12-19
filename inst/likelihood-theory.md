# Likelihood existence for fitPN

The observations are fixed finite vectors in dimension d. Location and
positive definite scatter are free. The shape is fixed or ranges over a
closed bounded rectangle strictly within one of the four reduced
non-Gaussian charts. Write h = d/2 and a0 for the minimum allowed a.
These statements concern the mathematical likelihood, independently of
floating-point optimization.

## Facts used about the mixture

Write L(u) = E[T^h exp(-uT)] for mean-one mixing precision T. A row
contributes (2 pi)^(-h) |Omega|^(-1/2) L(u), where u is half the
squared Mahalanobis distance. The package moment law gives finite
E[T^s] precisely for s > -a. Explicitly the raw positive precision has
moments Gamma(a+s)/Gamma(a) times 1 (Student), 1+c s (linked), or
Gamma(b)/Gamma(b+alpha s) (beta and ordinary), with b=alpha a+delta
and alpha=1 on the beta face. Divide by E[S]^s to normalize.

The gamma formulas make every admissible moment continuous and uniformly
bounded on compact subdomains. The laws of log T vary weakly continuously
by their moment generating functions on a common neighborhood of zero.
The positive moment bound of order h+1 gives uniform integrability, so
L is jointly continuous in shape and u, including u=0.

## Strict concentration implies unbounded likelihood

Suppose m data points belong to a k-dimensional affine flat, k<d.
Set the location on that flat and the scatter equal to the identity on
tangent directions and t times the identity on normal directions.
Use any allowed shape with a=a0. As t decreases to zero, each on-flat
factor L stays positive and constant. If m=n the determinant alone
proves divergence, including for Gaussian samples.

Otherwise all off-flat arguments satisfy u <= C/t for 0<t<=1 with C>0.
If m(2a0+d)>n(2a0+k), choose b1>a0 so close that
(n-m)(h+b1)<n(d-k)/2. There are arbitrarily large v with
L(v)>v^(-h-b1). Indeed, an eventual opposite bound would make
the integral of u^(h+b2-1)L(u) over (0,infinity) finite for
a0<b2<b1. By Tonelli this integral equals
Gamma(h+b2) E[T^(-b2)] = infinity. Take t=C/v along that sequence.
Monotonicity bounds every off-flat L below by L(v). The likelihood
therefore diverges along the sequence. This proves an infinite supremum
without assuming a uniform tail expansion.

For unrestricted shapes take the flat through one data point of dimension
zero and a=d/(4n). Even a single point gives strict excess. Choose c=1/(2a)
for linked, delta=1 for beta, and alpha=1/2, delta=1 for ordinary.
Each selected shape is admissible. This also rules out a finite global
MLE for the unrestricted union containing any of these families.

## Strict dispersion implies attainment

Suppose m(2a0+d)<n(2a0+k) on every proper affine flat.
Since only finitely many count and dimension pairs occur, choose
0<b<a0 sufficiently close to a0 to preserve all inequalities.
For all shapes, L(u) <= C (1+2u)^(-h-b) with a common finite C.
For small u use E[T^h], and otherwise bound (uT)^(h+b) exp(-uT)
by its supremum and use E[T^(-b)]. The density is positive.

To prove compactness of likelihood upper level sets, take a sequence
escaping every compact subset of location and scatter space. Pass to
subsequences so that the ordered eigenvalues of inverse scatter
lambda_1 >= ... >= lambda_d have extended limits, their orthonormal
eigenvectors converge, and all location projections in these moving
axes converge in the extended line. Put l_j=max(log lambda_j,0) and
l_(d+1)=0. For each j let I_j be the observations matching the first j
limiting projections, empty when one projection is infinite. This
nested set lies on a (d-j)-flat when nonempty. Once a row first fails
at index r its projected residual is bounded away from zero in that
axis. Hence log(1+2u) >= l_r-O(1) for this row. A row matching all
projections contributes at least zero. Summing yields

    sum log(1+2u_i) >= sum_j (n-|I_j|)(l_j-l_(j+1)) - O(1).

Twice the total NLL is bounded below, up to an additive constant, by

    sum_j [(2b+d)(n-|I_j|)-nj] (l_j-l_(j+1))
      + n sum_j max(-log lambda_j,0).

Every bracket is strictly positive. Escape through any extreme
eigenvalue forces this expression to infinity. With eigenvalues bounded
above and away from zero, an escaping location sends all distances
to infinity. Continuity and compactness of the allowed shapes now give
attainment. Equality alone is left undetermined. This argument gives
no uniqueness or algorithmic convergence assertion.

## Finite screening and Gaussian case

A nonempty flat can be replaced by the affine hull of the rows it
contains, preserving the count and only decreasing dimension. Thus
occupied spans suffice. Exact point multiplicities and affine rank give
early decisions. A block of rank r must leave at least max(r-k,0)
points outside a k-flat. If every d+1 points of a block of d+2 are
affinely independent, at most k+1 lie on any k-flat. Add these bounds
over disjoint blocks. Alternatively, if every cyclic block of d+2
has this independence property, each observation occurs d+2 times,
giving the bound floor(n(k+1)/(d+2)). A nonzero minor modulo 65537
proves independence over the dyadics, whose denominators are powers
of two. The modular filter uses column operations and only integer
products and differences of size at most 2^32. Failure of the modular
filter is inconclusive and triggers rational bounds. A remaining test groups rows modulo a basis span
by one-dimensional subspaces of the quotient. This covers each possible
extension. The lexicographically first basis for an occupied span is
reached by taking the first representative of each required group.
Truncation without a conclusive witness returns undetermined.

For Gaussian data of full affine rank, the sample mean minimizes the
quadratic term at every scatter. Write C for the positive definite
centered sample scatter with divisor n. The excess NLL at the sample
mean over the solution Omega=C is n/2 times the sum of
r-log(r)-1 over eigenvalues r of C^(1/2) Omega^(-1) C^(1/2).
Each term is nonnegative and vanishes only at one. The exact optimum
is unique. Rounding its fractions need not preserve stationarity.
