# Ordinary shape refinement in 0.2.0.9030

The strongest available lower bound on a parent remains in each child.
The new bounds are analytic refinements of the profile calculation in
ordinary-tree.md. The native proof occurs before taking an infimum over
all locations and positive definite scatters. The inputs are the cached
endpoint floors, not values at a selected fitted geometry.

## Curvature in a

Put k = a+p, l <= r <= h. In the beta and stable representation from
ordinary-integral.md, fix the tilted positive stable variable T. The beta
integrand contains the factor

    b^(k-1) (1-b)^(r-1) exp(-uTb).

Expand exp(uT(1-b)) after removing exp(-uT). Under this likelihood tilt
the conditional distribution of b is a positive mixture of Beta(k,r+j)
laws for integral j >= 0. For each component the variance of log b is
psi1(k) - psi1(k+r+j), where psi1 is trigamma. This is at least
psi1(k) - psi1(k+l). Differentiating the log of the integral twice in a
gives the posterior variance of log b + log T. Conditioning on T and
then on j proves this same lower bound for the variance. Both derivatives
exist by domination on compact shape neighborhoods, using finite positive
moments of T and the integrability of the logarithms against beta powers.

Subtracting that variance from the normalizer curvature permits the
stronger common convex majorant

    C(a) = log Gamma(a) - log Gamma((a+h)/8)
           + log Gamma(a+p+l) - log Gamma(a+p).

Indeed alpha^2 psi1(alpha(a+r)) >= psi1((a+h)/8)/64 for all alpha >= 1/8,
by the series of reciprocal squares. Convexity of C follows term by term.
Write D(x)=x^(-2)-(x+p)^(-2), which is positive and decreasing. Each
summand in C'' is at least D(a+j)-D(a+h+8j) >= 0. At any proposed tangent
point t, with T_t the tangent to C, the minimum of the two endpoint floors
plus n times T_t minus n times C at the respective endpoints is a valid
floor for the whole cell. This follows from concavity after subtraction,
which is preserved by infima over the common nuisance domain. The new
ceiling is no larger than the older one. Tangent choice is a numerical
proposal only. Arb evaluates both endpoint adjustments. Inherited bounds
still compete by maximum.

## Refinement policy

The second alpha bound in ordinary-angle.md competes with the original
angular bound. The closed interval is the same for each minimized chord.
Changing the coordinate does not change its infimum. Only the smaller
of the two verified charges is needed. If the second bound is unavailable,
the original one remains. The ratio and slab tests still apply.

Let G be the ordinary target floor including its small outward reserve,
L the selected cell floor and F the limiting column floor. Replace the
old unit margin by min(1,max(0,G-L)). Compare the remaining column deficit
max(0,G+margin-F) with 0.7 times the larger spatial interpolation cost.
Refresh stale values before splitting. For new direct solves the work
limit is 320 iterations and the proposed stopping tolerance is the gap cap
clamped to [1e-8,0.08]. The certificate always uses the actual computed
enclosure and regret. Earlier direct prices are preserved. None of the
scheduling tolerances is a bound on the true minimum.

The default prioritizes the lowest floor. Fair scheduling remains optional.
A completed batch is replayable, including old 9029 batches under their
original interpolation rule. Migration changes model version labels only.
A new direct attempt can fail without invalidating earlier lower bounds.
A tightened geometry projection is a separate consequence of stationarity,
not an additional pruning assumption. No uniform time bound is asserted.
