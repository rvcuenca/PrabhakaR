# Geometry, feasible scores and comparison

The mathematical problem for a call is one family, one data set and
one common fixed shape or closed shape box. User starts are checked
after exact reduction. For example, a linked law with k = 4 is
compatible with c = 1/4. In bounded mode use c and delta directly.
The existence proof is in likelihood-theory.md. Only an attained
screen allows fitting. All returned non-Gaussian points remain candidates.

## First-order conditions

Write H and g for the NLL Hessian and gradient in nllPN coordinates.
Geometry derivatives are already in the intended chart. For a varying
shape use the indicated column of the following differential, retaining
only coordinates present in the chosen family.

    rho = 1/a                d rho = -da/a^2
    linked v = c             d v = dc
    t = alpha, b = t*a+delta, db = t da + a dt + d delta
    u = t^2/b                d u = 2 t dt/b - t^2 db/b^2
    v = t(1-t)/b             d v = (1-2t)dt/b - t(1-t)db/b^2

On the beta face t = 1 and dt = 0. Each Jacobian column J is rational.
For componentwise midpoint and error vectors g0 and r, the pulled-back
derivative has center J' g0 and radius |J|' r. The code computes these
operations on exact rationals, including values stored in MPFR.

At a lower bound only positive steps are feasible, so a negative
derivative violates first-order necessity. At an upper bound the signs
reverse. Take the maximum of zero and each signed violation over all
free directions, divided by n. For an interval [l,h] use [l,h] for g and
[-h,-l] for -g. Retain both for free coordinates. Maxima of the lower
and upper endpoints give a valid enclosure even with dependence.
Fixed coordinates contribute nothing. A nonzero residual can be
numerically tiny. It measures neither distance to an optimizer nor
a gap in objective value.

## Geometry steps

Let D scale location and off-diagonal Cholesky entries by the marginal
standard deviation parameter sqrt(Omega_ii) in their row, and each
log-diagonal by one. These are positive binary64 proposal scales.
Use B = D H_gg D, where H_gg holds shape fixed. A computed eigenpair
only supplies a trial direction. For a proposed geometry vector w, the
upper bound w' H0 w + |w|' E |w| uses exact rational arithmetic on the
stored midpoint H0 and component error E. A negative value proves a
negative directional second derivative in this chart. An accepted
negative step retains its pre-step model, vector and upper bound.
When all rows satisfy

    (H0_ii - E_ii) D_ii > sum_{j != i} (|H0_ij| + E_ij) D_jj,

D H_gg D is strictly diagonally dominant with positive diagonal.
Symmetry and congruence prove positive definiteness of H_gg. This is
only a sufficient test. The full intrinsic Hessian can be indefinite
even when this block is positive definite. No assertion is made about
mixed shape directions or a local minimum away from stationarity.

Without a verified negative direction the proposal solves the scaled
Newton system after flooring eigenvalues at max(1e-10, 1e-8 times the
largest absolute computed eigenvalue). Cap its scaled infinity norm
at one. A failed factorization or numerical refusal can stop polishing.
For each sign and step length all decisions require reevaluation of
the represented model. Strict descent means a trial's upper endpoint
is below the current lower endpoint. A failed trial cannot replace
the current point. A derivative evaluation also occurs after the last
accepted step. The trace gives scalar enclosures. It does not store
the entire parameter path.

## Narrow neighborhoods in one dimension

When the third automatic start is requested in one dimension, sort
the observations and seek a shortest window containing the first
integer count strictly above n times 2a_min/(1+2a_min). This is the
mass that would violate the point condition if those observations
coincided. In the actual data their within-window variation can be
small and positive. The count is computed exactly. Widths on the
scaled data and the proposed center and scatter use binary64. A
rounded tie goes to the first window. This proposal has no bearing
on the independent exact existence screen. The ordinary farthest
row is still used to update distances for the fourth and later seeds.

## Interpretation

Additional starts increase computational work. Generated starts may
coincide or miss important attraction regions. Rank by the smallest
upper endpoint, using input order to break exact ties. Strict dominance
requires complete strict interval separation from the chosen point.
Retain failed attempts and overlapping intervals. No descent test,
rank, curvature diagnostic or finite search certifies a global solution.
