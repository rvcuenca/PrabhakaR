### A bounded stationary-weight refinement for a fixed beta shape

Let the raw precision be beta with parameters a and delta. The proof in
beta-proof.md encloses the weights of every minimizing geometry in a finite
positive box. In this box write q_i(w) for half of the augmented quadratic
form and b(w)=1/(2 mean(w)). For l <= w <= h, inverse matrix order implies

    q_i(h) <= q_i(w) <= q_i(l),    b(h) <= b(w) <= b(l).

Intersect the second range with the global bounds on b. Denote this
intersection by [L,H]. Every stationary solution in this box satisfies

    max(0,q_i(h)-H) <= u_i <= max(0,q_i(l)-L).

Since W is nonincreasing and w_i=W(u_i), the corresponding image of this
radius interval can be intersected with [l_i,h_i]. An empty intersection
or reversed endpoints exclude every stationary solution in the box.
All exclusion tests use the original outward interval operations. They
are valid both before and after any finite number of these intersections.

Divide a remaining weight interval at any strictly interior value into two
closed halves in the sense of coverage. Their union is the input interval.
For each surviving terminal box the original midpoint price and verified
relative weight error rho give a lower bound on the loss at every
minimizer in that box using the regret formula of beta-proof.md. The least
such bound over a completed cover therefore bounds the fixed-shape
infimum from below. If the node allowance is exhausted, no improved lower
bound is accepted from the partial cover. Any positive midpoint gives a
feasible upper trial, even on an incomplete cover. The iteration count,
choice of coordinate, approximate geometric split and width target only
schedule work. None enters the certificate as an error allowance.

The optional stage runs only for sharpened beta vertices. The outer
accelerator remains finite. Its success is unnecessary for termination.
