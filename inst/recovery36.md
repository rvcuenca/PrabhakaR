# Two arithmetic fallbacks used in 9036

The linked-family checkpoint operation can fail before it creates the
initial ordinary tree. If an endpoint of the accelerated projection
falls outside its required positive finite range, the linked checkpoint
recomputes the complete vector by ball arithmetic. With transformed
columns $y_i$ of the existing design $Y$ and positive point weights $w_i$,
$$
 M=Y\operatorname{diag}(w)Y^\top=LL^\top,\qquad
 q_i=\tfrac n2 \lVert L^{-1} y_i\rVert^2 .
$$
The fallback uses the original balls representing $Y$, certified Cholesky
factorization and a triangular solve. Each component uses the requested
outward endpoint and must pass the original range check. Failure of any
of these steps still rejects the transaction. This fallback is restricted
to the linked-family tree routine, where a range failure previously
aborted the entire transaction. It is disabled for optional linked
transfers, which may have contributed no bound in a saved computation.

The 9036 ordinary solver can encounter an unverified pivot or inverse
entry in the accelerated projection (codes 20 and 86). Its rectangular
weight enclosure then passes unchanged to the existing direct interval
contraction on the original centered design for the remaining iterations.
The accelerated projections update no weights until both projections
succeed. The fallback uses the same radial weight enclosure, mean bounds
and final directed regret calculation as a regular contraction. It does
not assume convergence to the requested tolerance. Physical vertex prices
enable this fallback for $n\leq128$.

The ordinary batch may also retry inherited codes 20 and 86 on the active
alpha interval when their floor is at most 0.05 above the batch target.
Success retains the old analytic lower bound, installs the new directed
interval and reduces the current count of refusals by one. A successful
retry consumes one unary tree event. Other failures leave the inherited
knot unchanged. Earlier ordinary batch methods use their previous vertex
entry point with the fallback disabled.
