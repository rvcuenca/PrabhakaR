# Mean-constrained stationary weight contraction

The implementation is in `contract.h`. The additional audit uses `audit.cpp` with the radial kernels and pinned frames of PrabhakaR 0.2.0.9027. The same contraction is also suitable for a verified shape box if all radial and mean bounds used are uniform on that box.

## Assumptions and initial enclosure

Use the conventions of the package notes `UNIFORM.md` and `moving-box.md`. The sample has full affine rank. Append a unit coordinate to each data vector, optionally after a common translation, to form the rows of $Z$. Let $S(v)=\sum_j v_j$, $c=n/2$, $D_v=\operatorname{diag}(v)$, $A_v=Z^\top D_v Z$ and $q_i(v)=c z_i^\top A_v^{-1}z_i$. For every stationary point, the weights and normalized radii satisfy

$$
 w_i=W(u_i),\qquad
 u_i=q_i(w)-c/S(w)\ge0,\qquad
 \sum_i w_i u_i=np,\qquad p=d/2.
$$

In the mean-one precision chart, $W(u)$ is the mean precision under the $T^p e^{-uT}$ tilt. Its derivative is minus the tilted variance, so $W$ is nonincreasing. For ordinary shapes, $k=a+p$ and

$$
 W(u)\ge k/(u+k/W(0)).
$$

Summing $w_i(u_i+k/W(0))\ge k$ proves $aW(0)/k\le S(w)/n\le W(0)$. The pinned vectors from `UNIFORM.md` valid with unit normalization may also be multiplied by a lower bound for $W(0)$, by applying the same proof to $w/W(0)$ and $W(0)u$. This covers the critical face $a=1/2$. A separately verified upper envelope $(u+a)W(u)\le k(1+\epsilon)$ gives the additional mean cap $1+k\epsilon/a$. The supplemental audit deliberately uses only the first pair of mean bounds.

At every update let $0<L\le w\le H$ and $0<x\le S(w)\le z$, with all inequalities verified. The sum interval is obtained by intersecting $[S(L),S(H)]$ with the mean interval multiplied by $n$, rounding outward. Put $\Delta_j=H_j-L_j$.

## Two rank-sensitive bounds

Define
$$
 C_{ij}(v)=c(z_i^\top A_v^{-1}z_j)^2,\quad
 A_{ij}=C_{ij}(L)L_j/H_j,\qquad B_{ij}=C_{ij}(H).
$$
Then
$$
 q_i(H)+\sum_j B_{ij}(H_j-w_j)
 \le q_i(w)\le
 q_i(L)-\sum_j A_{ij}(w_j-L_j).
$$
Indeed $q_i(w)/c$ is the supremum of $2z_i^\top y-y^\top A_w y$. Substituting $y=A_H^{-1}z_i$ proves the lower bound. It is also the infimum of $b^\top D_w^{-1}b$ subject to $Z^\top b=z_i$, by solving the weighted least-squares equations. In this second representation substitute $b=D_L Z A_L^{-1}z_i$. The result is $\sum_j C_{ij}(L)L_j^2/w_j$ after multiplying by $c$. Subtract the value at $L$ and use $L_j/w_j\ge L_j/H_j$.

## Explicit dual updates

For any nonnegative $\lambda$ write
$$
 G_i(T,\lambda)=\sum_j \min(T_{ij},\lambda)\Delta_j,\qquad
 f_\lambda(s)=-\lambda s-c/s.
$$
For the upper bound, replace $A_{ij}$ by $\min(A_{ij},\lambda)$ and use $w_j-L_j=\Delta_j-(H_j-w_j)$. For the lower bound, reverse the roles of the residuals. With $s=S(w)$ this gives
$$
 \begin{split}
 u_i &\ge q_i(H)+G_i(B,\lambda)+\lambda S(L)+ f_\lambda(s),\\
 u_i &\le q_i(L)-G_i(A,\lambda)+\lambda S(H)+ f_\lambda(s).
 \end{split}
$$
The two choices of $\lambda$ are independent. The lower calculation uses $\lambda=c/(xz)$. The two endpoint values of the concave $f_\lambda$ agree and give its minimum. For the upper calculation take $t=(x+z)/2$, $\lambda=c/t^2$ and use the maximum $f_\lambda(t)$. Whenever $S(L)<x$ is verified, also take $\lambda=4^j c/x^2$ for $j=0,\ldots,5$. Each such function is nonincreasing on $[x,z]$, with maximum at $x$. These six extra bounds use the trace constraint when the componentwise lower weights are still very small.

Intersect the resulting bounds with $[\max(0,q_i(H)-c/x),q_i(L)-c/z]$. Finally intersect $[L_i,H_i]$ with $[W(u_i^+),W(u_i^-)]$ using outward endpoints. All radii in one step use the original weight box for that step. The result encloses every stationary point by induction. No uniqueness or convergence claim enters the proof. The relative half-width stopping test is only an efficiency choice. The final regret calculation uses the certified exported intervals.

## Numerical safeguards

The code assumes IEEE binary64 evaluation, round to nearest, gradual underflow, ordinary expression order and no fast math. Build with contraction of floating-point operations disabled. It reuses the outward `bv::I` operators from `beta_vertex.h`. The LDL decomposition and triangular solves are interval operations. Positive pivots and candidate square-root brackets are explicitly verified. Let $Y_i$ be a whitened row satisfying $Y_i^\top Y_j=z_i^\top A_v^{-1}z_j$. Each coordinate is enclosed, and the code stores its lower endpoint and an upper bound on each row's maximum interval width.

For a pair of rows let $a,b$ be the stored vectors, $e$ the larger error bound and $s_0=\sum_h(|a_h|+|b_h|)$. The input contribution to the dot-product error is at most $e(s_0+me)$ with $m=d+1\le9$. The sum of the absolute products is at most $s_0^2/4$. In the standard floating-point model with unit roundoff $2^{-53}$ and additive error at most $2^{-1074}$, at most 18 rounding operations contribute to the dot product. The error is below $10^{-14}s_0^2+10^{-300}$, and the computed absolute sum differs from $s_0$ by at most $10^{-14}s_0+10^{-300}$. Since $|a_h|,|b_h|\le10^{30}$, $e\le 3\cdot10^{30}$, the subtraction in `cross` uses twice $e(s+me)+10^{-13}s^2+10^{-220}$ with computed $s$. This dominates those errors and the rounding in the inflation and subtraction. A nonpositive result contributes zero. Squaring the positive result and multiplying by $c$ uses a further relative reduction of $10^{-13}$ and absolute reduction of $10^{-220}$.

All terms in each gain sum are nonnegative. The rounded products and sums use fewer than 8,200 operations for $n\le2048$. Their cumulative relative inflation is below $10^{-12}$, and each computed product is bounded because $\Delta_j<10^{40}$ and $C_{ij}(v)<10^{128}$ under the whitening guard. Additive subnormal errors, including amplification by a width, total less than $10^{-260}$. Multiplying by $1-10^{-11}$, subtracting $10^{-200}$ and taking the maximum with zero gives a lower bound. These lower gains enter with a plus sign in the lower estimate and a minus sign in the upper estimate. All remaining combinations use the checked interval arithmetic. Nonfinite values, unresolved rank, incompatible sum bounds and contradictory weight intervals prevent a successful calculation.

## Supplemental challenge

Read `protocol.md` for the exact scope. The additional driver runs both projections on the same initial box and with identical moment and mean bounds. Both use the 9027 Taylor or shifted-residue route, with its periodized Mellin fallback also requested for nonzero arguments when fewer than 25 relative accuracy bits are available. The alternative must overlap the initial enclosure if both are available. Every endpoint price uses the exact midpoint weights and the geometry regret bound of `moving-box.md`. The feasible endpoint is the price at that implicitly specified exact geometry.

For the box in the protocol, the 9027 ordinary transfer and common-shape interpolation of `INDEPENDENT.md` give
$$
 \inf F \ge \min(L_{1/2},L_{17/32})
 -n[D(19/16,49/64)-D(5/4,3/4)]-6n/(8\cdot32^2),
$$
where $b=\alpha/2+\delta$, $t=b+\alpha p$ and $D(\delta,\alpha)=\log\Gamma(b)+p\log\Gamma(t+\alpha)-(p+1)\log\Gamma(t)$. The factor six bounds the trigamma at $1/2$ by separating the initial term and bounding the rest by an integral. The proof uses the same two vertices for all rows. The saved 9027 feasible price is imported from each verified sector table. The comparison is conditional on the earlier validation of that price.

For each case the supplemental checker uses a fresh row permutation and tests three weight boxes. These consist of a final critical enclosure, an artificially widened box where the extra dual multipliers must be active, and a nearly degenerate box. It forms $Z$ without translating the data, uses a high-precision inverse, validates every pairwise coefficient and independently recomputes the dual formulas from the original residual inequalities. Seven record changes and five input changes must fail. This checks selected states and shares FLINT with the primary solver. It does not replay every step or qualify native Windows code.

From the evidence root with a separately extracted 9027 source archive, the expected invocation is

    bash contract/run.sh PATH_TO_9027_SOURCE/src PATH_TO_SEVEN_MATRICES PATH_TO_9027_SURVIVING NEW_OUTPUT

The data root contains the original A and B data folders. The sector root contains A and B folders with ordinary-001.csv through ordinary-007.csv. The run script generates fresh seeds. To repeat one recorded challenge after building the audit library, run

    python3 -B contract/audit.py DATA_ROOT SECTOR_ROOT/A NEW_OUTPUT --seed ORIGINAL_SEED --bits 384

Use branch B and 512 bits for the second challenge. The implementation requires C++17, FLINT, MPFR, GMP, NumPy, python-flint and rdata.
