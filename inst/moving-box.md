# Continuous shape and geometry certificates

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

For the prototype shape limits see the 9041 manual. A successful status concerns the total NLL on the declared domain. Failed proofs, timeouts and open gaps do not certify a fit. All calculations require ordinary IEEE binary64 evaluation with gradual underflow, round-to-nearest, no fast math and no algebraic reassociation. The platform tests are necessary but cannot validate every compiler transformation.

Read **UNIFORM.md** for the common half-line bound and the pinned frames at the lower endpoint. For a single box put $k=a_L+p$. If a single leverage vector $v$ has all $v_iq_i(v)<k$, choose any
$0<e<\min_i (k-v_iq_i(v))/(kv_i)$ and use $ev$ as the lower seed. Indeed $w_i\ge k/(u_i+k)$, and $w\ge tv$ at the minimizing ratio $t=w_i/v_i$ implies $u_i\le q_i(v)/t$. Thus $t\le e$ is impossible. The same Jensen proof as in global-value.md shows coercivity with this strict margin. Otherwise try all pinned frames. The trace identity implies $\bar w\ge a_L/k$, hence $b(w)\le k/(2a_L)$. Apply the simultaneous weight updates from **global-value.md**, capping the upper bound on $b$ accordingly. Every iterate remains an enclosure. The stopping heuristic has no role in validity.

For beta the raw tilted mean is increasing in $a$ and decreasing in $\delta$ by monotone likelihood ratios. The raw mean $m=a/(a+\delta)$ has the same extrema. At fixed normalized radius $u$, $W_{\rm raw}(u/m)$ is therefore bracketed by its values at those corners. Divide by the opposite endpoints of $m$. For linked, the numerator $k+e m/[m(1+e)+u]$, with $e=ck/(1-ac)$, $m=a+ac$, increases in both parameters. Divide by opposite endpoints of $m+u$. **ordinary-box.md** and **mellin-fallback.md** give the continuous ordinary and fixed-law enclosures. The fallback evaluates the center and the price if needed. Only the shifted-residue calculation can evaluate the entire shape ball directly. Otherwise the center error allowance covers the shape variation.

## Regret at a common geometry

Use the exact midpoint weights $v=(L+H)/2$, and set $A=M(v)$. At a minimizing geometry the weights $w$ are in the box. Let $D=A^{-1/2}M(w)A^{-1/2}-I$ and $E=A^{-1/2}M((H-L)/2)A^{-1/2}$. Then
$-E\preceq D\preceq E\preceq\rho I$ for $\rho=\max_i(H_i-L_i)/(H_i+L_i)<1$.
Concavity of $h$ bounds regret by that of the Gaussian problem with $w$ held fixed. In coordinates centered at the midpoint weighted mean its value is
$$
\tfrac n2\{\operatorname{tr} D-\log\det(I+D)
 -[t-1-\log t]\},\quad t=\bar w/\bar v .
$$
This follows by the Schur complement determinant and the weighted residual sum of squares. Drop the nonnegative bracket. On $|x|\le\rho$,
$x-\log(1+x)\le x^2/[2(1-\rho)]$ by integration, and its maximum is $-\rho-\log(1-\rho)$. Since $\operatorname{tr}[(E-D)(E+D)]\ge0$, one may use the smaller of the two upper bounds
$$
\tfrac{n(d+1)}2[-\rho-\log(1-\rho)],\qquad
\tfrac n{4(1-\rho)}\operatorname{tr}(E^2).
$$
Triangular whitening is equivalent by orthogonal similarity. Price each vertex at the exact midpoint geometry for the lower calculation. Reprice the rounded location and scatter at the represented feasible center for the upper endpoint.

See **INDEPENDENT.md** for the raw-coordinate interpolation and ordinary transfer proof. The package uses the simpler bound $\psi'(t)\le1/t+1/t^2$ (sum the first term and bound the tail by an integral) and discards the negative trigamma contributions. The separate checker uses tighter trigamma bounds. For beta and linked the four vertices vary the first coordinate fastest. Ordinary uses two endpoints of $a$ on the line $\delta=\delta_U,\alpha=\alpha_L$ and charges the transfer of all remaining shapes.

## Whole domains

**LINKED.md** and **beta-proof.md** describe the full two-dimensional searches. The package additionally converts each winning raw geometry to its represented mean-one location and scatter and prices them again. The beta port uses eight bisection decisions to choose a supporting tangent and a 0.00999 internal stopping target. Its lower bound and final rational comparison cover the actual returned point. Pilot cuts and approximate weights propose proofs only. The prototype starts its feasible search from scratch using the bundled numerical multistart code, then checks membership and prices each accepted candidate with validated routines.

**PRUNE.md** gives the simultaneous lower calculation. The native routine uses 96 closed slabs, with 16 equal pieces per doubling. It computes the beta moment generating function and derivative by real-ball Kummer evaluation. It also uses the following extension for ordinary shapes. With $r=\delta/\alpha$ the nonnegative Levy kernel is
$$
 K(t)=\sum_{m\ge0}e^{-(a+m)t}
       [1-e^{-[r+m(1/\alpha-1)]t}].
$$
For integer $j\ge0$, keep $m\ge j$, replace $a$ by the slab upper endpoint $B$, and lower the bracket exponent to $(1+j)/31$. This proves an independent factor $\mathrm{Beta}(B+j,(1+j)/31)$. Take the largest valid gain across $j=0,1,2,4,8,16$. Gains are never added. The two cut columns h,g use the stricter tests against the actual feasible upper endpoint minus $1/100$. A negative cut is unavailable. A nonnegative h covers $\delta\ge h\alpha$ and a nonnegative g covers $\delta\ge(g+1)\alpha-1$. Both tests concern the same slab. The family floor uses the whole slab, including every remaining point. The Gaussian floor uses the sample covariance with divisor n. An unresolved family search can retain a coarser proved floor. Compare the smallest family lower endpoint with the smallest verified feasible upper endpoint from any family.

The ordinary slab bound is generally too conservative for certification. The single-box solver does not replace that floor without an exhaustive cover. The scripts named in the mathematical notes are distributed with the separate evidence archive.
