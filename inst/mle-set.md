# Guarded certificates for 0.2.3.9005

Version 3 starts with the full version 2 calculation. Only unresolved sets are examined further. The previous sections are retained below as versioned specifications. Use the exact original observations and `verifyMLESetPN(x, z, details=TRUE)`. The verifier regenerates the additional rational witnesses and enclosures and compares the whole record. Version 1 and 2 inputs bypass the additions. Older software rejects version 3.

## Reading the new fields

* On a line with guard below one half, `proof$finite5` compares one feasible trial with **all** isolated critical Student winners. Each upper endpoint uses the nearest distance to the center interval, the largest raw scatter in the quadratic term, and the smallest raw scatter in the determinant. Trials use the empirical Gaussian, the first box midpoint in raw units with shape increased by 1/65536, and Cauchy fits one sixteenth of the range inward from either end with raw scatter equal to the squared step. Endpoints of suppressed per-row log likelihoods use 192-bit balls and outward multiples of 2^(-96). The lower endpoint must beat the largest upper endpoint. A nonpositive margin never excludes a candidate.
* For equal counts and an unresolved slice, `proof$nearest5` can use the maximum line escape product H already computed at every site. The ratio is H times (11 V U)^N, where U is the eight-shift Jensen upper bound on the squared gamma ratio. Strictly below one certifies that the empirical Gaussian beats 2^n times escape, an upper bound on the critical Student slice. Here V uses divisor n and N=n-1 in primitive counts. Both line tests leave the separate Student record intact.
* On spanning multivariate inputs with undecided attainment and only points critical, `proof$point5` can enclose every point escape. The two escape and Gaussian endpoints, Student lower witness and three signed margins are expressed in (2/n) log(L/K_A^n), suppressing the common normal constant. Read the margins as Gaussian lower minus escape upper, Student lower minus escape upper, and escape lower minus Gaussian upper. They use primitive counts, exact rational matrices, 192-bit balls and an outward grid of 2^(-80). The first two can establish strict attainment. The third can exclude Gaussian independently. A stop alone contains no bracket.
* Above one half, `proof$translate5` can establish nonattainment. The grouped proposals in eighths of p are (-7,-3,7,5) and (-8,-2,7,5). First try the earliest critical nonsimplex flat with unequal counts, giving unit weight to its heaviest sites and one tenth to the others, with tilts (1,-3/4,1) times p. The contribution of the high group is identically zero in the mass correction. Bound the other mass from above on a grid of 2^(-20), capped at A. Numerator and denominator use ascending powers of x-A after collecting poles. All factors of the denominator are positive. Section 19 and the extensions in the cumulative manuscript justify the strict conclusion.

## Additional limits

Each stage has separate allowances. The finite line test requires positive max_refine, at most max_centers winners, (winners + 4) times sites within max_work and 64 times the combined rational input width plus 2048 within max_bits. The nearest-site test uses the line product limits plus the width of the rational comparison. At points, max_centers bounds heaviest sites, max_windows counts all their off-site rows, and max_basis bounds the primitive sample size. For k distinct off-site vectors at each of h centers require k at most 32 and at least one step within min(32, max_refine, floor(max_work/(h k^3))-1). One linear dependence permits a direct solve. Other proposals use damped rational Newton steps with integer rounding. Any positive weights suffice for validity.

For translates, cap each proposed length 10, 15, 30, 60, 120, 240, 480, 960 and 1024 at max_prefix and remove repeats. The flat comparison uses length one and requires n within max_basis. Charge max_work by 16 times the number of distinct flat sites times (d+1)^2, 32L per endpoint screen, and 8(M+1)^2 per clearing, with M=(2g+1)L+g+2 for g groups. The max_bits preflights screen rational widths and precision, with separate library scratch costs. No elapsed time, memory or convergence guarantee is implied. Inconclusive comparisons retain earlier evidence.

---

# Proof records for 0.2.3.9004

Version 2 retains the critical-guard domain, exact represented inputs and prior sufficient tests. The cumulative master is in theory/global in the source repository. The sections on line witnesses, empirical radii, translated bounds and finite-winner transfer give proofs. The version 1 note below remains the historical specification. A result has separate guard, tie, attainment, escape, exclusion, set and multiplicity fields. No negative conclusion follows from failure to find a witness.

## New evidence

* A line record can include proof$line4. The maximum product over **all** heaviest sites defines escape. The Gaussian sign uses two rational gamma bounds and a degree-20 exponential enclosure. Half mass permits a stricter modal comparison raised to the least primitive multiplicity. The optional native search tries linked, above-guard Student and beta trials in range-normalized coordinates. Four integers give family number in this order, location, raw scatter and positive shape parameter. Divide the last three by 2^26, restore the location origin and range and multiply scatter by squared range. The linked probability is below one. Student uses a shape increment, beta uses the second shape. A retained trial passes a rational power comparison or an outward Arb test at 128, 256 or 512 bits, with 512 positive beta terms after the constant. Replay checks the rational trial directly. A different valid trial can be a different valid certificate. This is proof verification, not authentication.
* proof$radial uses a strict rational upper logarithm bound with 4, 12 or 36 terms after binary reduction. The empirical comparison includes constant radii, the two endpoint choices of the split parameter at small splits, and the wider sufficient criterion above one half. The theorem requires nonnegative determinant exponents and proves strict separation from escape.
* proof$block uses three site groups ordered by frequency. The first and last are singleton sites. The remaining sites form the middle group. Lower and upper reference masses follow from rank bounds. A two-interval slope improves the derivative bound. The three proposed (z,c) vectors in eighths of p are (-10,2,6,5), (-8,-2,7,5), (-6,0,8,6). All groups and all rows enter each exact test. No design keys select an answer. After clearing positive factors, degree at most 12L permits exact interpolation. Nonnegative coefficients prove strict finite loss at every shape.
* proof$line$proof$cells is a rational cover of the sample hull for transfer when a critical Student trial meets escape and the exact slice has winners. It records slopes via checkable brackets, the trial height, moments and every leaf. An R verifier recomputes inequalities on the labeled rows. Existing algebraic winner isolation and full comparison are still required.
* representatives gives a list of unions of closed boxes indexed by winner, in coordinates r=1/a, z=a/k, alpha. Each coordinate stores two rational endpoints. The Gaussian has the r=0 face and the z=alpha=1 edge. Critical Student has r=1/A, z=0 and arbitrary alpha. Its canceled source with first shape A-1 cannot lie in the guarded cube. Geometry is that of the indexed law. For finite raw precision multiply mean-one scatter by its mean. See the master for original generator indices outside the cube. Empty list means no fit. NULL leaves the set unresolved.

## Work limits and replay

All added limits are separate uses of existing controls. max_windows caps off-site rows summed over heaviest centers, max_centers caps those centers and separately up to 8 starts per trial family. Proposal search uses at most 64 sites and min(max_refine,160) iterations per start. Numerical failure to propose has no evidentiary effect. The translated test tries length 1 and min(5,max_prefix), subject to max_work charged (12L+1)L per tested length. max_bits screens rational operands and optional enclosure precision. The extra transfer tries powers of ten through one million, at most min(4096,max_pairs) cells total, center depth min(16,max_refine), at most min(80,max_refine) scale subdivisions per cell and at most max_moments orders. No limit represents elapsed time or process memory. A stopped proof retains its independent conclusions.

The verifier accepts version 1 through its original computation path. Version 2 regenerates the bounded proof from the observations and supplied trial, checks exact record identity, then checks geometry, field consistency and any new cell cover. Several kernels are shared. External reference calculations have separate coverage. Neither the numerical proposal path nor a replay alone establishes completeness beyond the stated theorems. The full compact profile and generic isolation algorithms in the master are not implemented here.

---

# Maximizing distributions at the critical guard

This note documents proof version 1. Use §2 of the development audit and the companion note in `inst/attainment.md` for the inherited criteria. Every claim concerns the represented data. The full guarded domain contains the reduced Gaussian, Student, linked, beta and ordinary laws. The lower bound on free shape is the exact sample guard. A bounded joint fit searches a different set.

## Premises

The PN research manuscripts below supply the analytic results. This implementation checks their sufficient hypotheses and derives the numerical implications. It does not establish these analytic inputs from first principles.

| Key | Manuscript file | Premise used |
|---|---|---|
| ER | PNd-Exact-Recovery.tex | §§2–8 and 13, compactness and escape, identifying moments, Gaussian comparison, splitting and reflection |
| CO | PNd-Certified-Optimizer.tex | §5, determinant-weighted comparison to the Gaussian |
| SC | PNd-Symbolic-Certificates.tex | §§2 and 5, critical Student, cutoff and simplex comparison |
| ET | PNd-Exact-Tests-R.tex | §§1–4, weighted geometry, independent multiplier, transfer and face tests |
| AS | PNd-After-Summation.tex | §§7–12, tails, symmetry, tilt and reference probabilities |
| CZ | PNd-Compact-Zero-Tests.tex | §§14–16, critical site comparison |
| CE | PNd-Critical-Equality.tex | §21, critical codimension |
| II | PNd-Isolated-Identities.tex | §11, frequent critical sites |

## Proof aggregation

All rows are retained with their labels. All arithmetic on coordinates starts from the binary value before subtraction, including differences larger than a double. The original diagnostic runs first under its recorded limits. Repeating every row $g$ times multiplies every log likelihood by $g$ and preserves each flat frequency. Divide the site counts by their gcd for an additional canonical pass. Map every original witness to those sites. Intersect valid guard intervals before searching for ties, retaining the witness of the larger lower bound. A proper flat with count $m$, dimension $r$ gives $A=(dm-nr)/(2(n-m))$ if it attains the maximum. All available codimensions $j=d-r$ are checked against $A(A+1)j^2\ge4ps^2$. The complete ties flag is independent of the guard flag.

Write $s=A+p$, $p=d/2$, suppress $(2\pi)^{-np}$ and use the original $n$ for returned NLL values. The affine rank test is exact. With deficient rank choose $\mu$ on the affine hull and collapse the Gaussian normal eigenvalues to zero. The quadratic forms stay bounded while the determinant vanishes, giving an unbounded likelihood. Otherwise the critical guard gives a finite supremum by ER. A strict improvement over the escape level forces attainment by subsequence compactness. Even a finite candidate known to meet an upper bound on escape proves existence, since either there is strict improvement or the candidate itself attains the supremum. An escape equality on its own has no such implication. A finite unattained supremum equals escape. The negative rules here additionally identify critical Student escape through the cited comparisons, or ET transfer on the line.

The original diagnostic evaluates the site and symmetry shells before any other affirmative criterion. It checks exact site counts, off-site radii and orthogonality, or exact central reflection, and the certified rational sides of the cutoffs. The site comparison requires $A\ge1,d\le4$ and the symmetric comparison $A\ge1/2,d\le8$. The existing endpoint tests bracket each threshold at denominator at most 1000. The ER radii and CO one-relation checks also run on primitive counts independently of earlier success. The latter requires $d+2$ equal-mass sites. With $u=\min_i(d+1-2Q_i)>0$, its cost is $n(1/u-1)/2$. Compare to $\eta^2/[2(s+\eta)]$ for $\eta=p/[2(1+p)]$. The projection, spacing, derivative and Gaussian escape tests are strict under their existing hypotheses. For Gaussian escape the rational upper bound on $e$ is strict. The inherited Student witness only gives a weak inequality unless another calculation proves more. Split alone establishes existence. At $A=1/2$ with splitting, ER §8 gives $L_S\le B_X$ and $L_*=B_X$ exactly when $L_*=L_S$. Thus strict improvement excludes that slice.

## Strict separation of Gaussian winners

ER §7 directly covers the original radius test. In the CO tests the actual gap $\eta-s\log(1+\eta/s)=\int_0^\eta t/(s+t)\,dt$ strictly exceeds the implemented threshold since $s+t<s+\eta$ on the interior. Thus a radius outside the comparison interval gives a strict gap even at equality of rational costs. Otherwise the modal Gaussian comparison tends to zero on escape. Indeed ER's uniform row bounds make $q^p H(q)$ uniformly small at zero and infinity, whereas its value at $p$ has a positive minimum over the compact shape box. Modal rescaling therefore stays bounded above and away from zero. Gaussian superlevels are compact by the positive empirical covariance and the trace and determinant decomposition of the empirical quadratic form.

Both successful shell cutoffs give strictly positive log improvement over the critical Student boundary. A positive escaping sequence has a subsequence with limiting non-Gaussian law of shape $A$ by ER §4. The AS symmetric comparison has limiting ratio at most one at zero and infinity and requires Gaussian for finite equality at the higher ratio. In the univariate site shell all off-site rows coincide and the heavy site is unique, so SC gives the result. For the higher-dimensional site comparison CZ bounds the per-row ratio by
$$
 \frac{v^p H(vx^2/[d(1-x)])^{A/s}H(v(1-x/d))^{p/s}}{K_A\sqrt{1-x}},
 \qquad 0\le x<1,\ v>0.
$$
Finite equality at the winning ratio requires Gaussian. As $x\to1$ the uniform row estimate bounds this by a constant times
$(v/(1+v))^p (1-x)^{-1/2}(1+v/(1-x))^{-A}$.
Splitting at $1-x$ and 1 gives a vanishing bound because $A,p\ge1$. Away from 1 the expression vanishes at zero and also at infinity if $x$ stays away from zero. At infinity with $x\to0$ the second radius divided by $v$ tends to one. Bound the first kernel by its central value and use AS §8 to obtain limsup at most one. Thus the Gaussian is unique and separated from escape. The virtual shell arguments below transfer this strict comparison law by law.

## Coordinates, verification and limits

Take individual labeled rows. At any finite maximizing geometry, ET §1 supplies positive posterior weights $w_i\le W=s/A$ in mean-one precision units. Put $U=\sum_i w_i>0$. The two score equations give
$$
 \mu=U^{-1}\sum_i w_i x_i,\qquad
 \Omega=n^{-1}\sum_i w_i(x_i-\mu)(x_i-\mu)^\top .
$$
The mean uses $U$ and belongs to the sample hull. Scatter uses $n$ even when $U\ne n$. For the empirical mean $\bar x$, the cross terms vanish by $\sum_i w_i(x_i-\mu)=0$. Consequently
$$
 \Omega+\frac{U}{n}(\mu-\bar x)(\mu-\bar x)^\top
 = \frac1n\sum_i w_i(x_i-\bar x)(x_i-\bar x)^\top
 \preceq W S_X .
$$
Both terms on the left are positive semidefinite and spanning gives $\Omega\succ0$. This proves the claimed scatter bound without any normalization of the sum of posterior weights.

Jensen gives $\mathbb E T^j\ge1$. Multiplication by the independent mean-one factor in ET §2 can only increase these moments, giving upper bound $(A)_j/A^j$. Use orders 2 through 15 as in ER §5. The Gaussian moments are all one. Student saturates the upper endpoints at shape $A$. A proper outer region alone establishes neither existence nor accuracy.

For the Gaussian the empirical quadratic sum is $nd$ and the NLL is $np(1+\log(2\pi))+(n/2)\log\det S_X$. For Student use the product in the line section with original multiplicities. Isolators and polynomial maps encode exact coordinates. The full Student set is reported only after transfer and exhaustion. Distinct upper-half-plane conjugate pairs give distinct $(\mu,\Omega)$ and thus distinct laws. An exact set carries all five families as coverage. Competing evidence is checked for contradictions.

The verifier compares the original normalized data bitwise, rejects malformed budgets, regenerates the proof using the same bounded kernels and checks the entire record. It also reconstructs covariance and radii from the augmented Gram matrix of the labeled data, independently row-reduces each claimed critical flat, checks its ratio and checks the full winners against the proved slice and transfer. A missing label in a critical closure would strictly increase the ratio, contradicting the upper bound. The verifier shares the computational kernels and the analytic premises. It is not a second implementation of all theorems. Use trusted R objects. The record contains the full observations. A valid partial record leaves unproved fields marked missing in the detailed verification.

Existing guard and window limits apply separately to the original and, if needed, primitive passes. The tie search has its own prefix and work allowances. Limits meter deterministic steps, without a hard elapsed-time or process-memory bound. For proof version 1 there is no general profile optimizer, general basis-mixture solver, generic contour certificate or universal arithmetic decision procedure. A later version may prove more without contradicting an unresolved field.
# Geometry and balanced certificates

This note covers audit §§3–4 and the component extension in audit §5. The manuscript identifiers refer to the audit and its `delivery/papers.sha256`. The analytic premises are ER §§3–4 and 8, CO §5, and AS §§10–12. The implementation is in `R/mle-geometry.R`, with independent finite checks in `tests/mle-geometry.R`.

## Input, bounds and closure

Use the represented binary64 coordinates as rationals. The enclosing procedure has proved affine spanning in dimension $1\le d\le8$. Put $D=d+1$, $p=d/2$, and let $n\le1000$ be the sample size after dividing all site counts by their gcd $g$. The site counts $m_i$ refer to this reduced sample. A site ID represents every one of its labels. The original likelihood is the reduced likelihood to power $g$. Thus all maximizers, strict comparisons, escape comparisons, attainment decisions and the guard are preserved. All sums over labels below use the primitive multiplicities.

Let $v_i=(1,x_i^\top)^\top$, form $V$ from these columns with repeats, and write $r(I)$ for the column rank on a set of labels. The guard satisfies
$$
\frac{2A_X+d}{n}=\max_{\varnothing\ne I\subsetneq[n]}
              \frac{D-r(I)}{n-\lvert I\rvert}.
$$
Indeed, on an affine $a$-flat of mass $m$ the critical inequality rearranges to $2A_X\ge(dm-na)/(n-m)$. The point bound is positive. For a maximizing set the numerator in the rank formula is positive, so adjoining even one omitted label in its span strictly improves the ratio. All maximizers are full closures. This also justifies testing only distinct sites and using the gcd reduction.

For $T=(VV^\top)^{-1}$, $K=V^\top TV$ is a symmetric idempotent matrix of trace $D$. Centering the last $d$ rows makes the Gram matrix block diagonal with blocks $n$ and $nS_X$. Hence $l_i=K_{ii}=(1+2Q_i)/n$. For $U=\max_i l_i$, a principal block $K_{II}$ has rank $r(I)$ and eigenvalues in $[0,1]$. It follows that
$$
 D-r(I)\le D-\operatorname{tr}K_{II}=\sum_{i\notin I}l_i\le(n-\lvert I\rvert)U,
 \qquad A_X\le(nU-d)/2.
$$
The implementation keeps this numerical upper bound even when the component budget is insufficient. The left equality holds exactly when $K_{II}$ is idempotent. By $K^2=K$ this means the crossing block vanishes, since its product with its transpose is zero. Right equality requires maximal leverage on every omitted label. Therefore equality for the guard holds exactly when one can omit a nonempty proper union of all-maximum connected components of the nonzero-entry graph of $K$. All such complements are returned, with dimension one less than the trace on the retained components.

### Computing the partition without a dense matrix

Any direct sum of column spans makes $K$ block diagonal. To see this, choose coordinates adapted to the summands. The Gram matrix is block diagonal, and the projection is invariant under any invertible row transformation. Conversely, on a block diagonal projection each block has rank equal to its trace, and the sum of ranks is $D$, giving a direct sum of the corresponding column spans.

Expand every column in a single fixed basis and join it to each basis member with nonzero coefficient. Every component is spanned by its own basis members and these disjoint basis subsets form a direct sum. Any direct sum partition must preserve each edge, by uniqueness of the expansion. This gives precisely the finest direct sum, the projection graph components and the basis-exchange components. Every edge permits an exchange and no exchange crosses a direct sum. Repeated labels at a site necessarily stay together. The code in `.pms_components` uses an exact square inverse with pivoting. At most $D$ blocks exist, hence at most $2^D-2\le510$ proper nonempty complements need enumeration. On a simplex each site is its own block. On a line with at least three sites every pair of sites can be exchanged using a third site, so the graph is connected.

### Search and incomplete work

The search in `.pms_ties` starts from a valid legacy lower witness, retaining all tied heaviest sites. The old strict point-cover proof suffices when it applies. An $a$-flat must leave at least $d-a$ labels outside. The legacy cyclic and block rank bounds refine this ceiling. A dimension can be removed if its value ceiling is strictly below the current lower bound. When the guard is known, it must also leave the integer count $n(d-a)/(2A_X+d)$ outside.

At a prefix of $k$ independent augmented columns maintain its complete closure. Subtracting the first site and then eliminating a nonzero pivot per additional site represents the quotient. Every nonzero ray modulo that span describes exactly one $k$-flat extension. The signed ratios to a first nonzero coordinate identify the ray over the rationals. Its mass adds all labels on that ray. The value increases strictly in mass at fixed dimension, so it suffices to inspect all extensions tied for the largest mass at this prefix. Retain every tie at the current lower bound, discard earlier witnesses on a strict improvement and deduplicate by sorted full closures.

For any target closed flat choose its lexicographically first independent basis by greedily inserting the first site outside the current span. The whole ray of each chosen site is inside the target, so the ray's first member is that chosen site. Its increasing prefixes are visited unless the target dimension has already been ruled out. This proves exhaustion on completion. The line path uses all heaviest sites directly.

A stopped search with equal lower and upper bounds proves the guard and returns the encountered critical closures. Otherwise only a lower witness and bounds are certified. A stop never supplies absence of further ties. Independent earlier strict ceilings remain usable. The public verifier repeats the search from the original input and checks reported ranks and masses by a different elimination on each retained set.

## Split geometry and Student weights

At $A_X=1/2$, $D\lvert I\rvert/n\le r(I)$ for every set. A tight set splits exactly when its complement is also tight, by adding their ranks. Test this on a complete list only. If every tight set splits, every component is tight since the rank inequalities on the direct summands sum to equality. Conversely any split is a union of components. Thus grouping labels by their common membership in the complete tight list recovers the blocks. More than 510 proper tight sets precludes this split condition.

ER §8 gives attainment in this case. For $c$ blocks the sufficient count test is $3c\ge d+3$. Indeed a positive balanced vector $t$ normalized to sum one in each block satisfies $t_i\le D/n$, so
$$
 E=\sum_C\left(\sum_{i\in C}t_i^2\right)^{-1}\ge cn/D.
$$
At the count threshold equality in every block would force every $t_i=D/n$, hence $c=D$, impossible when $3c=d+3$ and $d\ge1$. The strict perturbation in ER §8 requires $3DE>n(d+3)$.

A second sufficient test constructs rational balanced weights. For constant leverage within a block the uniform weights work by its rank identity. In a rank-$k$ block with $k+1$ sites each basis omits one site. Under reference probabilities proportional to squared determinant the omission probability at site $i$ is $1-m_i l_i$. Multiplication by the product of label weights, constant within each site, changes the relative omission probabilities by factors $1/t_i$. The target omission probability is $1-m_iD/n$. Hence choose weights proportional to their reference-to-target ratios. After normalization, verify all labels exactly by
$$
 t_i v_i^\top\left(\sum_j m_j t_j v_jv_j^\top\right)^{-1}v_i=D/n .
$$
The derivative of the determinant gives these inclusion probabilities. Positivity, the marginal equations and the strict effective-count comparison are all required. If this construction is unavailable, the count test still applies. There is no general algebraic balancing solver. Split geometry alone proves existence. The open simplex of critical Student fits is globally optimal only under the further equality in ER §8.

## Balanced Gaussian certificate

Use this rule only at $A_X=1/2$. Define $s=D/2$, $\eta=p/[2(1+p)]$, and $P^0_B=\det(V_B)^2/\det(VV^\top)$ on labeled bases. Cauchy–Binet gives normalization, including repeated labels. The generating determinant $\det(V\operatorname{diag}(z)V^\top)/\det(VV^\top)$ gives means $l_i$ by one derivative. For distinct labels two derivatives give $l_i l_j-K_{ij}^2$ by differentiating the inverse. On the diagonal indicators square to themselves. Thus the second moment matrix of the basis indicator $e_B$ is
$$
 M=L+ll^\top-K\circ K,\qquad L=\operatorname{diag}(l).
$$
With $b=(D/n)\mathbf 1-l$, solve $Mc=b$. Then $P_B=P^0_B(1+c^\top e_B)$ has the target marginal $D/n$ on every label. The sum is one since $\mathbf 1^\top M=Dl^\top$ and $\sum_i b_i=0$.

For site rows $U_i=(l_i,\operatorname{vech}(v_i v_i^\top))$ and $W_i=(l_i,-\operatorname{vech}^*(Tv_i v_i^\top T))$, double the off-diagonal terms only in the starred array. The paired product equals $l_i l_j-K_{ij}^2$ by the trace identity. With $F=\operatorname{diag}(m_i)$ and $L$ now over sites, substitution of $y=W^\top F c$ yields
$$
 (I+W^\top F L^{-1}U)y=W^\top F L^{-1}b,\qquad c=L^{-1}(b-Uy).
$$
The order is $1+D(D+1)/2\le46$. Exact elimination allows free variables set to zero. The code checks both equations, zero mean, and independently recomputes the original labeled residual using $v_i^\top T(\sum_jm_jc_jv_jv_j^\top)Tv_i$ for the entry of $(K\circ K)c$. The greedy check repeatedly takes the least-cost site still outside the span by an exact rational minimum. This gives the minimum basis sum by exchange. For negative costs one may add the same constant to every cost, changing every basis sum equally. Use the original costs to check $\min_B(1+\sum_{i\in B}c_i)\ge0$.

For a nonnegative proposal the CO §5 discrepancy is
$$
 \frac n2\left(\sum_B P_B^2/P^0_B-1\right)
 =\frac n2 c^\top Mc=\frac n2\sum_i m_ic_i b_i .
$$
The CO marginal penalty vanishes. Equivalently Jensen for the determinant with weights $P$ cancels the $s$-weighted sum of log weights in the modal bound, leaving at most $n/2$ times relative entropy. Applying $\log u\le u-1$ gives the displayed discrepancy. This remains valid at zero proposal masses by continuity. An inconsistent system, negative multiplier or excess discrepancy rejects the proposal only.

The sufficient cutoff is $\eta^2/[2(s+\eta)]$. The loss $g=\eta-s\log(1+\eta/s)$ is its strict upper bound by integrating $t/(s+t)$ over $[0,\eta]$. CO §5 therefore proves a unique Gaussian and a uniform strict gap for any fit with a modal radius outside the comparison interval. For fits entirely inside, CO bounds them by the Gaussian at the same modal geometry. The transformation to modal units stays bounded above and below by positive constants. Indeed the row bounds in ER §3 give uniform decay of $q^p H(q)$ at both ends in mean-one units, while $H(p)$ has positive minimum by compactness and continuity. Thus an escaping geometry still escapes in modal units. Gaussian likelihood then tends to zero by spanning and the empirical quadratic decomposition. This proves separation from escape as well as uniqueness.

## Reference Student exclusion

For $A_X>1/2$ set $s=A_X+p$, $\gamma=1-1/(2A_X)$ and $r_i=(s-nl_i/2)/\gamma$. Nonnegativity requires that the projection upper bound be sharp. Test constancy on each projection component. Every basis uses exactly the rank of that component there. Consequently every AS §10 feasible pair has the same component sums of $r$. Zero components are forced zero, and the reference distribution is positive on every basis. In the logarithmic equations the log ratio to squared determinant is constant and the variations sum to zero on each positive component. This verifies the support and equations for the unique pair, so $P=P^0$. AS §§11–12 then give exact fixed-law reduction and place every finite Student fit strictly below the larger of the Gaussian and critical Student endpoints. This rules out the whole finite Student family. It does not decide which of the remaining laws wins.

## Resource accounting and tests

| Stage | Unit and decision on exhaustion |
|---|---|
| Projection | Charge $G(G-1)/2$ unordered distinct-site pairs before the nonsimplex graph calculation, where $G$ counts sites. Skip this proof when over `max_pairs`. The numerical upper bound and direct simplex and line identities survive. |
| Additional tie search | Charge one prefix to `max_flats` and $G(d-k+1)k^2$ to `max_work` before processing a prefix of size $k$. This is separate from the existing legacy budgets. |
| Basis proposals | Charge $n$ primitive labels against `max_basis`. Zero `max_bits` also disables these proposals. Fixed small Gram, rank and Student marginal checks are geometry arithmetic. The packed system has a separate integer-width check below. |
| Decisions | The certificate records projection, work, witnesses, available balance and proposal fields, and the unfulfilled budget names. Independent proofs, including the component count, remain valid on any proposal stop. |

For the packed system let $v,t,h,u,w$ bound the larger bit length of numerator and denominator for the entries of the design, its image under $T$, leverage, $(U,b)$ and $W$ respectively. An entry of a rational cross product has at most $G(u+w+10+h)+12$ bits per integer by a product denominator and a sum of at most 1000 terms. A simultaneous denominator has at most $2v+2DGt+3Gh+10$ bits by using one dyadic denominator for the design, all image denominators twice, all leverage denominators twice, all leverage numerators once, and $n$. The first width $H$ is the larger of the entry bound and this denominator bound plus $u+w+h+32$, allowing also the magnitudes of partial sums. Require $4H\le$ `max_bits` before forming the cross products.

For the resulting augmented matrix with entry width $b_0$ and least common denominator width $h_0$, a minor of its integer scaling has at most $J=k(b_0+h_0+6)$ bits for order $k\le46$, by the determinant expansion. Each reduced pivot row and residual entry is a ratio of such minors by Cramer's rule on the chosen pivot columns. Normalization, multiplication and subtraction involve at most four such widths. The solution shares a single pivot determinant denominator. The original simultaneous denominator and this determinant also control the sums for the residuals and cost, since those terms are linear in the solution. Require $4J+4H\le$ `max_bits` before elimination. These conservative preflights bound the optional large rational products, with no wall-clock or RAM guarantee.

The tests independently compare all closures, dimensions, split status and guards on 535 spanning planar multisets using integer areas. They enumerate the labeled triple probabilities on the six-row example and check the normalizer, marginals, minimum multiplier and cost. Other checks cover the curve, the 15-tie simplex and its order changes, 510 ties at the dimension limit, direct-sum reference success and failure, apex sizes through 100, a four-dimensional effective-count success and a split-only case, inconsistent and negative proposals, affine changes including subnormal coordinates, replication, budget edges and tampering. The audit `basis.py` skew and five-space computations are exercised only as direct linear-system checks outside the deployment guard.
# Additional guarded-likelihood certificates

These notes cover audit §5 and `R/mle-rules.R`. The analytic premises use the manuscript keys in the audit and its `delivery/papers.sha256`. The computations below establish their applicability to encoded samples. The unit tests use GMP on integers and rationals. The only interval calculation in these rules is the simplex log comparison.

## Inputs and replay

Start with the represented binary64 data, affinely spanning in dimension $1\le d\le8$. Verify the guard, frequencies and site order, exact empirical half squared radii $Q_i$, critical site sets and the scope of any exhaustive search before using these rules. Divide counts by their common divisor. This preserves frequencies, guard and the ordering of all likelihoods and limits, since the original likelihood is the corresponding positive integer power. In this note $n$ is the primitive total, $m_i$ its site counts, $p=d/2$, $A=A_X$, $s=A+p$, and $(u)_h$ denotes a rising factorial. A normalized proof index refers to a distinct site, never a position among replicated rows.

The rule evaluator receives these recomputed quantities from the public calculation. Its inputs contain no decision or free proof parameter from a certificate. Replay recomputes the comparisons, the applicability of each theorem, all polynomial coefficients and the claimed consequences. A simplex is recognized by the proved spanning rank and $d+1$ sites. For that case the face reports number the representative omissions of one, two, and successively more minimum sites in canonical order. Other face reports refer to the supplied geometry list. The codimensions in `first` and `second` indicate where the corresponding dimension inequalities hold. The `possible` field restricts them to actual or conservatively possible critical codimensions.

## Uniform and sample-specific nonattainment

AS §10 assumes $A>1/2$. Put $\nu=1/(2A)$ and $\gamma=1-\nu$. Its feasible pair obeys $n\pi_i/2+\gamma r_i=s$ on labeled rows, where $\pi_i$ is the inclusion probability in an augmented basis. Summing gives $\sum r_i=nA$. For a critical flat of codimension $j$, there are $nj/(2s)$ outside rows. Every basis uses at least $j$ outside rows, and their inclusion probabilities are at most $2s/n$ each. All must saturate, so $r_i=0$ off this flat. The theorem places the supremum $S$ of Student at $A$ exclusively at escape. In particular no finite fit on this slice can be global, whether or not $S=B_X$.

Take
$$
Y_z(x)=\frac{x+2z-p}{(x+z)^2},\qquad
H_z(x)=\frac{1}{(x+z)(x+z+1)},\qquad
a_z=\frac{\gamma(A+z)}{A+z-\nu(A+c)}.
$$
For $-A<z\le p$, $c>-A$ and $A+z>\nu(A+c)$, AS §10 gives a sufficient condition using a sum of consecutive translates of
$$
 -1/x+\sum_i\left[f_iY_{z_i}+(s f_i-a_{z_i}R_i)H_{z_i}
                 +(a_{z_i}-1)R_iH_c\right].
$$
Here $i$ indexes groups of equal tilt, $f_i$ is the group's primitive fraction and $R_i$ is its sum of $r$ divided by $n$. The formula follows by grouping the labeled sum. If the translate sum is nonnegative for every $x\ge A$, the supremum equals $B_X=S$ and every finite fit in all five families loses strictly.

### Fixed thresholds

Take $z=c$ on the flat and $z=q<c$ elsewhere. Then $a_c=1$, the off-flat fraction is $\lambda=j/(2s)$ and the on-flat group has $R=A$. The comparison reduces to
$$
 -1/x+\lambda Y_q+(1-\lambda)Y_c+(j/2)H_q+((d-j)/2)H_c.
$$

| Non-point witness | $A_0$ | $c$ | $q$ | Consecutive terms |
|---|---:|---:|---:|---:|
| $d=2$, $j=1$ | $25/8$ | $21/40$ | $-93/64$ | 15 |
| $3\le d\le8$, $j=1$ | $7d/4$ | $j/2$ | $-d/j$ | 1 |
| $3\le d\le8$, $2\le j<d$ | $3d/2$ | $j/2$ | $-d/j$ | 1 |

The strict tilt inequalities hold at each threshold and persist since $A+q-1/2-c/(2A)$ is increasing. For fixed $x\ge A\ge A_0$, $\partial_zY_z=2(p-z)/(x+z)^3\ge0$, and $\lambda$ decreases with $A$. Thus the expression at $A_0$ is a pointwise lower bound. To check it over the half-line, set $x=A_0+t$ and multiply each term by the common positive product over all shifts of $x(x+c)^2(x+c+1)(x+q)^2(x+q+1)$ at that shift. Its factors have strictly positive constant terms. For block length $L$ the numerator has degree at most $7L-1$. The test recovers this polynomial by exact forward differences at $7L$ consecutive nonnegative integers. Every coefficient through degree $7L-3$ is positive and the last two vanish in all 28 cases. This interpolation is independent of the companion program's polynomial-product recurrence. The test also probes the code at and below each threshold.

For a critical point use II §11 at $A\ge3/2$. One verified witness suffices. Alternatively, if every possible critical dimension passes, at least one witness must pass even with incomplete enumeration. This establishes the planar result at and above $25/8$ independently of witness selection.

### Rank and three-group tests

For a set of labels with fraction $\beta$ and augmented rank $k$, summing the feasibility equations and using the upper bound $k$ on its expected basis count yields
$$
 R\ge r_0=\max(0,(s\beta-k/2)/\gamma).
$$
Assign $c$ inside this group and $q<c$ outside. The coefficients of $H_c,H_q$ are respectively $b(R)=s\beta-R+(a_q-1)(A-R)$ and $p-b(R)$. The slope in $R$ is $a_q(H_q-H_c)>0$. Substitution of $r_0$ is a lower bound. The implemented candidate uses all labels at a heaviest site, $k=1$, $d=2$, $c=1$, $q=-3/4$. No search over arbitrary subsets is assumed.

Every simplex basis uses one label per site. Consequently $R_i=(s f_i-1/2)/\gamma$ exactly. For a triangle, sort by increasing multiplicity and use $z=(-1,-3/8,7/8)$, $c=7/8$. Include the entire last sum of the AS expression in the coefficient of $H_c$. Both candidates explicitly test admissibility. With $x=A+t$, multiply by $x\prod_i(x+z_i)^2(x+z_i+1)$, which is strictly positive for $t\ge0$. Direct rational multiplication gives the numerator in ascending powers. Nonnegative coefficients prove the claim with one term. A failed test supplies no opposite conclusion.

## Student boundary and cutoff eligibility

For a critical $r$-flat set $j=d-r$. Its mass must equal $n-nj/(2s)$, an integer from $r+1$ to $n-j$. A critical point must have a heaviest count. With incomplete geometry these tests give a superset of possible codimensions. Each of the inequalities
$$
 2A^2j\ge r(2A+r),\qquad r\le A\min(j,4)
$$
suffices on its own at that flat by ET §4. If they cover the superset, coverage is proved. Otherwise a non-simplex needs a complete list for the additional moment route.

A remaining critical flat has independent distinct sites exactly when there are $r+1$ of them, by the already verified affine rank. Use their **full-sample** frequencies $f_i=m_i/n$, $b=\sum_{i\in F}f_i$ and $v_i=1/(2f_i)-1/(2b)$. The on-flat determinant is proportional to the product of the site weights. ET §4's exchange condition orders admissible weights $w_i$ by frequency. Then $u_i-v_i=(1/b-w_i)/2$ has zero weighted mean and the same weak order as $v_i$ after ordering equal frequencies by weight. The tangent bound at $v_i$ and the nonnegative weighted covariance of $h v_i^{h-1}$ with $u_i-v_i$ imply $\sum f_i u_i^h\ge\sum f_i v_i^h$. It therefore suffices to check
$$
 (1-b)(s)_h+\sum_{i\in F} f_i v_i^h\ge(p)_h,\quad h\ge2 .
$$
Once $(1-b)(s)_h\ge(p)_h$ it suffices forever since the ratio increases by $(s+h)/(p+h)>1$. A short prefix cannot prove success. Where no other theorem covers a required failure, the rule stops without promoting the full boundary.

On a simplex with minimum count $m$, $s=n/(2m)$ by comparing omitted masses with the number of omitted sites. Equality requires every omitted count to be minimal. For ET §4 a single representative per possible number omitted suffices by symmetry. At $A>1/2$ SC §5's success for one minimum omission covers that face and all its subfaces. By symmetry this gives the Student escape conclusion even apart from the all-flat ET argument.

ET §4 coverage identifies $B_X$ with the critical Student **escape** value, and with $S$ itself when $A>1/2$. The eligibility field states which cutoff theorem applies. It reports no numerical cutoff.

| Value | Scope |
|---|---|
| `ET4_all` | ET §4 covers all flats and $A>1/2$, so AS §10 excludes the exceptional Student slice. |
| `ET4_except_student_at_guard` | ET §4 covers all flats but may leave Student at $A$ for separate analysis. |
| `SC2_all` | SC §2's first inequality holds throughout and either $A\ge1/2$ or $d=1$. |
| `SC5_all` | SC §5 supplies the triangle cutoff regardless of the separate boundary proof. |
| `unknown` | These eligibility tests have not certified a scope. |

The quantified trace test of ET §5 and general compact cutoff construction are outside these low-cost comparisons. Student escape alone implies neither a full-model tie nor attainment.

## Gaussian and Student comparisons

### The simplex ratio

Write $G$ for the empirical Gaussian likelihood. On a simplex at $A>1/2$, let $\rho=A-1/2$, $K_A=\Gamma(s)/\Gamma(A)$ and $h_i=m_i-m$. Then $s f_i-1/2=h_i/(2m)$ and $y_i=As h_i/(\rho m_i)$ for $h_i>0$. SC §5 gives
$$
 \frac1n\log(G/S)=s\log s-p-\log K_A-\tfrac12\log A
                  -\sum_{h_i>0}\frac{h_i}{2m}\log y_i.
$$
Exponentiating after multiplication by $2m$ yields
$$
 e^{dm}(G/S)^{2m/n}=\frac{s^n}{A^m(K_A^2)^m\prod_{h_i>0}y_i^{h_i}}.
$$
Each site contributes separately, including repeated values. For even $d$, $K_A=(A)_p$ by gamma recurrence. In particular the triangle denominator has $A^{3m}$. Bound $e$ below by $E=\sum_{k=0}^{20}1/k!$ and above by $E+1/(20\cdot20!)$ by bounding the tail ratios by $1/21$. The tests reconstruct both constants independently. The entire power comparison is rational. For odd $d$ or an inconclusive or too-costly power comparison, evaluate the displayed log expression from exact fractions with 192-bit FLINT Arb enclosures and restore the caller's precision. The dyadic lower endpoint must be strictly positive or the upper endpoint strictly negative. Overlap proves neither sign.

When $G>S$, a separate proof $B_X=S$ gives strict full attainment. This boundary proof is automatic for $A\ge d-1$ by the second dimension test. In particular it holds on triangles for $A>1$. When $G<S$, the Gaussian loses even without identifying $B_X$, since $S$ is a submodel supremum. This comparison alone does not exclude all other finite fits. The tetrahedron $(1,2,2,2)$ has $K_A^2=225\pi/64$ and the separate bounds $e<11/4$, $\pi<22/7$ give $(G/S)^{2/7}>403368/366025>1$. For $(2,3,3,3)$ the ratio is positive on the log scale but the implemented boundary tests do not suffice, so this comparison supplies no strict conclusion.

For simplex data the determinant-squared reference distribution includes each label at site $i$ with probability $1/m_i$. It gives feasible nonnegative $r$ constant within that site, with zero forced at each minimum site. Every feasible difference sums to zero within each site. The AS §10 logarithmic conditions hold since the basis log ratio is constant and the supported $r$ terms cancel site by site. Thus $P=P^0$. AS §§11–12 imply that every finite Student law is strictly below $\max(G,S)$ for $A>1/2$. This excludes the **entire** Student family independently of either ratio sign. The broader component criterion is handled in the geometry stage.

### Virtual site comparison

For $d\le4$ and $A\ge1$, use the proved positive endpoint of row $d+8$ of `.pna_cuts` with virtual frequency $A/s$. CZ §16 gives strict decrease of
$$
 \log R_1=p\log s-p+\log\Gamma(A)-\log\Gamma(s)+\tfrac12\log(s/A)
$$
in $A$. The frequency is strictly increasing, so comparison at or below the positive endpoint proves $R_1>1$. The existing rational endpoint checks in `tests/attainment-cutoffs.R` verify its sign. There is no interpolation and no negative conclusion from a failed virtual test, even for a frequency denominator above 1,000.

For a simplex $Q_i=1/(2f_i)-1/2$ and $1/(2s)\le f_i\le A/s$. This gives $p/(2A)\le Q_i\le s-1/2$. Other inputs must pass both bounds explicitly. The intermediate ER §7 support reduction is valid at $b=A\ge1/2$ under exactly these bounds. Writing $c_i=f_i(s-1/2-Q_i)$, one has $c_i\ge0$, $\sum c_i=A-1/2$ and $A c_i/[s(A-1/2)]\le f_i$. The two weighted groups therefore have total fractions $A/s,p/s$. Their normalized support bound is the score on an auxiliary simplex of frequencies $A/s,1/(2s),\ldots,1/(2s)$ for the same law. By ER §2 that score is bounded by the same-law supremum there. Equivalently SC §5 balancing compares a simplex directly to these starting frequencies. The auxiliary simplex obeys CZ §16's critical-site geometry. The positive shell comparison and the strict escape argument in audit §2 exclude both finite non-Gaussian fits and non-Gaussian limiting laws at the optimum. The argument transfers because the bound holds law by law, and ER §4 forces a non-Gaussian limiting law on positive escape. The full conclusion is the unique empirical Gaussian and strict separation from escape. This uses the intermediate reduction even when $A>1$, outside the range of ER §7's final theorem.

### Gaussian directions

For $d_j=\sum_i f_iQ_i^j-(p)_j$, ER §6 gives $B(b)=\sum_{j\ge2}d_j/[j(b+p)_j]$. The first nonzero coefficient at order $m$ satisfies $(b+p)_m B(b)\to d_m/m$. Indeed the remaining terms vanish by domination by the absolutely convergent series at $A$ after multiplication by $(A+p)_m$. A positive first coefficient excludes the Gaussian. Once $d_j\le0$ and $\max Q_i\le p+j$, the bound $\sum f_iQ_i^{j+1}\le(p+j)\sum f_iQ_i^j$ ensures that all later coefficients are nonpositive. If there have been no positive coefficients, further directions cannot improve this sufficient test.

For a finite test use $K=N+1$, require $d_K\le0$ and $\max Q_i\le p+K$, and evaluate $b$ at the guard and the admissible members of $8,4,2,1,16,32,64$. The tail after $N$ is bounded below by $-c_K(1+(b+p)/K)/b$, since $c_j=(p)_j/(b+p)_j$ gives $c_j-c_{j+1}=bc_j/(b+p+j)$ and $1+(b+p)/j$ is decreasing. Initialize
$$
 v_K=-(p)_K(1+(b+p)/K)/b,\qquad v_j=d_j/j+v_{j+1}/(b+p+j).
$$
Unrolling shows that $v_2$ is this lower bound on the series including its truncation, scaled by $(b+p)_2$. A strictly positive value gives an improving beta direction. A failed direction gives no proof of Gaussian optimality. An exclusion supplies no attainment proof.

## Arithmetic limits and checks

All scalar guard comparisons and fixed coefficient preparation use exact small fractions in the prescribed sample domain. The bit tests below use conservative widths for optional products and polynomial arithmetic. They do not bound wall time or total memory. Define $b(x)$ as the sum over components of numerator and denominator binary lengths, counting zero with one bit.

| Stage | Meter and effect |
|---|---|
| Thresholds and dimensions | Rational comparisons only. The 15-term uniform block is verified offline in the tests. |
| One-term tilt polynomial | For $k=2,3$ groups, let $u=A+z$, $v=A+2z-p$ and let $h$ be the vector of final $H$ coefficients. Require $2[b(A,u,u,u+1,v,f,h)+32]$ bits. Each coefficient expands into fewer than $2^{14}$ signed products of sublists. Clearing all input denominators bounds each term by the product of the corresponding integer sizes. The second factor allows an unreduced cross product. Failure records `tilt_bit_limit`. |
| Independent-site prefix | Per required flat the highest order is `max_prefix`, including the successful first-term-only order. Charge $64(k+3)(h+1)$ bits at order $h$ on $k$ sites. Each power factor, including $v_i=n(\sum_F m-m_i)/(2m_i\sum_F m)$, takes at most 48 bits for numerator and denominator together under $n\le1000$, $h\le1024$. The allowance includes sums and comparison products. A bit or order stop leaves this prefix unproved. |
| Simplex ratio | The power charge is $n b(s)+m[b(A)+b(K_A^2)+d b((E_-,E_+))]+(\sum h_i)b(y)$. This bounds both products and their cross multiplication. The fixed-precision fallback requires at least 192 bits of budget. Failure leaves the ratio unresolved. Neither route changes the independent AS exclusion. |
| Directions | `max_direction` caps $N$ and the first-coefficient search. One additional moment tests the tail. Lower $K=N+1$ to at most $\lfloor\texttt{max\_bits}/(2[b(Q)+80])\rfloor$ if necessary, retaining smaller proofs. If $K<2$ no search is possible. If $K=2$ only the second moment can succeed. |

For the last bound, write $D=\prod_i\operatorname{den}(Q_i)$. A moment difference at order $j$ has denominator dividing $n(2D)^j$. For $b=r/t$ in lowest terms use $t\le2000$, $r\le8000$ and $2r+t(d+2j)<2^{19}$ through $K\le65$. The recurrence denominators all divide
$$
 n(2D)^K K!\,(2r)\prod_{j=2}^{K-1}(2r+t(d+2j)).
$$
Together the extra factors add at most $27K$ bits beyond $K b(Q)$ for $K\ge3$. The radii obey $Q_i\le(n-1)/2$ by the empirical projection diagonal bound. Thus moments grow at most as $500^K$, and $1/b\le2000$. The scaled partial values have magnitude below $2^{9K+16}$. The remaining allowance and factor of two cover temporary cross products. The two-moment-only calculation fits the same charge directly.

## Evidence map

All entries refer to `tests/mle-rules.R` unless another path is shown. The companion checks named below are independent research references. The installed package requires no Python.

| Source and implementation | Checks |
|---|---|
| AS §10, II §11, `.pms_uniform` | Exact interpolation of all 28 non-point thresholds, both sides of each boundary, and triangles at $25/8$ and $13/4$. Compare `tilts.py`. |
| AS §10, `.pms_tilt_rank`, `.pms_tilt_simplex`, `.pms_tilt_poly` | $71,8,8,15$ gives $r_0=224/95$ and $a_q=627/452$. The seven grouped and two rank gains use the full sample formulas. Ten independent evaluations verify each degree-at-most-nine grouped numerator. Compare `rank_tilt.py` and `simplex_tilts.py`. |
| ET §4, SC §§2, 5, `.pms_prefix`, `.pms_faces` | The 53-site moment curve, order-four completion, premature order and width stops, partial enumeration, minimum-site subfaces and unresolved boundary controls. Compare `faces.py`. |
| SC §5, AS §§10–12, `.pms_ratio`, `.pms_rules` | Rational $e$ endpoints, strict triangle and tetrahedron, independent tetrahedron bound, restored precision, guard-only and full Student exclusions, negative ratio with unresolved attainment and incomplete proof controls. Compare `faces.py`, `counter_triangles.R`. |
| ER §§2, 4, 7, CZ §16, `.pms_rules` | Positive side of the virtual cut, failed comparison, five-site nonsimplex and perturbed radii, and an independent four-dimensional example with virtual frequency $731/2139$. Compare `radii.py` and the existing cutoff tests. |
| ER §6, `.pms_direction` | A zero second difference with positive third difference, explicit direct summation of the order-32 beta bound at $b=8$ with negative second difference, short order and disabled direction controls. Compare `radii.py` and the line grid. |
# Critical Student calculations on the line

## Scope and source map

The analytic premises are ET §§2–3, SC §2, AS §10, and ER §13, in the source notation of the audit. The calculations below specialize those premises to the stored data. They do not reprove the analytic theorems. Source paths are relative to the package.

| Source rule | Implementation | Reproduction and checks |
|---|---|---|
| SC §2, critical Student and escape heights | `R/mle-line.R`, `src/mle_line.cpp` in `Data` and `Trial` | `tests/mle-line.R` checks the seven-row trial, direct likelihood at the two successful transfers and the extra SC example. |
| ET §§2–3, all five families | `Transfer` | The R test recomputes all the rising factorials, denominators, gap inequalities and final excesses. It also cuts the second proof off one order early. |
| SC §2, admissible two-cycles | `Cycles`, `Sturm`, `Root`, `Stationary` | The R test clears the score denominators directly in the quotient, evaluates signs at rational endpoints, checks coverage by degree on both fixtures, tests repeated fixed points, a genuine pole and a failed first separator. |
| ER §13, lower cardinality | `Reflection` | The 64-row test checks the strict bound, scale change and loss of symmetry under perturbation. |
| SC §2, AS §10 and combination of proof fields | `Result` and `R/mle-set.R` | The tests separate a submodel optimum from full transfer, exercise resource stops and challenge replay with deleted winners, altered coefficients, bounds, counts, limits, data and premises. |

The internal caller passes primitive sorted rows, with gcd normalization done once. If the original sample repeats this one t times, every likelihood is raised to the same positive integer power t. The same holds for the escape supremum. The guard, maximizing laws and all strict or weak comparisons are unchanged. Normalization does not supply the original sample's NLL. The public NLL uses the original rows and count. Binary64 input is converted with GMP's exact rational conversion before differences, midpoints, products or comparisons. The wrapper checks the supplied guard against the one independently formed on the line whenever this arithmetic has completed.

## Height and trial

Write n for the primitive row count, m for the largest site count, N = n − m, A = m/(2N), p = 1/2 and s = n/(2N). A spanning line has at least two sites. The only critical flats are sites with count m. In suppressed units the Student likelihood is

\[
 L=(K_A/A^p)^n\Omega^{-n/2}
   \prod_i(1+(x_i-\mu)^2/(2A\Omega))^{-s m_i}.
\]

Therefore its increasing positive power \(H=(L/K_A^n)^{2N/n}\) equals

\[
 H=\frac{2^n(A\Omega)^m}
 {\prod_i((x_i-\mu)^2+2A\Omega)^{m_i}},\qquad
 H_e=\max_{m_c=m}\prod_{x_i\ne c}
 \left(\frac{2}{(x_i-c)^2}\right)^{m_i}.
\]

The second expression follows from SC's exact escape formula. The rank condition holds because a critical site has dimension zero. A finite trial at or above this height proves full existence. Strict improvement forces a finite maximum by compactness. In the other case the trial itself is a full winner if the full supremum equals escape. This reasoning alone does not certify a full tie. At A > 1/2, AS §10 instead excludes every finite critical Student fit as a maximizer of its slice.

For example, on the seven rows −1, 0, 0, 1000, 1001, 1002, 1003, the best tested geometry is (1001, 1). Its H is 50000/33957917999679651960521. The escape height is 1/31626817006035376125000, so their ratio exceeds 46567. This route leaves the full maximizing laws undecided.

## From the trial to full transfer

For the best trial the ET lower bound satisfies \(R_0^{2N}=A^N H\). Put \(\ell=(n-h)/n\), with \(m\le h<n\), and let \(D_h\) be the minimum difference between rows h indices apart. Each such difference is positive. Every center has at least n − h distances at least \(D_h/2\), because any h + 1 strictly closer observations would contradict the definition of \(D_h\). If more than h radii are less than Q, then \(z=D_h^2/(8\Omega)<Q\). With \(C^2=(A+1)/A\), the ET upper envelope is at most \(C\sqrt{8z}(1+z/s)^{-s\ell}/D_h\). The derivative of its logarithm is \(1/(2z)-s\ell/(s+z)>0\), since \(2s\ell\le1\). Thus the rational check

\[
 \left(\frac{8C^2 Q}{D_h^2\eta^2}\right)^N
 (1+Q/s)^{-(n-h)}< A^N H
\]

excludes such a violation throughout the ET high-likelihood region. A violation would be open in the compactified radii, so the count persists on its closure.

For those n − h radii, each ET factor is at least \((s+k)/(1+(s+k)/Q)\). Bounding the lost fraction of the product by the sum of the individual deficits gives \(B_j=\ell(s)_j(1-(js+j(j-1)/2)/Q)\). The implementation updates \((s)_j/(p)_j\) and checks every required inequality. The second order is strict. Higher orders may equal the target. The accumulated excess starts at \(1/s+p/(s(s+1))-1/A\) and adds \(\ell(1-(js+j(j-1)/2)/Q)/(s+j)\). Only a positive excess after all mandatory checks passes. The early break when even \(\ell(s)_2\le(p)_2\) is safe for all remaining h because \(\ell\) decreases. ET now equates the entire full set and supremum to the critical Student ones. Without transfer, emptiness or multiplicity of that slice alone does not determine either property of the full set.

## Exact coverage and comparison

Set \(y^2=2A\Omega>0\), \(z=\mu+iy\) and \(D_i=(x_i-\mu)^2+y^2\). Differentiation of H gives \(\sum m_i(x_i-\mu)/D_i=0\) and \(y^2\sum m_i/D_i=m\). Hence \(\sum m_i/(z-x_i)=-im/y\). This is equivalent to \(F(z)=\bar z\), with \(F=U/V=z-2mW/V\), \(W=\prod(z-x_i)\) and \(V=\sum m_i W/(z-x_i)\). At each site \(V(x_i)\ne0\). The code checks coprimality, composes homogeneously at the actual degree, divides out \(U-zV\) exactly, takes the radical and deletes the gcd with the original and composed denominators and all fixed points. Each discarded point is either inadmissible or already accounted for by the radical. The remaining J is checked for square-freeness and disjointness from those forbidden factors. Every finite nonfixed root occurs in a distinct two-cycle because \(F^2(z)=z\) and both maps are defined there. The balanced pair identity is left to the full Gaussian rule.

In the quotient by J, let \(b=z+F(z)\), \(l=zF(z)\). Different pairs give different \((b,l)\), since these determine both roots of the quadratic. With k pairs, at most \(k(k-1)/2\) choices of an integer j fail to separate via \(\theta=b+jl\). Full rank of the first k powers is equivalent to separation by Vandermonde. The interpolation includes the next power and both b and l. It checks the pivot block, square-free monic relation P, and all three modular residuals. On a real root of P the conjugacy condition is precisely \(4l-b^2>0\). The output maps are \(\mu=b/2\), \(\Omega=(4l-b^2)/(8A)\), reduced modulo P. Distinct pairs satisfying this condition give distinct geometries. All polynomial coefficient vectors are in descending order. Intervals are rational closed enclosures. Point intervals encode exact rational roots.

A signed Sturm chain counts all real roots. The initial power-of-two bound is checked against variations at both infinities. Bisection counts use the half-open convention \((l,r]\). A root at the right endpoint of a one-root interval is returned exactly. A left endpoint that is itself a root is bisected away before switching to simple-root sign bisection. Final closed isolators are recounted separately against the total and may touch only at a nonroot. Interval Horner evaluation certifies the sign of scatter. Positive radii use exact lower and upper squared distances, including zero when a distance interval crosses zero. A candidate is rejected only when its upper height falls strictly below escape or another lower height. A sole strictly superior survivor is maximal. Exact equal point values are retained. If two survivors of a symmetric data set are both away from the symmetry center and the maximum is strictly above escape, reflection of any maximizer forces the other survivor. In an unresolved comparison the fallback computes the height in the quotient, checks its annihilating characteristic polynomial, adjoins the escape factor and takes the radical. A single distinct real height root on the combined surviving intervals proves equality. The fallback cannot declare equality from overlapping intervals alone. Any remaining ambiguity leaves the slice unresolved. A previously proved witness survives.

| Primitive design | Transfer h, Q, J | Degree of P | Admissible | Full result |
|---|---|---|---|---|
| −2^80, 0, 1 with counts 6, 4, 3 | 7, 1000, 22 | 2 | 1 | One critical Student law. |
| −R−1, −R, 0, R, R+1 with counts 2, 3, 4, 3, 2 and R = 2^52 | 5, 1000000, 305 | 9 | 4 | Two critical Student laws. The positive center minus R lies strictly between 3333333/10000000 and 1/3. |

The second result uses the full binary64 sites and rational subtraction from R. A double-precision display of the center loses that offset. The input with sites 1, 2, 1/2, −4, −1/4 and counts 6, 1, 1, 2, 2 has zero mean and zero reciprocal sum. The pole at zero maps to infinity and back. The test checks deletion of that pole and of the repeated fixed point. Four sites −9, −1, 0, 1 force a nonzero separator j.

## Reflection without full recovery

For symmetry about h with no central observation, let r be the least positive paired distance and take \(b=2r/5\). For \(A\le1/4\) the raw Student trial of shape 1/4 is admissible. Its center is the midpoint of the right half, and its raw scatter is the square of one quarter of the right-hand span extended by the smaller of r and the least positive gap on that side. ER's gamma bound follows from \(\Gamma(5/4)/\Gamma(3/4)\le\sqrt{3/4}\). The fourth power of the trial likelihood is bounded below by

\[
 L_4=(12v)^{-2n}\prod_{\rm rows}(1+(x-u)^2/(2v))^{-3}.
\]

Maximizing a single row over precision gives \(e^{-1/2}/|x-\mu|\), so on the closed central band the likelihood's fourth power is bounded by \(\prod_{\rm pairs}(r_i^2-b^2)^{-4}\). Log convexity of gamma gives \(K_A\le A\sqrt\pi<2A\). Consequently \(L_4^N>(2A)^{4nN} H_e^{2n}\) certifies strict improvement over full escape. If both comparisons pass, reflection forces two winners at a distance strictly greater than 2b. On ±(10000,…,10031), b = 4000, u = 20031/2, v = 64. The exact count remains unresolved. The shape in this test can exceed A, so this proof is kept independent of critical Student attainment.

## Resource accounting

- The optional native line procedure uses at most 64 primitive rows. A larger data set has a `line_rows` stop. The original guard, other deductions and the outer region remain separate.
- The center limit counts distinct site candidates in order, dropping redundant reflected sites. At each site the procedure tries one and each distinct squared adjacent gap as scatter. One remaining center, if available, funds the separate reflection trial. Zero disables both kinds of trials. All successful trials use exact input units.
- The transfer tests powers of ten from 10 through 1000000 with η = 9/10. The moment limit bounds j separately per eligible gap and Q. Only the best trial is used in this stage. A moment stop does not disable stationary comparison.
- The degree limit applies after exact division by the fixed-point polynomial, before deleting remaining repeats and poles. The generic degree with k sites and n different from 2m is k² − k, since infinity is fixed with multiplier of the leading term 1 − 2m/n different from ±1. More than ten sites are screened out before composition under the degree cap. For n = 2m the actual map degree is k − 1. The possible loss at infinity is handled by the exact equation on supported sizes. The separator search uses only the finite bound above.
- The refinement limit counts binary splits down each root path, including isolation, sign refinement, coordinate refinement and comparisons. The code attempts to narrow valid coordinate boxes below 2^−30 when possible, in blocks of up to 64 levels. If a width stop interrupts a block before a comparison is saved, the code retries that block one depth at a time. No tolerance determines a sign or equality. A limit reached before proof leaves unresolved work. Zero disables this stage. A degree or refinement stop preserves the trial, any transfer and any already established strict or weak witness.
- The bit limit bounds absolute numerator and positive denominator sizes in base two, including stored polynomial numerators and common denominators and the values returned between FLINT operations. Both matrix calculations also screen twice the sum of column heights in bits plus six bits per column as a conservative minor bound. A discarded oversized result cannot establish a comparison. This is a bound on arithmetic operands and stored coefficients, with separate scratch space for individual GMP and FLINT calls. It does not impose a process memory or elapsed-time guarantee.
- Public verification recomputes the proof from the original rows under validated limits. No polynomial supplied by a caller is evaluated. The tests exercise numerical perturbation, exact affine changes, order reversal, uniform replication, independent resource cuts and alterations of the witness and full set.
