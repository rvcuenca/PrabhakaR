# Existence at the sample guard

This note specifies every decision rule in attainmentPN. The cited results
are mathematical inputs from the PN research manuscripts listed below.
Replay checks the implementation on the original data. It does not
independently prove the analytic theorems.

## Scope

Count repeated observations separately. Set $p=d/2$, $A=A_X$,
$s=A+p$, $K=\Gamma(s)/\Gamma(A)$. Use free location and positive
definite scatter in the full reduced model with $a\ge A$, including
Gaussian, Student, linked, beta and ordinary laws. Suppress the common
likelihood factor $(2\pi)^{-np}$. In mean-one precision units the
Gaussian has kernel $\exp(-q)$ and Student at $A$ has kernel
$K A^{-p}(1+q/A)^{-s}$, where $q$ is half squared Mahalanobis distance.

Rank deficiency permits Gaussian collapse normal to the sample hull
(rank_deficient). For spanning data the likelihood is bounded at the
guard. Let $B_X$ be the largest limiting likelihood on escape from
finite fits, including shape limits in the reduced model. A finite fit
with value at least $B_X$ suffices for attainment. Indeed a larger
supremum must be attained by compactness away from escape, and equality
already supplies a maximizer if there is no larger value [1, Sections 1-4].
We return unresolved whenever no test applies.

## Geometry and the fast guard

An $r$-flat with $k$ rows is critical if
$(2A+d)k=n(2A+r)$. For largest site count $m$ put $N=n-m$.
Some site is critical exactly when $2AN=dm$. Then all sites of count
$m$ are critical. A simultaneous critical flat of positive dimension
$r<d$ requires exactly $m+rN/d$ rows. Nonintegrality or a strictly
smaller proved count ceiling excludes it. The general search and its
budgets are described in the criticalGuardPN help.

For $d\ge2$ and $G\ge\max(16,2d+1)$ distinct sites the point_cover
screen uses one row per site in first-occurrence order and checks
all cyclic blocks of $d+1$ augmented rows $(1,x_i)$.
Each must be a basis, including after replacing any one member by any
outside row. We update the basis by column elimination. Once the basis
rows lie on distinct axes there are exactly $d(d+1)$ forced zeros.
Every additional zero would invalidate an exchange. One successful
modular calculation proves all the rational nonvanishings. We try
67108859 and, if needed, 67108837. Denominators are powers of two,
inverses are checked, and integer products and differences of products
of reduced residues have magnitude below $2^{52}$. Failure cannot
establish dependence. The guard then uses the other bounds and search.

To see why this works, fix a row in an occupied $r$-flat and remove
it from the cycle. Any $d$ consecutive remaining rows form an affine
basis together with the anchor. They either straddle the removed row
or belong to a consecutive block extendible by one row, allowing a
single exchange. The window thus contains at most $r$ other rows
of the flat. If it contains $h$ sites, summing gives $d(h-1)\le(G-1)r$.
In case of equality every window has exactly $r$. Starting immediately
after the anchor, the indicator of membership repeats with period $d$.
For $0<r<d$, take a member in the first $d$ positions and its repeat
$d$ positions later. These $d+1$ consecutive positions omit the anchor,
contain $r+1$ members, and contain a nonmember. Exchange that nonmember
for the anchor to contradict independence. Thus all such inequalities
are strict. It follows that $h\le\lceil(G-1)r/d\rceil$. For every
such dimension require the sum of the largest $\lceil(G-1)r/d\rceil$
multiplicities to be strictly below $m+(n-m)r/d$. This last check
is performed first to avoid unnecessary work. It proves, with the
site bound, that only points are critical. Thus $A=dm/[2(n-m)]$,
reducing to $d/[2(n-1)]$ for distinct rows. The screen takes
$O(G^2d)$ modular operations after input conversion.

## Rules allowing simultaneous critical flats

Use the empirical mean $\bar x$ and covariance $S$ with divisor $n$.
Write $q_i=(x_i-\bar x)^\top S^{-1}(x_i-\bar x)/2$. Orthogonalizing
the centered columns over the rationals gives these radii, all required
cross products and $\det S$ without rounding an inverse.

* **critical_codimension**. For the returned critical flat of codimension
  $j$, $A(A+1)j^2\ge4ps^2$ implies nonattainment [2, Theorem 21.1].
* **frequent_site**. A critical site with $A\ge3/2$ implies
  nonattainment [3, Theorem 11.1].
* **gaussian_radii**. If $1/2\le A\le1$ and
  $p/(2A)\le q_i\le s-1/2$ for all rows, existence follows
  from [1, Theorem 7.1].
* **split_flats**. At $A=1/2$, existence follows if the augmented
  ranks of every critical set and its complement sum to $d+1$
  [1, Theorem 8.1]. We check every nonempty proper subset of sites
  when there are at most ten sites. A critical set includes every
  repetition in its affine hull. A set of augmented rank $h$ needs
  exactly $nh/(d+1)$ rows to be tight.
* **one_relation**. For $G=d+2$ equally repeated sites the normalized
  squared deletion determinants are $L_i=1-(1+2q_i)/G$, by the
  rank-one determinant formula on the augmented site Gram matrix.
  If all are positive, every deletion is a basis. Put
  $\eta=p/[2(1+p)]$. Existence follows if
  $(n/2)(1/(G\min_i L_i)-1)\le\eta^2/[2(s+\eta)]$ [4, Section 5].

### Critical-site comparisons

Set $R_w=s^p e^{-p}(s/A)^{w/2}/K$. Require a critical site $c$.

* For $w=1$, $d\le4$, $A\ge1$, a value below one gives
  **site_threshold** (nonattainment). Above one, **site_shell** proves
  existence if $q_c=p/(2A)$ and each off-site row has $q_i=s-1/2$
  and $(x_i-\bar x)^\top S^{-1}(c-\bar x)=-1$ [5, Sections 15-16].
* For $w=0$, $A\ge1/2$, require central symmetry about $c$, including
  all multiplicities. Reflection reverses lexicographic order.
  A value below one gives **symmetric_threshold** (nonattainment).
  Above one, **symmetric_shell** proves existence if every off-site
  row has $q_i=s$ [6, Sections 7-9].

In these tests $A=pm/(n-m)$. Both ratios decrease strictly in $A$,
since $\psi(s)-\psi(A)>\log(s/A)>p/s$ by the trigamma series
and integral comparison. For each implemented dimension the two
fractions in the table in R/attainment-bounds.R have cross-difference
one and denominator sum above 1000. No permitted $m/n$ lies strictly
between them. The test in tests/attainment-cutoffs.R proves opposite
strict signs of $\log R_w$ at every pair of endpoints using rational
bounds from the Stirling remainder and the atanh series. These rules
therefore have no numerical tie tolerance. They cover every two-site
sample on a line together with gaussian_radii and frequent_site.

## When only points are critical

These comparisons require a critical site and proof that no critical
flat has positive dimension. For every heaviest site $c$, put
$z_i=x_i-c$ off the site. Then [1, Section 11] gives $B_X=\max_c B_c$,
where
$$
 B_c=K^n 2^{np}\max_{D\succ0}
   (\det D)^{n/2}\prod_{i:x_i\ne c}(z_i^\top D z_i)^{-s}.
$$
The objective is scale invariant because $sN=np$. The strict subspace
count bound on the off-site vectors ensures existence after imposing
$\det D=1$.

### Bounding products

Let $\Delta_c$ be the product of squared determinants of the $N$
cyclic windows of $d$ off-site vectors in input order. Hadamard's
inequality applied after transforming by $D^{1/2}$ and counting each
vector $d$ times gives $B_c^{2N/n}\le K^{2N}2^{dN}/\Delta_c$.
A zero determinant makes the bound unusable. Write
$\Delta=\min_c\Delta_c$. The minimizing row recorded in evidence
identifies the weakest determinant bound.

* **gaussian_escape**. The empirical Gaussian suffices when
  $\Delta\ge[\det(S)K_U^2(11/2)^d]^N$. Use $e<11/4$ and compute
  $K_U^2\ge K^2$ by the gamma recurrence. For a remaining half-step,
  shift the argument up eight times, apply
  $\Gamma(y+1/2)^2\le y\Gamma(y)^2$ by log convexity, then undo the shifts.
* **student_escape**. Student at $A$ with mean parameter $\bar x$ and
  scatter $S/f$ suffices when
  $\Delta\ge[\det(S)(2A/f)^d]^N\prod_i(1+fq_i/A)^d$.
  The code tries $f=1,16,256$. Both tests compare the finite witness
  and the escape bound raised to $2N/n$.
* **line_spacing**. In one dimension $\Delta_c$ is the product of
  squared off-site distances. For sorted rows $y_i$ put
  $D_h=\min_i(y_{i+h}-y_i)$. A ball containing the nearest $\ell$
  off-site rows and $m$ central copies has diameter at least
  $D_{m+\ell-1}$. Group the indices $m+\ell-1$ into blocks starting
  at $h=m,2m,4m,\ldots<n$, each ending at $\min(2h,n)-1$.
  This gives the simultaneous lower bound
  $\prod_h(D_h/2)^{2\min(h,n-h)}$ for use in gaussian_escape.

### Strict improvement along a Student path

At an optimizing $D$ put $t_i=z_i^\top D z_i$,
$C=\sum_i Dz_i/t_i$ and $U=\sum_i 1/t_i$, summing off the site.
Use Student at $A$ with location $c+uD^{-1}C/m$ and scatter
$uD^{-1}/(2A)$ for $u>0$. After cancellation of the powers of $u$
the log likelihood has limit $\log B_c$. Differentiating the remaining
logarithms at zero from the right gives $s(C^\top D^{-1}C/m-U)$.

* **line_derivative**. For $d=1$, $\Delta_c$ determines $B_c$ exactly.
  At one minimizing site, $(\sum_i 1/z_i)^2>m\sum_i 1/z_i^2$
  suffices by taking $D=1$.
* **point_projection**. At every heaviest site find a direction $v$
  with $a\le v^\top z_i\le b$, $ab>0$ and
  $4ab/(a+b)^2>dm/N$. Try each coordinate and the sum of off-site
  vectors. Stationarity gives
  $\sum_i z_i z_i^\top/t_i=(N/d)D^{-1}$.
  By Cauchy-Schwarz and the bound on the squared mean divided by the
  second moment of the projected values with weights $1/(Ut_i)$,
  $C^\top D^{-1}C\ge(N/d)U\,4ab/(a+b)^2>mU$.
  The moment bound follows by averaging $(b-y)(y-a)\ge0$ for
  $y=v^\top z_i$ and completing the square. This proves strict
  improvement even without knowing which site realizes $B_X$.

## Limits and replay

The guard budgets cover enumeration only. The window budget gates
the projection and cyclic determinant tests. Each attempted determinant
batch costs $N$ windows, even if the first determinant vanishes.
Before forming large products the code estimates numerator plus
denominator bit counts. It skips or stops selected products above
$2^{21}$ bits and skips the derivative for reciprocal vectors above
65536 bits. These checks do not bound total memory or elapsed time.
Changing row order may change which sufficient tests succeed.
A failed sufficient test never proves the converse. Replay compares
the complete result including normalized observations and limits.
Use trusted R objects. The result retains the observations.

## Mathematical inputs

These are PN research manuscripts. The software checks the stated
sufficient hypotheses. It does not implement a universal decision
procedure for arbitrary likelihood ties.

1. Exact attainment and recovery of global maximizing distributions.
2. Exact comparison at the critical guard.
3. Isolated identities at the critical guard.
4. Certified global profiling and recovery of the maximizing set.
5. Exact zero tests for compact likelihood integrals.
6. Cancellation at isolated likelihood fits.
