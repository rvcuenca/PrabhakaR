# A shape-independent Gaussian certificate for small univariate samples

This optional sufficient test covers all four finite families and the Gaussian simultaneously. It can run on either side of the strict versus critical distinction. No stationarity condition, compact weight floor, truncation allowance or pre-existing shape tree enters this proof. A failure of any check yields no conclusion. The implementation tries the test for univariate samples of size 3 through 12. The mathematical inequalities hold for any finite univariate sample of positive empirical variance.

Write $S=n^{-1}\sum_i(x_i-\bar x)^2>0$. Since the radial factor is decreasing, projection of any center onto the data interval can only increase the likelihood. Thus it suffices to cover $m\in[\min x_i,\max x_i]$ and all positive scatters.

## A common normalization

Write $T$ for the mean-one precision of the model and $w_0=\mathbb E T^{3/2}/\mathbb E T^{1/2}$. Divide both $T$ and the scatter by $w_0$. This preserves every conditional Gaussian law. Denote the new scatter by $s$ and the new precision by $Z$. Under bias by $Z^{1/2}$ let the precision have law $Y$. Then
$$
 \mathbb E Y=1,\qquad
 b=(\mathbb E Y^{-1/2})^{-1}=\mathbb E Z^{1/2}\in(0,1],
 \qquad g(u)=b\mathbb E e^{-uY}.
$$
The inequality for $b$ follows from Jensen applied to $Y^{-1/2}$. By the radial inequality in UNIFORM.md, after the rescaling,
$$
 -g'(u)/g(u)\ge k/(u+k)\ge 1/(1+u),\qquad k=a+1/2\ge1.
$$
This also holds for the Gaussian. It follows that $A(u)=(1+u)g(u)$ is nonincreasing. With $r_i=(x_i-m)^2/2$, the likelihood ratio to the maximized Gaussian likelihood is exactly
$$
 \Lambda=(eS/s)^{n/2}\prod_i g(r_i/s).
$$
Put $C=n^{-1}\sum_i(x_i-m)^2=S+(m-\bar x)^2$, $v_i=r_i/C$ and $\Delta=\sqrt{C/S}-1\ge0$.

## Broad scatter, $s\ge C/5$

It suffices to verify for every $t>0$
$$
 V(t):=n^{-1}\sum_i e^{(1-t)v_i}-t^{-1/2}
 \le \Delta(t^{-1/2}+t/10-1/2).                                      \tag{1}
$$
Indeed put $t=CY/s$ and take expectations. The linear term on the right after expanding is $\Delta(C/(10s)-1/2)\le0$. The remaining term gives
$$
 n^{-1}\sum_i e^{v_i}g(r_i/s)\le(1+\Delta)\sqrt{s/C}=\sqrt{s/S}.
$$
Apply AM–GM and $n^{-1}\sum_i v_i=1/2$ to obtain $\Lambda\le1$.

The coefficient multiplying $\Delta$ in (1) is positive. Its minimum is $3/(2\sqrt[3]{5})-1/2>0$, at $t=5^{2/3}$. Hence a nonnegative lower bound for $\Delta$ suffices. Near $t=1$, use $V(1)=V'(1)=0$ exactly and verify $V''\le0$ by
$$
 h^{5/2}\sum_i b_i^2 e^{(1-l)b_i}\le 3n/4
$$
on $[l,h]$ containing 1, with $b_i$ upper bounds for $v_i$. Elsewhere the mean exponential is convex in $t$. On $[l,h]$ on one side of 1, bound each radius by its upper endpoint for $t\le1$ or its lower endpoint for $t\ge1$. Compare the two endpoint values to the tangent at the midpoint of the convex right side after moving $t^{-1/2}$ there. The same test includes $l=0$ by using a tangent at positive argument.

For $t\ge h\ge8$ with lower radius bounds $a_i$, either $2ha_i\ge1$ for every row, so $\sqrt{t} e^{(1-t)a_i}$ is nonincreasing and the value at $h$ suffices if its mean is at most one, or bound the mean exponential by its value at $h$ and compare with the increasing linear part $\Delta(h/10-1/2)$. These are alternative sufficient tests. If both fail, try a larger endpoint up to the work cap.

## Narrow scatter, $0<s\le C/5$

For each integer $j=2,\ldots,8$ check on $y>0$
$$
 F_j(y)=e^{-j}(1+j-jy)+c_j(y^{-1/2}+(y-3)/2)-e^{-jy}\ge0,
$$
where $10^6 c_j$ are respectively $760000,625000,500000,412000,350000,300000,266000$. This finite list is verified anew by interval arithmetic. For $y\ge16$ the first two terms without the inverse square root form an increasing affine function above $e^{-16j}$ at 16. Near zero, $c_j(h^{-1/2}-3/2)\ge1$ on a short interval ending at $h<1$ suffices. At 1 use the exact identities $F_j(1)=F'_j(1)=0$ and verify convexity by $3c_j/4\ge j^2h^{5/2}e^{-jl}$ on the interval $[l,h]$ containing 1. Away from these contacts, use an interval for $F'_j$ to bound the function from its midpoint or use the favorable endpoint when the derivative has a strict sign.

Taking expectations at $Y$ and using monotonicity, obtain
$$
 A(u)\le b,\qquad
 A(u)\le(1+j)[b e^{-j}+(1-b)c_j]\quad(u\ge j).
$$
The bound holds simultaneously for every row with the same $b$. Cover $[0,1]$ by 128 equal closed bins. On each, take the least upper estimate among the first bound at the right endpoint and applicable affine bounds at the left endpoint after replacing $e^{-j}$ by a checked upper endpoint below $c_j$. Round each bound upward to a multiple of $2^{-26}$, multiply across rows with upward rounding after each multiplication, and maximize the resulting product over bins. Integer numerators before division are below $2^{58}$, safely within the unsigned 64-bit range.

For a location interval use nonnegative lower bounds $p_i\le r_i$ in place of $r_i$. Sort the $p_i$ and cover $0<s\le C_{\rm hi}/5$ by cutting at the positive rounded-down thresholds $p_i/j$ in this range. Each threshold at least as large as a segment's upper endpoint makes its radial bound applicable throughout the segment. Denote the resulting product bound by $P$. Then
$$
 \Lambda^2\le (eS)^n P^2\left/\prod_{i=1}^n
 \left[p_i+p_{n+1-i}+s+\frac{p_i p_{n+1-i}}{s}\right]\right. .
$$
The identity follows by multiplying $(s+p_i)(s+p_{n+1-i})/s$ over all indices. Each denominator factor has infimum on the segment at $\sqrt{p_i p_{n+1-i}}$ projected to its closed endpoints, using the limit at zero when the product is zero. If its side cannot be certified, the unconstrained minimum suffices. The pairing preserves all multiplicities and works for odd $n$. It permits a segment adjacent to zero even on critical samples.

## Coverage and failure behavior

The implementation encloses every pair of radius and moment bounds on each location interval using Arb with 128-bit working precision. It accepts an interval only after both scatter ranges have been verified. Otherwise it bisects the location, rejecting the entire proof attempt if the finite depth or operation caps are reached. The operation counter caps charged visits to location, scalar, constant-verification and narrow-segment checks at 24,000. It is not a wall-clock bound. The full interval and all scalar tail checks must pass to use the Gaussian lower endpoint. The hook supplies no non-Gaussian margin and makes no claim of uniqueness.
