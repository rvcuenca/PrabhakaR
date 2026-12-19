# A global lower bound from an arbitrary anchor

Fix Student or linked shape, full affine rank and strict dispersion.
Use the raw precision convention in closed35.md. Let \(z_i=(x_i^\top,1)^\top\),
\(G(w)=\sum_i w_i z_i z_i^\top\), \(\bar w=\sum_i w_i/n\), and let
\(C_w\) denote weighted scatter about the weighted mean with divisor \(n\).
At a global minimizer, \(w_i=h_u(u_i)>0\), the location and scatter are
the weighted Gaussian solution, and \(\sum_i w_i u_i=np\).
Thus the minimum value equals

\[
 np[1+\log(2\pi)]+\frac n2\log\det C_w+
 \sum_i [h(u_i)-w_i u_i].
\]

Only the weights at a minimizing geometry must satisfy the bounds below.

## Two supporting planes

For any strictly positive anchor \(b\), set
\(H_i=(n/2)b_i z_i^\top G(b)^{-1}z_i\) and
\(\lambda=1/(2\bar b)\). Block elimination gives
\(\det C_w=\det G(w)/(n^d\sum_i w_i)\).
By Cauchy–Binet, the determinant of \(G(w)\) is a sum of monomials
with nonnegative coefficients, at least one strictly positive.
Its logarithm is a convex function of the log weights by the
log-sum-exp formula. The gradient in each log weight at the anchor
is \(2H_i/n\). Combine this supporting plane with the tangent
of the convex function \(-\log(\sum_i w_i)\) in the weights to obtain

\[
 \frac n2\log\det C_w\ \ge\
 \frac n2\log\det C_b+
 \sum_i[H_i\log(w_i/b_i)-\lambda(w_i-b_i)].
\]

The anchor need not be stationary. The two supports hold simultaneously.

## Independent scalar minimizations

Write \(e=vk/[a(1-v)]\), \(s=1/(1+u)\), \(q=es/(1+es)\),
\(w=s(k+q)\), \(c_i=k-H_i\), and \(R=1-\lambda\).
Here \(v=0\) on Student. The mean-one stationary lower bound
\(\operatorname{pin}_i\) gives a lower endpoint
\(l_i=(a+v)\operatorname{pin}_i/[k+e/(1+e)]\) for \(s_i\).
The implementation rounds \(l_i\) down and requires \(0<l_i\le1\).

Since \(M=(1-v)(1+es)\) and \(wu=(1-s)(k+q)\), substitution into
the preceding display gives a lower bound on the infimum equal to

\[
 \begin{aligned}
 &n\{p[1+\log(2\pi)]+\log\Gamma(a)-\log\Gamma(k)-\log(1-v)-k\}
 +\frac n2(1+\log\det C_b)\\
 &\hspace{10mm}+\sum_i\left[\min_{l_i\le s\le1}C_i(s)-H_i\log b_i\right],\\
 C_i(s)&=-c_i\log s+H_i\log(k+q)-\log(1+es)-q+R s(k+q).
 \end{aligned}
\]

The extra \(n/2\) is \(\lambda\sum b_i\). The map \(s\mapsto w\)
is strictly increasing. Differentiating \(h(u)-wu\) with respect
to \(w\) gives \(-u\). Hence
\(d C_i/d\log w=Rw-q-c_i\).

For Student the nonconstant terms are \(Rks-c_i\log s\).
If \(Rk,c_i>0\) the minimum is at \(c_i/(Rk)\) clipped to the
closed interval. Otherwise lower-bound the two terms separately
by their minima at the endpoints. This remains valid at \(a=1/2\),
including an anchor with nearly vanishing \(R\) and \(c_i\).

For linked the routine requires \(A=R(k+1)e>0\), so that
\(Rw-q-c_i\) has the sign of
\(A s^2+B_i s-c_i\) with \(B_i=Rk-(1+c_i)e\).
The larger real root is the only possible strict interior minimum.
Check both endpoints and include that root whenever its enclosure
can intersect the interval. For positive \(B_i\) evaluate the root by
\(2c_i/(B_i+\sqrt{B_i^2+4A c_i})\). Otherwise use the usual positive
square-root branch. If the discriminant ball meets zero, evaluate
the square root on its nonnegative part. A spurious candidate can
only lower the minimum. Unresolved arithmetic raises a numerical
miss. This calculation provides no feasible upper price by itself.
