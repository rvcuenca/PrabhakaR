# Student and linked radial derivatives

The implementation in closed35.h uses the raw mixture
\((1-v)\operatorname{Gamma}(a,1)+v\operatorname{Gamma}(a+1,1)\).
Write \(p=d/2,\ k=a+p,\ t=1+u,\ A=a(1-v)t+vk,\ M=A/(at)\) and
\(q=vk/A\). The Student case has \(v=0\) fixed. For the raw half-squared radius
\(u\ge0\), the gamma integral gives

\[
 h=-\log E[S^p e^{-uS}]
 =\log\Gamma(a)-\log\Gamma(k)+k\log t-\log M.
\]

The raw precision has mean \(a+v\). A scatter matrix in this convention
is \(a+v\) times the corresponding scatter for mean-one precision.
The total likelihood is unchanged by this rescaling. The derivatives
below hold in raw coordinates, keeping the unmentioned arguments fixed.

## Derivative formulas

Write \(P=p/(ak)\). Then \(q_a=-Pq(1-q),\ q_v=akt/A^2,\)
and \(q_u=-q(1-q)/t\). Direct differentiation gives

\[
 h_a=\psi(a)-\psi(k)+\log t+\frac{pv}{aA},\qquad
 h_v=\frac{au-p}{A},\qquad h_u=\frac{k+q}{t}.
\]

With \(z=P(1-q)=p(1-v)t/(kA)\), the six distinct second derivatives are

\[
\begin{aligned}
 h_{aa}&=\psi_1(a+1)-\psi_1(k+1)+z(2/k+z),\\
 h_{av}&=pt/A^2,& h_{au}&=1/t-pv(1-v)/A^2,\\
 h_{vv}&=h_v^2,& h_{vu}&=ak/A^2,\\
 h_{uu}&=-[k+q(2-q)]/t^2.
\end{aligned}
\]

Indeed, the trigamma recurrence converts the expression
\(\psi_1(a)-\psi_1(k)-Pq(2/a-Pq)\) into the first line.
At \(v=0\) discard the derivatives involving \(v\).

## Validity of the corner evaluations

The physical parameter domain lies in \(a\ge1/2,\ 0\le v<1,\ t\ge1\).
The code allows the shape balls to extend to \(a>3/8\) for outward
rounding. Consequently \(P<8/3\). Excess radius below zero can be
discarded since the input is half a squared norm.

* The digamma function is increasing. Thus
  \(\log\Gamma(a)-\log\Gamma(k)\) decreases with \(a\).
  The factor \(M=(1-v)+v(1+p/a)/t\) decreases weakly with \(a,t\).
  The denominator \(A\) increases with \(a,t\). Both are affine in \(v\).
  Their extrema follow by checking both endpoints of \(v\) for each
  relevant pair of endpoints of \(a,t\).
* Every shape derivative of \(h_a,h_v\) is nonnegative. Their derivatives
  in \(u\) are positive because
  \(t h_{au}=1-Pq(1-q)>1/3\), and \(h_{vu}>0\).
  Thus the lower and upper opposite corners enclose both shape scores.
  The stationary weight \(h_u\) increases with \(a,v\) and decreases
  with \(u\). Its lower corner uses the largest radius and the two
  smallest shapes. Its upper corner reverses these choices.
* The positive series for the trigamma difference
  \(\sum_{j\ge0}[(a+1+j)^{-2}-(a+p+1+j)^{-2}]\) decreases with \(a\).
  The explicit formula for \(z\) shows that it decreases with \(a,v\)
  and increases with \(t\). This proves the stated corner rule for
  \(h_{aa}\), and also \(0<h_{aa}\le\psi_1(a)-\psi_1(k)\).
* The numerator \(k+q(2-q)\) of \(-h_{uu}\) increases with \(a\)
  because its derivative \(1-2Pq(1-q)^2\) is at least
  \(1-2(8/3)(4/27)>0\). It also increases with \(v\) and decreases
  with \(t\). Hence \(-h_{uu}\) has the same corner choices as \(h_u\).
* The remaining entries use ordinary interval operations on the
  displayed identities. Every hull includes both endpoint evaluation
  errors. Pointwise formula checks by finite differences are diagnostic
  tests, separate from the interval proof.
