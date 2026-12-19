# Interpolation in the logarithm of the ordinary shape ratio

This supplemental bound concerns \(0<l\le r=\delta/\alpha\le R\le1\), \(0<\alpha\le1\), fixed \(a>0\), \(p=d/2\), \(k=a+p\ge1\). It is uniform in every finite radius, including zero, and in \(\alpha\). Its most useful range is near the smallest allowed \(r\).

## A log-coordinate curvature bound

Set \(x=\log r\), \(A=a+r\), and let \(T=Z^{-\alpha}\) with \(E e^{-sZ}=e^{-s^\alpha}\). The case \(\alpha=1\) gives \(T=1\). The ordinary precision is a product of an independent \(B\sim\mathrm{Beta}(a,r)\) and the \(A\)th power tilt of \(T\). Indeed \(E T^v=\Gamma(1+v)/\Gamma(1+\alpha v)\) for \(v>0\), by integrating the Laplace transform. Expand \(e^{uT(1-B)}\) in positive terms at fixed raw radius \(u\ge0\). The radial factor is
\[
 g(u)=\frac{\alpha\Gamma(\alpha A)\Gamma(k)}{\Gamma(a)\Gamma(k+r)}
 E\left[T^{k+r}e^{-uT}\sum_{j\ge0}\frac{(r)_j}{(k+r)_j}
                 \frac{(uT)^j}{j!}\right].
\]
For the loss \(h=-\log g\), the varying normalizer in the loss is
\(C=\log\Gamma(k+r)-\log\Gamma(\alpha A)\).
The second derivative of the log of the expectation is the integral average of the log-integrand second derivative plus a nonnegative variance. Differentiate locally at \(r>0\). Powers of \(\log T\) are integrable under the positive power tilt, including near zero. On compact neighborhoods the first two logarithmic derivatives of the Pochhammer ratio grow at most as polynomials in \(j\). The exponential series with those factors is bounded after multiplication by \(e^{-uT}\) by a polynomial in \(uT\). All required positive moments exist. This also justifies the formulas at \(r=1\).

Write \(E_*\) for averaging with the normalized weights inside this expectation. Since
\[
 \partial_x^2\log\frac{(r)_j}{(k+r)_j}
 = r\sum_{i=0}^{j-1}\left[\frac{i}{(i+r)^2}-\frac{k+i}{(k+i+r)^2}\right]
 \ge -\frac{rk}{(k+r)^2},
\]
as all terms with \(i\ge1\) are nonnegative, we get
\[
 h_{xx}\le C_{xx}+\frac{rk}{(k+r)^2}-r E_*\log T .
\]
The digamma recurrence, \(\psi(1+\alpha A)\ge-\gamma_E\), and \(\psi_1(\alpha A)\ge(\alpha A)^{-2}\) imply
\[
 C_{xx}/r\le \psi(k+R)+a/(a+l)^2+\gamma_E+R\psi_1(k+l).
\]

## Controlling the log of the latent precision

For \(u>0\), the posterior of \(T\) is its \(r\)th power tilt reweighted by
\[
 H(uT),\qquad H(z)=z^k\int_0^1 b^{k-1}(1-b)^{r-1} e^{-zb}\,db .
\]
We prove \(H(z_1)\le L H(z_2)\) whenever \(0<z_1\le z_2\), with
\[
 L=(k+1)^{-l}\left[k+1+\frac{((k+1)/e)^k}{l\Gamma(k)}\right]>1 .
\]
For the tilted beta mean \(W(z)\) with parameters \((k,r)\) and tilt \(e^{-zb}\), integration of the derivative of \(b^k(1-b)^r e^{-zb}\) gives \(zW'=zW^2-(z+k+r)W+k\). Then \(Y=zW\) satisfies
\[
 zY'=Y(Y+1-k-r)+(k-Y)z,\qquad zH'/H=k-Y .
\]
At \(Y=k\) the first right side is \(k(1-r)>0\) for \(r<1\). Since \(Y(0)=0\), \(H\) increases and can then only decrease. When \(r=1\) it is the increasing incomplete gamma integral. Its limit is \(\Gamma(k)\) in all cases, by substituting \(y=zb\) on \(b\le1/2\) and bounding the rest exponentially. Thus a decrease between \(z_1\) and \(z_2\) implies \(H(z_2)\ge\Gamma(k)\). To bound the maximum of \(H\), integrate up to \(b=k/(k+1)\) using \((1-b)^{r-1}\le(k+1)^{1-r}\). Beyond that cutoff \(b^{k-1}\le1\), and \(z^k e^{-zb}\le ((k+1)/e)^k\). Integrating the remaining power gives the stated constant.

For any \(y>0\) the unweighted distribution obeys
\[
 P(T\le y)\le \frac{E[1-e^{-y^{1/\alpha}Z}]}{1-e^{-1}}\le c y,
 \qquad c=(1-e^{-1})^{-1}.
\]
Any positive power tilt can only decrease this probability. If its probability under the \(r\)th tilt is \(s\), the pairwise comparison of the weight on \(T\le y\) to the weight above \(y\) gives \(P_*(T\le y)\le Ls/[1+(L-1)s]\). For \(u=0\) the posterior is the \((k+r)\)th tilt, so the same inequality holds. Integrate over \(y=e^{-v}\), \(v\ge0\), using the unit bound through \(\log c\). This yields
\[
 -E_*\log T\le E_*[(-\log T)_+]\le \log c+L\log L/(L-1).
\]

## Application and independent diagnostics

The resulting per-row upper curvature bound is
\[
 H_x=R\left[\psi(k+R)+\frac a{(a+l)^2}+\gamma_E+R\psi_1(k+l)
  +\frac{k}{(k+l)^2}+\log c+\frac{L\log L}{L-1}\right].
\]
For \(n\) observations set \(D=nH_x\log^2(R/l)\). At the shared shape fraction \(s=\log(r/l)/\log(R/l)\), the profile is bounded below by
\((1-s)L_0+sL_1-Ds(1-s)/2\) given endpoint floors \(L_0,L_1\). Subtract \(H_x x^2/2\) from each row, use concavity, sum with one shared fraction and take the infimum over geometry. A tangent to that quadratic at any \(m\) gives the lower floor
\(\min(L_0-Dm^2/2,L_1-D(1-m)^2/2)\).
Endpoint floors may themselves cover all alphas because the curvature bound is uniform in alpha. The code uses real balls and returns a lower dyadic endpoint. The earlier raw-r interpolation remains available where stronger.

The check uses direct derivatives of the original signed gamma series. Write \(b=\alpha A\), \(c_i=b+\alpha(p+i)\) and omit the factor \(\Gamma(b)\Gamma(k)/\Gamma(a)\) after differentiation. The signed terms are \(t_i=(-u)^i(k)_i/[i!\,\Gamma(c_i)]\), with first and second derivative multipliers
\[
 q_i=\alpha r[\psi(b)-\psi(c_i)],\qquad
 q_i^2+q_i+(\alpha r)^2[\psi_1(b)-\psi_1(c_i)].
\]
The ratio of consecutive absolute terms is nonincreasing because \(k\ge1\) and gamma is log convex. If the first omitted term is \(t_N\) with ratio bound \(q<1\), then \(|q_{N+j}|\le (j+1)\alpha r(c_N+1/b+1)\). The code sums these geometric tails weighted by \(1,j+1,(j+1)^2\) and encloses the differentiated loss. Every test holds raw radius fixed while differentiating. These finitely many checks and the small-r cost comparison are diagnostics. They do not establish an optimization verdict.

Run from this directory using Python and python-flint.

    python -B check_logr.py --seed 122 --bits 160
