# Point pricing by periodizing the Mellin inversion

The optional `mellin_fallback.h` evaluates an exact ordinary shape at an exact positive radius. It addresses loss of significance or refusal in the fixed-law Taylor and shifted-residue formulas. At zero one can instead use the exact moment. This fallback has a finite work limit, so a failed positivity test or inadequate precision can still leave a problem unresolved.

Write $F(q)=\mathbb E T^q$, $p=d/2$, $k=a+p$ and $g_j(u)=\mathbb E[T^{p+j}e^{-uT}]$ for $j=0,1$, with mean-one $T$. Set
\[
 \sigma=k/2,\quad s_j=\sigma+j,\quad \eta=15\sigma/16,
 \quad q=p-\sigma,\quad f_j(x)=e^{s_jx}g_j(e^x).
\]
In particular $q-\eta>-a$. Choose a positive period $D$ and let $h=2\pi/D$. The code uses the represented binary64 value of $12+54/\sigma$ for $D$. Its truncation index $N$ is a numerical suggestion. All bounds use the actual values of $D,N$.

## Periodization error

At $x=\log u$ consider $\sum_{\ell\in\mathbb Z} f_j(x+\ell D)$. The two omitted sets of translates have total at most
\[
 \frac{u^{s_j}F(p+j)}{e^{s_jD}-1}
 +\frac{u^{-\eta}F(q-\eta)
 ((s_j+\eta)/e)^{s_j+\eta}}{e^{\eta D}-1}.
\]
For negative translates use $g_j(y)\le F(p+j)$. For positive translates maximize $t^{s_j+\eta}e^{-yt}$ and take the moment of the remaining power. Both geometric bounds are uniform on compact $x$-intervals, so the periodized sum is continuous.

## Fourier coefficients and truncation

The coefficient multiplying $e^{-inhx}$ is
\[
 c_{j,n}=D^{-1}\Gamma(s_j+inh)F(q-inh).
\]
Indeed unfold the period integral, substitute $u=e^x$ and integrate the gamma kernel. Absolute interchange follows from the finite integral $\Gamma(s_j)F(q)$. The rectangular complex balls enclose the gamma ratios using the real logarithm of the positive normalizer $m$. Since $c_{1,n}=(\sigma+inh)c_{0,n}$ only one coefficient array is needed.

For $s>0$ and real $v$, rotate the gamma integral by one radian toward the sign of $v$. The large circular arc vanishes because the real part on it is at least the radius times $\cos 1>1/2$ and the small arc is $O(R^s)$ as $R\downarrow0$. The principal logarithm on the sector gives
\[
 |\Gamma(s+iv)|\le(\cos 1)^{-s}\Gamma(s)e^{-|v|}
 \le2^s\Gamma(s)e^{-|v|}.
\]
Also $|F(q-iv)|\le F(q)$. Hence the Fourier series converges absolutely to the continuous periodized sum by uniqueness of Fourier coefficients. The two uncomputed tails $|n|>N$ are bounded together by
\[
 \frac{2^{s_j+1}\Gamma(s_j)F(q)}{D}
 \frac{e^{-(N+1)h}}{1-e^{-h}} .
\]
The implementation adds the two error bounds to the radius of each real Fourier sum $G_j$. A successful computation proves $u^{s_j}g_j(u)\in G_j$ and verifies positive denominators. It returns
\[
 h_{\rm loss}(u)=\sigma\log u-\log G_0,
 \qquad W(u)=G_1/(uG_0)
\]
using interval operations. Negative frequencies are represented by conjugation. Periodic recomputation of the phase limits the wrapping error from complex multiplication.

## Verification

Run `python audit_mellin.py PATH_TO_PACKAGE_SRC --bits 384 --seed 42191 --out mellin.csv` alongside `audit_ordinary.py`. An alternate header location can be specified by `--header DIRECTORY`. The second route integrates the actual complex Mellin integrand on $\Re s=2(k+j)/5$ using certified adaptive complex integration through imaginary ordinate 160 and symmetry. The remaining integral is bounded by
$u^{-s_0}2^{s_0}\Gamma(s_0)F(p+j-s_0)e^{-160}/\pi$
for $s_0=2(k+j)/5$. Only meromorphic functions and exponentials of explicit real logarithms occur on the quadrature path, so singularities give nonfinite enclosures. The independent integrals must prove at least 72 relative bits and lie inside the native, outward-rounded bounds for both $h_{\rm loss}$ and $W$. This compares two discretizations and two different contours within FLINT. It does not test an independent arithmetic library.
