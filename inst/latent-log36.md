# A log-delta curvature bound from a scatter trace

Use the independent $W,Z$ representation of `latent36.md`. The present argument works for **every** $0<L\le\delta\le H$, for fixed $a$ and $0<l\le\alpha\le h\le1$, including the beta face. It applies to strict samples, for which compact sublevels and attainment are available as in `UNIFORM.md`. Write $q=-\log\delta$, $p=d/2$, $r=\alpha a$, $j=\alpha(a+p)$.

## Scaling and derivatives

For a number $b\in[0,1]$ fixed throughout the chord, set
$$
 y=-\delta^b\log(1-Z),\quad z=e^{bq}y,\quad U=1-e^{-z},\quad
 S=W\left(e^{-bq/2}U\right)^\alpha.
$$
This changes the precision only by a deterministic positive multiplier, which is absorbed in the free scatter. At fixed scaled geometry the row loss depends on $q$, up to affine terms, through
$$
 \log[\delta\,\mathrm B(r,\delta)]
 -\log E_W\left[W^p\int_0^\infty U^{j-1}
       \exp(-\delta^{1-b}y-uS)\,dy\right].
$$
Indeed $Z=U$ and $dZ=e^{bq-z}\,dy$. Differentiation is justified by the integrable $y^{j-1}$ behavior at zero, exponential decay in $y$ uniformly on the compact interval, and finite moments of $W$.

For $P=z/(e^z-1)$ we have $(\log U)_q=bP$, $(\log U)_{qq}=-b^2 K$ with $K=-zP'(z)$ and $0\le K\le1/2$. For the upper bound multiply $1-2K$ by $(e^z-1)^2$. The series starting at order two has numerators $2^k-2-2k(k-2)$ over $k!$. All coefficients from order six on are positive, and through order six the sum is $z^2-z^4/12+14z^6/720\ge0$. Therefore
$$
 S_{qq}/S=b^2[\alpha^2(P-1/2)^2-\alpha K]\le b^2\alpha^2/4.
$$

For the normalizer $\log\mathrm B(t,\delta+1)$ is concave in $q$ for all $t>0$. Indeed its second derivative is
$$
 -\delta\int_0^\infty (1-\delta v)e^{-\delta v}
            \frac{1-e^{-tv}}{e^v-1}\,dv\le0
$$
by the digamma difference formula and integration by parts. The fraction is decreasing as a product of $(1-e^{-tv})/v$ and $v/(e^v-1)$. Using $\delta\mathrm B(r,\delta)=(r+\delta)\mathrm B(r,\delta+1)$ gives the normalizer ceiling
$$
 D=\max\{v(1-v): L/(L+ha)\le v\le H/(H+la)\}.
$$
When $la\ge1$ take $D=0$, since $\delta\mathrm B(r,\delta)=(r-1)\mathrm B(r-1,\delta+1)$ for $r>1$ and the normalizer is constant for $r=1$.

## Curvature at stationary geometries

Let $E_i$ denote expectation under the normalized tilted integral of row $i$. In $Z$ coordinates, conditional on $W$, this is a decreasing tilt of $\operatorname{Beta}(j,\delta)$ by $\exp(-uS)$. Consequently
$$
 E_i[\delta^{1-b} y]\le\delta[\psi(\delta+j)-\psi(\delta)]
 \le1+JH/(H+1/2)=:M,\qquad J=(h(a+p)-1)_+.
$$
The last inequality uses the recurrence for $\psi$ and $\psi'(\delta+1)\le1/(\delta+1/2)$, obtained by bounding the trigamma sum by integrals over the unit intervals centered at its arguments, using convexity of the inverse square.

The scatter scale equation at any minimizing geometry gives
$\sum_i u_i E_i[S]=np$. Drop the nonpositive score variance in the negative log integral. Its second derivative averaged over rows is then at most
$$
 (1-b)^2 M+b^2 C,\qquad C=J/2+ph^2/4.
$$
Taking $b=M/(C+M)$ gives total loss curvature at most $n[D+CM/(C+M)]$ at every shape with minimizing geometry, uniformly in the allowed alpha interval.

## Chord justification

Fix any $\alpha$ in the band. Suppose the profile at some interior $q$ fell strictly below the line joining its endpoint floors minus $n[D+CM/(C+M)](q-q_0)(q_1-q)/2$. Increase the curvature constant slightly while retaining the strict violation. Subtract this revised quadratic lower curve from the objective and minimize jointly in $q$ and the scaled geometry. The minimum is attained, is negative, and must be interior in $q$. Its geometry minimizes at that $q$, so the second derivative of the difference with geometry fixed is strictly negative. This contradicts local minimality. The chord therefore holds over the band and survives the infimum over $\alpha$. Its scaled penalty is $n[D+CM/(C+M)]\log^2(H/L)$.
