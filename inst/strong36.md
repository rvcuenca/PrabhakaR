# Transport of a single vertex across all three shape coordinates

Use the raw precision law, \(p=d/2\), \(r=\delta/\alpha\), and
\[
 f_\theta(s)=\log\Gamma(a+s)-\log\Gamma(\alpha(a+s)+\delta).
\]
The beta family has \(\alpha=1\). In a physical rectangle let
\(P=(a_-,\delta_+,\alpha_-)\) and \(Q=(a_+,\delta_-,\alpha_+)\).
These corners maximize and minimize respectively the Lévy density
\[
 \nu_\theta(v)=\frac{e^{-av}}v
 \left[\frac1{1-e^{-v}}-\frac{e^{-rv}}{1-e^{-v/\alpha}}\right].
\]
The bracket is nonnegative. Its second fraction decreases when delta rises
or alpha falls. The Mellin integral and the compensated Poisson construction
in PRUNE.md imply that, up to deterministic scale, the precision at P is
the precision at any enclosed shape multiplied by a separate positive
variable with Lévy density difference \(\nu_P-\nu_\theta\). Free scatter
absorbs every deterministic rescaling.

Apply the posterior comparison of factor.md to that multiplier. Every
enclosed law contains the independent \(\operatorname{Beta}(a,r)\)
factor required there, also for beta itself. For a single choice of
coefficients over the entire box use \(k_*=a_++p\) and
\(r_*=\delta_-/\alpha_+\), and
\[
 c_0=1,\qquad c_{i+1}=\frac{p c_i}{i+1}
 \left[1+\frac{i r_*}{k_*(k_*+r_*+i)}\right],\qquad 0\le i<12.
\]
Each bracket decreases with k and increases with r. The coefficients are
therefore at most those of factor.md at the actual shape. They match its
constant and linear terms. In particular, with \(w=1-e^{-v}\),
\[
 q(v)=e^{-pv}\sum_{i=0}^{12} c_i w^i\in(0,1],\qquad
 1-q(v)=O(v^2)\quad (v\downarrow0).
\]
The multiplier path of factor.md preserves the original beta factor.
The integrated profile charge is at most
\(n\int(1-q)(\nu_P-\nu_Q)\,dv\), since the integrand weight is
nonnegative. Equivalently, setting
\[
 b_j=(-1)^j\sum_{i=j}^{12}\binom{i}{j}c_i,\qquad
 \Phi(\theta)=f_\theta(0)-\sum_{j=0}^{12} b_j f_\theta(p+j),
\]
a certified vertex floor \(L(P)\) gives the simultaneous floor
\[
 L(P)-n\{\Phi(P)-\Phi(Q)\}.
\]
Indeed the linear functional annihilates constants and linear terms and
applied to \(e^{-sv}\) gives \(1-q(v)\). The same fixed coefficients
remain valid on every subface. The maximum-dispersion corner always
supplies the original price. Order one gives exactly the negative moment
transport of the normalized power tilt. Nonnegative additional polynomial
terms can only reduce the mathematical charge. Use the smaller of the two
outward charge bounds to retain the earlier numerical precision.
