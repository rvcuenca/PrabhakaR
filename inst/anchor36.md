# Student reference for a whole box

For a strictly dispersed sample take the tabulated supports of the concave
envelope $H$ in floors34.md. Interpolating two adjacent supports at $a$
gives a lower bound $h(a)$ on $H(a)$. The Student profile therefore
exceeds or equals $h(a)+nC(a)$.

At this same $a$ the excess Levy density of Student over any ordinary
or beta precision in the delta and alpha band is nonnegative. It equals
$$
  e^{-(a+\delta/\alpha)v}/[v(1-e^{-v/\alpha})].
$$
It is largest at the smallest delta and largest alpha. The order-12
polynomial in strong36.md uses $k=a+p$ and $r=\delta_{\min}/\alpha_{\max}$.
The excess log Mellin transform, up to an affine function, is precisely
$F(s)=\log\Gamma(\alpha_{\max}(a+s)+\delta_{\min})$. Consequently
$$
  h(a)+n\left[C(a)-F(0)+\sum_{j=0}^{12}b_j F(p+j)\right]
$$
is a lower bound throughout this band at fixed $a$. Each endpoint uses
its own coefficients. Interpolate the two resulting lower bounds by the
physical a chord of physical36.md with its uniform ceiling. This needs no
new geometry calculation. The larger of the inherited and new floors is
retained. This optional comparison uses the unseeded table only.
