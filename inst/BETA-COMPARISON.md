# A second radial comparison for further shape subdivision

This supplementary bound is independent of the measured volume cuts. Use the notation and inverse moment representation of UNIFORM.md. It is an analytic option for reuse of a beta-family certificate.

Under the probability tilt $T^p/M(p)$ set $X=T/W(0)$, so $\mathbb EX=1$. Put $K=k$,
\[
G_i(u)=\mathbb E X^i e^{-uX},\qquad w=G_1/G_0,\qquad
z=\frac{K+1}{\mathbb E X^2}-K.
\]
For the standardized law the inverse consecutive moment ratio becomes
\[
R_X(s)=W(0)R(p+s)=B+\sum_j\frac{b_j}{K+s+j},\quad
B=W(0)b_*,\quad b_j=W(0)c_j .
\]
In particular $R_X(0)=1$ and
\[
z=(K+1)R_X(1)-K R_X(0)=B+\sum_j\frac{b_jj}{(K+j)(K+j+1)}
\in[0,1].
\]

Apply the size-bias argument to this standardized law. The exact difference left after the first inequality in UNIFORM.md is
\[
(K+u)G_1-KG_0=B uG_2+
\sum_j b_j j\int_0^1 t^{K+j-1}\{G_1(ut)-G_1(u)\}\,dt .
\]
Every integrand in braces is at least $u(1-t)G_2(u)$ by convexity, so
\[
(K+u)G_1-KG_0\ge zuG_2,\qquad
zu w'\ge zu w^2-(K+u)w+K.
\]
For $0<z<1$ take $X_\beta=Z/z$ with $Z\sim\operatorname{Beta}(K,\delta')$ and $\delta'=K(1-z)/z$. This variable has mean one. Its inverse ratio has an atom of size $z$ and a single term at $j=0$. It satisfies equality in the differential inequality above. The difference $D=w-w_\beta$ therefore satisfies
\[
D'\ge [w+w_\beta-1/z-K/(zu)]D .
\]
Integrate from $\epsilon$ to $u>0$. The coefficient of $D(\epsilon)$ in the resulting lower bound is at most $(\epsilon/u)^{K/z}e^{2u}$, which tends to zero. Since both functions are bounded near zero this proves $D\ge0$. Integration gives
\[
G_0(u)\le \mathbb E e^{-uX_\beta}
={}_1F_1(K;K+\delta';-u/z).
\]
For $z=0$ use the Student bound. For $z=1$ the variance vanishes and the comparison is Gaussian.

In either original family express the free scatter as $V=\Omega/W(0)$. The shape normalization at the origin in this geometry is $P=M(p)/W(0)^p$. Hence a reference beta floor $L_\beta(a,\delta')$ over all geometries implies
\[
\inf_{\mu,\Omega} F_{\mathrm{original}}
\ \ge\ L_\beta(a,\delta')-n\log(P/P_\beta).
\]
For beta or ordinary with $b=\delta+\alpha a$, $s=b+\alpha p$ and $\alpha=1$ on beta,
\[
\log P=\log\Gamma(K)-\log\Gamma(a)-p\log K+
\log\Gamma(b)+p\log\Gamma(s+\alpha)-(p+1)\log\Gamma(s).
\]
Use the same formula with $\alpha=1,\delta=\delta'$ for the reference. An application to a cell requires a bound on the whole correction and verification that the reference domain contains every induced $\delta'$. In particular $\delta'$ can exceed 32. This formula alone does not remove such a cell.
