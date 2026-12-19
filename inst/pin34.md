# A uniform positive weight bound from a small spectral test

Assume full affine rank, \(D=d+1\), \(K=D/2\), \(p=d/2\), and \(k=a+p\ge K\).
Write \(z_i=(x_i^\top,1)^\top\) and \(G(s)=\sum_i s_i z_i z_i^\top\).
The argument is invariant under every invertible common transformation
of the augmented columns, so the code may use exact basis coordinates.
Let \(\bar v=n^{-1}\sum_i v_i\), and use divisor \(n\) for variances.
The code attempts the bound on samples with strict dispersion.
The guarantee applies to every stationary location and positive
definite scatter, for every allowed finite shape.

## 1. Reciprocal weights satisfy a positive linear inequality

Use mean-one precision, the physical squared half-radii \(u_i\),
the radial score \(W(u)=h'(u)\), and \(H=W(0)\in[1,D]\).
Set \(w_i=W(u_i)\), \(s_i=w_i/H\in(0,1]\), \(m=\bar s\).
The weighted location and scatter equations and block inversion give
\[
 H u_i=q_i(s)-1/(2m),\qquad
 q_i(s)=n z_i^\top G(s)^{-1}z_i/2,\qquad
 \sum_i s_i H u_i=np.
\]
The radial inequality in UNIFORM.md yields
\(s_i\ge k/(k+H u_i)\), so \(m\ge a/k\ge1/D\).
For the Gaussian fit \(w=s=1\) and the same inequality holds for
\(k=K\). These deductions also hold for projected weights
\(w_i=\max\{\lambda,W(u_i)\}\) with \(0<\lambda\le1\), if their
geometry is the corresponding weighted mean and scatter.

Fix any positive anchor \(b\), and put
\[
 r_i=b_i/s_i,\qquad
 P_{ij}=\sqrt{b_i b_j}\,z_i^\top G(b)^{-1}z_j,\qquad
 A_{ij}=(n/D)P_{ij}^2 .
\]
The minimum of \(\sum_j c_j^2/s_j\) subject to
\(\sum_j c_j z_j=z_i\) is \(z_i^\top G(s)^{-1}z_i\).
Indeed \(c_j=s_j z_j^\top G(s)^{-1}z_i\) is feasible and its weighted
cross term with every feasible perturbation vanishes. Evaluate this
minimum from above at the coefficients for \(b\) instead. It follows
that \(b_i q_i(s)\le K(Ar)_i\). Thus
\[
 k r_i\le[k-1/(2m)]b_i+K(Ar)_i.
\]
Since \(k\ge K\) and \(r_i\ge b_i\), subtraction of
\((k-K)r_i\) gives
\[
 r\le c b+A r,\qquad c=1-t/D,\quad t=1/m\in[1,D].
\]
All inequalities between vectors here are coordinatewise.

## 2. Reduction to a small eigenvalue bound

The matrix \(P\) is an orthogonal projector of trace \(D\).
Consequently \(a_i=(A\mathbf1)_i=(n/D)P_{ii}\), \(\bar a=1\),
and \(n A_{ii}=D a_i^2\). Choose \(e\ge0\) with \(a_i\le1+e\)
for every row. Write \(G(b)=LL^\top\), \(y_i=L^{-1}z_i\), and
let \(F\) have rows obtained by vectorizing \(b_i y_i y_i^\top\)
on and below the diagonal, multiplying strictly lower entries by
\(\sqrt2\). Then \(A=(n/D)FF^\top\). With
\(\Pi=I-\mathbf1\mathbf1^\top/n\), certify
\[
 \ell I-(n/D)F^\top\Pi F\succ0,\qquad 0<\ell<1 .
\]
This test has order \(D(D+1)/2\). It bounds the largest eigenvalue
of \(\Pi A\Pi\) by \(\ell\), by equality of the nonzero spectra
of the two Gram matrices. Neither \(A\) nor \(P\) is constructed.

## 3. Scalar solution

Let \(\sigma=\operatorname{sd}(r)\), \(\sigma_b=\operatorname{sd}(b)\).
Since \(\overline{sr}=\bar b\) and
\(\operatorname{var}(s)\le m(1-m)\), Cauchy-Schwarz gives
\[
 \bar r\le t\bar b+\sqrt{t-1}\,\sigma .
\]
For \(v=r-\bar r\mathbf1\), expanding \(r^\top A r/n\) yields
\(\bar r^2+2\bar r\,\overline{r(a-1)}+v^\top A v/n\).
This is at most \((1+2e)\bar r^2+\ell\sigma^2\) because \(r>0\).
Multiply the reciprocal inequality by \(r_i\) and average to obtain
\[
 (1-\ell)\sigma^2\le2e\,\bar r^2+c(\bar b\bar r+\sigma_b\sigma).
\]
For \(t\in[t_0,T]\), set \(C=1-t_0/D\) and \(V=\sqrt{T-1}\).
Inserting the preceding upper bounds gives
\[
 B\sigma^2\le L_1\sigma+L_0,\quad
 B=1-\ell-2e(T-1),\quad
 L_1=4eT\bar b V+C(\bar b V+\sigma_b),\quad
 L_0=(2eT^2+CT)\bar b^2.
\]
Require \(B>0\), and use the positive root
\(S=(L_1+\sqrt{L_1^2+4 B L_0})/(2 B)\).
The Gram representation and Cauchy-Schwarz give
\[
 |(Av)_i|\le\sqrt{A_{ii}\,v^\top A v}
     \le(1+e)\sqrt{D\ell}\,\sigma.
\]
Hence each \(r_i\) is at most
\[
 M_{[t_0,T]}=C\max_j b_j+
 (1+e)\big[T\bar b+(V+\sqrt{D\ell})S\big].
\]
Take \(M\) at least the largest such bound over the 32 equal closed
subintervals of \([1,D]\). The resulting componentwise lower endpoints
satisfy \(w_i\ge s_i\ge b_i/M>0\). A scalar minimum can be used in
any common cutoff for stationary weights. A stronger, independent
lower bound on the same weights may be combined by taking the maximum.

## 4. Verification and scope

The proposal \(b\) can be inaccurate. Its represented rational values
are read anew, and positivity, both factorizations, the row excess and
every scalar bound are checked in outward ball arithmetic. A successful
positive-definiteness test alone authorizes the selected \(\ell\).
The lower endpoints of \(b_i/M\) are rounded down again to at most
32 significant binary digits. Any refusal returns no improvement.
This calculation requires \(O(nD^4+D^6)\) arithmetic operations for
the fixed number of spectral trials, without an \(n\) by \(n\) matrix.
The bound need not exist on nonattained critical samples. It localizes
minimizing geometries under the stated hypotheses. It does not enclose
the coordinates of every point in a likelihood sublevel set.

## 5. An improved scatter bound

In the Cholesky chart let \(Y\) be the exact centered and standardized
design. Suppose \(w_i\ge l_i>0\) at a minimizing geometry. The weighted
scatter with divisor \(n\) satisfies
\[
 n x^\top C_w(Y)x=\min_t\sum_i w_i(x^\top y_i-t)^2
                  \ge n x^\top C_l(Y)x.
\]
Equal observations have equal stationary weights, so a single valid
lower bound per distinct row can be used with its multiplicity.
The implementation computes \(C_l(Y)\) using weighted first and second
moments and tests \(C_l(Y)-\tau I\succ0\) by a verified Cholesky
factorization at dyadic \(\tau>0\). Only successful tests can raise
the lower bound. Thus \(C_w(Y)\succeq \tau I\), and if \(C_w(Y)=BB^\top\),
then \(\|B^{-1}\|_2\le1/\sqrt{\tau}\), giving
\(B_{jj}\ge\sqrt{\tau}\) for every positive Cholesky diagonal.
The scalar \(\tau\) bounds eigenvalues in the standardized scatter
chart alone. It need not bound the individual weights.

## 6. Proposal when balancing is slow

When the original anchor does not pass, a bounded heuristic makes a
second proposal. For the logarithms of the anchor coordinates the
Jacobian of the leverage vector is \(\operatorname{diag}(P_{ii})-FF^\top\).
This follows by differentiating the Gram inverse. A regularized Newton
direction is computed in binary64 through the smaller Gram matrix,
using at most 48 updates. QR row ordering, shifts and scaling affect
only the proposed positive weights. The original exact design and
the entire spectral test are used again for the new proposal.
