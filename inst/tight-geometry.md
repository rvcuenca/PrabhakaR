# Stationary geometry from normalized weights

This is a consequence of the stationary equations in UNIFORM.md and
tree-geometry.md. The hypothesis is a correct prototype proof with attained
minimum. Restrict the shapes using the tie-preserving cover at gap zero.
The construction includes every minimizing geometry on those shapes.
It does not require a unique stationary point.

## 1. A common scale and a lower bound on the mean

Write \(p=d/2\), \(k=p+1/2\), \(h=W(0)\), \(s_i=W(u_i)/h\), and
\(m=\sum s_i/n\). With \(z_i=(x_i^\top,1)^\top\) and
\(q_i(s)=n z_i^\top(\sum s_j z_jz_j^\top)^{-1}z_i/2\), the equations give
\[
 v_i=h u_i=q_i(s)-1/(2m),\qquad
 \sum_i s_i v_i=np,\qquad
 1\ge s_i\ge\frac{k}{k+v_i}.
\]
The last inequality follows from (1) in UNIFORM.md and monotonicity of
\(k/(k+v)\) in \(k\). Gaussian weights are identically one. Summing
\(s_i(k+v_i)\ge k\) gives \(m\ge1/(d+1)\).
These same inequalities justify the original pinned lower endpoints
for the normalized weights by the proof of (4) and (5) in UNIFORM.md.

## 2. Conditional anchor certificates

Partition the possible means by closed bands \([l,r]\) with positive
\(l\) and \(r>1/(d+1)\). At least one row \(j\) has \(s_j\ge l\).
For each possible anchor seek a positive vector \(b\) satisfying
\[
 b_j\le l,\qquad
 b_i[q_i(b)+k-1/(2r)]<k\quad(i\ne j).
\]
If \(t=\min_i s_i/b_i<1\), an attaining row differs from the anchor.
Matrix order implies \(q_i(s)\le q_i(b)/t\). Consequently
\[
 k\le s_i(v_i+k)\le b_i[q_i(b)+t(k-1/(2r))]<k,
\]
a contradiction. Thus \(s\ge b\). Take componentwise minima over the
anchors, intersect with the original lower endpoints and take minima
over all bands. A band with an incomplete set of witnesses uses the
original lower endpoints in full. The returned matrix for each successful
band has one column per anchor. All leverage inequalities are checked
with GMP rationals formed from the original binary coordinates and weights.
For a proposed column \(b\), put \(B=\operatorname{diag}(b)\). Exact
weighted Gram-Schmidt on the columns of the augmented design \(Z\)
produces \(U=ZT\) for an invertible change of basis \(T\) whenever
each pivot \(p_k=\sum_i b_i U_{ik}^2\) is positive. Consequently
\[
 Z(Z^\top BZ)^{-1}Z^\top
 = U\operatorname{diag}(1/p_k)U^\top,\qquad
 q_i(b)=\frac n2\sum_k U_{ik}^2/p_k .
\]
The routine uses only exact vector operations for this calculation.
A nonpositive pivot rejects the proposed certificate for the entire band.
The projection leverages \(2b_i q_i(b)/n\) must be positive, at most one
and sum exactly to \(d+1\). Failure of these identities is an internal
error. They supplement the strict per-anchor inequalities above.
Floating-point whitening, iteration and rescaling only propose witnesses.

## 3. Upper bound on the center weight

The moment ratios in UNIFORM.md imply \(1\le h\le1+p/a\) at finite
shape and \(h=1\) in the Gaussian case. For linked shapes, \(t=ac\),
the upper bound can be multiplied by
\[
 1-\frac{p t^2}{(a+t)(a+pt)}.
\]
This follows by direct simplification of the exact ratio and the factor
increases in \(a\) and decreases in \(t\).

For ordinary and beta shapes set \(A=a+\delta/\alpha\), with
\(\alpha=1\) on beta. The exact multiplicative factor is
\(f(\alpha A)/f(\alpha(A+p))\), where
\(f(x)=\Gamma(x+\alpha)/\Gamma(x)\).
Moving both arguments up by one extracts the factor
\(1-p/[(A+1)(A+p)]\) by the gamma recurrence. Concavity of the digamma
function, which follows from the negative second derivative series,
gives
\[
 (\log f)'(x)=\psi(x+\alpha)-\psi(x)\ge\alpha/x .
\]
Integrating on the shifted interval and applying \(e^x\ge1+x\)
therefore bounds the full factor above by
\[
 \frac{1-p/[(A+1)(A+p)]}
 {1+\alpha^2p/[1+\alpha(A+p)]}.
\]
This bound increases in \(A\) and decreases in \(\alpha\). Each
piece thus uses its upper endpoints for \(A\), its lower endpoint for
\(\alpha\), and the lower endpoint of \(a\) for \(1+p/a\).
Maximization over the entire tied cover gives the reported rational
upper endpoint \(H\). The original weights lie in \([L_i,H]\),
where \(L\) denotes the final lower endpoint for \(s\).

## 4. Explicit location and scatter

The center is the weighted mean with weights \(s\).
For fixed total mass and any coordinate, minimizing this mean fills
the smallest observations first starting from \(L\), subject to
\(s_i\le1\). Transferring mass from a larger observation proves the
claim. Reverse the order for maximization. Between successive saturation
points the ratio of affine functions is monotone or constant. It suffices
to evaluate these points and the first admissible mass
\(\max(\sum L_i,n/(d+1))\). All such calculations use exact rationals.

For the scatter map in tree-geometry.md, homogeneity and monotonicity
give \(C(L)\preceq\Omega=h C(s)\preceq H C(\mathbf 1)\).
These are Loewner bounds, with no individual ordering of the off-diagonal
entries implied. The sets can contain incompatible combinations. The
procedure neither localizes arbitrary nonstationary sublevel points nor
establishes uniqueness, a smaller NLL gap or statistical coverage.
