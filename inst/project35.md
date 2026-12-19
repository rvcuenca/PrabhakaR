# Projecting stationary geometry and bounding the number of splits

These arguments supplement the 9034 clipping, compulsory weight, and
quadratic Gaussian comparisons. The new projection of a broad shape region
uses strict dispersion. The subsequent stopping inequality holds at critical
dispersion as well, with the 9034 truncation allowance charged separately.
All statements concern the bounded joint problem. A path bound counts
geometry splits and excludes shape splits, the preliminary search, and
any restarts.

## A common set of constraints for all surviving shapes

Work in the exact standardized coordinates of completion33.md. Write
\(D=d+1\), \(p=d/2\), \(M(v)=n^{-1}\sum_i v_i z_i z_i^\top\),
\(z_i=(y_i^\top,1)^\top\), and let \(C_v\) be the Schur complement
of the final scalar in \(M(v)\). Multiplicities are counted throughout.
The empirical covariance \(S=C_{\boldsymbol 1}\) is diagonal and positive.
For a minimizing geometry of fixed shape, let \(w_i=W(u_i)\) in the mean-one
convention, \(H=W(0)\), and \(s_i=w_i/H\). If \(A\) is a common lower
endpoint for \(a\) among all surviving roots, put \(K=A+p\) and \(U=K/A\).
The inequalities in UNIFORM.md and pin34.md imply

\[
 1\le H\le U,\qquad 0<s_i\le1,\qquad \textstyle\sum_i s_i\ge n/U,
 \qquad C_w=H C_s .
\]

The spectral bound of pin34.md directly bounds \(s_i\) from below.
A seed can supply additional lower bounds only known to apply to \(w_i\).
When a seed is present, divide the combined lower endpoints by \(U\)
before using them for \(s_i\). Retain their original values separately
for \(w_i\).

Let \(l\le s\) be any proved positive lower vector. By monotonicity of
the inverse and the lifted identity for the half-radii,

\[
 0\le H u_i=\tfrac12 z_i^\top M(s)^{-1}z_i-1/(2\bar s)
 \le b_i=\tfrac12 z_i^\top M(l)^{-1}z_i-1/2.
\]

Thus \(s_i\ge K/(K+b_i)\). Each simultaneous intersection with these
lower bounds preserves every relevant geometry, with no convergence
assumption. The code may take a finite number of such steps at \(A>1/2\).
The resulting vector \(l\) also bounds \(w\) because \(H\ge1\).
Let \(b\) now denote the componentwise maximum of these weight bounds and
the prior bounds on \(w\). Then \(C_w\succeq C_b\), by minimizing a
weighted sum of squares over its scalar center in every direction.

## Coordinate projections

For a signed coordinate \(x_i=\pm y_{ij}\) and any threshold \(c\),

\[
 \frac{\sum_i s_i x_i}{\sum_i s_i}
 \le c+\frac{U}{n}
   \max\left(0,\sum_i\max\{x_i-c,l_i(x_i-c)\}\right).
\]

Indeed the numerator of the excess over \(c\) is bounded by the sum of the
coordinatewise maxima. Use the mass bound if this sum is positive and
discard a negative excess otherwise. Sorting intermediate approximations
only proposes the threshold. The displayed inequality is evaluated anew
with outward ball arithmetic for both signs.

For the triangular factor write \(C_w=LL^\top\), with positive diagonal.
Normalize each marginal by its empirical standard deviation to obtain

\[
 B=S^{-1/2} C_l S^{-1/2}\preceq
 P=S^{-1/2} C_s S^{-1/2}\preceq I .
\]

Taking the Schur complement of the first \(j-1\) coordinates preserves
this ordering. This follows by minimizing each quadratic form over those
coordinates for fixed trailing entries. The resulting matrix \(P^{(j)}\)
has first column entries
\(P^{(j)}_{ij}=L_{ij} L_{jj}/(H\sqrt{S_{ii}S_{jj}})\), with original
indices retained. Hence \(S_{jj}B^{(j)}_{jj}\le L_{jj}^2\le U S_{jj}\).

For \(i>j\), let \(c\ge0\) be a certified lower bound on the smaller
eigenvalue of the corresponding two-coordinate principal submatrix of
\(B^{(j)}\). The matching matrix \(Q\) of \(P^{(j)}\) has spectrum in
\([c,1]\). With \(x=Q_{jj}>0\) and \(y=Q_{ij}\), the diagonal entry of
\((Q-cI)(I-Q)\succeq0\) gives

\[
 y^2\le(x-c)(1-x),\qquad
 y^2/x\le1+c-x-c/x\le(1-\sqrt c)^2 .
\]

Consequently \(\lvert L_{ij}\rvert\le\sqrt{U S_{ii}}(1-\sqrt c)\).
The code intersects these intervals with the earlier ones. It rounds upper
bounds up and lower bounds down before conversion to fractions. A failed
projection leaves the previous intervals and scatter floor intact.

## An inverse covariance bound for the Gaussian excess

Let \((\mu,L)\) be the retained minimizing geometry in a cell and
\((\mu_0,L_0)\) its arithmetic center. Define

\[
 E=L^{-1}(L_0-L),\qquad v=L^{-1}(\mu_0-\mu),\qquad e_j=E_{jj}.
\]

Take \(R=C_b^{-1}\succeq C_w^{-1}\) when available. For each column
\(j\), put \(r_{ij}=\sum_{k=j}^d\lvert R_{ik}\rvert\). A vector \(x\)
supported from \(j\) onward satisfies
\(x^\top R x\le\sum_{i\ge j}r_{ij}x_i^2\) by the arithmetic-geometric
mean inequality and symmetry. Also \((L^{-1}_{jj})^2\le R_{jj}\).
With \(h_{ij}\) and \(h_i\) the factor and location half-widths, set

\[
 T=\frac12\left[U\sum_i r_{i1} h_i^2+
 \sum_{i\ge j}\left(r_{ij}+\mathbf1_{i=j}R_{ii}\right)h_{ij}^2\right].
\]

This majorizes
\((\lVert E\rVert_F^2+\bar w\lVert v\rVert^2+\sum_j e_j^2)/2\).
The fallback uses \(R=I/\lambda\) with \(C_w\succeq\lambda I\) and
\(U=D\). This choice also covers a clipped dual minimum in the critical
case. When both metrics are available the code selects one complete
positive vector of coefficients by the smaller product of entries.
The heuristic choice changes subdivision order only.

Write \(r=\sqrt{2T}\). For \(r<1\) the inverse of \(I+E\) has
operator norm at most \(1/(1-r)\). The exact Gaussian comparison of 9034
has two squared norm terms involving \((I+E)^{-1}E\) and
\((I+E)^{-1}v\). For its diagonal logarithms integrate the derivative
\(2t/(1+t)^2\) from zero to \(e_j\) to obtain

\[
 2\left[\log(1+e_j)-\frac{e_j}{1+e_j}\right]
 \le e_j^2/(1-r)^2 .
\]

The total charge is therefore at most \(nT/(1-r)^2\). At
\(T\le1/512\) this is bounded above by \(256nT/225\).
If this certificate alone does not suffice, the prior local and global
charges remain available. Whichever charge is used, include the clipping
allowance and the actual interval price at the center as in 9034.

## A finite bound by greedy subdivision

Let the positive coefficients of \(T\) stay fixed throughout a stage.
Store its nonnegative coordinate contributions as a vector \(u\).
A geometry split quarters its largest entry, and the other contractions
only decrease entries. The charge condition necessarily holds once

\[
 \sum_i u_i\le\min\{1/512,225\varepsilon/(1024n)\}=g .
\]

On vectors sorted from largest to smallest, the operation replacing
\((u_1,\ldots,u_m)\) by the sorted version of
\((u_2,\ldots,u_m,u_1/4)\) is monotone in every coordinate. Thus the
uncontracted greedy sequence dominates the actual sequence at equal
geometry depth, even with intervening shape splits. To count a conservative
prefix quickly, quarter each initial contribution until at most \(4g/m\).
This performs all reductions of values strictly above that threshold in a
possible greedy order. If the sum criterion held earlier the count is still
an upper bound. Afterwards only a short greedy suffix is needed. All
comparisons are rational and the maximum over the root boxes is used.
The count bounds geometry splits on a path, including those taken before
a tighter target was requested when the same stage is retained.

In the grouped chart the 9034 relative-width charge and split rule still
apply. Bisecting the integer exponent span until it is at most one, or
until the endpoint ratio is at most four, needs at most the ceiling of
the base-two logarithm of the initial span, with zero steps for a span
below two. After \(j\) further arithmetic splits the full width relative
to the lower endpoint is at most \(3/2^j\). The corresponding
\(\rho=(h-l)/(h+l)\) is at most \(3/(2^{j+1}+3)\). The grouped charge
is at most \(\varepsilon/4\) once
\(9nD\le\varepsilon 2^{j+1}(2^{j+1}+3)\).
Summing a sufficient count over axes is safe because a split always
selects the largest relative width. These refinements retain the
\((m/2)\log_2(1/\varepsilon)+O_X(1)\) strict-data depth bound at fixed
sample. They give no uniform time bound on the entire search.

## Arithmetic checks

The implementation counts paths with GMP rationals and evaluates individual
geometry gates using FLINT rationals. It compares the exact weighted squared
widths before selecting an axis, resolving ties in index order. The scalar
fallback multiplies all squared widths by the same positive factor before
computing the maximum, which preserves this order. A charge requiring the
earlier local triangular calculation still uses its 128-bit outward enclosure.
The R implementation of the same decision remains available if the native
rule declines. The gate can be compared directly against an independent
GMP implementation, including intervals below binary64 range.
