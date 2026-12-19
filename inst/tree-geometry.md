# Location and scatter at a minimizing geometry

The five-family prototype uses the mean-one precision
\(T=S/\mathbb E S\) and \(X\mid T\sim N_d(\mu,\Omega/T)\).
At any stationary location and scatter put \(w_i=\mathbb E[T\mid x_i]\).
The Gaussian has \(w_i=1\). The score equations for the free location and
positive definite scatter give
\[
    m(w)=\frac{\sum_i w_i x_i}{\sum_i w_i},\qquad
    C(w)=\frac1n\sum_i w_i(x_i-m(w))(x_i-m(w))^\top .
\]
The denominator of the scatter is the number of observations. Rescaling
the weights changes this scatter. The matrix \(\Omega\) is the scatter in
the normalized precision model. It need not equal the covariance.

By the pinned frame argument in UNIFORM.md, each minimizing geometry has
\(L_i\le w_i\le H_i\) with the positive bounds in the two columns of
`weights`, in original observation order. These bounds also hold for the
Gaussian. Every global minimizer is stationary in these unrestricted
geometry coordinates, including when its shape is on a boundary. With the
tie-preserving query, the retained shapes together with the common image
\(\{(m(w),C(w)):L\le w\le H\}\) therefore cover all global minimizers.
The score equations couple shape and weights. The image of the box can
include geometries incompatible with any retained shape.

## Explicit bounds

The entries of `geometry` are exact rational strings for the recorded
binary inputs. For each coordinate, `mu` gives the minimum and maximum of
that weighted coordinate over the entire weight box. To see why, write
\(y_i=x_{ij}\). At a minimum \(b\) of the weighted average, the minimum
of \(\sum_i w_i(y_i-b)\) is zero. Set \(w_i=H_i\) for \(y_i<b\) and
\(w_i=L_i\) for \(y_i>b\). Either endpoint works at equality.
Thus sorting \(y_i\) and testing prefixes suffices. At a maximum reverse
the endpoint choices. The smallest observation is at or below either
extremal average, so it can always take its upper weight at a minimum and
its lower weight at a maximum. Both searches may therefore start with a
prefix of length one. Distinct coordinate extrema may require different
weights.

For every vector \(v\),
\[
    v^\top C(w)v=\frac1n\min_{b\in\mathbb R}
                \sum_i w_i(v^\top x_i-b)^2.
\]
This minimum increases weakly in each weight. Hence
\[
    C(L)\preceq\Omega\preceq C(H).
\]
The matrices `Omega_lower` and `Omega_upper` store these endpoints in
Loewner order. Their off-diagonal entries do **not** bound the corresponding
individual entries of the scatter. The joint weight image is more informative
than taking a product of the coordinate and matrix bounds.

## Scope

The weight box is common to all queries on the same certificate. Its
geometry bounds concern stationary points, including minimizers. A
positive-gap shape query covers shapes of all strict improvements of the
specified size, but the location and scatter of an arbitrary improving
point need not satisfy a score equation. For any such shape its minimizing
geometry remains covered. These sets carry no statistical coverage level.
