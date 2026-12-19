# A joint enclosure on a shape rectangle

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

A successful boundGeometryPN call encloses the best total negative
log-likelihood on the supplied rectangle with all locations and positive
definite scatters allowed. It cannot discard other shapes. The full
completeJointPN solver combines the same local calculations with a cover
of the entire bounded problem. This note applies to strict data. Every
fixed shape attains its minimum. Compactness and uniform coercivity give
the same conclusion on the rectangle. See completion33.md and UNIFORM.md.

## Coordinates, enclosure, and feasible point

Use raw S, with mean m=a for Student, m=a+v for linked and
m=a Gamma(alpha a+delta)/Gamma(alpha a+delta+alpha) for ordinary. Raw
scatter V and reported scatter Omega satisfy V=m Omega. At a minimizer
the raw weights satisfy w_i=h_u, and the geometry is the unique weighted
Gaussian solution using divisor n. enclose35.md covers all relevant
solutions simultaneously. Take the midpoint weights and their weighted
mean and scatter factor L to make an invertible reference transformation
z_i=L^{-1}(X_i-mu). Its contribution to the original NLL is n log det L.

In these coordinates write the inverse lower triangular factor as B with
positive diagonal, and the offset as r=B times location. The NLL is
the reference adjustment plus n p log(2 pi) minus n log det B plus
sum h(theta,u_i), with u_i=||B z_i-r||^2/2. The affine residual has
Jacobian A_i, so du_i=A_i' (B z_i-r) and d2u_i=A_i' A_i. Each row adds
h_uu du_i du_i' + h_u d2u_i to the geometry block and h_{theta,u} du_i'
to the cross block. The diagonal entries B_jj add -n/B_jj to the score
and n/B_jj^2 to the Hessian diagonal. See closed35.md and ordinary35.md
for all derivative enclosures. The ambient dimension is at most 47.

Interval weighted moments, elimination, Cholesky and triangular solution
give an outer rectangle of inverse factors and offsets. A projected
Newton iteration only proposes shape and positive weights. The shape
uses an original endpoint fraction or a verified interior dyadic. Divide
raw trial weights by m and choose represented positive dyadics. Multiply
these exact normalized weights by m again before re-evaluating the raw
geometry and likelihood. This matters for an irrational ordinary m.
The reported rational geometry is formed from the same normalized
weights on the original data. Enlarge the box to contain the resulting
feasible point x0. No estimate obtained during the iteration is a proof.

## Simultaneous stationary enclosure and objective bound

Write the variables as shape s and geometry y. For any optimum in the
rectangle put d=x*-x0. A full Hessian enclosure H on the convex hull
contains the average Hessian along the segment. The geometry score at x*
is zero. Therefore

    d_y in -H_yy^{-1} [g_y + H_ys d_s],     g = grad J(x0).

When the inverse verifies, intersect the geometry with this enclosure and
include x0 again. A failed optional inverse changes nothing. Recompute
H on the resulting hull.

Taylor's formula gives J(x*)=J(x0)+g'd+d'Kd/2. Here K is the integral
of Hessians with nonnegative density 2(1-t) along the segment, so K
belongs to H as well. Choose a free block F containing all geometry and
any subset of the shapes. Let S consist of the remaining bounded shapes.
With A=K_FF, B=K_FS, C=K_SS, verify positive definiteness of the whole
interval block A using Cholesky. Completion of the square gives the
lower increment

    -g_F' A^{-1} g_F / 2
    + (g_S-B' A^{-1} g_F)' d_S
    + d_S' (C-B' A^{-1} B) d_S / 2.

Combine half the last matrix-vector product with the linear coefficient.
Enclose each resulting coefficient by intervals. The minimum of its
product with the corresponding displacement occurs at a displacement
endpoint for each fixed coefficient. Sum those lower bounds. Maximize
over the at most eight successful subset choices. A stationary shape
need not be interior. If all shapes are free, this reduces to the full
Hessian argument. If every test fails, no Hessian-based floor is used.
The diagnostic mask marks bounded shapes by increasing powers of two.

## Independent interpolation

For Student and linked the fixed-corner supports in tangent35.md or the
joint kernel provide lower bounds. For fixed geometry and r=1+u, the
linked loss is C(a)+(a+p) log r-log(1+vD), with
C=log Gamma(a)-log Gamma(a+p) and D=(a+p)/(ar)-1. The last log is convex
in a since it is log(c1+c2/a) with c1>0,c2>=0. Thus h_aa <= C''(a),
decreasing by the trigamma series. At fixed a, -1<=D<=p/a and
h_vv <= max(1/(1-v_hi),p/(a+p v_lo))^2. Student drops the v term.
Multiply by n for the total loss. If its second derivative is bounded
above by M, the endpoint chord less M times the squared width times
t(1-t)/2 is a lower support for every geometry at fraction t.
The lower bound remains valid after taking the infimum in geometry.
Minimize it using a supporting tangent of this convex quadratic. Apply
first along v at each fixed a endpoint and then along a. The corner
coordinates are exact. Repeated evaluations cache only matching
precision, shape, family and strength inside one batch.
