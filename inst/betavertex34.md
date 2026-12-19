# Beta profile at rational vertices and arbitrary working precision

This optional step concerns strict samples only. It requires a verified
positive lower bound on the normalized stationary weights at each fixed
shape. The bounds in UNIFORM.md or pin34.md suffice. If a numerical
inclusion fails, the parent cover remains responsible for that cell.
The step places no assumption of uniqueness on the minimizing geometry.

Write p=d/2, D=d+1, k=a+p and c=k+delta. Use the raw precision
S ~ Beta(a,delta), its mean m=a/(a+delta), and the raw scatter
V=m Omega. Put z_i=(x_i,1), A=sum w_i z_i z_i', q_i=n z_i' inv(A) z_i/2
and b=n/(2 sum w_i). The fixed-shape minimizer exists by strict dispersion.
Its geometry has raw weights w_i=W(q_i-b) where W is the mean of S under
the tilt S^p exp(-uS). The prior lower bounds on normalized weights are
multiplied by m. The upper bound is k/c. Since W(u)>=k/(c+u) and
sum w_i (q_i-b)=np, the mean raw weight is at least a/c.

For l<=w<=h, the radius is bounded by q_i(h)-min(b(l),c/(2a))
and q_i(l)-max(b(h),c/(2k)), intersected with [0,infinity). Intersect
the weight box with the corresponding image under decreasing W.
The initial coarse contractions use the positive binary64 recurrence in
beta-proof.md with outward endpoints for k and delta. For fixed truncation
order its two bounds for W grow with k and decrease with delta and radius.
Indeed each step x -> (delta+u*x)/(K+delta+u*x) increases with x, delta
and u and decreases with K. Its two starting bounds have the same order.
The final step k/(k+delta+u*x) reverses the order. The original log error
bound and inflation apply, including rounding after extracting the
directed endpoints, under the same IEEE assumptions. If contraction
is slow, the remaining calculations need only the achieved enclosure.

## A verified Newton correction with a small linear system

Center at the dyadic positive vector v and let w_i=v_i(1+t_i) with
|t_i|<=rho<1. In the rest of this section evaluate A, b, q at v. Write
A(w)=A+E. Then -rho A <= E <= rho A. The first-order part of the
radius change is

    du_i = -n/2 sum_j v_j (z_i' inv(A) z_j)^2 t_j
           + b sum_j v_j t_j / sum_j v_j.

Diagonalize inv(sqrt(A)) E inv(sqrt(A)) and use
1/(1+y)=1-y+y^2/(1+y). The remainder after subtracting du_i is at
most (q_i+b)rho^2/(1-rho) in absolute value. The full change is bounded
by (q_i+b)rho/(1-rho). For the raw beta tilt, W'=-Var(S)=-s_i^2 and
W'' is the third central moment. Its absolute value is at most the
variance, hence at most 1/4, because 0<=S<=1. Consequently every
stationary vector satisfies

    (I-J)t=f+e,   (Jt)_i=-s_i^2 du_i/v_i,
    f_i=(W(q_i-b)-v_i)/v_i,
    |e_i| <= [s_i^2(q_i+b)rho^2/(1-rho)
              + ((q_i+b)rho/(1-rho))^2 / 8] / v_i.

All moments in this step are ratios of ordinary Kummer functions
enclosed with Arb. Define y_i=inv(A)z_i and let the index jk range over
the lower triangle including the diagonal, with component D the constant
coordinate. The factorization J=UT uses

    T_(jk),i = v_i z_ij z_ik,
    U_i,(jk) = s_i^2/v_i [
        (n/2)(2-1{j=k}) y_ij y_ik - (2 b^2/n) 1{j=k=D} ].

If Arb certifies a finite inverse of I-TU, then
(I-UT)^(-1)=I+U(I-TU)^(-1)T. Thus the only inverse needed for the
correction has order D(D+1)/2, at most 45 for d<=8. Apply this identity
to the full ball f+e, then intersect v_i(1+t_i) with the previous box.
The argument retains every stationary solution initially in that box.
It does not require a local iteration to converge.

## Two-sided prices and an interval floor

The dyadic center v defines an unrounded feasible raw geometry. Its
normalized weights are stored as exact fractions v_i(a+delta)/a.
Use det V=det A/(n^d sum v_i) and the Kummer formula in beta-proof.md
to enclose its cost J0. By the determinant regret inequality proved
there, subtract nD[-rho-log(1-rho)]/2 from J0 for a lower bound on
the entire fixed-shape minimum. The upper endpoint of J0 is feasible.

Use separate shape interpolation as in beta-proof.md. With the second
coordinate bounded above by D0, an upper curvature constant for the
first on [l,h] is n times psi'(l)-psi'(l+D0). The difference is a
sum of positive decreasing terms

    f(j)=1/(l+j)^2 - 1/(l+D0+j)^2.

Sum indices 0 through 7 and bound the remainder by the integral from
7 to infinity. For delta<=1 the second log-delta interpolation from
beta-proof.md is also evaluated. For endpoint floors L,R, let s bound
the curvature in unit-segment coordinates, including the squared
coordinate width. Then a valid floor for every t in [0,1] is

    min(L-s*t^2/2, R-s*(1-t)^2/2).

This is the smaller endpoint of a tangent to the quadratic
(1-x)L+xR-s*x*(1-x)/2. The selected t affects sharpness only. Apply
this first along delta at each endpoint of a and then across a. An
eligible node can therefore advance by shape subdivision alone.
A cache local to a batch reuses evaluations with identical exact
vertex coordinates and working precision.
