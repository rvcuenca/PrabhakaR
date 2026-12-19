# PrabhakaR 0.2.0.9032 | Bounded likelihood completion

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

The original 9031 model and tree serialization tags are preserved.
Only the separate completion object uses the new completion-9032-v1 tag.
The 9032 manual documents completeJointPN, pointCompletePN and verifyCompletePN together. All new comparisons use rational strings.

## Scope
For augmented data columns z_i=(x_i,1), D=d+1, check D |I| <= n rank(Z_I)
for every row subset. A strict excess gives a collapsing Student model.
A strict inequality for every nonempty proper subset gives attainment.
Equality can lead to a finite limiting value with unresolved attainment.
The domain is exactly the closed 9031 five-family shape prototype.

## Construction
Minimize the profile over auxiliary weights 0<w_i<=D. With k=a+d/2,
h(u)=-log E[T^(d/2) exp(-uT)] and phi(w)=sup_{y>=0}(h(y)-wy), the
profile is the NLL at the Gaussian weighted geometry with radial terms
replaced by d/2 plus phi. Its infimum is exact by concavity and the
supporting lines of h. Feasible upper prices always use the actual
likelihood at this geometry. A cell lower bound is on the dual objective.
It can exceed the actual price at the same weight without contradiction.

Put v=w/D. Factor tight flats F using v_i=s_i product_{F not containing i} t_F.
The s_i range from 2^(-M) to one, where M=n bitlength(R)+6 and
R=det(ZZ') times the square of a common minor denominator. The cube
coordinates below 2^(-M) are clipped to that value for lower bounds.
The upper bound can use unclipped positive centres. Adapt a basis to
all tight flats and cancel their determinant powers. At positive t_F
the only singular terms are (a-1/2)(n-|F|)(-log t_F) and minus n/2
times log(sum v_i). The first uses zero at zero coefficient. The second
diverges to positive infinity when all v_i vanish.

Process the queue in order. Every split bisects the next coordinate.
At depth b use 160+32b bits and level floor(b/chart dimension). Each
fixed rational dual probe and each fixed quadrature rule is eventually
available on all descendants. Refusals inherit and split. Keep the
largest valid lower bound and the best certified feasible upper price.
Prune only at a strict exclusion. The optional 9031 seed improves the
initial bracket after replay and does not control later refinement.

## Limitations
The proof uses finite but arbitrarily large precision, storage and time.
Physical integer limits, allocation failures and interruptions can stop a run.
The exhaustive tree can be prohibitive even for small samples. The new
functions are research interfaces. They do not imply parameter accuracy,
uniqueness, arbitrary-domain existence, or a practical runtime bound.
The companion report PrabhakaR-9032-Termination.pdf contains the full
proof, including the envelope, cutoff, critical boundary and quadrature.
