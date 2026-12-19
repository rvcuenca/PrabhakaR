# Point derivatives and precision scheduling

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

Use nllPN with fast_derivatives = TRUE at order 1 or 2. The direct default
retains the earlier path. Endpoint assessment and curvature polishing in
searchPN and allocatePN opt in. The scalar argument accelerated = TRUE
continues to require order 0. No new regional or posterior routine is used.

## Positive beta series

For beta shapes b = a + delta and q equal to half the squared distance,
put z = q b/a. At orders one and two, fast_derivatives can try the
existing differentiated Kummer series early when 48 <= z <= 512
and the working precision is 96 to 512 bits. If q <= 1 and 2q/a <= 1
are both verified, stay on the regular route. A large multiplier b/a
can push z above the threshold even when the direct moments series
is inexpensive. This scheduling rule is
heuristic. If a bound is unavailable, the usual radial routes remain
eligible under the same deadline and precision checks.

For s = d/2 + j and j = 0, 1, 2, the k-th term is

    exp(-z) (b/a)^s Gamma(b) Gamma(a+s) / (Gamma(a) Gamma(b+s))
        * (delta)_k z^k / ((b+s)_k k!).

The terms are positive. From the first omitted term k, all later
ratios are at most R = z/(k+1). If R < 1, log derivative bounds grow
at most linearly in the additional index l. The corresponding
second derivative bounds need a factor (l+1)^2. Summing against
R^l gives (1+R)/(1-R)^3, bounded by 2/(1-R)^3. The native evaluator
propagates a common absolute tail bound through the shifted moments
before normalization. It checks every 64 terms, up to 1024 per shift
for this early trial. The method beta_kummer_series reports the
maximum prefix length across shifts. The separate recovery path
retains its 24576 limit. All output conversion tests still apply.

## Early shifted contour for beta derivatives

At the same point orders and working precisions, beta_early_residues
tries the existing differentiated, shifted contour when the enclosures
prove 512 < z <= 3072, a <= 16 and b <= 64. Then q/a = z/b > 8.
The upper shape limits reduce unsuccessful probes for concentrated
laws or large multipliers. They are scheduling choices. Shortening the
positive series outside its tested interval is unnecessary.

For this beta face, use the shifted Mellin expression in row-recovery.md
at alpha = 1 and m = a/b. The beta moment formula supplies the same
initial inversion, and the signed residues include 1/Gamma(delta-k).
A zero of this entire reciprocal does not cancel its shape derivatives.
The unrotated decay rate in that document vanishes on the beta face.
Instead rotate the Euler integral of Gamma(A+i*y) by sign(y)*pi/3.
For A > 0, deformation inside the open right half-plane is valid since
the small arc is O(radius^A) and the large arc decays exponentially.
Taking absolute values gives

    |Gamma(A+i*y)| <= 2^A Gamma(A) exp(-pi |y|/3).

Consequently the integrated majorant in row-recovery.md gains 2^A
and uses lambda = pi(5/6 - alpha/2) = pi/3. All other factors, paired
ratios and the degree-seven bound apply with the same positivity tests.
Differentiation uses the original gamma derivatives. The rotation
only bounds their common gamma factor. The positive decay rate persists
locally in the beta coordinates, justifying the differentiated contour.

An early attempt uses at most min(max_terms,192) residues. The relative
tail check precedes normalization. Each needed normalized slot must be
finite with radius at most 2^(-floor(p/2)-4) for p working bits. On a miss
the regular evaluator remains available at that tier and under the same
deadline. The recorded count describes the successful method only.
The original output accuracy, storage and fallback checks remain in force.

## Ordinary coefficients and shape derivatives

Use the notation of scalar-series.md. For j from 0 to 2, the radial
transform is E[T^(h+j) exp(-q T)]. Its coefficient of (-q)^k is

    c(j,k) = E[T^(h+j+k)] / k! = (k+j)! c(0,k+j) / k!.

Differentiate the coefficient in the full intrinsic coordinates (rho,u,v).
The value table carries the three shifts. First derivatives use shifts
0 and 1, and second derivatives use shift 0. The signs for the q
derivatives follow from dF_j/dq = -F_(j+1). The existing joint evaluator
applies the quotient and log rules, then assembles the scatter, location
and shape blocks in observation order. Each Hessian-vector product uses
the same row enclosures as the dense calculation.

For y_k = b + alpha (h+k), set G=log Gamma, P=G' and U=G''. If alpha
equals r/s in lowest terms with s <= 16 and r <= 4, exact rational
comparison proves y_k = y_(k-s) + r at this point. Advance the three
scalar functions by r applications of

    G(y+1) = G(y) + log y
    P(y+1) = P(y) + 1/y
    U(y+1) = U(y) - 1/y^2.

Use direct interval values for the first s entries and other shapes.
The shift identity holds at one shape. Differentiating that identity
as if alpha were constant would be incorrect. Instead compose each
updated triplet with the derivatives of the current argument y_k.

    D G(y_k) = P(y_k) D y_k
    D^2 G(y_k) = U(y_k) D y_k D y_k^T + P(y_k) D^2 y_k.

## Uniform remainder

For c = h+j, let A_k = E[T^(c+k)] R^k/k! at the upper radius R.
For all k >= N, the gamma ratio bound used by Shape::ratio_bound gives

    A_(k+1) / A_k <= B
    B = (R/m) max(1,(a+c+N)/(N+1)) x^(-alpha) (1+alpha/x)^(1-alpha)
    x = b + alpha (c+N).

Indeed log convexity gives Gamma(x+1)/Gamma(x+alpha) <=
(x+alpha)^(1-alpha). Divide by x and use monotonicity of both factors
in x. A plan needs an interval upper bound strictly below one. Absolute
value tails are then at most A_N/(1-B). For k=N+l, arguments and
their first and second shape derivatives grow at most linearly in l.
The existing Shape::tail_bound uses, on x>0, |psi(x)| <= 1+1/x+x
and trigamma(x) <= 1/x + 1/x^2. It bounds each log derivative by a
constant times (1+l)^2. The second coefficient derivative also contains
a product of two first log derivatives. The common polynomial factor
(1+l)^4 is bounded by 24 binomial(l+4,4). Summing its geometric
majorant gives 24/(1-B)^5. Strict contraction and positive shape
arguments persist locally by continuity, justifying differentiation
inside this ordinary-family series. All five tail bounds are checked
again at the selected length. At zero radius only the constant survives.

## Routing and limits

A prepass groups eligible radii up to 3 and above 3 through 16 into
two local tables at most. The outer limits are 96 through 512 bits,
4,096 observations and dimension 16. Degree counts are capped by both
the term budget and 384 or 1,024, respectively. In the upper band, a
derivative tail estimate at up to 256 terms selects 16 or 256 additional
bits, limited by precision_max. It is a cost heuristic. Every actual
plan has to pass the full remainder tests. A guarded solve rebuilds
the Cholesky factors from the original rational LDL decomposition.
Each row's computed q interval must be nonnegative and within its table.
Ordinary Arb interval Horner evaluation propagates both coefficient
and argument uncertainty, followed by the uniform truncation radius.
Each accepted radial factor must be strictly positive. In dimension
two the zero-radius identity stays with the original evaluator.
Ineligible or inaccurate rows fall back. No table crosses a call.

## Precision trial

For an accelerated ordinary point with at most 4,096 rows and dimension
at most 16, let e be the binary magnitude exponent of a downward
approximation to the tolerance. When -448 <= e <= -80, consider the
first requested tier at or above 40-e, clipped to the cap. For scalar
MPFR passes, prefer the first tier at or above 2(16-e), again clipped
to the cap, if the target exceeds the start and both that target and
the clipped tier are at most 512 bits. Try the selected tier only
if higher than the start, within 96 through 512 bits, and at least
16-e bits. A trial may only use shortcut rows. No generic quadrature
is initiated inside a missed trial. On a miss the ordinary grid starts
at precision_start. If the entire enclosure lies in a binary64 gap and
neither neighbor meets tolerance, a second binary64 integral is unnecessary.
Automatic storage can then retry using MPFR. An internal error or elapsed
budget can terminate a call. On the regular schedule, a shortcut storage
failure triggers an original-method retry at that same tier.

The output check still applies to every requested component. These
heuristics may change enclosure widths, near-tie decisions and runtime.
They imply no fixed speedup, hard deadline or global optimum.

## Wider contour retry in 9020

For an accelerated ordinary point derivative with d <= 16 and q > 16,
a failed radial calculation including its residue fallback may attempt
one further contour integration at the current precision. This applies to
MPFR output (including the MPFR part of automatic mode) when the tolerance
is below 2^(-80). Let e be the exponent used in the precision trial above.
Require -304 <= e <= -80, 320 <= p <= 640 and p >= 2(16-e). These are
cost controls. Failure can still cause refusal. The default contour has
4,096 nodes available. The fallback has up to 8,192 and reports the actual
count under recovered_derivative_mellin. It uses the same contour spacing,
discretization proof, polynomial-exponential tail integral and target
2^(-floor(p/2)-4). The larger cap allows a later verified cutoff. All
component rounding and storage checks remain in force. The first result
meeting all requirements wins. A single integration can exceed the soft
budget. The conditional retry does not change the supplied precision grid.
