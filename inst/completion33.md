# Bounded joint NLL completion in 0.2.0.9033

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

The loss is the total negative log-likelihood. The five rectangles and
normalization match 9032. The public limits remain n <= 1000 and d <= 8.
For the full derivation and reproducible timings see the accompanying
PrabhakaR-9033-Reduction.pdf and evidence archive.

In 9033 the fresh call used completeJointPN with acceleration and 64 steps.
A finite batch can return open_gap. Use the same observations, the same or
a tighter tolerance, and checkpoint=z for subsequent calls. Request the
optional shape prepass only on the initial call. The prepass may finish
without running the reduced cover. Check z$events, z$chart and z$seed.
verifyCompletePN(X,z) replays the recorded seed and every completion batch.
The internal point decoder gives the feasible witness when the problem is bounded.
Its geometry uses exact fraction strings. Its scatter uses the mean-one
precision convention. A rounded conversion requires a fresh enclosure.

The new engine packs repeated augmented observations into independent
bases. A failed augmentation supplies a violating flat. Equality sets are
read from one basis. Tight-set count does not enter the new search dimension.
With m distinct observations, the auxiliary count is min(m,d(d+3)/2).
In the first chart equal rows share the mean of their weights. In the second
chart an exact orthogonalization gives centered columns with variances in
[1,4). The search uses location and a lower triangular scatter factor there.
Both charts evaluate the physical loss directly at feasible centers.

Let D=d+1, p=d/2, K=32+p and R be the integer Gram determinant after
clearing binary data denominators. Put C=n(R+2DK). In descending row
weights divided by D, first raise the maximum to at least 1/D^2 by common
scaling if needed. List the greedy pivot rows. Floor each successive
pivot ratio and each within-block ratio to its pivot at delta. Cauchy-Binet
and the one-sided conjugate derivative bound imply total loss increase at
most C*delta/2, and the resulting weights are at least delta^D/D.
On strict data delta=1/(1+C) incurs zero loss by the strict rank penalty.
At equality delta=min(1,epsilon/(4*C)) gives allowance <=epsilon/8.
Lower endpoints are charged before pruning. A tighter request can rebuild
a critical cover while retaining both verified global endpoints.

The heap chooses the least lower endpoint, also comparing with the
Gaussian enclosure. Children inherit the parent endpoint and bisect in
cyclic order. At fixed target, any infinite sequence of selected cells
would contain a nested path with convergent lower and upper evaluations,
separated at most by the allowance in the limit. The selected lower
endpoint is then a global minimum among the live bounds. This contradicts
remaining above target. The proof assumes unbounded time, storage and
access to arbitrarily large finite precision. It supplies no runtime
guarantee on physical machines. A value gap does not imply uniqueness,
parameter accuracy or attainment at a critical sample.

The 9031 model and tree tags remain readable. A 9032 completion checkpoint
uses its own engine, described in completion32.md. Start a fresh run to use
the reduced engine. A trusted schema-3 tree may seed a fresh run. A checksum
detects accidental corruption only. Do not load untrusted RDS files.
