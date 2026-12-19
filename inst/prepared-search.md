# Validated inputs during likelihood search

All public entry points validate the original arguments and model records.
The fitter checks dimensions, labels, finiteness, the input size, tolerance,
and every proposed start as before. It retains one flattened binary64 copy
of the validated data and one exact tolerance within a fitting call.
A generated proposal is resolved with the same model validator as pn_model.
The exact law and record travel together through its likelihood calculation.
Only the accepted pair supplies the next posterior request. Rejected
candidates cannot replace the accepted law. Resuming an allocation retains
that pair. Raw posterior results use the same precision conversion code.
The R request paths share the native calls and interval checks with
nllPN and posteriorPN. The public API does not accept a prepared object.

An eight-entry first-in, first-out list maps exact canonical law records
to the three rational coordinates. Identity of all law fields is required.
A hit changes no entry order. The list is private to this fitting call.

At dimensions 3 through 16, one native slot can retain a positive
factorization of a binary scatter. Before lookup the native routines
still check dimensions, finite entries and symmetry. Every lower-triangle
entry must agree as an exact rational. A hit copies the pivots, multipliers,
determinant and diagonal flag. Location and observation coordinates are
always taken from the current request. A miss updates the slot only after
a successful exact LDL factorization. The slot never stores pointers to
R-owned objects, data rows, points, gradients, tolerances or fitted answers.
A sampling reserve, a region, and a scatter supplied as exact text do
not reuse that factorization. Public fitting functions use on.exit cleanup
on success and on error. A nested fit may evict or disable reuse in its
caller, which then refactors as needed. The counters describe one slot
lifetime and are private diagnostics. No accuracy decision reads them.

These optimizations do not reduce the number of requests charged against
a call budget. A process time limit can stop a different number of requests
on different runs. Compare exact traces with the CPU cutoff disabled.
The jointly bounded likelihood, strict descent inequality, and ranking
of endpoints keep their original definitions. No general global optimum
is established.
