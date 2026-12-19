# Refining the ordinary tree in version 9036

The internal batch method `interior36` continues a replayable schema-3
tree. A batch uses the same closed shape cover, endpoint definitions and
all-geometry interpretation as `interior31.md`. The new method changes
two parts of that calculation.

* On a ratio interval entirely above or at one, the reciprocal-coordinate
  bound in `inverse36.md` competes with the existing charges. The comparison
  uses the minimum over the full chord in each coordinate separately.
* A competitive inherited knot may have a wide enclosure that persists in
  every incident cell. Before further subdivision the solver can tighten
  that same knot using the original certified vertex algorithm with a
  larger contraction budget. It retains the intersection of the successful
  enclosures and the maximum of all the corresponding lower bounds.

For a fixed shape let the infimum over geometry be $P$. If the previous
direct interval was $[L,U]$, the column already supplied a floor $B$,
and a new direct calculation gives $[L',U']$, then
$$
 \max(B,L,L')\le P\le\min(U,U').
$$
An inconsistent intersection rejects the transaction. An unsuccessful
optional reprice cannot lower the inherited floor. A strict improvement
records an event with one child covering the same rectangle as its
parent. Other cells sharing the knot retain their valid older bounds and
can reuse the new floor when visited. No knot price supplies an incumbent
in this calculation. Some interpolation shapes lie outside the physical
domain.

## Scheduling and reproducibility

A refresh is eligible when the direct interval has width greater than
$10^{-5}$, the floor is within 0.05 above the batch target or below it,
the knot is on the active alpha interval, and the previous contraction
used fewer than 640 steps. A batch checks each such knot at most once.
New direct prices and refreshes allow 640 iterations with a requested
regret of $10^{-8}$. These are scheduling choices. The actual directed
endpoints determine the certificate. The nonpersistent attempted flags
are reinitialized at every batch boundary. An unsuccessful attempt can
therefore be retried after resumption.

The recorded method and batch boundaries identify the replay path.
The direct count is the number of distinct tried knots. The weight-step
count sums the iteration counts of the currently recorded successful
knot calculations. Neither is a cumulative count of all work spent
repricing earlier knots. The event count includes successful price
refreshes. If a selected binary64 interval has no representable interior
split, the method keeps the cell in the partition and ends the batch.
The arbitrary-precision completion stage can continue from the stored
outer cover. This finite accelerator alone gives no target-attainment
or runtime guarantee.
