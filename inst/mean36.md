# Conditional mean bounds for large physical vertices

Write $w$ for stationary weights with mean $m$, and let
$u_i=Q_i(w)-1/(2m)$, with $Q_i$ the augmented weighted leverage
including its factor $n/2$. In the componentwise order $Q_i$ decreases
with weights by the inverse matrix order. The posterior mean $W(u)$
is nonincreasing because its derivative is minus a posterior variance.

Start with a certified box $l\le w\le h$. For a proposed threshold
$t>0$, under the hypothesis $m\le t$, a conditional lower bound $L$
initially equal to $l$ can be increased componentwise to at least
$W(\max(0,Q_i(L)-1/(2t)))$. This follows by substituting an upper bound
on the true radius. Without conditioning, $m\ge\min(t,\bar L)$, since
the alternative is $m>t$. Similarly, under $m\ge s>0$ an upper vector
$U$ initially equal to $h$ can be decreased to at most
$W(\max(0,Q_i(U)-1/(2s)))$, giving $m\le\max(s,\bar U)$.
Only the unconditional mean bounds are retained. Floating proposals do
not enter the proof except as chosen positive thresholds. Each directed
comparison with a mean uses an interval sum. Failure of a later trial
leaves earlier valid mean bounds intact. The final regret test uses the
unconditional box.

For more than 128 observations the physical solver skips the repeated
quadratic cross-leverage calculations. This optional mean test uses the
linear-cost Gram projections of vertex.md at fixed dimension. Its finite
iteration limits do not imply any particular degree of contraction.
