# Certified incumbent updates

This module changes only the feasible upper bound. It makes no exclusion, stationarity or global optimality claim. The five-family domain, data and scatter convention remain fixed. A valid input checkpoint supplies a feasible model and its upper bound.

## Acceptance rule

Reprice the incumbent and every candidate eligible for acceptance with `nllPN`, using MPFR output, absolute tolerance `1e-26`, and diagnostics. The model in the receipt must match the represented model. Parse the stored center and radius as exact rationals. If $[l,h]$ encloses the current model's total NLL and $[L,H]$ encloses the candidate's, accept only when $H<l$ and the candidate's outward endpoint does not exceed the stored upper bound. Then the exact decrease lies in $[l-H,h-L]$, a strictly positive interval. A refusal or an overlapping interval cannot replace the model. A fresh price for the same model can tighten the stored endpoint without changing the point.

For an exact upper endpoint $H$, convert the GMP rational to a binary64 proposal. If its exact value falls below $H$, advance to the next larger representable double. Check the final inequality again using rational arithmetic. The operation assumes standard IEEE binary64 with gradual underflow. The old and new stored endpoints include different rounding slack. Their difference is not an estimate of the change in the model's NLL.

## Candidate generation

Use the existing dense gradient and Hessian evaluator, shape-coordinate pullback, regularized geometry solve and box-face search. A numerical quadratic step proposes changes to shape, location and log-diagonal Cholesky coordinates. For the linked family the numerical rectangle in $(a,c)$ only generates proposals. Acceptance requires the exact product $1/128\le ac\le127/128$. The other represented laws undergo the same exact prototype membership checks. Try the full step and then fractions $1/2$, $1/4$ and $1/8$ until a decrease is certified. Try a second correction after a successful first correction. The Gaussian point and alternative input charts without a matching pullback bypass this correction.

Optional extra starts use one eligible piece per surviving ordinary leaf. The first starts at the lowest floor. Further starts maximize the squared distance to the nearest preceding start in scaled log coordinates $(\log a/\log 64,\log r/\log 8192)$, divided by one plus the floor excess over the smallest floor. The distance calculation uses interval centers in these log coordinates. The initial shape itself uses the clipped physical midpoint, checked by exact rational arithmetic. The optimization can subsequently move throughout the ordinary prototype. With the incumbent geometry as a whitening transform, L-BFGS-B proposes a full location, scatter and shape fit using the fast numerical radial kernel. Each proposal still requires a separate certified price. After acceptance, try a further Newton correction.

These heuristics can miss a better basin. Their speed or apparent convergence cannot justify pruning. The callback uses a cooperative deadline. If the deadline expires, the caller retains the previous checkpoint.

## Receipts and reproducibility

Each entry of `proof$polish` records the selected model and upper bound, exact initial and final intervals, and the enclosure `gain_lower` through `gain_upper` for the total decrease. The `strict` flag is the direct comparison of final and initial intervals. The diagnostics table records the proposal route, source leaf and slab for an ordinary start, price status, exact endpoints, outward binary64 endpoint and acceptance decision. The source leaf identifies the start only. The row-level gain compares to the immediately preceding accepted model.

The supplementary tests in `qa/price-audit.R` repeat the computation, examine every comparison and reprice both models using the nonaccelerated evaluator at tolerance `1e-29`. Both paths share package infrastructure. The tests provide cross-checks and do not constitute independent mathematical proofs of the underlying kernel.
