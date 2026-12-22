# Reproducible comparison with MittagLeffleR

## Scope, provenance and methods

The numerical baseline is **PrabhakaR 0.2.1**, GitHub commit
[d0306294c23af2706c7d1df4f0f26846377b477e](https://github.com/rvcuenca/PrabhakaR/commit/d0306294c23af2706c7d1df4f0f26846377b477e),
built from source, against **MittagLeffleR 0.4.1**, installed from CRAN.
This is an evaluation benchmark, not a modification of either numerical
engine or an evaluation of the packages' respective distribution models.

Both are evaluated for the same *unnormalized* value
$E_{a,b}^{g}(-x)=\sum_{k\ge0}(g)_k(-x)^k/(k!\Gamma(ak+b))$.
The common domain contains positive real shapes with
$0<a\le1,\ b\ge ag,\ g>0,\ x\ge0$. PrabhakaR's CM specialization
does not provide arbitrary positive or complex arguments. MittagLeffleR's
documented `mlf(z, a, b, g)` supports positive real arguments in documented
cases, exposes the third shape and uses Garrappa's inverse Laplace
transform approach. Its ordinary-scale function returns a value, not a
per-value error enclosure; inspection of its R source shows an initial
internal target of 1e-15 that can be relaxed. This is not a guaranteed
observed absolute accuracy or a user-selectable precision/tolerance.
Classical Mittag-Leffler distribution functions are distinct from
Prabhakar-normal models.

The fixed grid has 16 shape sets and 154 distinct cases, all with exact
binary64 (dyadic) inputs. These include ordinary and cancelled boundaries,
near-boundary values, alpha=1 endpoints, small and large shapes, zero,
and x from 2^-40 through 1,000,000. The largest arguments occur in
analytic-reference cases, not every shape. The grid is a deterministic
challenge set, not a random draw from an application population.
The authoritative machine-readable inputs are
[`reference-input.txt`](results/reference-input.txt), which contains
round-trip 17-significant-digit binary64 strings, and the exact dyadic
grid definitions in `compare.R`. The numeric input fields in `grid.csv`
and `accuracy.csv` are R's display/export decimals and need not round-trip
to the identical binary64 value (notably near the cancellation seam).
Use the canonical input file and case identifier for exact replay, not
the shortened CSV input fields. The discrepancy affects 24 grid cases
(96 method-by-case result rows), not the inputs to the executed code.

The standalone C++ reference, independent of either R package's
evaluator, uses FLINT/Arb ball arithmetic (which is also a dependency
of PrabhakaR, so library-level independence is **not** claimed).
Some analytic branches also use the same mathematical identities and
FLINT primitives as the package (e.g., the exponential, regularized
confluent hypergeometric and half-order error-function calculations).
These comparisons exercise separate drivers, input mapping, arithmetic
and returned error bounds but do not independently validate a defect
shared by those primitives. In particular, the largest-x cases are
analytic rather than independently summed general-shape cases.
Analytic reductions are used at x=0 (1/Gamma(b)), a=1 (regularized
confluent hypergeometric function; exponential when b=g), and
a=1/2, g=1, b=1 or b=1/2 (scaled complementary error function
and its recurrence). Otherwise it evaluates the defining alternating
series. For y=ak+b>1, convexity of log Gamma gives
psi(y) >= log(y-1) and Gamma(y+a)/Gamma(y) >= (y-1)^a.
For k>=K the absolute term ratio is bounded by
x max(1,(g+K)/(K+1))/(aK+b-1)^a. Once this bound is below one,
terms decrease; the absolute alternating remainder is no greater
than the magnitude of the last included term. That magnitude is
added to the ball radius. Precision is increased through 256, 1024,
and 4096 bits as needed; every reference must be positive, finite
and have at least 110 relative accuracy bits. The reference exports
outward-rounded binary interval endpoints as exact integer mantissas
and exponents, including separate log intervals. For the exponential
case with Gamma(b)=1, the log reference is exactly -x. Reference
construction failure aborts the benchmark; no points are silently dropped.

The returned binary64 values and bounds are converted to exact GMP
rationals for comparisons. Upper absolute error is the greater distance
from the returned value to the reference endpoints; upper relative error
divides by the strictly positive lower endpoint. An error bound passes
the strong comparison if it contains the entire independently computed
reference interval. Disjoint or overlapping-but-not-containing intervals
are reported separately; this is not evidence of certification beyond
the grid. Absolute errors are calculated on the scale requested.
For `mlf_log`, log is applied to a strictly positive finite ordinary
output, not an independent logarithmic evaluator. A reported zero at
a positive target is marked even if it meets absolute tolerance. Displayed
numeric error magnitudes may underflow or overflow; log10 error columns
retain scale. The hex columns preserve exact binary64 outputs.

PrabhakaR's default double evaluator is called with diagnostic bounds
(default 1e-12 absolute tolerance). The value-only interfaces are timed
separately; comparator outputs are not assumed accurate. The common
observable timing tier requires positive finite values plus independently
bounded absolute error <=1e-12 and relative error <=1e-8 in both packages.
This is a threshold screen, **not** equality of their internal error
targets. Each scalar pair gets three replicate blocks with randomized method
order within each block; vector pairs use the full fixed-shape vector only if every
scalar point passes the tier. Warmups and pre-/post-timing values and
the final value from the timed loop are checked. Clock time is measured
for repeated calls (at least 0.03 s where feasible, up to 1024 repetitions)
including ordinary R call overhead. Only complete six-block pairs enter
ratios; failures and excluded cases remain in the raw files. The timing
ratio is MittagLeffleR time divided by PrabhakaR time. A cooperative
10-second R time limit is applied per guarded operation, not a hard
native-code wall-clock deadline. These are warm, in-process,
single-machine, single-thread observations. No claim about cold startup,
all inputs, Windows, or uniform speed/accuracy is made.

Twelve additional value/log checks (six selected grid points) use
PrabhakaR's MPFR mode with 1e-30 absolute tolerance. They are not timed
against the ordinary binary64 comparator.

## Results

### Numerical accuracy (all 154 cases)

| Measure | PrabhakaR value | MittagLeffleR value |
| --- | ---: | ---: |
| Finite positive results | 150/154 | 153/154 |
| Positive target rounded to zero | 4 | 0 |
| Negative result | 0 | 1 |
| Absolute error upper bound <= 1e-12 | 154/154 | 151/154 |
| Positive result meeting both timing accuracy thresholds | 145/154 | 141/154 |
| Median upper absolute error among finite results | 3.45e-18 | 1.53e-17 |
| Maximum upper absolute error among finite results | 4.92e-13 | 1.77e-7 |
| Returned bound contains independent reference | 154/154 | Not returned |

All 154 PrabhakaR ordinary-scale reported bounds also met the requested
absolute tolerance. In particular, an absolute tolerance is not a
relative-error guarantee: the four rounded zeros and five additional
positive outputs did not meet the tighter common relative-error tier.
MittagLeffleR gave a negative output for a=1, b=g=2.5, x=1,000,000
and exceeded the ordinary absolute threshold at three grid points.

| Log-scale measure | PrabhakaR direct log | log(MittagLeffleR value) |
| --- | ---: | ---: |
| Finite returned log result | 153/154 | 153/154 |
| Absolute log error upper bound <= 1e-12 | 153/154 | 138/154 |
| Maximum upper absolute log error among finite results | 7.33e-13 | 9.9995e5 |
| Returned bound contains independent log reference | 153/153 returned | Not returned |

PrabhakaR refused the log evaluation at a=1, b=g=2.5, x=1,000,000
with a dyadic rational exponent resource-limit error; the corresponding
MittagLeffleR log was unavailable because the linear output was negative.
The comparator's largest log error occurs on the exponential endpoint,
where taking the logarithm of a very small inexact ordinary-scale result
is ill-conditioned. The direct log interface is a material distinction,
not an identical API comparison. All 12 selected MPFR value/log
evaluations returned bounds no greater than 1e-30 containing the
reference intervals. This is limited evidence on selected inputs,
not validation of every MPFR evaluation.

### Execution time (matched tier only)

| Measure | Scalar | Fixed-shape vectors |
| --- | ---: | ---: |
| Eligible pairs | 136 of 154 | 12 of 16 |
| Complete timed pairs | 133 | 12 |
| PrabhakaR faster | 117/133 | 12/12 |
| MittagLeffleR faster | 16/133 | 0/12 |
| Ratio of sums of within-pair median times (ML/PN) | 5.00 | 7.74 |
| Median within-pair ratio (ML/PN) | 6.79 | 6.80 |
| Minimum–maximum paired ratio (ML/PN) | 0.49–25.57 | 4.05–30.87 |

The three scalar pairs c148, c149 and c150 failed the PrabhakaR
value-only pre-timing accuracy screen on their first replicate despite
passing the diagnostic-call tier. All three whole pairs were excluded
from the timing aggregates, not from the accuracy results. Eighteen
additional scalar cases did not qualify for timing at all. Four shape
vectors did not qualify for vector timing. No timing superiority is
asserted on these unmatched cases. The measured ratios demonstrate
a speed advantage on many of the **matched** cases in this experiment,
but PrabhakaR is slower on some cases and a stricter tolerance or
precision promotion may require additional work. These are descriptive
measurements with no population inference.

The benchmark completed with exit code 0. An R data-frame construction
warning about discarded row names was emitted during result assembly;
the CSVs retain explicit unique case identifiers and all 616
method-by-case results. No package-evaluator warning was observed
in those calls. The source build used GCC 14.2.0 and FLINT 3.1.0,
with R 4.5.0 on Debian 13, x86-64. Full raw tables are in
[results](results/); [summary.txt](results/summary.txt) reproduces the
reported counts and timing ratios.

### Reproduction

Install the pinned source versions of both packages and their
dependencies. Build the standalone oracle using a compiler with FLINT
3.1+ / MPFR / GMP headers and libraries (adjust flags for local paths):

```sh
g++ -std=c++17 -O2 reference.cpp -lflint -lmpfr -lgmp -o reference
Rscript compare.R ./reference results
Rscript summarize.R results
```

The original PrabhakaR baseline archive SHA-256 was
`b1399246766deb1d0b7324314be802a85b4d6024e7f1e55479bf69da64f40556`;
the CRAN MittagLeffleR 0.4.1 source archive SHA-256 was
`4edc53fa2f7f0d1dde9d237a5663f1f3f4f607172a81d9073efb881a51209fe2`.
The stabledist 0.7-2 archive hash was
`26671710c0d8e3c815b56e6e4f6bc9ea0509db47c0ef5b8acfbfa16095a16fd5`.
The [environment record](results/environment.txt) gives the actual
R and package versions and host CPU. Use the saved results for this report;
reruns are expected to vary in time and sometimes in rounding/caching.
The reference and comparison scripts are supplemental research materials;
the package has no new runtime dependency on MittagLeffleR or on executing
the standalone oracle.

### References

- Garrappa, R. (2015). Numerical Evaluation of Two and Three Parameter
  Mittag-Leffler Functions. SIAM Journal on Numerical Analysis, 53(3),
  1350–1369. [DOI](https://doi.org/10.1137/140971191).
- Gill, G., and Straka, P. (2018). *MittagLeffleR: Using the Mittag-Leffler
  distributions in R*. [DOI](https://doi.org/10.6084/m9.figshare.6235898.v1).
  This is the [package's recommended citation](https://cran.r-project.org/web/packages/MittagLeffleR/citation.html).
  The [CRAN package record](https://cran.r-project.org/package=MittagLeffleR)
  credits Katharina Hees, Peter Straka and Gurtek Gill as authors and
  Roberto Garrappa as contributor.
- Giusti, A., et al. (2020). A practical guide to Prabhakar fractional
  calculus. Fractional Calculus and Applied Analysis, 23(1), 9–54.
  [DOI](https://doi.org/10.1515/fca-2020-0002).
- Cuenca, R. R., Patungan, W. R., and Ragas, R. (2026).
  Complete Monotonicity of the Srivastava-Tomovski Function and Its
  Laplace-Wright Realization: Necessary and Sufficient Conditions.
  [arXiv:2608.08198](https://doi.org/10.48550/arXiv.2608.08198) (preprint).
