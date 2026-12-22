# Numerical evaluation and benchmark guide

PrabhakaR provides numerical evaluation of the three-parameter
Mittag-Leffler (Prabhakar) function, with particular emphasis on
completely monotone functions, absolute error control, logarithmic
evaluation, configurable precision, and applications to
Prabhakar-normal statistical models.

This guide compares **PrabhakaR 0.2.1** and **MittagLeffleR 0.4.1**
on 154 common-domain inputs spanning 16 shape sets. PrabhakaR attained
the ordinary-scale absolute error threshold of 1e-12 on every tested
input. Among complete matched scalar evaluations, it was faster on
117 of 133 inputs; it was faster on all 12 matched fixed-shape vectors.
Direct logarithmic evaluation also retained accuracy in cases where
taking the logarithm of an ordinary-scale result was numerically
difficult. These findings describe the tested parameter and argument
ranges, not every possible input.

## Choosing an evaluator

The two packages evaluate the same unnormalized function
$E_{a,b}^{g}(-x)=\sum_{k\ge0}(g)_k(-x)^k/(k!\Gamma(ak+b))$
on the common completely monotone domain:
$0<a\le1$, $b\ge ag$, $g>0$ and $x\ge0$.

| Capability | PrabhakaR | MittagLeffleR |
| --- | --- | --- |
| Evaluation function | `prabhakar_cm()` | `mlf()` |
| Argument domain | Nonpositive real arguments in the completely monotone parameter regime | Broader argument domain in documented cases |
| Numerical method | Specialized completely monotone evaluation | Garrappa's optimal parabolic contour method |
| Numerical accuracy control | Requested absolute tolerance and returned error bounds | Ordinary values without a per-value error enclosure |
| Logarithmic evaluation | Direct log interface | Logarithm of ordinary result |
| Precision | Configurable, including MPFR | Ordinary floating-point evaluation |
| Statistical models | Multivariate Prabhakar-normal distributions | Classical Mittag-Leffler distribution workflows |

For computation on the completely monotone domain, PrabhakaR is
particularly useful when a numerical error bound, a logarithmic
quantity or higher precision is required. MittagLeffleR is an
alternative for users needing its broader argument coverage or its
classical distribution functions. The two statistical model families
are not interchangeable.

## Numerical accuracy

The ordinary-scale evaluation returns the Prabhakar function itself.
The following table summarizes all 154 evaluated inputs.

| Measure | PrabhakaR value | MittagLeffleR value |
| --- | ---: | ---: |
| Finite positive results | 150/154 | 153/154 |
| Positive target rounded to zero | 4 | 0 |
| Negative result | 0 | 1 |
| Absolute error upper bound <= 1e-12 | 154/154 | 151/154 |
| Positive result meeting both timing accuracy thresholds | 145/154 | 141/154 |
| Median upper absolute error among finite results | 3.45e-18 | 1.53e-17 |
| Maximum upper absolute error among finite results | 4.92e-13 | 1.77e-7 |
| Returned bound contains reference interval | 154/154 | Not returned |

![Accuracy thresholds across the complete 154-case grid](figures/accuracy.png)

**Figure 1.** Counts meeting the specified error criteria, including all
154 grid cases. The joint criterion requires a positive finite ordinary
result, absolute error at most 1e-12 and relative error at most 1e-8.
Logarithmic evaluation compares a direct log result with the log of an
ordinary-scale result.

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
| Returned bound contains log reference interval | 153/153 returned | Not returned |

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

## Execution time

The time comparison uses positive finite ordinary-scale values meeting
common absolute and relative error thresholds in both packages.
Each reported ratio is the MittagLeffleR time divided by the
PrabhakaR time; a ratio above one favors PrabhakaR.

| Measure | Scalar | Fixed-shape vectors |
| --- | ---: | ---: |
| Eligible pairs | 136 of 154 | 12 of 16 |
| Complete timed pairs | 133 | 12 |
| PrabhakaR faster | 117/133 | 12/12 |
| MittagLeffleR faster | 16/133 | 0/12 |
| Ratio of sums of within-pair median times (ML/PN) | 5.00 | 7.74 |
| Median within-pair ratio (ML/PN) | 6.79 | 6.80 |
| Minimum–maximum paired ratio (ML/PN) | 0.49–25.57 | 4.05–30.87 |

![Distribution of paired execution-time ratios](figures/timing.png)

**Figure 2.** Ratios of median elapsed times for 133 complete scalar
pairs and 12 complete vector pairs. The vertical reference line indicates
equal performance. Each point represents one input pair or fixed-shape
vector pair; the dark marks show median ratios. The ratio of sums is a
separate aggregate measure reported in the table.

The three scalar pairs c148, c149 and c150 failed the PrabhakaR
value-only pre-timing accuracy screen on their first replicate despite
passing the diagnostic-call tier. All three whole pairs were excluded
from the timing aggregates, not from the accuracy results. Eighteen
additional scalar cases did not qualify for timing at all. Four shape
vectors did not qualify for vector timing. The aggregate timings apply
only to the matched cases. PrabhakaR was
faster in most of these cases, while MittagLeffleR was faster in 16 scalar
cases. Stricter tolerances or higher precision can increase computation.
These are descriptive measurements from a single host, not estimates of
performance in a population of inputs.

## Interpreting the results in practice

- **Absolute and relative accuracy:** the requested absolute tolerance
  is not a relative error guarantee, particularly near zero. Inspect
  the returned error bounds when a small value is important.
- **Underflow and logarithms:** direct log evaluation avoids
  forming the ordinary value before taking its logarithm, but resource
  limits can still prevent evaluation at extreme parameters or arguments.
- **Precision and runtime:** higher precision and stricter tolerances
  can incur extra computation. Benchmarking the intended parameters
  and argument range is more informative than applying a single
  speed ratio to every workload.
- **Scope:** the comparison concerns evaluation of the common special
  function. It does not compare simulation, likelihood fitting, or
  the statistical distributions offered by the two packages.

## Benchmark design and computational environment

The numerical baseline is PrabhakaR 0.2.1, GitHub commit
[d0306294c23af2706c7d1df4f0f26846377b477e](https://github.com/rvcuenca/PrabhakaR/commit/d0306294c23af2706c7d1df4f0f26846377b477e),
built from source, compared with MittagLeffleR 0.4.1 from CRAN. The
benchmark was run with R 4.5.0 on Debian 13, x86-64, GCC 14.2.0 and
FLINT 3.1.0, on an AMD EPYC 9V74 processor with single-thread settings.
See the [environment record](results/environment.txt) for details.

MittagLeffleR's documented `mlf(z, a, b, g)` interface implements
Garrappa's inverse Laplace transform approach. It supports positive
real arguments in documented cases and exposes the third shape.
The R implementation starts with an internal target of 1e-15
that can be relaxed; this is not a guaranteed observed absolute
accuracy or a user-selectable precision/tolerance.

### Test inputs and reference calculations

The fixed grid has 16 shape sets and 154 distinct cases, all with exact
binary64 (dyadic) inputs. These include ordinary and cancelled boundaries,
near-boundary values, alpha=1 endpoints, small and large shapes, zero,
and x from 2^-40 through 1,000,000. The largest arguments occur in
analytic-reference cases, not every shape. The grid is a deterministic
test grid, not a random draw from an application population.
The authoritative machine-readable inputs are
[`reference-input.txt`](results/reference-input.txt), which contains
round-trip 17-significant-digit binary64 strings, and the exact dyadic
grid definitions in `compare.R`. The numeric input fields in `grid.csv`
and `accuracy.csv` are R's display/export decimals and need not round-trip
to the identical binary64 value (notably near the cancellation seam).
Use the canonical input file and case identifier for exact replay, not
the shortened CSV input fields. The shorter display decimals affect 24 grid cases
(96 method-by-case result rows); the canonical inputs are unchanged.

The standalone C++ reference, separate from either R package's
evaluator, uses FLINT/Arb ball arithmetic (which is also a dependency
of PrabhakaR, so the underlying arithmetic library is shared).
Some analytic branches also use the same mathematical identities and
FLINT primitives as the package (e.g., the exponential, regularized
confluent hypergeometric and half-order error-function calculations).
These comparisons exercise separate drivers, input mapping, arithmetic
and returned error bounds but cannot detect all potential errors shared by those primitives. In particular, the largest-x cases are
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
divides by the strictly positive lower endpoint. A returned error bound is counted as containing the reference
when its enclosure contains the entire reference interval. Disjoint or overlapping-but-not-containing intervals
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
single-machine, single-thread observations. Cold startup, Windows, and performance outside this grid
are not measured.

Twelve additional value/log checks (six selected grid points) use
PrabhakaR's MPFR mode with 1e-30 absolute tolerance. They are not timed
against the ordinary binary64 comparator.

### Data and figures

The saved tables contain explicit unique case identifiers and all 616
method-by-case results. Full raw data are in [results](results/), and
[summary.txt](results/summary.txt) contains the counts and timing ratios.
The figures are generated from these saved tables by [plot.R](plot.R),
which uses base R.

## Reproducing the results

Install the pinned source versions of both packages and their
dependencies. Build the standalone reference program using a compiler with FLINT
3.1+ / MPFR / GMP headers and libraries (adjust flags for local paths):

```sh
g++ -std=c++17 -O2 reference.cpp -lflint -lmpfr -lgmp -o reference
Rscript compare.R ./reference results
Rscript summarize.R results
Rscript plot.R results figures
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
the standalone reference program.

## References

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
