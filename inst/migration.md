# Migrating to PrabhakaR 0.2.3

## Upgrading from 0.2.2

Existing calls need no changes. Some logarithmic evaluations that
previously reached a resource limit now succeed at the requested
tolerance. For example, `prabhakar_cm(5000, 1, 1, 1, log = TRUE,
precision = "auto")` returns -5000.

Some extreme ordinary-scale requests with `precision = "mpfr"` can now
report `RESOURCE_EXHAUSTED`. In 0.2.2, rounding toward positive infinity
or away from zero in FLINT could let a very small error bound bypass
the limit on conversion to an exact fraction. If you need the logarithm,
request `log = TRUE` directly.

If your analysis handles failed evaluations separately, check which
observations succeeded before and after the upgrade. Keep the original
package version and dependencies when reproducing earlier results.

## Density changes introduced in 0.2.2

All 15 exported functions keep their existing arguments. Some density
and log-density calculations that previously failed now succeed at the
same tolerance. A retry within the same method can also resolve a value
that previously needed a different method. In `dPN()` log-density
diagnostics, the `fallback` attribute records only actual changes of
method. See the [density evaluation note](density-batch.md) for details.

## Migrating the 38-function interface

The following 15 names form the supported interface in 0.2.0.9042,
0.2.1, 0.2.2 and 0.2.3.
The package continues to register 18 S3 methods, including methods
for historical pilot fits.

`prabhakar_cm()`, `pn_model()`, `momentPN()`, `regionPN()`, `dPN()`, `rPN()`, `projectPN()`, `radiusPN()`, `dPNrad()`, `pPNrad()`, `posteriorPN()`, `nllPN()`, `fitPN()`, `fitJointPN()`, `verifyCompletePN()`.

### Existing analyses

In 0.2.0.9041 the 23 names below are deprecated in the documentation.
They remain callable without added run-time warnings so existing scripts
and checks can run unchanged. In 0.2.0.9042 they are private. Code using
a withdrawn name through the attached package or the double-colon operator
will fail. Keep 9041 in a separate library for exact reproduction of such
analyses. Start a fresh session when switching versions. The implementation
of every former function remains in the package for testing and replay.

| Former functions | Migration |
| --- | --- |
| `completeJointPN()`, `pointCompletePN()` | Use `fitJointPN()`. Read `fit$checkpoint` and, after replay of a finite fit, `fit$point`. |
| `estimatePN()` | The pilot estimator has no equivalent public call. Choose `fitPN()` for a specified family or `fitJointPN()` for the restricted union when that is the intended analysis. |
| `certifyJointPN()`, `verifyTreePN()`, `refineJointPN()`, `accelerateJointPN()`, `interiorJointPN()` | Use optional acceleration on a fresh joint fit and continue its completion checkpoint. A stand-alone historical search tree needs the version that exposes its own verifier. |
| `rPNrad()`, `qPNrad()`, `pPN1()`, `qPN1()` | Use `radiusPN(rPN(n, model), model)` for observed radii when appropriate. Random streams and precision can differ from direct radial draws. Radial CDFs remain available. Direct quantiles and signed tails have no general public replacement. |
| `searchPN()`, `allocatePN()` | Retain 9041 for experiments on multiple starts or allocation of a fixed budget. |
| `certifyPN()`, `verifyPN()`, `certifyBoxPN()`, `verifyBoxPN()`, `verifyJointPN()` | Preserve the original program and verifier for these distinct optimization problems. |
| `regionsJointPN()`, `tightenGeometryPN()`, `boundGeometryPN()`, `verifyGeometryPN()` | Use 9041 to reproduce region and geometry calculations. A completed fit has a different scope. |

### Package versions and saved models

Use `getNamespaceVersion("PrabhakaR")` to identify the version of the
loaded package. The software version and serialized compatibility tags
serve different purposes. New schema-1 models use the compatibility tag
`PrabhakaR-0.2.0.9031`. Intact, valid schema-1 model records with tags
from 0.2.0.9000 through 0.2.0.9031 remain readable and retain their
original tags and receipts. Do not rewrite a saved model's tag to match
the loaded package version. See `help("pn_model")` for model receipts
and reuse.

Versioned mathematical notes under `inst` identify the implementation
discussed. The [completion notes](completion.md) describe the active
joint-likelihood workflow and link to earlier algorithm-specific notes.
Use the corresponding dated notes when reproducing earlier calculations.
Consult `NEWS.md` in the package source or the installed package's release
history for changes across versions.

### Read an existing completion checkpoint

Use only a trusted record. Preserve the original R version, numerical
dependencies, data, labels and row order. A serialization change can
invalidate a checksum. Never overwrite a checksum to force a match.
Here `X`, `z` and `intended` are the original observations, completion
checkpoint and independently recorded exact target text.

```r
stopifnot(isTRUE(PrabhakaR::verifyCompletePN(X, z, epsilon = intended)))
fit <- PrabhakaR::fitJointPN(X, checkpoint = z, inspect = TRUE,
                             epsilon = intended)
stopifnot(isTRUE(fit$replay), identical(fit$checkpoint, z))
if (identical(fit$status, "open_gap")) {
    more <- PrabhakaR::fitJointPN(X, checkpoint = z, steps = 16L)
    stopifnot(isTRUE(more$replay), identical(more$target, fit$target))
}
```

Use `fit$point` for the exact feasible witness, if present. A numerical
display and a separately evaluated rounded model have different guarantees.
An open gap can replay successfully. An unbounded likelihood has no finite
witness. Refit or inspect the original checkpoint to obtain a new report.
Do not change the package version, engine tags or checksum in an old report.
