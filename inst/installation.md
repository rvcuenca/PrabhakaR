# Installation from source

## Requirements

PrabhakaR requires:

- R 4.3 or later.
- R packages Rcpp, gmp, flint (0.1.5 or later), and Rmpfr
  (1.1-3 or later).
- A C++17 compiler and development headers and libraries for FLINT
  (3.1 or later), MPFR and GMP.

On Windows, install the Rtools release corresponding to your version
of R and compatible FLINT, MPFR and GMP development libraries. On other
platforms, use the matching compiler and development libraries for the
installed R. The R packages do not by themselves supply all required
external headers and libraries.

For nonstandard library locations, set `PRABHAKAR_CPPFLAGS` and
`PRABHAKAR_LIBS` to the required include and library-search flags.
Avoid compiling numerical code with fast-math optimizations, which
can invalidate its numerical guarantees.

## Install directly from GitHub

```r
install.packages("remotes")
remotes::install_github("rvcuenca/PrabhakaR", upgrade = "never")
library(PrabhakaR)
```

This builds the current `main` branch from source. Its version can differ
from the 0.2.2 source archive described below.
With `upgrade = "never"`, `remotes` skips optional dependency upgrades.
Install any missing or insufficiently recent required versions first.
To reproduce a particular repository snapshot, supply its commit SHA
or tag as the `ref` argument to `install_github()`.
The `remotes` package is an installation helper, not a runtime
dependency of PrabhakaR.

If access to the GitHub API is blocked but the source archive can
be downloaded, an alternative is:

```r
archive <- tempfile(fileext = ".tar.gz")
download.file(
  "https://codeload.github.com/rvcuenca/PrabhakaR/tar.gz/refs/heads/main",
  archive, mode = "wb"
)
remotes::install_local(archive, upgrade = "never")
unlink(archive)
```

This downloads the current `main` branch as a source archive. For exact
reproduction, use the URL ending in `tar.gz/<commit SHA>` instead of
`tar.gz/refs/heads/main`. Keep a copy of the archive and its checksum.

## Install an existing package source archive

To install `PrabhakaR_0.2.2.tar.gz`, start a fresh R session in the
directory containing the built archive. Install the system libraries
first. A local installation with `repos = NULL` requires the R dependencies
to be available in advance.

```r
# Run this line if the required R packages are missing or out of date.
# install.packages(c("Rcpp", "gmp", "flint", "Rmpfr"))

lib <- file.path(getwd(), "PrabhakaR-022-library")
dir.create(lib, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
install.packages("PrabhakaR_0.2.2.tar.gz", lib = lib,
                 repos = NULL, type = "source")
library(PrabhakaR, lib.loc = lib)
stopifnot(as.character(getNamespaceVersion("PrabhakaR")) == "0.2.2")
```

To reuse the isolated installation in a later session, restore the
library path before loading the package. Record the loaded package
version and numerical dependencies for reproducibility, for example
with `sessionInfo()`. The [migration guide](migration.md) discusses
saved-model compatibility and earlier analyses.

## Getting started

After installation, open `vignette("workflow", package = "PrabhakaR")`
for a worked analysis. The installed `workflow.R` contains additional
examples and numerical consistency checks. If the vignette is not
available in a source installation, the
[worked example PDF in the repository](doc/workflow.pdf) is included
with the source.
