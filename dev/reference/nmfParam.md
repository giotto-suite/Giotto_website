# NMF parameters

Settings for non-negative matrix factorization with
[`reduceData()`](https://giotto-suite.github.io/GiottoClass/reference/reduceData.html).
The input is features x cells; the result describes the cells.
[`runNMF()`](https://giottosuite.com/dev/reference/runNMF.md) builds
these internally.

## Usage

``` r
nmfParam(
  method = c("auto", "rcppml", "als"),
  k = 20L,
  scale = TRUE,
  tol = 1e-04,
  maxit = 100L,
  seed = 1234L,
  rev = FALSE,
  verbose = FALSE,
  dry_run = FALSE,
  ...
)
```

## Arguments

- method:

  `"auto"` (default): RcppML for in-memory matrices. On
  GiottoDisk-backed expression, RcppML when the store fits the memory
  budget (`giottodisk.chunk_ram_frac`), otherwise the streaming ALS
  engine. `"rcppml"`: RcppML, in memory. `"als"`: alternating least
  squares with RcppML's solvers, in memory or streamed over a disk store
  one cell window at a time. Both engines need RcppML.

- k:

  number of factors

- scale:

  logical. Scale the cell coordinates by each factor's weight (`d`);
  otherwise each factor's coordinates sum to 1.

- tol, maxit:

  stop when `1 - cor()` between the feature loadings of two iterations
  falls below `tol`, or after `maxit` iterations

- seed:

  integer seed for the random start; `NULL` for none

- rev:

  logical (`"rcppml"` only). Factorize the transpose; the result still
  describes the cells.

- verbose:

  logical. Show the engine's progress.

- dry_run:

  logical (`"auto"` only). `reduceData()` returns the engine it would
  run, as a concrete `nmfParam`, instead of running it.

- ...:

  further arguments for
  [`RcppML::nmf()`](https://rdrr.io/pkg/RcppML/man/nmf.html) (`"rcppml"`
  only)

## Value

A concrete `nmfParam` subclass object. `reduceData()` returns a list
with `coords` (cells x k), `loadings` (features x k), `d` (factor
weights), `iter` and `tol`.

## References

DeBruine ZJ, Melcher K, Triche TJ (2021). Fast and robust non-negative
matrix factorization for single-cell experiments. bioRxiv.
[doi:10.1101/2021.09.01.458620](https://doi.org/10.1101/2021.09.01.458620)

Lee DD, Seung HS (1999). Learning the parts of objects by non-negative
matrix factorization. *Nature* 401, 788-791.
[doi:10.1038/44565](https://doi.org/10.1038/44565)

## Examples

``` r
m <- Matrix::rsparsematrix(50, 200, density = 0.2)
m@x <- abs(m@x)
dimnames(m) <- list(paste0("g", 1:50), paste0("c", 1:200))
res <- reduceData(m, nmfParam("als", k = 3))
dim(res$coords)
```
