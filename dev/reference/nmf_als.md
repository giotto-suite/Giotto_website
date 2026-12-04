# Alternating least squares NMF building blocks

The arithmetic of \`nmfParam("als")\`, shared by the in-memory method
and GiottoDisk's streaming method so both compute the same
factorization. The two least-squares solves are RcppML's
(\`RcppML::project()\`, \`RcppML::nnls()\`). For an expression \`X\`
(features x cells), feature loadings \`F\` (features x k) and cell
coefficients \`C\` (k x cells): \* \`nmf_als_init()\`: checks for
RcppML, and draws a seeded random start for \`F\`; \*
\`nmf_als_pass()\`: the coefficients of a block of cells given \`F\`,
and that block's contribution to the next update (\`CtC\`, \`XC\`);
summing these over blocks gives the whole data's; \* \`nmf_als_step()\`:
the next \`F\` from the summed contributions, its columns scaled to sum
to 1, and the change from the previous \`F\`; \* \`nmf_als_result()\`:
the result list of \`reduceData()\`.

## Usage

``` r
nmf_als_init(P, k, seed = NULL)

nmf_als_pass(F, X)

nmf_als_step(F_old, CtC, XC)

nmf_als_result(F, Ct, feat_ids, cell_ids, scale, iter, tol)
```

## Arguments

- P, k:

  number of features and of factors

- seed:

  integer seed, or \`NULL\`

- F, F_old:

  feature loadings, features x k

- X:

  expression block, features x cells (matrix or sparse matrix)

- CtC, XC:

  summed \`C C'\` (k x k) and \`X C'\` (features x k)

- Ct:

  cell coefficients, cells x k

- feat_ids, cell_ids:

  feature and cell IDs

- scale, iter, tol:

  see \[nmfParam()\]

## Value

see Description
