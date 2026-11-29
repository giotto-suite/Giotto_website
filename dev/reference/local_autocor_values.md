# Local spatial autocorrelation from its building blocks

Dispatches a \[localAutoCorParam()\] to \[local_moran_values()\] or
\[local_getis_ord_values()\], so a backend that works in windows of
cells needs one call for every local statistic.

## Usage

``` r
local_autocor_values(param, x, lag, sums, n, w2, degree, isolated = NULL)
```

## Arguments

- param:

  a \[localAutoCorParam-class\]

- x:

  feature x cell matrix of values (a block of cells is fine)

- lag:

  matrix of the same shape: each cell's neighbour mean, with the
  neighbours' weights normalized to sum to 1 per cell

- sums:

  per-feature power sums over all \`n\` cells: \`total_expr\`,
  \`sumsq\`, \`sum3\`, \`sum4\`

- n:

  number of cells the sums are taken over

- w2:

  per column of \`x\`, the sum of the cell's squared normalized
  neighbour weights

- degree:

  per column of \`x\`, the cell's number of neighbours (for \`star =
  TRUE\`)

- isolated:

  logical per column of \`x\`: cells without neighbours, which get
  \`NA\`

## Value

a list of two matrices shaped like \`x\`: \`statistic\` and \`z\`
