# Clusters of local spatial autocorrelation

Labels each cell for each feature from a stored \[runLocalAutoCor()\]
result, and adds the labels to the cell metadata as
\`\<name\>\_cluster\_\<feat\>\` (a factor), for maps with
\`spatPlot2D(cell_color = )\`:

\* \`"moran"\` (a LISA cluster map): \`"high-high"\` and \`"low-low"\`
(a cell like its neighbours, above or below the feature's mean),
\`"high-low"\` and \`"low-high"\` (a cell unlike its neighbours), as the
\`pysal\` quadrants of \`spdep::localmoran()\`. \* \`"gi"\`, \`"gi\*"\`:
\`"hot spot"\` (high values around the cell) and \`"cold spot"\` (low
values).

Cells whose z-score is not significant are \`"not significant"\`; cells
without neighbours are \`NA\`. Reads only the given features, so it runs
on disk-backed objects too.

## Usage

``` r
localAutoCorClusters(
  gobject,
  feats,
  method = c("moran", "gi", "gi*"),
  spat_unit = NULL,
  feat_type = NULL,
  expression_values = "normalized",
  name = NULL,
  alpha = 0.05,
  adjust_method = "none",
  return_gobject = TRUE
)
```

## Arguments

- gobject:

  a \`giotto\` object with a \[runLocalAutoCor()\] result

- feats:

  features to label (at most 100)

- method:

  \`"moran"\`, \`"gi"\` or \`"gi\*"\`: the statistic that was run

- spat_unit, feat_type:

  spatial unit and feature type

- expression_values:

  for \`"moran"\`, the expression values the statistic was computed on

- name:

  name of the stored result (default as in \[runLocalAutoCor()\])

- alpha:

  significance level of the two-sided p-values

- adjust_method:

  p-value adjustment across cells, per feature, passed to
  \[stats::p.adjust()\]; \`"none"\` (default) as usual for cluster maps

- return_gobject:

  logical. Return the \`giotto\` object with the labels in its cell
  metadata; otherwise a \`data.table\` with \`cell_ID\` and one column
  per feature.

## Value

the \`giotto\` object, or the label table

## Examples

``` r
if (FALSE) { # \dontrun{
g <- GiottoData::loadGiottoMini("visium")
g <- runLocalAutoCor(g, feats = "Gfap")
g <- localAutoCorClusters(g, feats = "Gfap")
spatPlot2D(g, cell_color = "local_moran_cluster_Gfap")
} # }
```
