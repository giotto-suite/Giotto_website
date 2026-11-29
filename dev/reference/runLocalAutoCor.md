# Local spatial autocorrelation

Computes a local spatial autocorrelation statistic for each cell and
feature over a spatial network – local Moran's I (Anselin 1995), or
Getis-Ord Gi / Gi\* (Getis and Ord 1992) – with its z-score, and stores
both as expression values: \`name\` (the statistic) and \`\<name\>\_z\`.
Runs on in-memory and GiottoDisk-backed objects. Plot a feature with
\`spatFeatPlot2D(gobject, expression_values = "local_moran_z", feats =
)\`. See \[localAutoCorParam()\] for the statistics. \*\*If you use it,
please cite the original papers\*\* (see \[localAutoCorParam()\]).

The result is dense: a feature that is zero in a cell still has a value
there. Choose the features: by default those with \`moran.padj \< 0.05\`
from a stored \[spatialAutoCor()\] result, otherwise all features for
objects of up to 100,000 cells held in memory.

## Usage

``` r
runLocalAutoCor(
  gobject,
  method = c("moran", "gi", "gi*"),
  spat_unit = NULL,
  feat_type = NULL,
  feats = NULL,
  expression_values = "normalized",
  spatial_network_name = NULL,
  weighted = FALSE,
  variance = c("conditional", "total"),
  name = NULL,
  return_gobject = TRUE,
  verbose = NULL
)
```

## Arguments

- gobject:

  a \`giotto\` object

- method:

  \`"moran"\`, \`"gi"\` or \`"gi\*"\` (see \[localAutoCorParam()\])

- spat_unit, feat_type:

  spatial unit and feature type

- feats:

  features to compute

- expression_values:

  expression values to use

- spatial_network_name:

  spatial network to use; \`NULL\` uses the object's default network,
  and creates a Delaunay network when there is none

- weighted:

  logical. Weight neighbours by the network's \`weight\` column (in
  Giotto networks, the inverse distance) instead of equally. Not for
  \`"gi\*"\`, whose self-weight has no distance.

- variance:

  \`"conditional"\` or \`"total"\`, the randomisation null of local
  Moran's I.

- name:

  name of the expression values written (\`name\` and \`\<name\>\_z\`);
  default \`"local_moran"\`, \`"local_gi"\` or \`"local_gistar"\`

- return_gobject:

  logical. Return the \`giotto\` object with the results; otherwise the
  list returned by \[analyzeData()\].

- verbose:

  verbosity

## Value

the \`giotto\` object, or the result list

## References

Anselin, L. (1995). Local Indicators of Spatial Association – LISA.
Geographical Analysis 27, 93-115.
[doi:10.1111/j.1538-4632.1995.tb00338.x](https://doi.org/10.1111/j.1538-4632.1995.tb00338.x)

Getis, A. and Ord, J. K. (1992). The Analysis of Spatial Association by
Use of Distance Statistics. Geographical Analysis 24, 189-206.
[doi:10.1111/j.1538-4632.1992.tb00261.x](https://doi.org/10.1111/j.1538-4632.1992.tb00261.x)

## Examples

``` r
if (FALSE) { # \dontrun{
g <- GiottoData::loadGiottoMini("visium")
g <- runLocalAutoCor(g, feats = c("Gfap", "Mbp"))
g <- runLocalAutoCor(g, method = "gi*", feats = c("Gfap", "Mbp"))
spatFeatPlot2D(g, expression_values = "local_gistar_z", feats = "Gfap")
} # }
```
