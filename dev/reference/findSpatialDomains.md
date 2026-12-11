# Find spatial domains

One command for spatial domains, with two native methods:

- `"hmrf"` (default): the hidden Markov random field
  ([`runHMRF()`](https://giottosuite.com/dev/reference/runHMRF.md), Zhu
  et al. 2018);

- `"banksy"`: the BANKSY embedding
  ([`runNeighborhoodPCA()`](https://giottosuite.com/dev/reference/runNeighborhoodPCA.md),
  Singhal et al. 2024) at `lambda`, clustered by Leiden on an sNN
  network of all its PCs, with the defaults of
  [`GiottoConnect::runBanksy()`](https://giotto-suite.github.io/GiottoConnect/reference/runBanksy.html)
  so the native and original BANKSY can be compared directly.

HMRF fits the input it is given, made in separate steps beforehand:
usually a dimension reduction of spatially variable genes
(`dim_reduction_to_use`; see the example), or a spatial enrichment
(`spat_enr_name`), or the features in `feats_to_use` directly (slow with
many features).

BANKSY uses `feats_to_use`, by default the `"hvf"` features, or all
features when the feature metadata has no `"hvf"` column (for example a
gene panel without
[`calculateHVF()`](https://giottosuite.com/dev/reference/calculateHVF.md)).

**If you use them, please cite the original papers** (see the pages of
[`runNeighborhoodPCA()`](https://giottosuite.com/dev/reference/runNeighborhoodPCA.md)
and [`runHMRF()`](https://giottosuite.com/dev/reference/runHMRF.md)).

## Usage

``` r
findSpatialDomains(
  gobject,
  method = c("hmrf", "banksy"),
  spat_unit = NULL,
  feat_type = NULL,
  feats_to_use = NULL,
  dim_reduction_to_use = NULL,
  dim_reduction_name = NULL,
  spat_enr_name = NULL,
  k = 10L,
  beta = 2,
  lambda = 0.8,
  resolution = 0.8,
  k_neighbors = 30L,
  seed = 1234L,
  param = NULL,
  name = "spatial_domain",
  return_gobject = TRUE,
  ...
)
```

## Arguments

- gobject:

  giotto object

- method:

  `"hmrf"` or `"banksy"`

- spat_unit, feat_type:

  spatial unit and feature type

- feats_to_use:

  features: a character vector or a logical feature metadata column such
  as `"hvf"`; `NULL` (default) uses `"hvf"` for `"banksy"`

- dim_reduction_to_use, dim_reduction_name:

  `"hmrf"`: the stored dimension reduction to fit, e.g. `"nmf"` and the
  name given to
  [`runNMF()`](https://giottosuite.com/dev/reference/runNMF.md); with no
  input given, the stored `"pca"`; more arguments of
  [`runHMRF()`](https://giottosuite.com/dev/reference/runHMRF.md), e.g.
  `dimensions_to_use`, go through `...`

- spat_enr_name:

  `"hmrf"` only: a spatial enrichment to fit instead of expression, such
  as the module scores of
  [`spatialCoexpression()`](https://giottosuite.com/dev/reference/spatialCoexpression.md)

- k:

  number of domains (`"hmrf"`)

- beta:

  spatial prior strength (`"hmrf"`)

- lambda:

  neighbourhood weight (`"banksy"`)

- resolution:

  Leiden resolution (`"banksy"`)

- k_neighbors:

  neighbours of the sNN network on all PCs (`"banksy"`)

- seed:

  Leiden seed (`"banksy"`)

- param:

  optional engine of the spatial domain family
  ([GiottoClass::spatialDomainParam](https://giotto-suite.github.io/GiottoClass/reference/spatialDomainParam-class.html)),
  from any package:
  [`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md) or
  [`GiottoConnect::bayesspaceParam()`](https://giotto-suite.github.io/GiottoConnect/reference/bayesspaceParam.html).
  When given, `method`, `k`, `beta`, `lambda`, `resolution`,
  `k_neighbors` and `seed` are not used: the Param holds the settings.
  The input is `dim_reduction_to_use` / `dim_reduction_name`,
  `spat_enr_name` or `feats_to_use`, and `...` goes to the engine's
  [`clusterData()`](https://giottosuite.com/dev/reference/clusterData.md)
  method. Clustering without the spatial context (k-means, Leiden) runs
  through
  [`clusterData()`](https://giottosuite.com/dev/reference/clusterData.md)
  or
  [`doLeidenCluster()`](https://giottosuite.com/dev/reference/doLeidenCluster.md).

- name:

  name of the cell metadata column with the domains

- return_gobject:

  logical. Add the domains to the cell metadata and return the object
  (default); otherwise return the domains.

- ...:

  passed to
  [`runNeighborhoodPCA()`](https://giottosuite.com/dev/reference/runNeighborhoodPCA.md)
  or [`runHMRF()`](https://giottosuite.com/dev/reference/runHMRF.md)
  (named arguments of
  [`neighborhoodPCAParam()`](https://giottosuite.com/dev/reference/neighborhoodPCAParam.md)
  or
  [`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md))

## Value

The giotto object with the domains in cell metadata `name`, or with
`return_gobject = FALSE` a `data.table` with `cell_ID` and `cluster`.

## References

Singhal V, Chou N, Lee J, et al. BANKSY unifies cell typing and tissue
domain segmentation for scalable spatial omics data analysis. *Nature
Genetics* 56, 431–441 (2024).
[doi:10.1038/s41588-024-01664-3](https://doi.org/10.1038/s41588-024-01664-3)

Zhu Q, Shah S, Dries R, Cai L, Yuan GC. Identification of spatially
associated subpopulations by combining scRNAseq and sequential
fluorescence in situ hybridization data. *Nature Biotechnology* 36,
1183–1190 (2018).
[doi:10.1038/nbt.4260](https://doi.org/10.1038/nbt.4260)

## Examples

``` r
g <- GiottoData::loadGiottoMini("visium")

# 1. spatially variable genes
sv <- spatialAutoCor(g, method = "binspect", return_gobject = FALSE)

# 2. NMF factors of those genes
g <- runNMF(g, feats_to_use = head(sv$feats, 1000), k = 10,
    name = "nmf_svg", verbose = FALSE)

# 3. domains from those factors
g <- findSpatialDomains(g, dim_reduction_to_use = "nmf",
    dim_reduction_name = "nmf_svg", k = 5, nstart = 20)
table(pDataDT(g)$spatial_domain)
```
