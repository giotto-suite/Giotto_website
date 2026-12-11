# Spatial domains with HMRF

Finds spatial domains with the hidden Markov random field model of Zhu
et al. (2018) (see
[`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md)) for
one or more `k` and `beta`, so a range of settings is fitted in one
call. For each setting the domains are added to the cell metadata
(column `<name>_k<k>_b<beta>`) and the posterior domain probabilities
stored as a spatial enrichment of the same name. All `beta` share one
k-means start.

The input is expression of the features in `feats_to_use`, a stored
dimension reduction (`dim_reduction_to_use`), or a stored spatial
enrichment (`spat_enr_name`). A few spatially informed values per cell
make a fast and stable start, for example NMF factors or PCs of spatial
genes
([`spatialAutoCor()`](https://giottosuite.com/dev/reference/spatialAutoCor.md),
then [`runNMF()`](https://giottosuite.com/dev/reference/runNMF.md) or
[`runPCA()`](https://giottosuite.com/dev/reference/runPCA.md) on its top
genes) or the module scores of
[`spatialCoexpression()`](https://giottosuite.com/dev/reference/spatialCoexpression.md).
Fitting many features directly is slow: the time grows with the square
of the number of features, and above 200 a warning says so. These are
separate steps, so any gene test, reduction or module method can feed
HMRF. **If you use it, please cite the original paper** (see
References).

## Usage

``` r
runHMRF(
  gobject,
  spat_unit = NULL,
  feat_type = NULL,
  expression_values = "scaled",
  feats_to_use = NULL,
  dim_reduction_to_use = NULL,
  dim_reduction_name = NULL,
  dimensions_to_use = NULL,
  spat_enr_name = NULL,
  spatial_network_name = "Delaunay_network",
  k = 10L,
  betas = 2,
  zscore = NULL,
  nstart = 200L,
  seed = 100L,
  subsample = 20000L,
  maxit = 50L,
  err = 1e-07,
  label_tol = 1e-04,
  n_icm = 10L,
  name = "hmrf",
  return_gobject = TRUE,
  verbose = NULL
)
```

## Arguments

- gobject:

  giotto object

- spat_unit, feat_type:

  spatial unit and feature type

- expression_values:

  expression values (default `"scaled"`)

- feats_to_use:

  genes to fit instead of a dimension reduction: a character vector
  (e.g. spatial genes from
  [`binSpect()`](https://giottosuite.com/dev/reference/binSpect.md)) or
  the name of a logical feature metadata column such as `"hvf"`. Give
  one input: `dim_reduction_to_use`, `spat_enr_name` or `feats_to_use`.

- dim_reduction_to_use:

  reduction method of a stored dimension reduction to fit (e.g.
  `"nmf"`); `NULL` uses the stored `"pca"` when no other input is given

- dim_reduction_name:

  its name; `NULL` uses `dim_reduction_to_use`

- dimensions_to_use:

  its dimensions; `NULL` uses all

- spat_enr_name:

  name of a spatial enrichment to use instead of expression, e.g. the
  module scores of
  [`spatialCoexpression()`](https://giottosuite.com/dev/reference/spatialCoexpression.md)

- spatial_network_name:

  spatial network

- k:

  integer vector of numbers of domains

- betas:

  numeric vector of `beta` values

- zscore:

  see
  [`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md);
  `NULL` (default) uses `"feature"` with PCs (the first PCs would
  otherwise dominate), `"none"` with another dimension reduction such as
  NMF, `"feature"` with `spat_enr_name` and `"cell"` with expression.

- nstart, seed, subsample, maxit, err, label_tol, n_icm:

  see
  [`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md)

- name:

  prefix of the results

- return_gobject:

  logical. Add the results to the object and return it (default);
  otherwise return the results.

- verbose:

  be verbose

## Value

The giotto object with the domains and probabilities. The spatial
enrichment of each setting keeps its diagnostics in `misc` (see
[`hmrfSummary()`](https://giottosuite.com/dev/reference/hmrfSummary.md)).
With `return_gobject = FALSE`, a list with one `data.table` (`cell_ID`,
`cluster`) per setting, named `<name>_k<k>_b<beta>`, as returned by
[`clusterData()`](https://giottosuite.com/dev/reference/clusterData.md)
with [`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md)
(attributes `prob`, `likelihood`, `iterations` and more).

## Details

Choosing `k` and `beta`: fit a grid, compare the settings with
[`hmrfSummary()`](https://giottosuite.com/dev/reference/hmrfSummary.md),
then look at the domains with
`spatPlot2D(cell_color = "<name>_k<k>_b<beta>")` and at the
probabilities with
`spatCellPlot2D(spat_enr_names = "<name>_k<k>_b<beta>", cell_annotation_values = paste0("domain_", 1:k))`.

## References

Zhu Q, Shah S, Dries R, Cai L, Yuan GC. Identification of spatially
associated subpopulations by combining scRNAseq and sequential
fluorescence in situ hybridization data. *Nature Biotechnology* 36,
1183–1190 (2018).
[doi:10.1038/nbt.4260](https://doi.org/10.1038/nbt.4260)

## See also

[`hmrfParam()`](https://giottosuite.com/dev/reference/hmrfParam.md),
[`hmrfSummary()`](https://giottosuite.com/dev/reference/hmrfSummary.md)

## Examples

``` r
g <- GiottoData::loadGiottoMini("visium")

# 1. spatially variable genes
sv <- spatialAutoCor(g, method = "binspect", return_gobject = FALSE)
svg <- head(sv$feats, 1000)

# 2. a dimension reduction of those genes
g <- runNMF(g, feats_to_use = svg, k = 10, name = "nmf_svg",
    verbose = FALSE)

# 3. HMRF on that reduction, for a grid of k and beta
g <- runHMRF(g, dim_reduction_to_use = "nmf", dim_reduction_name = "nmf_svg",
    k = 5, betas = c(2, 5), nstart = 20, name = "hmrf_nmf")
hmrfSummary(g, name = "hmrf_nmf")

# or PCs of the same genes (fitted feature-scaled)
g <- runPCA(g, feats_to_use = svg, ncp = 20, name = "pca_svg",
    verbose = FALSE)
g <- runHMRF(g, dim_reduction_to_use = "pca", dim_reduction_name = "pca_svg",
    k = 5, betas = 2, nstart = 20, name = "hmrf_pca")

# on spatial co-expression module scores
sv <- spatialAutoCor(g, method = "moran", return_gobject = FALSE)
g <- spatialCoexpression(g, feats = head(sv$feats, 200), n_modules = 8)
g <- runHMRF(g, spat_enr_name = "spatial_module", k = 5, nstart = 20,
    name = "hmrf_modules")
```
