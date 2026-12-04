# filterGiotto

filter Giotto object based on expression threshold

## Usage

``` r
filterGiotto(
  gobject,
  spat_unit = NULL,
  feat_type = NULL,
  expression_values = c("raw", "normalized", "scaled", "custom"),
  expression_threshold = 1,
  feat_det_in_min_cells = 100,
  min_det_feats_per_cell = 100,
  spat_unit_fsub = ":all:",
  feat_type_ssub = ":all:",
  all_spat_units = NULL,
  all_feat_types = NULL,
  poly_info = NULL,
  tag_cells = FALSE,
  tag_cell_name = "tag",
  tag_feats = FALSE,
  tag_feats_name = "tag",
  verbose = TRUE,
  param = NULL
)
```

## Arguments

- gobject:

  giotto object

- spat_unit:

  character. spatial unit. If more than one is provided then the first
  will be filtered, the filtering results will be applied across the
  other spat_units provided

- feat_type:

  character. feature type. If more than one is provided then the first
  will be filtered, the filtering results will be applied across the
  other feat_types provided.

- expression_values:

  expression values to use

- expression_threshold:

  threshold to consider a gene expressed

- feat_det_in_min_cells:

  minimum \# of cells that need to express a feature

- min_det_feats_per_cell:

  minimum \# of features that need to be detected in a cell

- spat_unit_fsub:

  character vector. (default = ':all:') limit features to remove results
  to selected spat_units

- feat_type_ssub:

  character vector. (default = ':all:') limit cells to remove results to
  selected feat_types

- all_spat_units:

  deprecated. Use spat_unit_fsub = ":all:"

- all_feat_types:

  deprecated. Use feat_type_ssub = ":all:"

- poly_info:

  polygon information to use

- tag_cells:

  tag filtered cells in metadata vs. remove cells

- tag_cell_name:

  column name for tagged cells in metadata

- tag_feats:

  tag features in metadata vs. remove features

- tag_feats_name:

  column name for tagged features in metadata

- verbose:

  verbose

- param:

  optional
  [`filterParam()`](https://giottosuite.com/dev/reference/process_param.md)
  that replaces the `expression_threshold`, `feat_det_in_min_cells` and
  `min_det_feats_per_cell` arguments. For example
  `filterParam("variance")` removes features that are constant across
  cells (and keeps all cells), which suits continuous features such as
  image embeddings.

## Value

giotto object

## Details

The function
[`filterCombinations`](https://giottosuite.com/dev/reference/filterCombinations.md)
can be used to explore the effect of different parameter values. Please
note that this function filters data in a predefined order, features,
then cells. After filtering in this order, certain features may be left
over in the metadata with a corresponding number of cells which is less
than that of the threshold value of cells, feat_det_in_min_cells. This
behavior is explained in detail here:
<https://github.com/giotto-suite/Giotto/issues/500#issuecomment-1396083446>

## Examples

``` r
g <- GiottoData::loadGiottoMini("visium")

filterGiotto(g)

# remove features without variance, keep all cells
filterGiotto(g, param = filterParam("variance"))
```
