# lrmap ligand-receptor co-location

The
[`analyzeData()`](https://giottosuite.com/dev/reference/analyzeData.md)
method for an
[lrmapCccParam](https://giottosuite.com/dev/reference/ccc_param.md) on
an expression matrix. The computation is done by the lrmap package,
which is suggested rather than imported: install it with
`remotes::install_github("drieslab/lrmap")` (and optionally
`drieslab/lrmaprs` for its Rust kernels).

## Usage

``` r
# S4 method for class 'ANY,lrmapCccParam'
analyzeData(x, param, ..., coords, cell_type, lib, lr, spill_edges = NULL)

# S4 method for class 'giotto,lrmapCccParam'
analyzeData(
  x,
  param,
  spat_unit = NULL,
  feat_type = NULL,
  cluster_column = NULL,
  lr = NULL,
  ...
)
```

## Arguments

- x:

  raw counts, features by cells: a `matrix` or `Matrix`, or a GiottoDisk
  expression store, of which only the ligand and receptor features (and,
  for the leak estimate, feature blocks) are read.

- param:

  an
  [lrmapCccParam](https://giottosuite.com/dev/reference/ccc_param.md).

- ...:

  unused. Declared because
  [`analyzeData()`](https://giottosuite.com/dev/reference/analyzeData.md)
  carries it.

- coords:

  numeric matrix of cell centroids (x, y), row names = cell IDs.

- cell_type:

  cell type labels named by cell ID.

- lib:

  library size per cell over all features, named by cell ID.

- lr:

  ligand-receptor table: columns `ligand`, `receptor` and optionally
  `ligand_subunits`, `receptor_subunits` (genes joined by `_`).

- spill_edges:

  optional touching-cell edges (`recv`, `send`, `w`) with `recv` /
  `send` indexing `colnames(x)`, for the leak model (estimate and
  removal). Default: the `k` nearest cells.

- spat_unit, feat_type:

  spatial unit and feature type

- cluster_column:

  cell metadata column holding cell type labels

## Value

an `LRmap` fit (see `lrmap::lrmap()`).
