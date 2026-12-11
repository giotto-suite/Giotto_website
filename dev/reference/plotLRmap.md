# Plots for lrmap ligand-receptor co-location

Views of the result of
[`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md)
with `method = "lrmap"`:

- `plotLRmapOverview()`: called ligand-receptor pairs per sender and
  receiver cell type at each scale.

- `plotLRmapLeak()`: the leak coefficients that were removed before the
  test (the share of a touching neighbour's expression found in the
  receiver), per receiver and sender cell type; the counterpart of
  [`plotICFLeak()`](https://giottosuite.com/dev/reference/plotICF_edgeicg.md).
  Pairs of cell types with little contact carry a pooled value and are
  marked.

- `plotLRmapPair()`: one pair on the tissue. `view = "tissue"` colours
  every receiver cell by its local score (receptor x ligand it is
  exposed to from sender cells at the scale); `view = "zoom"` shows a
  window with the ligand in sender cells (circles, orange) and the
  receptor in receiver cells (squares, blue). Expression after the leak
  removal of the fit, the values the test was made on.

- `plotLRmapCompare()`: for a result with the `"expression"` scale, how
  the expression-only calls (mean ligand x mean receptor, no spatial
  information) split into spatially supported, co-located cell types
  without pair support, and cell types that never co-locate.

## Usage

``` r
plotLRmapOverview(
  gobject,
  cccResult,
  scale = c("contact", "paracrine", "niche"),
  test = c("type", "shuffle", "colocation"),
  q_thr = 0.05,
  min_fold = 1.25,
  cell_order = NULL,
  show_plot = NULL,
  return_plot = NULL,
  save_plot = NULL,
  save_param = list(),
  default_save_name = "plotLRmapOverview"
)

plotLRmapLeak(
  gobject,
  cccResult,
  cell_order = NULL,
  show_plot = NULL,
  return_plot = NULL,
  save_plot = NULL,
  save_param = list(),
  default_save_name = "plotLRmapLeak"
)

plotLRmapPair(
  gobject,
  cccResult,
  sender,
  receiver,
  ligand,
  receptor,
  scale = NULL,
  view = c("tissue", "zoom"),
  zoom_size = 500,
  zoom_center = NULL,
  point_size = NULL,
  spat_unit = NULL,
  feat_type = NULL,
  show_plot = NULL,
  return_plot = NULL,
  save_plot = NULL,
  save_param = list(),
  default_save_name = "plotLRmapPair"
)

plotLRmapCompare(
  gobject,
  cccResult,
  test = c("type", "shuffle", "colocation"),
  q_thr = 0.05,
  min_fold = 1.25,
  show_plot = NULL,
  return_plot = NULL,
  save_plot = NULL,
  save_param = list(),
  default_save_name = "plotLRmapCompare"
)
```

## Arguments

- gobject:

  giotto object

- cccResult:

  output of `spatCellCellcom(method = "lrmap")`

- scale:

  scales to show; for `plotLRmapPair()` one scale (default: the spatial
  scale where the pair is most significant)

- test:

  which call rule (see
  [`cccParam()`](https://giottosuite.com/dev/reference/ccc_param.md)):
  `"type"` (default), `"shuffle"` or `"colocation"`

- q_thr, min_fold:

  q-value and fold thresholds for a call

- cell_order:

  optional order of cell types on the axes

- show_plot:

  logical. show plot

- return_plot:

  logical. return ggplot object

- save_plot:

  logical. save the plot

- save_param:

  list of saving parameters, see
  [`showSaveParameters`](https://giotto-suite.github.io/GiottoVisuals/reference/showSaveParameters.html)

- default_save_name:

  default save name for saving, don't change, change save_name in
  save_param

- sender, receiver:

  sender (ligand) and receiver (receptor) cell types

- ligand, receptor:

  ligand and receptor names as in the result

- view:

  `"tissue"` or `"zoom"`

- zoom_size:

  side of the zoom window (coordinate units, microns)

- zoom_center:

  optional centre (x, y) of the zoom window; default: the window with
  the highest summed local score

- point_size:

  point size (default from the number of cells)

- spat_unit:

  spatial unit (e.g. "cell")

- feat_type:

  feature type (e.g. "rna", "dna", "protein")

## Value

ggplot

## See also

[`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md),
[`cccParam()`](https://giottosuite.com/dev/reference/ccc_param.md)
