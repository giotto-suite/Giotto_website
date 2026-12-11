# Cell-cell communication params

Parameter objects for ligand-receptor co-location through
[`analyzeData()`](https://giottosuite.com/dev/reference/analyzeData.md).
Use them through
[`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md)
with `method = "lrmap"`, or pass one to
[`analyzeData()`](https://giottosuite.com/dev/reference/analyzeData.md)
with a `giotto` object.

`"lrmap"` (package lrmap) scores, for every sender cell type, receiver
cell type and ligand-receptor pair, how much ligand from sender cells
surrounds receiver cells that express the receptor, at three scales:
touching cells (`contact`), short-range neighbours (`paracrine`) and the
regional neighbourhood (`niche`). Significance comes from toroidal
shifts of the sender layer, with empirical p-values (tests the shifts
rarely reach get more shifts, up to `max_shifts`, and then a fitted
tail). The default test asks whether ligand-high senders sit nearer
receptor-high receivers than the two cell types do on average, so a call
is specific to the pair rather than to the cell-type layout. Transcripts
leaked between touching cells are estimated and removed first.

## Usage

``` r
cccParam(method = "lrmap", ...)
```

## Arguments

- method:

  character. Only `"lrmap"` for now.

- ...:

  method-specific parameters; see Details.

## Value

a
[GiottoClass::cccParam](https://giotto-suite.github.io/GiottoClass/reference/cccParam-class.html)-inheriting
object

## Details

lrmap:

- `expression_values`:

  raw counts to use (default `"raw"`).

- `scales`:

  any of `"contact"`, `"paracrine"`, `"niche"` and `"expression"` (the
  expression-only reference: mean ligand x mean receptor against
  shuffled cell labels). Default: the three spatial scales.

- `leak`:

  `TRUE` (default): estimate the leak between touching cells on all
  features with `lrmap::lrmap_leak()` and remove it; `FALSE`: no leak
  removal; or leak coefficients: the result of
  [`findInteractionChangedFeats()`](https://giottosuite.com/dev/reference/findInteractionChangedFeats.md)
  (`method = "edgeicg"`) on the same cells and cell types, so both
  analyses remove the same leak, an `lrmap_leak()` table or an edgeicg
  fit. The coefficients removed are kept in the fit
  ([`plotLRmapLeak()`](https://giottosuite.com/dev/reference/plotLRmap.md)).

- `use_polygons`:

  logical (default `TRUE`). Take the touching cells of the leak model
  from the cell polygons when the spatial unit has them, as
  [`findInteractionChangedFeats()`](https://giottosuite.com/dev/reference/findInteractionChangedFeats.md)
  does; otherwise (and without polygons) from the `k` nearest cells.

- `leak_pool`:

  how pairs of cell types with little contact get their leak: `"median"`
  (default), `"q1"` or `"none"` (see `lrmap::lrmap_leak()`).

- `test`:

  which null decides `p.adj`, `log2fc` and `PI` in the result: `"type"`
  (default; beyond the co-location of the two cell types), `"shuffle"`
  (within-type shuffle) or `"colocation"` (includes the co-location of
  the two cell types). All are kept as columns.

- `threads`:

  threads for the Rust kernels of lrmaprs when installed (default:
  [`GiottoUtils::determine_cores()`](https://giotto-suite.github.io/GiottoUtils/reference/determine_cores.html),
  the session's cores).

- other:

  passed to `lrmap::lrmap()`, e.g. `k`, `sigma_p`, `sigma_n` (scale
  definitions), `B`, `max_shifts` (shifts every test gets, and the most
  a test near the smallest possible p can get; 200 and 1000), `tail`,
  `min_blocks` (a paracrine or niche scale is skipped, with a warning,
  on a section too small for a valid shift null), `min_shift`,
  `min_det`, `min_cells`, `same_type`, `seed`.

## See also

[`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md),
[analyze_param](https://giottosuite.com/dev/reference/analyze_param.md)

## Examples

``` r
p <- cccParam("lrmap", sigma_p = 40, threads = 2)
p$sigma_p
```
