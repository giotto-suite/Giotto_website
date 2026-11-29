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
shifts of the sender layer. The default test asks whether ligand-high
senders sit nearer receptor-high receivers than the two cell types do on
average, so a call is specific to the pair rather than to the cell-type
layout. Transcripts leaked between touching cells are estimated and
removed first.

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

a cccParam-inheriting object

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
  removal; or leak coefficients (an `lrmap_leak()` table or an edgeicg
  fit).

- `leak_pool`:

  how pairs of cell types with little contact get their leak: `"median"`
  (default), `"q1"` or `"none"` (see `lrmap::lrmap_leak()`).

- `test`:

  which null decides `p.adj`, `log2fc` and `PI` in the result: `"type"`
  (default; beyond the co-location of the two cell types), `"shuffle"`
  (within-type shuffle) or `"colocation"` (includes the co-location of
  the two cell types). All are kept as columns.

- `threads`:

  threads for the Rust kernels of lrmaprs when installed (default 1).

- other:

  passed to `lrmap::lrmap()`, e.g. `k`, `sigma_p`, `sigma_n` (scale
  definitions), `B`, `min_shift`, `min_det`, `min_cells`, `same_type`,
  `seed`.

## See also

[`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md),
[analyze_param](https://giottosuite.com/dev/reference/analyze_param.md)

## Examples

``` r
p <- cccParam("lrmap", sigma_p = 40, threads = 2)
p$sigma_p
```
