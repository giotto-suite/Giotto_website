# Spatial cell cell communication scoring

Spatial Cell-Cell communication scores based on spatial expression of
interacting cells

## Usage

``` r
spatCellCellcom(
  gobject,
  feat_type = NULL,
  spat_unit = NULL,
  spatial_network_name = "Delaunay_network",
  cluster_column = NULL,
  random_iter = 1000,
  feat_set_1,
  feat_set_2,
  gene_set_1 = NULL,
  gene_set_2 = NULL,
  log2FC_addendum = 0.1,
  min_observations = 2,
  detailed = FALSE,
  adjust_method = c("fdr", "bonferroni", "BH", "holm", "hochberg", "hommel", "BY",
    "none"),
  adjust_target = c("feats", "cells"),
  do_parallel = TRUE,
  cores = NA,
  set_seed = TRUE,
  seed_number = 1234,
  verbose = c("a little", "a lot", "none"),
  method = c("lrmap", "classic"),
  param = NULL,
  lr_table = NULL,
  ...
)

specificCellCellcommunicationScores(
  gobject,
  feat_type = NULL,
  spat_unit = NULL,
  spatial_network_name = "Delaunay_network",
  cluster_column = NULL,
  random_iter = 100,
  cell_type_1 = NULL,
  cell_type_2 = NULL,
  feat_set_1,
  feat_set_2,
  gene_set_1 = NULL,
  gene_set_2 = NULL,
  log2FC_addendum = 0.1,
  min_observations = 2,
  detailed = FALSE,
  adjust_method = c("fdr", "bonferroni", "BH", "holm", "hochberg", "hommel", "BY",
    "none"),
  adjust_target = c("feats", "cells"),
  set_seed = FALSE,
  seed_number = 1234,
  verbose = TRUE
)
```

## Arguments

- gobject:

  giotto object to use

- feat_type:

  feature type

- spat_unit:

  spatial unit

- spatial_network_name:

  spatial network to use for identifying interacting cells

- cluster_column:

  cluster column with cell type information

- random_iter:

  number of iterations

- feat_set_1:

  first specific feature set from feature pairs

- feat_set_2:

  second specific feature set from feature pairs

- gene_set_1:

  deprecated, use feat_set_1

- gene_set_2:

  deprecated, use feat_set_2

- log2FC_addendum:

  addendum to add when calculating log2FC

- min_observations:

  minimum number of interactions needed to be considered

- detailed:

  provide more detailed information (random variance and z-score)

- adjust_method:

  which method to adjust p-values

- adjust_target:

  adjust multiple hypotheses at the cell or feature level

- do_parallel:

  run calculations in parallel with mclapply

- cores:

  number of cores to use if do_parallel = TRUE

- set_seed:

  set a seed for reproducibility

- seed_number:

  seed number

- verbose:

  verbose

- method:

  `"lrmap"` (default): multi-scale ligand-receptor co-location of the
  lrmap package. For every sender cell type (ligand), receiver cell type
  (receptor) and pair it scores how much ligand from sender cells
  surrounds receptor-expressing receiver cells at contact, paracrine and
  niche scale, tests it against toroidal shifts of the sender layer, and
  by default asks whether ligand-high senders sit nearer receptor-high
  receivers than the two cell types do on average. Transcripts leaked
  between touching cells are estimated and removed first. It uses raw
  counts and works on GiottoDisk-backed objects; see
  [`cccParam()`](https://giottosuite.com/dev/reference/ccc_param.md).
  Arguments specific to the classic test (`spatial_network_name`,
  `random_iter`, `log2FC_addendum`, ...) are then ignored, and
  `feat_set_1` / `feat_set_2` are the ligands and receptors.
  `"classic"`: the original test described in Details, kept as a
  baseline. It compares the mean ligand + receptor expression of cells
  that are neighbours in a spatial network with random cell positions,
  at contact range only, without modelling leaked transcripts.

- param:

  optional
  [`cccParam()`](https://giottosuite.com/dev/reference/ccc_param.md)
  object; overrides `method`.

- lr_table:

  with `method = "lrmap"`, optional ligand-receptor table used instead
  of `feat_set_1` / `feat_set_2`: columns `ligand`, `receptor` and
  optionally `ligand_subunits`, `receptor_subunits` (genes joined by
  `"_"`; a complex ligand is the minimum over its subunits, a complex
  receptor the mean), e.g. converted from CellPhoneDB.

- ...:

  with `method = "lrmap"`, settings passed to
  [`cccParam()`](https://giottosuite.com/dev/reference/ccc_param.md),
  e.g. `scales`, `leak`, `threads`, `sigma_p`, `B`.

- cell_type_1:

  character. First cell type

- cell_type_2:

  character. Second cell type

## Value

Cell-Cell communication scores for feature pairs based on spatial
interaction

## Details

With `method = "lrmap"` the result has one row per ligand-receptor pair,
sender / receiver cell type and scale (`scale`), with the columns below
where they apply (`lig_cell_type` = sender, `rec_cell_type` = receiver,
`LR_expr` = the co-location score, `rand_expr` = its expectation under
the chosen test, `p.adj` = BH within each scale) and the lrmap columns
`z`, `fold_coloc`, `p.adj_coloc`, `fold_type`, `p.adj_type`,
`p.adj_shuffle`, `lig_det`, `rec_det`. The full fit is kept in
`attr(result, "lrmap")`; see
[`plotLRmapOverview()`](https://giottosuite.com/dev/reference/plotLRmap.md)
and
[`plotLRmapPair()`](https://giottosuite.com/dev/reference/plotLRmap.md).

Classic method: Statistical framework to identify if pairs of genes
(such as ligand-receptor combinations) are expressed at higher levels
than expected based on a reshuffled null distribution of feature
expression values in cells that are spatially in proximity to each
other.

- **LR_comb:** Pair of ligand and receptor

- **lig_cell_type:** cell type to assess expression level of ligand

- **lig_expr:** average expression of ligand in lig_cell_type

- **ligand:** ligand name

- **rec_cell_type:** cell type to assess expression level of receptor

- **rec_expr:** average expression of receptor in rec_cell_type

- **receptor:** receptor name

- **LR_expr:** combined average ligand and receptor expression

- **lig_nr:** total number of cells from lig_cell_type that spatially
  interact with cells from rec_cell_type

- **rec_nr:** total number of cells from rec_cell_type that spatially
  interact with cells from lig_cell_type

- **rand_expr:** average combined ligand and receptor expression from
  random spatial permutations

- **av_diff:** average difference between LR_expr and rand_expr over all
  random spatial permutations

- **sd_diff:** (optional) standard deviation of the difference between
  LR_expr and rand_expr over all random spatial permutations

- **z_score:** (optional) z-score

- **log2fc:** log2 fold-change (LR_expr/rand_expr)

- **pvalue:** p-value

- **LR_cell_comb:** cell type pair combination

- **p.adj:** adjusted p-value

- **PI:** significance score: \\log2fc \* -log10(p.adj)\\

## Examples

``` r
# lrmap (default): leak-aware, contact / paracrine / niche scale. The mini
# object is small, hence two scales, few shifts and a short min_shift;
# keep the defaults on real tissue sections.
if (requireNamespace("lrmap", quietly = TRUE)) {
    gv <- GiottoData::loadGiottoMini("vizgen")
    res0 <- spatCellCellcom(gv,
        spat_unit = "aggregate",
        cluster_column = "leiden_clus",
        feat_set_1 = "Cxcl12",
        feat_set_2 = "Cxcr4",
        scales = c("contact", "paracrine"),
        B = 20, min_shift = 100, leak = FALSE
    )
    force(res0)
}

# the original test, kept as a baseline
g <- GiottoData::loadGiottoMini("visium")

res1 <- spatCellCellcom(
    gobject = g,
    cluster_column = "leiden_clus",
    feat_set_1 = "Gm19935",
    feat_set_2 = "9630013A20Rik",
    method = "classic",
    verbose = "a lot",
    random_iter = 10
)
force(res1)

res2 <- specificCellCellcommunicationScores(g,
    cluster_column = "leiden_clus",
    cell_type_1 = 1,
    cell_type_2 = 2,
    feat_set_1 = "Gm19935",
    feat_set_2 = "9630013A20Rik"
)

force(res2)
```
