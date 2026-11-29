# Detection of spatially variable genes

## 1 Overview

A gene is *spatially variable* when where it is expressed in the tissue
is not random: neighbouring cells look more alike than cells picked at
random. This tutorial compares the ways the Giotto Suite finds such
genes, and shows which of them scale to whole slides:

| approach | question | functions | scale |
|----|----|----|----|
| global autocorrelation | is this gene spatial anywhere in the tissue? | [`spatialAutoCor()`](https://giottosuite.com/dev/reference/spatialAutoCor.md): Moran’s I, Geary’s C, binSpect | disk-backed, any size |
| local autocorrelation | *where* does it cluster? | [`runLocalAutoCor()`](https://giottosuite.com/dev/reference/runLocalAutoCor.md): local Moran’s I, Getis-Ord Gi / Gi\* | disk-backed, any size |
| model-based tests | an independent check from another method | GiottoConnect’s [`runSparkX()`](https://giotto-suite.github.io/GiottoConnect/reference/runSparkX.html), [`runNnSVG()`](https://giotto-suite.github.io/GiottoConnect/reference/runNnSVG.html) | in memory |
| co-expression | which spatial genes share a pattern? | [`spatialCoexpression()`](https://giottosuite.com/dev/reference/spatialCoexpression.md) | disk-backed |

The global and local statistics share the same building blocks (a
spatial network, per-gene sums and each cell’s neighbour mean) and
stream through GiottoDisk, so the same code runs on a crop and on a
whole slide. Two things make the global tests fast and well calibrated:

- **Analytic significance.** P-values come from the closed-form
  randomisation null of each statistic, not from shuffling the tissue
  hundreds of times.
- **A covariate null.** `null = "covariate"` tests each gene against
  cells with similar sequencing depth (or the same cell type), so genes
  that only follow depth or cell composition stop looking spatial.

The tutorial uses three public datasets: a crop of the 10x **Xenium**
human lung cancer FFPE sample to compare the methods, a **Visium HD**
colorectal cancer crop to show the covariate null on sequencing-based
data, and the **whole Xenium lung section** (162,254 cells) to run the
scalable methods on a full slide. The whole tutorial takes about 5.5
minutes on 4 parallel workers and at most 5.7 GB of memory (see [Run
time and memory](#run-time-and-memory)).

## 2 Install packages

``` r

# Install Giotto Suite once (see the Installation page)
install.packages("GiottoUtils",
    repos = c("https://giotto-suite.r-universe.dev", "https://cloud.r-project.org"))
GiottoUtils::suite_install(ref = "disk_full", install_arrow = TRUE)
```

The model-based tests in [Other methods](#other-methods) run through
GiottoConnect and need the tools themselves. They are optional: skip
that section if you do not install them.

``` r

remotes::install_github("giotto-suite/GiottoConnect@dev")
BiocManager::install("nnSVG")                  # Bioconductor
remotes::install_github("xzhoulab/SPARK")      # SPARK-X; needs a C++ compiler
```

## 3 Dataset explanation

| dataset | technology | used for | size |
|----|----|----|----|
| `xenium_mini_lung_ffpe` | Xenium, 377 genes | comparing the methods | 425 × 425 µm crop |
| `visiumhd_mini_crc` | Visium HD, whole transcriptome | the covariate null | 400 × 400 µm crop |
| Xenium Human Lung Cancer FFPE | Xenium, 377 genes | a whole slide | 162,254 cells |

The two crops download with
[`GiottoData::getSpatialDataset()`](https://giotto-suite.github.io/GiottoData/reference/getSpatialDataset.html).
The whole section is the 10x dataset [Preview Data: FFPE Human Lung
Cancer with Xenium Multimodal Cell
Segmentation](https://www.10xgenomics.com/datasets/preview-data-ffpe-human-lung-cancer-with-xenium-multimodal-cell-segmentation-1-standard):
adult human lung adenocarcinoma, the Human Multi-Tissue and Cancer panel
(377 genes), cells segmented with the multimodal staining and processed
by Xenium Onboard Analysis 2.0. Download the *Xenium Output Bundle* from
that page (**Output and supplemental files**) and unpack it; the
whole-slide section reads these files of it:

| file | size | holds |
|----|----|----|
| `experiment.xenium` | 1.6 KB | run settings, including the pixel size |
| `gene_panel.json` | 209 KB | the panel |
| `cell_feature_matrix.h5` | 6.7 MB | counts per cell and gene |
| `cells.parquet` | 2.9 MB | cell centroids and areas |
| `cell_boundaries.parquet` | 14.4 MB | cell polygons |
| `nucleus_boundaries.parquet` | 13.5 MB | nucleus polygons |

The transcripts (`transcripts.parquet`, 228 MB) are not needed here.

## 4 Setup

``` r

suppressMessages({
  library(arrow)
  library(Giotto); library(GiottoClass); library(GiottoDisk)
  library(data.table); library(ggplot2)
})
# run GiottoDisk's tiled steps on 4 parallel workers and hide progress bars;
# set the number of workers for your computer (each one costs memory)
future::plan(future::multisession, workers = 4)
options(progressr.enable = FALSE)
# GiottoDisk sizes its memory use from one setting: the fraction of free RAM
# it may use (default 0.25)
options(giotto.memory_frac = 0.25)

data_dir       <- "data"      # downloads go here
lung_dir       <- file.path(data_dir, "Xenium_V1_humanLung_Cancer_FFPE_outs")
project_dir    <- "projects"  # GiottoDisk projects (one per dataset)
results_folder <- "results"   # every figure is saved here as a PNG
dir.create(project_dir, showWarnings = FALSE)
dir.create(results_folder, showWarnings = FALSE)

instructions <- createGiottoInstructions(
  save_dir = results_folder, save_plot = TRUE,
  show_plot = TRUE, return_plot = FALSE
)
```

## 5 Quick start: a Xenium lung cancer crop

The crop is a 425 × 425 µm window of the 10x Xenium human lung cancer
FFPE sample (Human Multi-Tissue and Cancer panel, 377 genes), with its
transcripts, cell and nucleus boundaries and morphology images.

### 5.1 Create a disk-backed object

``` r

xen_dir <- GiottoData::getSpatialDataset("xenium_mini_lung_ffpe",
                                         directory = data_dir)

xen_source <- sourceCreate(file.path(project_dir, "xenium"),
                           type = "gDirSource")
setArtifactDumpDir(xen_source)

g_xen <- createGiottoXeniumObject(
  xenium_dir       = xen_dir,
  backend          = xen_source,   # creates the object as a disk-backed project
  load_transcripts = TRUE,
  load_expression  = TRUE,
  load_cellmeta    = TRUE,
  load_images      = "focus",
  instructions     = instructions
)
```

The expression matrix and, below, the spatial network are stores on
disk. The statistics read them in chunks, so memory stays bounded
however large the dataset is.

``` r

class(getExpression(g_xen, values = "raw", output = "matrix"))
```

    [1] "parquetExprStore"
    attr(,"package")
    [1] "GiottoDisk"

### 5.2 Filter, normalize and build a spatial network

``` r

g_xen <- addStatistics(g_xen, expression_values = "raw")
g_xen <- filterGiotto(g_xen,
  expression_threshold   = 1,
  feat_det_in_min_cells  = 10,
  min_det_feats_per_cell = 10
)
g_xen <- normalizeGiotto(g_xen, scale_feats = FALSE, scale_cells = FALSE)

# the Delaunay network joins each cell to its natural neighbours
g_xen <- createSpatialNetwork(g_xen, method = "Delaunay")
```


    Feature type:  rna 
    Number of cells removed:  57  out of  1531 
    Number of feats removed:  50  out of  376

``` r

g_zoom <- crop(g_xen, c(150, 250, -300, -200), view = "roi")
spatPlot2D(g_zoom,
  show_network = TRUE, network_color = "#4FC3F7",
  spatial_network_name = "Delaunay_network",
  point_size = 1.5, point_alpha = 1, background_color = "black",
  view = "roi",
  save_param = list(save_name = "01-delaunay-network")
)
```

![](images/spatial_genes/01_xen-network-plot.png)

### 5.3 Find spatial genes

``` r

bs_xen <- spatialAutoCor(g_xen, method = "binspect", return_gobject = FALSE)
bs_xen[1:8, .(feats, statistic, expected, z, adj.p.value, n_on, odds_ratio)]
```

        feats statistic   expected        z   adj.p.value  n_on odds_ratio
       <char>     <num>      <num>    <num>         <num> <num>      <num>
    1:  MARCO       268   68.58911 26.75583 1.721670e-155   188  12.552041
    2: MCEMP1       251   64.97977 25.56765 2.848251e-142   183  11.136574
    3:   MALL      1870 1407.93413 22.91926 1.622512e-114   850   7.020221
    4:  EPCAM      1683 1234.62742 22.45591 4.565162e-110   796   6.735536
    5: GPRC5A      1262  871.88318 20.65363  2.952181e-93   669   5.053945
    6: CYP2B6      1094  729.53873 20.10209  1.922036e-88   612   4.942007
    7: CYP4B1       956  615.11299 19.67081  8.932170e-85   562   4.677609
    8: STEAP4       894  567.85604 19.25584  2.569590e-81   540   4.409562

Each row is a gene. For binSpect, `statistic` counts network edges whose
two cells are both *on*, `expected` is that count under the
randomisation null, and `z` is the standardised difference. `n_on` is
how many cells were called *on*, and `odds_ratio` is the odds ratio of
the 2 × 2 table of edges by the on/off state of their two cells (the
`estimate` of earlier binSpect versions). The table is sorted by `z`.

With `return_gobject = TRUE` (the default), the results are written to
the feature metadata instead, as `binspect.z`, `binspect.p` and
`binspect.padj` (and `binSpect.pval`, the adjusted p-value under its
earlier name):

``` r

g_xen <- spatialAutoCor(g_xen, method = "binspect")
fDataDT(g_xen)[order(-binspect.z)][1:4, .(feat_ID, binspect.z, binspect.padj)]
```

       feat_ID binspect.z binspect.padj
        <char>      <num>         <num>
    1:   MARCO   26.75583 1.721670e-155
    2:  MCEMP1   25.56765 2.848251e-142
    3:    MALL   22.91926 1.622512e-114
    4:   EPCAM   22.45591 4.565162e-110

The top genes, plotted as their transcripts over the cell boundaries:

``` r

top4 <- bs_xen$feats[1:4]
spatInSituPlotPoints(g_xen,
  show_image = TRUE, image_name = "dapi",  # the morphology focus DAPI stain
  feats = list(rna = top4), feat_type = "rna", use_overlap = FALSE,
  feats_color_code = c("#FFD54F", "#FF7043", "#4FC3F7", "#AED581"),
  point_size = 0.4, plot_last = "points",
  show_polygon = TRUE, polygon_feat_type = "cell",
  polygon_color = "grey60", polygon_line_size = 0.05, polygon_alpha = 0,
  background_color = "black",
  save_param = list(save_name = "02-binspect-top-insitu")
)
```

![](images/spatial_genes/02_xen-top-insitu.png)

### 5.4 What binSpect counts

binSpect first calls every cell *on* or *off* for a gene. The default
rule, `bin_method = "kmeans"`, splits the gene’s values into two groups
with an exact one-dimensional 2-means (Otsu’s threshold).
[`histThreshold()`](https://giottosuite.com/dev/reference/histThreshold.md)
exposes that rule, so we can redraw what the test sees for the top gene
and for a gene with no pattern:

``` r

genes <- c(bs_xen$feats[1], "ACTG2")
vals  <- spatValues(g_xen, feats = genes, expression_values = "normalized")
locs  <- getSpatialLocations(g_xen, output = "data.table")
edges <- getSpatialNetwork(g_xen, name = "Delaunay_network",
                           output = "networkDT")

panel <- function(gene) {
  v   <- vals[[gene]]
  tab <- table(v)
  thr <- histThreshold(as.numeric(names(tab)), as.numeric(tab))
  on  <- setNames(v > thr, vals$cell_ID)
  e   <- edges[, .(from, to, both_on = on[from] & on[to])]
  e[locs, on = .(from = cell_ID), `:=`(x0 = i.sdimx, y0 = i.sdimy)]
  e[locs, on = .(to = cell_ID), `:=`(x1 = i.sdimx, y1 = i.sdimy)]
  pts <- merge(locs, data.table(cell_ID = names(on), on = on), by = "cell_ID")
  ggplot() +
    geom_segment(data = e[both_on == FALSE],
      aes(x0, y0, xend = x1, yend = y1),
      colour = "grey30", linewidth = 0.15) +
    geom_segment(data = e[both_on == TRUE],
      aes(x0, y0, xend = x1, yend = y1),
      colour = "#FFD54F", linewidth = 0.5) +
    geom_point(data = pts, aes(sdimx, sdimy, colour = on), size = 0.6) +
    scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#FF7043"),
                        labels = c("off", "on"), name = NULL) +
    coord_fixed() + theme_void(base_size = 10) +
    theme(plot.background = element_rect(fill = "black", colour = NA),
          plot.margin = margin(10, 10, 10, 10),
          text = element_text(colour = "white")) +
    labs(title = sprintf("%s: %d on cells, %d on-on edges (%.0f expected)",
                         gene, sum(on), sum(e$both_on),
                         bs_xen[feats == gene, expected]))
}
p <- cowplot::plot_grid(panel(genes[1]), panel(genes[2]), ncol = 2)
ggsave(file.path(results_folder, "03-binspect-explained.png"), p,
       width = 11, height = 5, dpi = 150)
p
```

![](images/spatial_genes/03_xen-binspect-explained.png)

Yellow edges join two *on* cells. MARCO, a marker of alveolar
macrophages, is *on* in only 188 cells, but they sit together: 268 edges
join two *on* cells where about 69 are expected if the same cells were
scattered at random. ACTG2 is *on* in more cells, but its *on*-*on*
edges (466) are close to what chance gives (430).

### 5.5 Compare the three statistics

All three methods take the same arguments. Running them side by side:

``` r

res <- lapply(c(moran = "moran", geary = "geary", binspect = "binspect"),
  function(m) spatialAutoCor(g_xen, method = m, return_gobject = FALSE))

z <- Reduce(function(a, b) merge(a, b, by = "feats"),
  lapply(names(res), function(m)
    setnames(res[[m]][, .(feats, z)], "z", paste0("z_", m))))
cor(z[, -1], method = "spearman", use = "complete.obs")
```

                 z_moran   z_geary z_binspect
    z_moran    1.0000000 0.9198885  0.9924898
    z_geary    0.9198885 1.0000000  0.9055192
    z_binspect 0.9924898 0.9055192  1.0000000

``` r

label <- c("TFPI", "TCIM", "CD163", "MRC1", "CPA3", "AQP9", "ACTG2",
           bs_xen$feats[1:2], z[order(-z_moran), feats][1:3])
p <- ggplot(z, aes(z_moran, z_binspect)) +
  geom_abline(colour = "grey70", linetype = 2) +
  geom_point(aes(colour = z_geary), size = 1.6) +
  ggrepel::geom_text_repel(data = z[feats %in% label], aes(label = feats),
                           size = 3.2, min.segment.length = 0) +
  scale_colour_viridis_c(name = "Geary z") +
  labs(x = "Moran's I z-score", y = "binSpect z-score") +
  theme_classic(base_size = 11)
ggsave(file.path(results_folder, "04-moran-vs-binspect.png"), p,
       width = 6.5, height = 5.5, dpi = 150)
p
```

![](images/spatial_genes/04_xen-compare-plot.png)

The methods agree on most genes; where they differ, it is informative.
Genes above the diagonal are favoured by binSpect, below it by Moran’s
I:

``` r

# fill each cell by a value (here a gene's normalized expression); the
# colour scale is capped at the 95th percentile of the cells above 0, so a
# few very high cells do not wash out the pattern
fill_map <- function(gobject, feat, title = feat, ...) {
  v <- spatValues(gobject, feats = feat, ...)
  cap <- quantile(v[[feat]][v[[feat]] > 0], 0.95)
  v <- data.table(cell_ID = v$cell_ID, expression = pmin(v[[feat]], cap))
  gobject <- addCellMetadata(gobject, new_metadata = v,
                             by_column = TRUE, column_cell_ID = "cell_ID")
  spatInSituPlotPoints(gobject,
    polygon_feat_type = "cell", show_polygon = TRUE,
    polygon_fill = "expression", polygon_fill_gradient_style = "sequential",
    polygon_color = "grey15", polygon_line_size = 0.05, polygon_alpha = 1,
    background_color = "black", show_legend = FALSE, show_axes = FALSE,
    show_plot = FALSE, save_plot = FALSE, return_plot = TRUE) +
    ggtitle(title) +
    theme(plot.background = element_rect(fill = "black", colour = NA),
          plot.title = element_text(colour = "white", size = 14, hjust = 0.5))
}
p <- cowplot::plot_grid(plotlist = lapply(c("TFPI", "CD163", "ACTG2"),
                                          fill_map, gobject = g_xen,
                                          expression_values = "normalized"),
                        nrow = 1)
ggsave(file.path(results_folder, "05-method-maps.png"), p,
       width = 13, height = 4.6, dpi = 150)
p
```

![](images/spatial_genes/05_xen-compare-maps.png)

TFPI is expressed throughout the epithelium at levels that fade towards
the stroma: a broad gradient, which Moran’s I, working on the expression
level, scores higher than binSpect. CD163, a macrophage marker, is high
in few cells that cluster together, which binSpect ranks higher. ACTG2
shows no pattern under any of the three.

## 6 Local patterns

A global test gives one score per gene for the whole tissue. A local
statistic gives one value per cell: how a cell’s value relates to its
neighbours’.
[`runLocalAutoCor()`](https://giottosuite.com/dev/reference/runLocalAutoCor.md)
computes it for chosen genes, with a z-score per cell, and stores both
as expression values.

- **Local Moran’s I** (`method = "moran"`, Anselin 1995) is high where a
  cell resembles its neighbours, either both high or both low, and
  negative where a cell is unlike them.
- **Getis-Ord Gi\*** (`method = "gi*"`) asks only whether the cell and
  its neighbours together hold more (a *hot spot*) or less (a *cold
  spot*) of the gene than expected.

Both use the same spatial network as the global tests, and both run on
disk-backed objects.

``` r

local_genes <- c("TFPI", "CD163", "MARCO")
g_xen <- runLocalAutoCor(g_xen, method = "moran", feats = local_genes,
                         spatial_network_name = "Delaunay_network")
g_xen <- runLocalAutoCor(g_xen, method = "gi*", feats = local_genes,
                         spatial_network_name = "Delaunay_network")
list_expression(g_xen)[feat_type == "rna", name]
```

    [1] "raw"            "normalized"     "local_moran"    "local_moran_z"  "local_gistar"   "local_gistar_z"

[`localAutoCorClusters()`](https://giottosuite.com/dev/reference/localAutoCorClusters.md)
turns a local result into a label per cell, for a cluster map. For local
Moran’s I these are the four LISA quadrants: high-high and low-low (a
cell like its neighbours), high-low and low-high (a cell unlike them),
and *not significant*:

``` r

g_xen <- localAutoCorClusters(g_xen, feats = local_genes, method = "moran")
lisa_colors <- c("high-high" = "#d7301f", "low-low" = "#2171b5",
                 "high-low" = "#fc8d59", "low-high" = "#6baed6",
                 "not significant" = "grey25")
lisa_map <- function(gobject, feat) {
  spatInSituPlotPoints(gobject,
    polygon_feat_type = "cell", show_polygon = TRUE,
    polygon_fill = paste0("local_moran_cluster_", feat),
    polygon_fill_as_factor = TRUE, polygon_fill_code = lisa_colors,
    polygon_color = "grey15", polygon_line_size = 0.05, polygon_alpha = 1,
    background_color = "black", show_legend = FALSE, show_axes = FALSE,
    show_plot = FALSE, save_plot = FALSE, return_plot = TRUE) +
    ggtitle(feat) +
    theme(plot.background = element_rect(fill = "black", colour = NA),
          plot.title = element_text(colour = "white", size = 14, hjust = 0.5))
}
# one legend for all maps, with every category
key <- ggplot(data.frame(x = 1, y = 1, f = factor(names(lisa_colors),
                                                  levels = names(lisa_colors))),
              aes(x, y, fill = f)) +
  geom_tile() + scale_fill_manual(values = lisa_colors, name = NULL) +
  theme(legend.background = element_rect(fill = "black", colour = NA),
        legend.text = element_text(colour = "white", size = 11))
p <- cowplot::plot_grid(
  plotlist = c(lapply(local_genes, lisa_map, gobject = g_xen),
               list(cowplot::get_legend(key))),
  nrow = 1, rel_widths = c(1, 1, 1, 0.75)) +
  theme(plot.background = element_rect(fill = "black", colour = NA))
ggsave(file.path(results_folder, "14-lisa-maps.png"), p,
       width = 15, height = 4.8, dpi = 150)
p
```

![](images/spatial_genes/06_xen-lisa.png)

TFPI is high-high in several large patches of epithelium, with low-low
pockets where it is absent, and high-low cells scattered where single
cells express it among neighbours that do not. CD163 is high-high in a
few small stromal clusters (interstitial macrophages) and MARCO in one
compact group of alveolar macrophages in an airspace. Both are ringed by
low-high cells: cells without the gene next to a cluster that has it,
which mark the cluster’s edge.

The Gi\* z-scores show the same genes as hot and cold spots on a
continuous scale:

``` r

# a z-score map: red above 0 (hot), blue below (cold), capped at the 95th
# percentile of |z| so a few extreme cells do not set the scale
z_map <- function(gobject, feat, values) {
  v <- spatValues(gobject, feats = feat, expression_values = values)
  cap <- quantile(abs(v[[feat]]), 0.95, na.rm = TRUE)
  v <- data.table(cell_ID = v$cell_ID, z = pmax(pmin(v[[feat]], cap), -cap))
  gobject <- addCellMetadata(gobject, new_metadata = v,
                             by_column = TRUE, column_cell_ID = "cell_ID")
  spatInSituPlotPoints(gobject,
    polygon_feat_type = "cell", show_polygon = TRUE,
    polygon_fill = "z", polygon_fill_gradient_style = "divergent",
    polygon_fill_gradient_midpoint = 0,
    polygon_color = "grey15", polygon_line_size = 0.05, polygon_alpha = 1,
    background_color = "black", show_legend = FALSE, show_axes = FALSE,
    show_plot = FALSE, save_plot = FALSE, return_plot = TRUE) +
    ggtitle(feat) +
    theme(plot.background = element_rect(fill = "black", colour = NA),
          plot.title = element_text(colour = "white", size = 14, hjust = 0.5))
}
p <- cowplot::plot_grid(plotlist = lapply(local_genes, z_map, gobject = g_xen,
                                          values = "local_gistar_z"),
                        nrow = 1)
ggsave(file.path(results_folder, "15-gistar-maps.png"), p,
       width = 13, height = 4.6, dpi = 150)
p
```

![](images/spatial_genes/07_xen-gistar.png)

The hot spots (red) match the high-high clusters. Gi\* has no
counterpart of the high-low and low-high categories: it sums a cell with
its neighbours, so a single high cell among low ones counts towards
neither a hot nor a cold spot.

## 7 Other methods

Beyond autocorrelation, model-based tests ask whether a gene’s
expression depends on location. Two are connected through GiottoConnect:

- **SPARK-X** (Zhu, Sun and Zhou 2021) tests each gene against several
  spatial kernels with a non-parametric covariance test. It is fast on
  large data.
- **nnSVG** (Weber et al. 2023) fits a Gaussian process per gene with
  nearest-neighbour approximations and reports how much of the variance
  is spatial. It is the most detailed and the slowest.

Both run on the expression **in memory**: on a disk-backed object they
read the values they test into memory, so keep them to a crop or a set
of genes on a whole slide.

``` r

g_xen <- GiottoConnect::runSparkX(g_xen, expression_values = "raw")
```

``` r

g_xen <- GiottoConnect::runNnSVG(g_xen, expression_values = "normalized")
```

The four rankings side by side:

``` r

fm <- fDataDT(g_xen)
cmp <- Reduce(function(a, b) merge(a, b, by = "feats"), list(
  res$moran[, .(feats, Moran = z)],
  res$binspect[, .(feats, binSpect = z)],
  fm[, .(feats = feat_ID, `SPARK-X` = -log10(sparkx_pval),
         nnSVG = nnSVG_LR_stat)]))
# rank agreement between the methods (Spearman)
round(cor(cmp[, -1], method = "spearman", use = "complete.obs"), 2)
# how many of each method's top 50 genes the others share
top <- lapply(cmp[, -1], function(s) cmp$feats[order(-s)][1:50])
sapply(top, function(a) sapply(top, function(b) length(intersect(a, b))))
```

             Moran binSpect SPARK-X nnSVG
    Moran     1.00     0.99    0.74  0.97
    binSpect  0.99     1.00    0.74  0.96
    SPARK-X   0.74     0.74    1.00  0.74
    nnSVG     0.97     0.96    0.74  1.00
             Moran binSpect SPARK-X nnSVG
    Moran       50       47      30    45
    binSpect    47       50      31    45
    SPARK-X     30       31      50    27
    nnSVG       45       45      27    50

``` r

long <- melt(cmp, id.vars = c("feats", "Moran"),
             measure.vars = c("SPARK-X", "nnSVG"),
             variable.name = "method", value.name = "score")
label <- c(local_genes, "ACTG2", "PCSK2", cmp[order(-Moran), feats][1:3])
p <- ggplot(long, aes(Moran, score)) +
  geom_point(colour = "grey40", size = 1.2) +
  ggrepel::geom_text_repel(data = long[feats %in% label], aes(label = feats),
                           size = 3, min.segment.length = 0) +
  facet_wrap(~method, scales = "free_y",
             labeller = as_labeller(c(`SPARK-X` = "SPARK-X: -log10 p",
                                      nnSVG = "nnSVG: likelihood ratio"))) +
  labs(x = "Moran's I z-score", y = NULL) +
  theme_classic(base_size = 11)
ggsave(file.path(results_folder, "18-methods.png"), p,
       width = 9, height = 4.2, dpi = 150)
p
```

![](images/spatial_genes/08_xen-methods-plot.png)

nnSVG ranks the genes almost exactly as Moran’s I and binSpect do: a
rank correlation of 0.97, and 45 of their top 50 genes in common.
SPARK-X agrees less (0.74, and 30 of the top 50): it gives MALL and
EPCAM, the top genes of Moran’s I and nnSVG, only modest p-values, and
ranks several genes with patchy patterns higher. The two also differ in
cost: on this crop of 1,474 cells, SPARK-X took a fraction of a second
and nnSVG over two minutes, which grows with the number of cells. For a
whole slide, use the autocorrelation statistics, and SPARK-X or nnSVG on
a crop or a set of genes as a second opinion.

## 8 Spatial co-expression modules

Spatial genes often share a pattern: the genes of one cell type or
region rise and fall together.
[`spatialCoexpression()`](https://giottosuite.com/dev/reference/spatialCoexpression.md)
groups them into modules. It smooths each cell’s expression with its
neighbours’, correlates the genes on the smoothed values, clusters the
correlation, and scores every module in every cell. On this disk-backed
object the smoothing and the correlation run on the stores.

``` r

top_genes <- bs_xen$feats[1:80]
g_xen <- spatialCoexpression(g_xen,
  feats = top_genes,
  spatial_network_name = "Delaunay_network",
  n_modules = 6
)
coexpr <- spatialCoexpression(g_xen,
  feats = top_genes,
  spatial_network_name = "Delaunay_network",
  n_modules = 6,
  return_gobject = FALSE
)
coexpr$summary
```

       module  size within_cor  between_cor     score
        <int> <int>      <num>        <num>     <num>
    1:      2    26  0.5565854 -0.260558067 0.5565854
    2:      1    14  0.5528519 -0.030621812 0.4257312
    3:      5     7  0.5500639  0.008921023 0.4018332
    4:      4    12  0.4166297 -0.081124593 0.3418724
    5:      3    13  0.4064160 -0.081006461 0.3334434
    6:      6     8  0.3181477 -0.037948786 0.2473251

Each module’s genes are in the feature metadata (`spatial_module`), and
its scores per cell are the spatial enrichment `spatial_module`. The
heatmap shows the gene-gene correlation, ordered and annotated by
module:

``` r

heatmapCoexpression(g_xen, coexpr,
  save_param = list(save_name = "12-coexpression-heatmap"))
```

![](images/spatial_genes/09_xen-coexpression-heatmap.png)

The three most distinct modules in the tissue, each titled with its
genes that belong to it most firmly:

``` r

module_title <- function(m) {
  genes <- coexpr$feats[module == m][order(-module_cor), feat_ID]
  sprintf("module %s: %s", m, paste(head(genes, 3), collapse = ", "))
}
mods <- head(coexpr$summary$module, 3)
p <- cowplot::plot_grid(plotlist = lapply(mods, function(m)
  fill_map(g_xen, as.character(m), title = module_title(m),
           spat_enr_name = "spatial_module")), nrow = 1)
ggsave(file.path(results_folder, "13-module-maps.png"), p,
       width = 13, height = 4.6, dpi = 150)
p
```

![](images/spatial_genes/10_xen-module-maps.png)

The epithelial module (MALL, EPCAM, CAPN8) covers the airway and tumour
epithelium. The two macrophage modules separate alveolar macrophages
(MCEMP1, MARCO, VSIG4) in the airspaces from CD163-high interstitial
macrophages (MS4A4A, MS4A6A, CD163) in the stroma, a distinction no
single gene ranking makes.

See [Detection of spatial co-expression
modules](https://giottosuite.com/dev/articles/spatial_coexpression_modules.md)
for the options.

## 9 Spatial genes within cell types

A cell-type marker is spatial almost by definition: the cell type sits
somewhere in the tissue. To find genes that vary *within* a cell type,
condition the null on the cell type itself. First, quick clusters:

``` r

g_xen <- runPCA(g_xen, feats_to_use = NULL, ncp = 20)
g_xen <- createNearestNetwork(g_xen, dimensions_to_use = 1:15, k = 15)
g_xen <- doLeidenClusterIgraph(g_xen, resolution = 0.4, name = "leiden_clus")
spatInSituPlotPoints(g_xen,
  polygon_feat_type = "cell", show_polygon = TRUE,
  polygon_fill = "leiden_clus", polygon_fill_as_factor = TRUE,
  polygon_color = "grey20", polygon_line_size = 0.05, polygon_alpha = 1,
  background_color = "black",
  save_param = list(save_name = "06-clusters")
)
```

![](images/spatial_genes/11_xen-clusters.png)

`null = "covariate"` with `covariate = "leiden_clus"` compares each cell
only with cells of the same cluster:

``` r

within <- spatialAutoCor(g_xen, method = "moran", null = "covariate",
                         covariate = "leiden_clus", return_gobject = FALSE)
w <- merge(res$moran[, .(feats, z_tissue = z)],
           within[, .(feats, z_within = z)], by = "feats")
```

``` r

label <- c("EGFR", "PPARG", "KRT7", "STEAP4", "CXCL9", "PCSK2", "CPA3", "MALL")
p <- ggplot(w, aes(z_tissue, z_within)) +
  geom_abline(colour = "grey70", linetype = 2) +
  geom_point(colour = "grey40", size = 1.4) +
  geom_point(data = w[feats %in% label], colour = "#E64A19", size = 2) +
  ggrepel::geom_text_repel(data = w[feats %in% label], aes(label = feats),
                           size = 3.2, min.segment.length = 0) +
  labs(x = "Moran z (permutation null)",
       y = "Moran z (within clusters)") +
  theme_classic(base_size = 11)
ggsave(file.path(results_folder, "07-within-clusters.png"), p,
       width = 6.5, height = 5.5, dpi = 150)
p
```

![](images/spatial_genes/12_xen-within-plot.png)

``` r

p <- cowplot::plot_grid(plotlist = lapply(c("KRT7", "PPARG", "PCSK2", "CXCL9"),
                                          fill_map, gobject = g_xen,
                                          expression_values = "normalized"),
                        nrow = 1)
ggsave(file.path(results_folder, "08-within-maps.png"), p,
       width = 16, height = 4.6, dpi = 150)
p
```

![](images/spatial_genes/13_xen-within-maps.png)

Markers of a cell type drop sharply: KRT7 and PPARG cover the epithelial
clusters wholesale, so once each cell is compared only with cells of its
own cluster, little pattern is left. Genes that keep a high score vary
*within* their cell type: PCSK2 is high in only part of the epithelium,
and CXCL9 in a single small focus.

## 10 Sequencing depth: a Visium HD crop

On sequencing-based data, the number of molecules captured per spot or
bin varies across the tissue, and many genes simply follow it. Under the
permutation null those genes look spatial. This crop is a 400 × 400 µm
window of the 10x Visium HD colorectal cancer sample, at the tissue
edge.

``` r

vhd_dir <- GiottoData::getSpatialDataset("visiumhd_mini_crc",
                                         directory = data_dir)
vhd_source <- sourceCreate(file.path(project_dir, "visiumhd"),
                           type = "gDirSource")
setArtifactDumpDir(vhd_source)
g_vhd <- createGiottoVisiumHDObjectBin(
  file.path(vhd_dir, "binned_outputs"),
  bin          = 8,
  backend      = vhd_source,
  instructions = instructions
)

g_vhd <- addStatistics(g_vhd, expression_values = "raw")
g_vhd <- filterGiotto(g_vhd,
  expression_threshold   = 1,
  feat_det_in_min_cells  = 20,
  min_det_feats_per_cell = 20
)
g_vhd <- normalizeGiotto(g_vhd, scale_feats = FALSE, scale_cells = FALSE)
g_vhd <- addStatistics(g_vhd, expression_values = "raw")

# the 8 nearest bins
g_vhd <- createSpatialNetwork(g_vhd, method = "kNN", k = 8,
                              name = "kNN_network")
```


    Feature type:  rna 
    Number of cells removed:  748  out of  2500 
    Number of feats removed:  5892  out of  15035

``` r

spatPlot2D(g_vhd,
  show_image = TRUE, image_name = "image",
  cell_color = "total_expr", color_as_factor = FALSE,
  cell_color_gradient = "viridis", point_size = 1.6, point_alpha = 0.9,
  save_param = list(save_name = "09-vhd-depth")
)
```

![](images/spatial_genes/14_vhd-depth-plot.png)

Run Moran’s I with both nulls. `covariate = "libsize"` (the default)
cuts the bins into `n_groups` (default 10) quantile groups of total
counts and tests each gene against bins of similar depth:

``` r

perm <- spatialAutoCor(g_vhd, method = "moran",
                       spatial_network_name = "kNN_network",
                       return_gobject = FALSE)
cov  <- spatialAutoCor(g_vhd, method = "moran", null = "covariate",
                       covariate = "libsize",
                       spatial_network_name = "kNN_network",
                       return_gobject = FALSE)
c(permutation = sum(perm$adj.p.value < 0.01, na.rm = TRUE),
  covariate   = sum(cov$adj.p.value  < 0.01, na.rm = TRUE))
```

    permutation   covariate 
           3617         917

``` r

v <- merge(perm[, .(feats, z_perm = z)], cov[, .(feats, z_cov = z)],
           by = "feats")
label <- c("ACTB", "OAZ1", "TMSB4X", "MT-CO1", "FTL",
           "IGHA1", "JCHAIN", "VIM", "COL3A1", "LYZ")
p <- ggplot(v, aes(z_perm, z_cov)) +
  geom_abline(colour = "grey70", linetype = 2) +
  geom_point(colour = "grey50", size = 0.6, alpha = 0.5) +
  geom_point(data = v[feats %in% label], colour = "#E64A19", size = 1.8) +
  ggrepel::geom_text_repel(data = v[feats %in% label], aes(label = feats),
                           size = 3.2, min.segment.length = 0) +
  labs(x = "Moran z (permutation null)",
       y = "Moran z (covariate null, library size)") +
  theme_classic(base_size = 11)
ggsave(file.path(results_folder, "10-vhd-nulls.png"), p,
       width = 6.5, height = 5.5, dpi = 150)
p
```

![](images/spatial_genes/15_vhd-nulls-plot.png)

``` r

spatFeatPlot2D(g_vhd,
  feats = c("ACTB", "OAZ1", "IGHA1", "COL3A1"),
  expression_values = "normalized",
  cell_color_gradient = "viridis", point_size = 1.2,
  cow_n_col = 2,
  save_param = list(save_name = "11-vhd-maps")
)
```

![](images/spatial_genes/16_vhd-maps.png)

Under the permutation null 3,617 of 9,143 genes are significant at a 1%
false discovery rate; conditioned on library size, 917 are. Housekeeping
and mitochondrial genes (ACTB, OAZ1, TMSB4X, MT-CO1, FTL) fall from the
top 100 to below rank 300: their maps trace the dense epithelium, where
more molecules are captured per bin. Immunoglobulins (IGHA1, JCHAIN),
VIM, COL3A1 and LYZ keep their scores; they follow plasma cells, stroma
and myeloid cells rather than depth.

The same works for binSpect
(`spatialAutoCor(g_vhd, method = "binspect", null = "covariate")`).
Geary’s C has no covariate null.

## 11 A whole slide

The global and local statistics stream through GiottoDisk, so the code
above runs unchanged on the whole lung section: 162,254 cells instead of
a crop.

``` r

lung_source <- sourceCreate(file.path(project_dir, "xenium_lung"),
                            type = "gDirSource")
setArtifactDumpDir(lung_source)

g_lung <- createGiottoXeniumObject(
  xenium_dir       = lung_dir,
  backend          = lung_source,
  load_transcripts = FALSE,   # the expression matrix is all this section needs
  load_expression  = TRUE,
  load_images      = NULL,
  instructions     = instructions
)
g_lung <- addStatistics(g_lung, expression_values = "raw")
g_lung <- filterGiotto(g_lung,
  expression_threshold   = 1,
  feat_det_in_min_cells  = 100,
  min_det_feats_per_cell = 10
)
g_lung <- normalizeGiotto(g_lung, scale_feats = FALSE, scale_cells = FALSE)
g_lung <- createSpatialNetwork(g_lung, method = "Delaunay")
```


    Feature type:  rna 
    Number of cells removed:  10472  out of  162254 
    Number of feats removed:  0  out of  377

``` r

lung_moran <- spatialAutoCor(g_lung, method = "moran", return_gobject = FALSE)
lung_bs    <- spatialAutoCor(g_lung, method = "binspect", return_gobject = FALSE)
lung <- merge(lung_moran[, .(feats, z_moran = z)],
              lung_bs[, .(feats, z_binspect = z)], by = "feats")
lung[order(-z_moran)][1:8]
```

          feats  z_moran z_binspect
         <char>    <num>      <num>
    1: C20orf85 396.5935   369.0675
    2:     MALL 355.7652   266.1114
    3:   CYP2B6 354.9009   266.5775
    4:    EPCAM 338.2299   273.1938
    5:    CAPN8 313.1469   256.6626
    6:      MYC 299.8438   247.2527
    7:    MS4A1 266.9573   210.6245
    8:     KRT7 256.4093   218.0530

Of the 162,254 cells, 151,782 pass the same filters as the crop. The
ranking is led by C20orf85, a marker of ciliated airway cells that the
crop does not contain, followed by the epithelial genes of the crop
(MALL, CYP2B6, EPCAM, CAPN8) and by MS4A1 from B cells. The z-scores are
about ten times those of the crop: a z-score grows with the number of
cells tested, so compare genes within a dataset by rank, not z-scores
across datasets.

Local statistics on the whole slide, for the same genes as on the crop:

``` r

g_lung <- runLocalAutoCor(g_lung, method = "gi*", feats = local_genes,
                          spatial_network_name = "Delaunay_network")
g_lung <- runLocalAutoCor(g_lung, method = "moran", feats = local_genes,
                          spatial_network_name = "Delaunay_network")
g_lung <- localAutoCorClusters(g_lung, feats = local_genes, method = "moran")
```

``` r

spatFeatPlot2D(g_lung,
  feats = local_genes, expression_values = "local_gistar_z",
  gradient_style = "divergent", gradient_midpoint = 0,
  gradient_limits = c(-5, 5),   # one scale for all genes; larger z capped
  plot_method = "scattermore", point_size = 1.2,
  background_color = "black", cow_n_col = 1,
  save_param = list(save_name = "16-lung-gistar", base_width = 11,
                    base_height = 10)
)
```

![](images/spatial_genes/17_lung-gistar-map.png)

``` r

spatPlot2D(g_lung,
  cell_color = "local_moran_cluster_TFPI", cell_color_code = lisa_colors,
  plot_method = "scattermore", point_size = 1.2,
  background_color = "black", title = "TFPI: LISA clusters",
  save_param = list(save_name = "17-lung-lisa-TFPI", base_width = 11,
                    base_height = 3.6)
)
```

![](images/spatial_genes/18_lung-lisa-map.png)

On the whole section, TFPI forms large high-high regions over the left
two thirds and low-low ones around the structures in the middle, while
the right-hand edge shows little either way. The hot spots of CD163 and
MARCO are small foci spread over the section, as on the crop. Cells
marked `NA` have no neighbours in the network: the Delaunay network
drops its longest edges, which leaves a few isolated cells.

## 12 Choosing a method and using the results

| you want | use | scales to |
|----|----|----|
| a robust default ranking | `spatialAutoCor(method = "moran")` | whole slides, on disk |
| sparse genes, rare cell types, or a binary on/off view | `spatialAutoCor(method = "binspect")` | whole slides, on disk |
| genes with sharp local boundaries | `spatialAutoCor(method = "geary")` | whole slides, on disk |
| sequencing-based data (Visium, Visium HD, Stereo-seq) | add `null = "covariate"` | whole slides, on disk |
| genes that vary within cell types | `null = "covariate", covariate = "<cell type column>"` | whole slides, on disk |
| where a gene clusters, cell by cell | [`runLocalAutoCor()`](https://giottosuite.com/dev/reference/runLocalAutoCor.md) and [`localAutoCorClusters()`](https://giottosuite.com/dev/reference/localAutoCorClusters.md) | whole slides, on disk |
| a model-based second opinion | [`GiottoConnect::runSparkX()`](https://giotto-suite.github.io/GiottoConnect/reference/runSparkX.html) | in memory, large data |
| the share of variance that is spatial | [`GiottoConnect::runNnSVG()`](https://giotto-suite.github.io/GiottoConnect/reference/runNnSVG.html) | in memory, crops or gene sets |

Some details:

- `feats =` tests only the given genes; the multiple-testing correction
  then counts only those genes.
- `weighted = TRUE` uses the network’s edge weights (Moran’s I and
  Geary’s C, local Moran’s I and Gi); the default treats every edge
  alike.
- Genes with the same value in every cell cannot be tested and get `NA`.
- The same calls work on in-memory objects, and on a matrix or
  GiottoDisk store directly through
  `analyzeData(x, spatAutoCorParam(...), network = )` and
  `analyzeData(x, localAutoCorParam(...), network = )`.
- Local statistics are dense, one value per cell and gene, so compute
  them for the genes you want to map rather than the whole panel.

[`binSpect()`](https://giottosuite.com/dev/reference/binSpect.md) runs
the same join-count test as `spatialAutoCor(method = "binspect")` and
keeps its familiar arguments (`bin_method = "rank"`, `percentage_rank`,
`subset_feats`, …). The previous implementation, with a Fisher test per
gene, is available as `binSpect(implementation = "data.table")`, and is
chosen automatically when you use options only it has
(`calc_hub = TRUE`, `spatial_network_k`, `bin_matrix`,
`do_fisher_test = FALSE`).

## 13 Further reading

- [Detection of spatial co-expression
  modules](https://giottosuite.com/dev/articles/spatial_coexpression_modules.md):
  the options of
  [`spatialCoexpression()`](https://giottosuite.com/dev/reference/spatialCoexpression.md),
  used briefly above.
- [Spatial domains with BANKSY and
  HMRF](https://giottosuite.com/dev/articles/spatial_domains.md): HMRF
  runs on co-expression modules of spatial genes, the next step after
  this page.
- [Spatially informed
  clusters](https://giottosuite.com/dev/articles/spatial_informed_clusters.md):
  clustering cells on spatial genes only.

## 14 Run time and memory

How long each section of this tutorial took and the most memory it used,
on the computer that built this page, an Apple M4 Max with 16 cores and
128 GB of memory:

- **4 workers, 128 GB:** the setup shown above, with the default memory
  setting. About 5.5 minutes in total.
- **4 workers, 16 GB (simulated):** the same computer, with GiottoDisk
  told that only 16 GB is free, so it sizes its reads as it would on a
  smaller machine. About 5.4 minutes in total.

Both runs take the same time and memory: everything here, the whole
slide included, fits in GiottoDisk’s windows on 16 GB. nnSVG takes most
of the time (2.3 minutes on the 1,474 cells of the crop), and reading
the two crops most of the rest (68 and 63 seconds), because they load
transcripts and images. The whole slide takes about half a minute: 22
seconds to read its expression, under 10 seconds for the global and
local statistics.

![](images/spatial_genes/19_runcost.png)

Memory is what macOS counts for the R session and its workers together
(the Memory column of Activity Monitor), sampled once a second; each bar
is the highest value during that section, and the session keeps the
objects of earlier sections. The 16 GB run is a simulation: it limits
how much GiottoDisk reads at once, but nothing caps the memory of the
processes themselves. Fewer workers in [Setup](#setup) lower it.

Time and memory per section

| Section | Time, 128 GB | Memory, 128 GB | Time, 16 GB | Memory, 16 GB |
|:---|---:|---:|---:|---:|
| Crop: global tests | 1.2 min | 2.5 GB | 1.2 min | 2.5 GB |
| Crop: local statistics | 4 s | 2.8 GB | 4 s | 2.8 GB |
| Crop: SPARK-X and nnSVG | 2.3 min | 3.9 GB | 2.4 min | 3.8 GB |
| Crop: co-expression modules | 4 s | 4.0 GB | 3 s | 3.8 GB |
| Crop: within cell types | 3 s | 4.0 GB | 3 s | 3.8 GB |
| Visium HD crop | 1.1 min | 4.3 GB | 1.0 min | 4.1 GB |
| Whole slide, 162k cells | 31 s | 5.7 GB | 33 s | 5.7 GB |

## 15 Session info

``` r

sessionInfo()
```

    R version 4.5.3 (2026-03-11)
    Platform: aarch64-apple-darwin20
    Running under: macOS Tahoe 26.7.3

    Matrix products: default
    BLAS:   /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRblas.0.dylib 
    LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

    locale:
    [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

    time zone: America/New_York
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] ggplot2_4.0.4       data.table_1.18.6.1 GiottoDisk_0.0.0.8  Giotto_4.3.9        GiottoClass_0.8.0  
    [6] arrow_23.0.1.2     

    loaded via a namespace (and not attached):
      [1] RColorBrewer_1.1-3          shape_1.4.6.1               jsonlite_2.0.0              wk_0.9.5                   
      [5] magrittr_2.0.5              magick_2.9.1                farver_2.1.2                rmarkdown_2.32             
      [9] GlobalOptions_0.1.4         ragg_1.5.2                  vctrs_0.7.3                 memoise_2.0.1              
     [13] GiottoUtils_0.2.12          CompQuadForm_1.4.4          terra_1.9-11                htmltools_0.5.9            
     [17] S4Arrays_1.10.1             SPARK_1.1.1                 BiocNeighbors_2.4.0         SparseArray_1.10.9         
     [21] pracma_2.4.6                sass_0.5.0                  parallelly_1.50.0           bslib_0.12.0               
     [25] htmlwidgets_1.6.4           plotly_4.12.1               cachem_1.1.0                GiottoIngest_0.1.0         
     [29] igraph_2.3.4                iterators_1.0.14            lifecycle_1.0.5             pkgconfig_2.0.3            
     [33] rsvd_1.0.5                  Matrix_1.7-5                R6_2.6.1                    fastmap_1.2.0              
     [37] clue_0.3-68                 MatrixGenerics_1.22.0       future_1.82.0               magic_1.6-1                
     [41] digest_0.6.39               colorspace_2.1-4            S4Vectors_0.48.1            ps_1.9.1                   
     [45] irlba_2.4.1                 textshaping_1.1.0           GenomicRanges_1.62.1        beachmat_2.26.0            
     [49] labeling_0.4.3              progressr_0.18.0            httr_1.4.9                  polyclip_1.10-7            
     [53] abind_1.4-8                 compiler_4.5.3              BRISC_1.0.6                 doParallel_1.0.17          
     [57] GiottoConnect_0.1.0         bit64_4.6.0-1               withr_3.0.3                 S7_1.0.0                   
     [61] backports_1.5.1             BiocParallel_1.44.0         viridis_0.6.5               ggforce_0.5.0              
     [65] R.utils_2.13.0              MASS_7.3-65                 DelayedArray_0.36.0         rjson_0.2.23               
     [69] bluster_1.20.0              gtools_3.9.5                rdist_0.0.6                 GiottoVisuals_0.2.16       
     [73] tools_4.5.3                 otel_0.3.0                  future.apply_1.21.0         R.oo_1.27.1                
     [77] glue_1.8.1                  dbscan_1.2.4                grid_4.5.3                  checkmate_2.3.4            
     [81] cluster_2.1.8.2             generics_0.1.4              hdf5r_1.3.12                gtable_0.3.6               
     [85] R.methodsS3_1.8.2           tidyr_1.3.2                 BiocSingular_1.26.1         tidygraph_1.3.1            
     [89] ScaledMatrix_1.18.0         xml2_1.5.2                  XVector_0.50.0              BiocGenerics_0.56.0        
     [93] tilework_1.0.0              RANN_2.6.2                  foreach_1.5.2               ggrepel_0.9.8              
     [97] pillar_1.11.1               nanoarrow_0.9.0             circlize_0.4.18             dplyr_1.2.1                
    [101] tweenr_2.0.3                lattice_0.22-9              bit_4.6.0                   tidyselect_1.2.1           
    [105] ComplexHeatmap_2.26.1       SingleCellExperiment_1.32.0 pbapply_1.7-5               knitr_1.52                 
    [109] gridExtra_2.3.1             IRanges_2.44.0              Seqinfo_1.0.0               SummarizedExperiment_1.40.0
    [113] scattermore_1.2             stats4_4.5.3                xfun_0.62                   graphlayouts_1.2.3         
    [117] Biobase_2.70.0              matrixStats_1.5.0           yaml_2.3.12                 GiottoKernels_0.3.0        
    [121] evaluate_1.0.5              codetools_0.2-20            ggraph_2.2.2                GiottoData_0.3.8           
    [125] tibble_3.3.1                colorRamp2_0.1.0            cli_3.6.6                   matlab_1.0.4.1             
    [129] geometry_0.5.2              systemfonts_1.3.4           processx_3.8.6              jquerylib_0.1.4            
    [133] dichromat_2.0-0.1           Rcpp_1.1.2                  globals_0.20.0              png_0.1-9                  
    [137] parallel_4.5.3              assertthat_0.2.1            listenv_1.1.0               SpatialExperiment_1.20.0   
    [141] viridisLite_0.4.3           nnSVG_1.14.0                scales_1.4.0                crayon_1.5.3               
    [145] purrr_1.2.2                 GetoptLong_1.1.1            rlang_1.3.0                 cowplot_1.2.0
