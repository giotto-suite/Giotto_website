# CosMx Multiomic: Human Breast Cancer

## 1 Overview

This tutorial analyzes Bruker’s [CosMx Human Breast FFPE Multiomic
dataset](https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/cosmx-human-multiomic-breast-dataset/),
a breast cancer section in which the whole transcriptome and 64 proteins
were measured in the same cells. It reads both layers into an on-disk
GiottoDisk project, processes each layer, integrates them in two ways
(weighted nearest neighbors and block-weighted PCs), names cell types,
immune subtypes and spatial domains, and looks at which cell types touch
and what changes where they meet. The whole tutorial took about 15
minutes with 4 threads and used at most 13 GB of memory; [Run time and
memory](#run-time-and-memory) gives each section.

For RNA alone on CosMx, read with the same disk-backed reader, see
[CosMx Whole Transcriptome: Human Colon
Cancer](https://giottosuite.com/dev/articles/cosmx_colon_wtx_giottodisk.md).

## 2 Install packages

``` r

install.packages(c("remotes", "GiottoUtils"),
    repos = c("https://giotto-suite.r-universe.dev", "https://cloud.r-project.org"))
GiottoUtils::suite_install(ref = "disk_full", install_arrow = TRUE) # Giotto 4.3.11 or later
install.packages(c("BiocManager", "RcppHNSW", "ggdendro"))
BiocManager::install("scran")
install.packages("spatialHMRF", repos = c("https://drieslab.r-universe.dev", "https://cloud.r-project.org"))
```

`ref = "disk_full"` installs Giotto and GiottoDisk with the optional
speed-ups this tutorial uses: `GiottoKernels` (a faster PCA), `SedonaDB`
(faster spatial queries), `cosmxscan` (reads the CosMx count matrix),
`smotif` and `edgeicg` (cell contacts). The other lines add packages
Giotto suggests but does not install, among them `spatialHMRF` (spatial
domains). The versions this page was built with are listed in [Session
info](#session-info).

## 3 Dataset explanation

Bruker’s [CosMx Human Breast FFPE Multiomic
dataset](https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/cosmx-human-multiomic-breast-dataset/)
is one FFPE section of human breast cancer (108 FOVs, 14.5 mm² of
tissue), measured on the same slide with the CosMx Human Whole
Transcriptome panel and the 64-plex CosMx Human Immuno-Oncology Protein
panel (62 targets and 2 isotype controls). Bruker segmented the cells
and exported each layer from AtoMx (SIP 3.10.5) as its own set of flat
files. Both sets describe the same cells: their polygon and FOV position
files are identical.

### 3.1 Download

On the dataset page, **Download data** lists Bruker’s files in groups.
The tutorial reads two archives from the Flat Files, the RNA flat files
(4.1 GB) and the protein flat files (70 MB). From the command line:

``` bash
curl -O https://objects.liquidweb.services/smi-public/multiomic_breast/Flatfiles_RNA.zip
curl -O https://objects.liquidweb.services/smi-public/multiomic_breast/Flatfiles_Protein.zip
unzip Flatfiles_RNA.zip
unzip Flatfiles_Protein.zip
```

Or from Bruker’s pages for the [RNA flat
files](https://brukerspatialbiology.com/resources/smi-public-cosmx-breast-flatfiles-rna/)
and the [protein flat
files](https://brukerspatialbiology.com/resources/smi-public-cosmx-breast-flatfiles-protein/).
The archives unzip into `Flatfiles_RNA/flatFiles/BreastCancer/` and
`Flatfiles_Protein/flatFiles/BreastCancer/`. Each holds a matrix,
metadata, polygons and FOV positions under the same file names, so keep
the two folders apart; only the RNA archive has the transcripts:

| file | RNA | protein | content |
|:---|:--:|:--:|:---|
| `BreastCancer_exprMat_file.csv.gz` | 294 MB | 26 MB | per cell: counts of each gene (RNA), mean intensity of each target (protein) |
| `BreastCancer_metadata_file.csv.gz` | 14 MB | 14 MB | per cell: FOV, area, shape, stain intensities |
| `BreastCancer-polygons.csv.gz` | 30 MB | 30 MB | cell polygons (the same file in both) |
| `BreastCancer_fov_positions_file.csv.gz` | 3 KB | 3 KB | FOV positions on the slide (the same file in both) |
| `BreastCancer_tx_file.csv.gz` | 3.8 GB |  | every detected transcript (not read here) |

The tutorial uses Bruker’s composite stain images for 2 FOVs. These are
not in the flat files but in a third archive,
[CellStatsDir](https://brukerspatialbiology.com/resources/smi-public-cosmx-breast-cellstatsdir/)
(18.8 GB), listed under the Basic Data Files. Only its `CellComposite/`
folder (one JPEG per FOV, 685 MB) is used; it goes inside the RNA
folder, where the reader looks for it:

``` bash
curl -O https://objects.liquidweb.services/smi-public/multiomic_breast/CellStatsDir.zip
unzip CellStatsDir.zip "CellStatsDir/CellComposite/*"
mv CellStatsDir/CellComposite Flatfiles_RNA/flatFiles/BreastCancer/
```

Without the images, skip [Two fields of view up
close](#two-fields-of-view-up-close); nothing later needs them.

Start R in the folder you downloaded into, so the default paths in
[Setup](#setup) find the data, or set `MO_RNA_DIR` and `MO_PROT_DIR` to
the two `BreastCancer/` folders.

## 4 Setup

``` r

Sys.setenv(ARROW_DEFAULT_MEMORY_POOL = "system") # before arrow loads: makes Arrow return freed memory to the system

suppressMessages({
    library(arrow)
    library(Giotto)
    library(GiottoDisk)
    library(data.table)
    library(ggplot2)
})

RNA_DIR <- Sys.getenv("MO_RNA_DIR", "Flatfiles_RNA/flatFiles/BreastCancer") # vendor RNA flat files
PROT_DIR <- Sys.getenv("MO_PROT_DIR", "Flatfiles_Protein/flatFiles/BreastCancer") # vendor protein flat files
VAULT <- Sys.getenv("GIOTTO_VAULT", "vault")
results_folder <- "results"
SEED <- 1234

options(giotto.no_python_warn = TRUE)
future::plan(future::multisession, workers = 2) # two parallel workers are used only for reading

instructions <- createGiottoInstructions(save_dir = results_folder, save_plot = TRUE, show_plot = TRUE,
                                         return_plot = FALSE)
```

## 5 Read RNA and protein

`sourceCreate()` makes the project directory (the vault) that holds the
data on disk; the Giotto object only points into it.
`setArtifactDumpDir()` sends the files that later steps write to the
vault’s artifact folder, so everything stays in one place.

The protein export uses the same file names as the RNA export, so it is
given as its own folder (`protein_dir`). The reader keeps only cells
that have RNA, protein and a polygon. The last warning below counts the
1,395 cells that miss one of these: 1,388 have protein but no RNA, and 7
have no polygon.

``` r

giotto_source <- sourceCreate(VAULT, type = "gDirSource")

setArtifactDumpDir(giotto_source)

g <- createGiottoCosMxObject(
    cosmx_dir         = RNA_DIR,
    protein_dir       = PROT_DIR,
    backend           = giotto_source,
    slide             = 1,
    version           = "v6",
    micron            = TRUE, # convert Bruker's pixel coordinates to microns
    px2um             = 0.12028,
    poly_pref         = "csv",
    feat_type         = c("rna", "negprobes", "falsecode"), # genes, negative probes, system controls
    protein_feat_type = c("protein", "protein_neg"), # targets, isotype controls
    split_keyword     = list("^Negative", "^SystemControl"), # feature names sent to negprobes and falsecode
    # columns of the metadata file used in quality control (names in the file's first line)
    meta_cols         = c("fov", "Area.um2", "nCount_RNA", "nFeature_RNA",
                          "Area", "Mean.DAPI", "Circularity"),
    load_expression   = TRUE,
    load_transcripts  = FALSE,
    load_images       = NULL,
    instructions      = instructions,
    verbose           = FALSE)

g
```

    An object of class giotto 
    >Active spat_unit:  cell 
    >Active feat_type:  rna 
    dimensions    : 18942, 152444 (features, cells)
    [SUBCELLULAR INFO]
    polygons      : cell 
    [AGGREGATE INFO]
    expression -----------------------
      [cell][rna] raw
      [cell][negprobes] raw
      [cell][falsecode] raw
      [cell][protein] raw
      [cell][protein_neg] raw
    spatial locations ----------------
      [cell] raw


    Use objHistory() to see steps and params used

Five feature types in 152,444 cells: 18,942 RNA genes, 50 RNA negative
probes, 1,393 false codes, 62 protein targets and 2 protein isotype
controls (`protein_neg`).

Counting the transcripts yourself. This step is optional and not run
here: Bruker’s RNA matrix read above is used. To count the transcripts
with Giotto instead, for example after drawing new cell polygons, read
them in place of the matrix
(`load_transcripts = TRUE, load_expression = FALSE` above) and aggregate
them into the cell polygons. On the computer used for this page, reading
and counting the transcripts took about 3.5 minutes and at most 15 GB of
memory. *The counts differed slightly, so the clusters changed and the
cell-type names given below by cluster number would need to be redone.*

``` r

# Uncomment after reading with load_transcripts = TRUE and load_expression = FALSE above.
# Counting needs the duckdb and dbplyr packages; this installs them if they are missing:
# for (pkg in c("duckdb", "dbplyr")) if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
#
# for (ft in c("rna", "negprobes", "falsecode")) {
#     g <- aggregateFeatures(g, feat_info = ft, verbose = FALSE)
# }
# activeFeatType(g) <- "rna" # read this way, the object's default would otherwise be the protein
```

``` r

future::plan(future::sequential) # workers are only needed for reading; each keeps the memory it used there
```

## 6 Quality control

**Morphology.** Cells far from the rest in nuclear stain (DAPI), area or
circularity are removed, using a common outlier rule (more than 3.5
median absolute deviations from the median).

``` r

cx <- pDataDT(g, feat_type = "rna")
mad_z <- function(x) (x - stats::median(x)) / stats::mad(x)
keep <- mad_z(cx$Mean.DAPI) >= -3.5
keep[keep] <- abs(mad_z(log(cx$Area[keep]))) <= 3.5
keep[keep] <- mad_z(cx$Circularity[keep]) >= -3.5
cat(sprintf("%d cells removed by morphology, %d kept\n", sum(!keep), sum(keep)))

g <- subsetGiotto(g, feat_type = "rna", cell_ids = cx$cell_ID[keep])
```

    658 cells removed by morphology, 151786 kept

**Counts.**
[`filterDistributions()`](https://giottosuite.com/dev/reference/filterDistributions.md)
shows the RNA counts and the genes detected per cell. Cells with fewer
than 100 detected genes are removed (dashed line), and genes detected in
fewer than 100 cells; on this slide every gene passes.

``` r

cowplot::plot_grid(
    filterDistributions(g, feat_type = "rna", expression_values = "raw", detection = "cells",
                        method = "sum", nr_bins = 60, scale_axis = "log2",
                        show_plot = FALSE, return_plot = TRUE, save_plot = FALSE) +
        labs(title = "RNA counts per cell"),
    filterDistributions(g, feat_type = "rna", expression_values = "raw", detection = "cells",
                        expression_threshold = 1, nr_bins = 60, scale_axis = "log2",
                        show_plot = FALSE, return_plot = TRUE, save_plot = FALSE) +
        geom_vline(xintercept = 100, linetype = "dashed") + labs(title = "genes detected per cell"),
    nrow = 1)
```

![](images/cosmx_breast_multiomic_giottodisk/01_qc-distributions.png)

**In space.** RNA counts, the nuclear stain and the isotype controls
(nonspecific antibody binding) on the slide, before the RNA filter. Low
RNA counts fall in the cores of tumor nests, where the nuclear stain is
also weak, and along a thin rim at the edge of the tissue; the cell
types section shows which cells these are.

``` r

qc_meta <- merge(pDataDT(g, feat_type = "rna")[, .(cell_ID, log10_RNA_counts = log10(nCount_RNA + 1))],
                 pDataDT(g, feat_type = "protein")[, .(cell_ID, log10_isotype = log10(nCount_protein_neg + 1))],
                 by = "cell_ID")

g <- addCellMetadata(g, feat_type = "rna", new_metadata = qc_meta,
                     by_column = TRUE, column_cell_ID = "cell_ID")

qc_maps <- c(log10_RNA_counts = "RNA counts (log10)", Mean.DAPI = "nuclear stain (DAPI)",
             log10_isotype = "isotype controls (log10)")

cx <- pDataDT(g, feat_type = "rna")

qc_plots <- lapply(names(qc_maps), function(col)
    spatPlot2D(g, feat_type = "rna", cell_color = col, color_as_factor = FALSE,
               gradient_style = "sequential",
               gradient_limits = stats::quantile(cx[[col]], c(0.01, 0.99), names = FALSE),
               point_size = if (nrow(cx) > 50000) 0.3 else 0.8, point_border_stroke = 0,
               coord_fix_ratio = 1, background_color = "white", title = qc_maps[[col]],
               show_plot = FALSE, return_plot = TRUE, save_plot = FALSE))

cowplot::plot_grid(plotlist = qc_plots, nrow = 2)
```

![](images/cosmx_breast_multiomic_giottodisk/02_qc-spatial.png)

``` r

n_before <- c(cells = length(spatIDs(g)), genes = length(featIDs(g, feat_type = "rna")))

g <- filterGiotto(g, feat_type = "rna", expression_threshold = 1,
                  feat_det_in_min_cells = 100, min_det_feats_per_cell = 100,
                  verbose = FALSE)

n_cells <- length(spatIDs(g))

cat(sprintf("%d of %d cells and %d of %d genes kept by the RNA filter\n", n_cells, n_before[["cells"]],
            length(featIDs(g, feat_type = "rna")), n_before[["genes"]]))
```

    145693 of 151786 cells and 18942 of 18942 genes kept by the RNA filter

**Protein background.** The isotype controls measure nonspecific
antibody binding. Cells whose isotype signal lies more than 3.5 median
absolute deviations above the rest of their FOV (the background level
shifts between FOVs) are flagged as `isotype_high` in the protein cell
metadata. Such flags are a common quality check for antibody data, and
the flagged cells are often removed (in CITE-seq, for example). Here
they are kept. Their isotype signal is 2.4 times that of the other cells
(median 48.4 vs 20.1), while every RNA and nuclear measure is as good or
better: 1.3 times the RNA counts (1,782 vs 1,390) and genes (1,342 vs
1,025), the same nuclear stain (DAPI 2,608 vs 2,498) and the same RNA
background (0.76 vs 0.73 negative probes per 1,000 RNA counts). Damaged
cells would show fewer counts and genes, an abnormal nuclear stain and
more background. Flagged cells are most common among endothelial cells
(4.1%) and pericytes (3.3%), against 1.4% of all cells (map). The flag
stays on the object for checking protein results; to remove the cells
instead, run the
[`subsetGiotto()`](https://giotto-suite.github.io/GiottoClass/reference/subsetGiotto.html)
line.

``` r

px <- pDataDT(g, feat_type = "protein")[, .(cell_ID, fov, nCount_protein_neg)]
px[, isotype_high := ave(log(nCount_protein_neg), fov, FUN = mad_z) > 3.5]
cat(sprintf("%d cells flagged for high isotype background, all kept\n", px[, sum(isotype_high)]))

g <- addCellMetadata(g, feat_type = "protein", new_metadata = px[, .(cell_ID, isotype_high)],
                     by_column = TRUE, column_cell_ID = "cell_ID")
# g <- subsetGiotto(g, feat_type = "rna", cell_ids = px[isotype_high == FALSE, cell_ID])

neg <- spatValues(g, feats = featIDs(g, feat_type = "negprobes"), feat_type = "negprobes",
                  expression_values = "raw", verbose = FALSE)
neg[, negprobes := rowSums(.SD), .SDcols = !"cell_ID"]

bg_check <- merge(merge(pDataDT(g, feat_type = "rna")[, .(cell_ID, nCount_RNA, nFeature_RNA, Mean.DAPI)],
                        px[, .(cell_ID, nCount_protein_neg, isotype_high)], by = "cell_ID"),
                  neg[, .(cell_ID, negprobes)], by = "cell_ID")
rm(neg)

bg_check[, .(n = .N,
             isotypes = round(median(nCount_protein_neg), 1),
             `RNA counts` = median(as.numeric(nCount_RNA)),
             genes = median(as.numeric(nFeature_RNA)),
             DAPI = round(median(Mean.DAPI)),
             `negprobes per 1,000 counts` = round(1000 * sum(negprobes) / sum(nCount_RNA), 2)),
         by = .(cells = fifelse(isotype_high, "flagged", "other"))][order(cells)]

spatPlot2D(g, feat_type = "protein", cell_color = "isotype_high", select_cell_groups = "TRUE",
           cell_color_code = c("TRUE" = "#D7301F"), show_other_cells = TRUE, other_cell_color = "gray85",
           point_size = 0.6, other_point_size = 0.3, point_border_stroke = 0, show_legend = FALSE,
           coord_fix_ratio = 1, background_color = "white", title = "flagged cells (red)",
           save_param = list(save_name = "qc_isotype_flagged"))
```

    2107 cells flagged for high isotype background, all kept
         cells      n isotypes RNA counts genes  DAPI negprobes per 1,000 counts
        <char>  <int>    <num>      <num> <num> <num>                      <num>
    1: flagged   2107     48.4       1782  1342  2608                       0.76
    2:   other 143586     20.1       1390  1025  2498                       0.73

![](images/cosmx_breast_multiomic_giottodisk/03_qc-protein-background.png)

## 7 RNA layer

Counts are scaled to the cell’s total and log-transformed. The 2,000
highly variable genes are chosen on the raw counts by Pearson residuals:
a gene’s variance is measured after removing what its mean and each
cell’s total counts predict, so genes are not chosen just because some
cells have more counts. GiottoDisk computes it in one pass over the
store.

``` r

g <- normalizeGiotto(g, feat_type = "rna", scale_feats = FALSE,
                     scale_cells = FALSE, scalefactor = 6000, verbose = FALSE)

g <- calculateHVF(g, feat_type = "rna", method = "var_p_resid",
                  n_top_feats = 2000, show_plot = FALSE, save_plot = FALSE,
                  return_plot = FALSE, verbose = FALSE)

g <- runPCA(g, feat_type = "rna", feats_to_use = "hvf", scale_unit = TRUE,
            center = TRUE, ncp = 30, method = "auto", set_seed = TRUE,
            seed_number = SEED, verbose = FALSE)
```

``` r

screePlot(g, feat_type = "rna", ncp = 30, ylim = c(0, 35), verbose = FALSE,
          save_param = list(save_name = "scree_rna"))
```

![](images/cosmx_breast_multiomic_giottodisk/04_rna-scree.png)

The neighbor graph is built once: Leiden partitions the shared nearest
neighbor graph (sNN, k = 30), and UMAP embeds the kNN it was built from.

``` r

g <- createNearestNetwork(g, feat_type = "rna", type = "sNN", k = 30,
                          dimensions_to_use = 1:30, engine = "hnsw",
                          keep_knn = TRUE, verbose = FALSE)

g <- doLeidenCluster(g, feat_type = "rna", nn_network_to_use = "sNN",
                     network_name = "sNN.pca", resolution = 1,
                     n_iterations = 20, set_seed = TRUE, seed_number = SEED,
                     name = "leiden_rna")

g <- runUMAP(g, feat_type = "rna", dimensions_to_use = 1:30,
             n_neighbors = 30, min_dist = 0.05, spread = 1, n_sgd_threads = 0,
             init = "spectral", batch = FALSE,
             nn_engine = "giotto", network_name = "kNN.pca", name = "umap_rna",
             set_seed = TRUE, seed_number = SEED, verbose = FALSE)
```

``` r

plotUMAP(g, feat_type = "rna", dim_reduction_name = "umap_rna",
         cell_color = "leiden_rna", point_size = 0.6, point_border_stroke = 0, point_alpha = 0.7,
         show_center_label = TRUE, title = "RNA only",
         save_param = list(save_name = "umap_rna"))
```

![](images/cosmx_breast_multiomic_giottodisk/05_rna-umap.png)

## 8 Protein layer

**CLR (centered log-ratio) normalization**, introduced for
antibody-derived tags in CITE-seq by [Stoeckius et
al. 2017](https://doi.org/10.1038/nmeth.4380), removes each cell’s
overall brightness: every target is expressed relative to the geometric
mean of the cell’s targets, in the form used by established packages.

``` r

g <- normalizeGiotto(g, feat_type = "protein", norm_methods = "clr", verbose = FALSE)

g <- runPCA(g, feat_type = "protein", expression_values = "normalized",
            feats_to_use = NULL, scale_unit = TRUE, ncp = 30, method = "auto",
            set_seed = TRUE, seed_number = SEED, verbose = FALSE)
```

**The FOV background.** The raw intensities carry a background that
shifts from FOV to FOV: FOXP3, a weak target on this slide, shows the
square FOV tiles under the raw values. They fade under CLR, and under
gamma_pearson, the normalization of Bruker’s reference code for CosMx
protein ([McGuire 2025, CosMx Analysis Scratch
Space](https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space)),
computed here for comparison only (`name = "gamma_pearson"`, so the CLR
values stay the `"normalized"` ones).

``` r

g <- normalizeGiotto(g, feat_type = "protein", norm_methods = "gamma_pearson", name = "gamma_pearson",
                     verbose = FALSE)

foxp3_values <- c(raw = "raw", CLR = "normalized", gamma_pearson = "gamma_pearson")

foxp3_maps <- list()

for (nm in names(foxp3_values)) {
    x <- spatValues(g, feats = "FOXP3", feat_type = "protein", expression_values = foxp3_values[[nm]],
                    verbose = FALSE)
    x[, (nm) := 100 * frank(FOXP3) / .N] # percentile within each map, so the three scales match
    g <- addCellMetadata(g, feat_type = "protein", new_metadata = x[, c("cell_ID", nm), with = FALSE],
                         by_column = TRUE, column_cell_ID = "cell_ID")
    foxp3_maps[[nm]] <- spatPlot2D(g, feat_type = "protein", cell_color = nm, color_as_factor = FALSE,
                                   gradient_style = "sequential", gradient_limits = c(0, 100), point_size = 0.5,
                                   point_border_stroke = 0, coord_fix_ratio = 1, background_color = "white",
                                   title = paste("FOXP3 percentile,", nm), show_plot = FALSE,
                                   return_plot = TRUE, save_plot = FALSE)
}

cowplot::plot_grid(plotlist = foxp3_maps, nrow = 2)
```

![](images/cosmx_breast_multiomic_giottodisk/06_protein-normalization-maps.png)

**CLR or gamma_pearson.** Both express each target relative to the
cell’s overall intensity, in different ways. CLR works within each cell
(above), so a cell’s values depend only on its own measurements.
gamma_pearson works across cells, one target at a time: it fits how the
target rises with the cells’ total intensity (a Gamma model) and keeps
how far each cell lies from that fit, in units of the expected spread.
This tutorial uses CLR, an established normalization for antibody-based
protein measurements, from here on.

``` r

screePlot(g, feat_type = "protein", ncp = 30, ylim = c(0, 35), verbose = FALSE,
          save_param = list(save_name = "scree_protein"))
```

![](images/cosmx_breast_multiomic_giottodisk/07_protein-scree.png)

``` r

g <- createNearestNetwork(g, feat_type = "protein", type = "sNN", k = 30,
                          dim_reduction_name = "protein.pca",
                          dimensions_to_use = 1:30, engine = "hnsw",
                          keep_knn = TRUE, name = "sNN.protein.pca", verbose = FALSE)

g <- doLeidenCluster(g, feat_type = "protein", nn_network_to_use = "sNN",
                     network_name = "sNN.protein.pca", resolution = 1,
                     n_iterations = 20, set_seed = TRUE, seed_number = SEED,
                     name = "leiden_protein")

g <- runUMAP(g, feat_type = "protein", dim_reduction_name = "protein.pca",
             dimensions_to_use = 1:30, n_neighbors = 30, min_dist = 0.05,
             spread = 1, n_sgd_threads = 0, init = "spectral", batch = FALSE, nn_engine = "giotto",
             network_name = "kNN.pca", name = "umap_protein",
             set_seed = TRUE, seed_number = SEED, verbose = FALSE)
```

``` r

plotUMAP(g, feat_type = "protein", dim_reduction_name = "umap_protein",
         cell_color = "leiden_protein", point_size = 0.6,
         point_border_stroke = 0, point_alpha = 0.7, show_center_label = TRUE,
         title = "protein only", save_param = list(save_name = "umap_protein"))
```

![](images/cosmx_breast_multiomic_giottodisk/08_protein-umap.png)

## 9 Integration

The two layers are integrated in two ways, one per subsection. Each
builds a joint neighbor graph, clusters it with Leiden (resolution 1, as
for each layer) and embeds it in a UMAP.

### 9.1 WNN

**WNN** (weighted nearest neighbors; Hao et al. 2021, *Integrated
analysis of multimodal single-cell data*): for every cell, it asks which
layer’s neighbors predict the cell better and weights that layer more,
then builds one integrated neighbor graph (k = 30) and its
shared-neighbor (sNN) graph, which the clusters use.

``` r

g <- runWNN(g, feat_types = c("rna", "protein"),
            reduction_names = c("pca", "protein.pca"),
            dimensions_to_use = list(1:30, 1:30), k = 20,
            integrated_k = 30, engine = "hnsw", n_threads = 4L,
            graph = "knn",  # scalable: neighbor lists only, no cells x cells matrix
            integrated_snn = "giotto", add_to_metadata = TRUE,
            integrated_feat_type = "wnn", integrated_network_name = "wnn")

g <- runIntegratedUMAP(g, graph = "knn", network_name = "wnn",
                       k = 30, min_dist = 0.05, spread = 1, name = "umap_wnn",
                       seed = SEED, n_threads = 4)
```

Each cell’s RNA weight (`w_rna`, stored in the cell metadata) says how
much its integrated neighbors follow the RNA; below 0.5, protein leads.

``` r

pDataDT(g, feat_type = "rna")[, .(cells = .N, median_w_rna = round(median(w_rna), 2),
                                  q25 = round(quantile(w_rna, 0.25), 2), q75 = round(quantile(w_rna, 0.75), 2),
                                  protein_led = sprintf("%.0f%%", 100 * mean(w_rna < 0.5)))]
```

        cells median_w_rna   q25   q75 protein_led
        <int>        <num> <num> <num>      <char>
    1: 145693         0.38  0.22   0.5         75%

``` r

g <- doLeidenCluster(g, feat_type = "rna", nn_network_to_use = "sNN",
                     network_name = "wnn", resolution = 1, n_iterations = 20,
                     set_seed = TRUE, seed_number = SEED, name = "cluster_wnn")
```

``` r

plotUMAP(g, feat_type = "rna", dim_reduction_name = "umap_wnn",
         cell_color = "cluster_wnn", point_size = 0.6, point_border_stroke = 0, point_alpha = 0.7,
         show_center_label = TRUE, title = "WNN clusters",
         save_param = list(save_name = "umap_wnn_clusters"))
```

![](images/cosmx_breast_multiomic_giottodisk/09_umap-wnn.png)

### 9.2 Block-weighted PCs

**Block-weighted PCs**
([`runBlockPCA()`](https://giottosuite.com/dev/reference/runBlockPCA.md);
multiblock PCA with block scaling, Westerhuis et al. 1998, *Analysis of
multiblock and hierarchical PCA and PLS models*): the same 30 RNA and 30
protein PCs as WNN, side by side, each block scaled to the same total
variance and rotated to principal axes. Like
[`runWNN()`](https://giottosuite.com/dev/reference/runWNN.md), it then
builds the integrated neighbor graph (k = 30) on the joint embedding,
with its shared-neighbor (sNN) graph for the clusters, and
[`runIntegratedUMAP()`](https://giottosuite.com/dev/reference/runIntegratedUMAP.md)
embeds it.

``` r

g <- runBlockPCA(g, feat_types = c("rna", "protein"),
                 reduction_names = c("pca", "protein.pca"),
                 dimensions_to_use = list(1:30, 1:30), name = "block",
                 integrated_k = 30, integrated_network_name = "block",
                 integrated_snn = "giotto", engine = "hnsw", n_threads = 4L)

g <- runIntegratedUMAP(g, graph = "knn", network_name = "block",
                       k = 30, min_dist = 0.05, spread = 1, name = "umap_block",
                       seed = SEED, n_threads = 4)
```

The first ten joint dimensions: the share of the total variance each
holds, and how much of it comes from each layer.

``` r

block_obj <- getDimReduction(g, feat_type = "rna", reduction_method = "blockpca",
                             name = "block", output = "dimObj")

round(cbind(variance = block_obj@misc$eigenvalues,
            block_obj@misc$block_input$block_share)[1:10, ], 2)
```

           variance  rna protein
    Dim.1      0.24 0.39    0.61
    Dim.2      0.10 0.55    0.45
    Dim.3      0.08 0.79    0.21
    Dim.4      0.05 0.25    0.75
    Dim.5      0.04 0.78    0.22
    Dim.6      0.04 0.47    0.53
    Dim.7      0.03 0.73    0.27
    Dim.8      0.03 0.58    0.42
    Dim.9      0.03 0.26    0.74
    Dim.10     0.02 0.28    0.72

``` r

g <- doLeidenCluster(g, feat_type = "rna", nn_network_to_use = "sNN",
                     network_name = "block", resolution = 1, n_iterations = 20,
                     set_seed = TRUE, seed_number = SEED, name = "cluster_block")

g <- addCellMetadata(g, feat_type = "protein",
                     new_metadata = pDataDT(g, feat_type = "rna")[, .(cell_ID, cluster_block)],
                     by_column = TRUE, column_cell_ID = "cell_ID")
```

``` r

plotUMAP(g, feat_type = "rna", dim_reduction_name = "umap_block",
         cell_color = "cluster_block", point_size = 0.6, point_border_stroke = 0, point_alpha = 0.7,
         show_center_label = TRUE, title = "block-weighted PC clusters",
         save_param = list(save_name = "umap_block_clusters"))
```

![](images/cosmx_breast_multiomic_giottodisk/10_umap-block.png)

## 10 Save the clustered object

Both integrations and their clusters are saved to the vault as the
snapshot `"clustered"`; `loadGiotto(VAULT, name = "clustered")` picks up
from here.

``` r

g <- saveGiotto(g, name = "clustered", overwrite = TRUE, verbose = FALSE)
```

## 11 Cell types

From here on, the tutorial follows the block-weighted PCs. On this slide
WNN lets the protein lead for most cells (median RNA weight 0.38,
above), so its clusters mostly follow the 62-protein panel. That balance
is learned from the data and differs between datasets; the
block-weighted PCs give both layers the same weight by construction.

[`findScranMarkers_one_vs_all()`](https://giottosuite.com/dev/reference/findScranMarkers_one_vs_all.md)
compares each cluster with all other cells (t-test, `scran`), on RNA and
on protein (CLR), in one pass over the disk store.

``` r

scran_rna <- findScranMarkers_one_vs_all(g, feat_type = "rna", cluster_column = "cluster_block",
                                         expression_values = "normalized", verbose = FALSE)
markers_rna <- scran_rna[, .(feats, cluster = as.character(cluster), logFC, p_value = p.value, FDR, ranking)]
markers_rna <- markers_rna[logFC >= 0.25 & FDR <= 0.05][order(cluster, ranking)]

scran_protein <- findScranMarkers_one_vs_all(g, feat_type = "protein", cluster_column = "cluster_block",
                                             expression_values = "normalized", verbose = FALSE)
markers_protein <- scran_protein[, .(feats, cluster = as.character(cluster), logFC, p_value = p.value, FDR,
                                     ranking)]
markers_protein <- markers_protein[logFC > 0 & FDR <= 0.05][order(cluster, ranking)]

cluster_sizes <- pDataDT(g, feat_type = "rna")[, .(cells = .N), by = .(cluster = as.character(cluster_block))]

cat(sprintf("%s marker genes across %d of %d clusters; %s marker proteins across %d clusters\n",
            format(nrow(markers_rna), big.mark = ","), uniqueN(markers_rna$cluster), nrow(cluster_sizes),
            format(nrow(markers_protein), big.mark = ","), uniqueN(markers_protein$cluster)))
```

    3,050 marker genes across 31 of 31 clusters; 309 marker proteins across 31 clusters

Three clusters hold cells with little RNA (the lowest median counts
below, next to cluster 1 with the adipocytes, whose RNA is also low),
and where they sit tells them apart: the centers of tumor nests
(`necrotic core (low RNA)`, with EpCAM protein), the outer edge of the
tissue (`tissue edge (low RNA)`, no lineage markers), and tumor cells
with fewer counts across one side of the slide (kept with the tumor).

``` r

cluster_qc <- pDataDT(g, feat_type = "rna")[
    , .(cells         = .N,
        median_counts = as.numeric(median(nCount_RNA)),
        median_genes  = as.numeric(median(nFeature_RNA))),
    by = .(cluster = cluster_block)]

head(cluster_qc[order(median_counts)], 5)
```

       cluster cells median_counts median_genes
         <num> <int>         <num>        <num>
    1:       2  1554           320        265.5
    2:      10  7452           422        337.0
    3:       1  5019           436        342.0
    4:       6  3123           659        509.0
    5:      31    93           758        547.0

Each cluster is named by hand from its RNA and protein markers. Where
the two disagree, the lineage proteins (CD3, CD8, CD20, …) decide,
because a neighbor’s RNA can spill into a cluster’s top genes. Nine
tumor clusters that differ only by graded programs are all named
`tumor`, two clusters that mix immune types are split in the immune
step, and cluster 1, adipocytes and lymphocytes with too little RNA to
tell apart, is `adipocyte / immune (mixed)`.

*Leiden cluster numbers can change between package versions or numbers
of workers. Check the markers before reusing this mapping on your own
run.*

``` r

block_types <- list(
    "tumor" = c(6, 7, 12, 14, 15, 18, 19, 24, 29), "tumor (HER2-high)" = 11, "tumor (hypoxic)" = 13,
    "tumor (interferon)" = 25, "tumor (cycling)" = 17, "CAF" = 5, "activated fibroblast" = 31,
    "pericyte / vSMC" = 21, "endothelial" = 20, "adipocyte / immune (mixed)" = 1, "CD4 and CD8 T" = 3,
    "CD8 T" = 8, "cycling T / myeloid" = 23, "mixed immune (CCR7+)" = 4, "B cell" = 16, "plasma" = 27,
    "macrophage" = 9, "macrophage (APOE+)" = 22, "pDC" = 26, "mast" = 28, "necrotic core (low RNA)" = 10,
    "tissue edge (low RNA)" = 2, "unresolved" = 30)

broad_types <- list(
    "epithelial (tumor)" = grep("^tumor", names(block_types), value = TRUE),
    "low_RNA (tumor core)" = "necrotic core (low RNA)", "low_RNA (tissue edge)" = "tissue edge (low RNA)",
    fibroblast = c("CAF", "activated fibroblast"), pericyte_SMC = "pericyte / vSMC", endothelial = "endothelial",
    "adipocyte / immune (mixed)" = "adipocyte / immune (mixed)",
    NK_T = c("CD4 and CD8 T", "CD8 T", "cycling T / myeloid", "mixed immune (CCR7+)"),
    B_plasma = c("B cell", "plasma"), myeloid = c("macrophage", "macrophage (APOE+)", "pDC"),
    mast = "mast", unresolved = "unresolved")

labels_block <- as.data.table(stack(block_types))[, .(cluster = values, label = as.character(ind))]
broad_of <- stack(broad_types)
labels_block[, broad := as.character(broad_of$ind)[match(label, broad_of$values)]]

for (ft in c("rna", "protein")) {
    g <- annotateGiotto(g, feat_type = ft, cluster_column = "cluster_block",
                        annotation_vector = setNames(labels_block$label, labels_block$cluster),
                        name = "celltype_block")
    g <- annotateGiotto(g, feat_type = ft, cluster_column = "cluster_block",
                        annotation_vector = setNames(labels_block$broad, labels_block$cluster),
                        name = "celltype_block_broad")
}

celltype_order <- names(block_types)
```

Markers of each cluster, in the order of the cell types below

``` r

top_markers <- Reduce(function(x, y) merge(x, y, by = "cluster", all.x = TRUE), list(
    cluster_sizes,
    labels_block[, .(cluster = as.character(cluster), label, broad)],
    markers_rna[order(ranking), .(RNA = paste(head(feats, 10), collapse = ", ")), by = "cluster"],
    markers_protein[order(ranking), .(protein = paste(head(feats, 5), collapse = ", ")), by = "cluster"]))

top_markers[order(match(label, celltype_order), as.integer(cluster))]
```

        cluster cells                      label                      broad
         <char> <int>                     <char>                     <char>
     1:       6  3123                      tumor         epithelial (tumor)
     2:       7  6701                      tumor         epithelial (tumor)
     3:      12 12131                      tumor         epithelial (tumor)
     4:      14  3339                      tumor         epithelial (tumor)
     5:      15  9586                      tumor         epithelial (tumor)
     6:      18  5893                      tumor         epithelial (tumor)
     7:      19   499                      tumor         epithelial (tumor)
     8:      24  6544                      tumor         epithelial (tumor)
     9:      29  1493                      tumor         epithelial (tumor)
    10:      11  2135          tumor (HER2-high)         epithelial (tumor)
    11:      13  5164            tumor (hypoxic)         epithelial (tumor)
    12:      25  5302         tumor (interferon)         epithelial (tumor)
    13:      17  4750            tumor (cycling)         epithelial (tumor)
    14:       5 11386                        CAF                 fibroblast
    15:      31    93       activated fibroblast                 fibroblast
    16:      21  4697            pericyte / vSMC               pericyte_SMC
    17:      20  4987                endothelial                endothelial
    18:       1  5019 adipocyte / immune (mixed) adipocyte / immune (mixed)
    19:       3 12274              CD4 and CD8 T                       NK_T
    20:       8  3409                      CD8 T                       NK_T
    21:      23  1291        cycling T / myeloid                       NK_T
    22:       4  1720       mixed immune (CCR7+)                       NK_T
    23:      16  4562                     B cell                   B_plasma
    24:      27  3877                     plasma                   B_plasma
    25:       9  9277                 macrophage                    myeloid
    26:      22  6714         macrophage (APOE+)                    myeloid
    27:      26   189                        pDC                    myeloid
    28:      28   496                       mast                       mast
    29:      10  7452    necrotic core (low RNA)       low_RNA (tumor core)
    30:       2  1554      tissue edge (low RNA)      low_RNA (tissue edge)
    31:      30    36                 unresolved                 unresolved
        cluster cells                      label                      broad
         <char> <int>                     <char>                     <char>
                                                                             RNA
                                                                          <char>
     1:                                               MUCL1, DUX4, APOD, TAF11L3
     2:        MUCL1, APOD, FASN, CXCL13, DBI, AZGP1, RPS27, RPL37A, KRT19, GLUL
     3:      MUCL1, AZGP1, PIP, SERHL2, RPL35, FTH1, KRT19, RPS12, RPL37A, RPL38
     4:     CASP14, S100A9, S100A8, LTF, KRT19, MUCL1, FTH1, KRT8, WFDC2, TMSB10
     5:       APOD, SERHL2, FABP7, MUCL1, AZGP1, PGC, KRT19, TMSB10, CYP1B1, CLU
     6:       MUCL1, AZGP1, PIP, SERHL2, APOD, FASN, FABP7, PABPC1, KRT7, TMSB10
     7:            CLU, APOD, FABP7, SERHL2, AZGP1, FASN, ACSL3, MUCL1, PIP, DBI
     8:      MUCL1, AZGP1, PIP, PABPC1, TMSB10, PTMA, RPL41, KRT19, RPL37A, KRT7
     9:     APOD, FASN, MUCL1, AZGP1, SERHL2, PABPC1, CXCL13, WFDC2, HSPB1, CDV3
    10:      AZGP1, APOD, MUCL1, TMSB10, SERHL2, CLU, FASN, CALML5, KRT19, ACSL3
    11:       MUCL1, PIP, FABP7, KRT19, TMSB10, NAMPT, FASN, AZGP1, SERHL2, KRT7
    12:       MUCL1, PTMA, S100A9, FASN, LTF, FABP7, RPL7A, RPS27, AZGP1, PABPC1
    13:       MUCL1, H4C14, H3C15, H3-7, H2AC18, H2BC4, H4C11, PTMA, AZGP1, H3C2
    14:     COL1A1, COL3A1, COL1A2, FN1, SPARC, AEBP1, LUM, POSTN, COL12A1, FBN1
    15:      FN1, MT2A, TIMP3, MXRA7, COL6A3, DUSP1, COL1A1, VEGFA, AEBP1, TGFBI
    16: SPARC, COL3A1, COL1A1, COL1A2, COL4A1, COL18A1, VIM, IGFBP7, COL4A2, FN1
    17:      SPARC, PLVAP, COL4A1, IGFBP7, VIM, A2M, COL4A2, HSPG2, AQP1, TMSB4X
    18:                                           RPS26, DUX4, FABP4, CD36, CST3
    19:      TMSB4X, COL1A1, HLA-B, COL3A1, B2M, SPARC, VIM, COL1A2, CD74, TRBC1
    20:     MUCL1, AZGP1, PTMA, PABPC1, TMSB10, RPS27, RPL41, RPL37A, PIP, RPL19
    21:   H4C14, H3C2, H4C12, H4C11, H2BC4, H3C10, H3C15, H2AC18, H2AC11, H2AC16
    22:       CD74, TMSB4X, HLA-B, HLA-DRB1, B2M, HLA-DRA, APOE, LYZ, VIM, HLA-C
    23: CD74, TMSB4X, COL1A1, HLA-B, COL3A1, HLA-DRA, B2M, HLA-DRB1, COL1A2, VIM
    24:         IGHA1, IGKC, IGHG1, JCHAIN, IGLL5, DERL3, HLA-B, MZB1, CYBA, B2M
    25:  HLA-DRB1, CD74, HLA-DRA, APOE, LYZ, CTSB, RNASE1, HLA-DPA1, C1QC, HLA-B
    26:   APOE, HLA-DRB1, LYZ, HLA-DRA, CD74, CTSD, APOC1, CTSB, GPNMB, HLA-DQB1
    27:        CD74, HLA-DRB1, PTGDS, HLA-DRA, IRF8, B2M, APOE, LYZ, HLA-B, CYBA
    28:         TPSB2, CPA3, MS4A2, B2M, HLA-B, VWA5A, VIM, TPSD1, SLC18A2, SRGN
    29:                                                                     DUX4
    30:                                                                     DUX4
    31:                                                                   CXCL13
                                                                             RNA
                                                                          <char>
                                               protein
                                                <char>
     1:   EpCAM, LAMP1, NF-kB p65, CD127, Beta-catenin
     2:           NF-kB p65, CD127, EpCAM, LAMP1, EGFR
     3:         CD127, EGFR, pan-RAS, NF-kB p65, EpCAM
     4:      EGFR, Beta-catenin, CD127, pan-RAS, EpCAM
     5:       EpCAM, CD127, FABP4, VISTA, Beta-catenin
     6:      VISTA, EpCAM, CD27, Beta-catenin, pan-RAS
     7:           CD127, NF-kB p65, CD27, FABP4, EpCAM
     8:      EGFR, pan-RAS, CD127, Beta-catenin, EpCAM
     9: EpCAM, Beta-catenin, NF-kB p65, pan-RAS, CD127
    10:                CD27, EpCAM, LAMP1, CD127, CD31
    11:         CD127, NF-kB p65, EGFR, pan-RAS, EpCAM
    12:     IDO1, Beta-catenin, NF-kB p65, EpCAM, EGFR
    13:         CD127, EGFR, pan-RAS, NF-kB p65, EpCAM
    14:         Vimentin, Fibronectin, SMA, CD39, CD16
    15:             ICAM1, Vimentin, CD27, CD68, B7-H3
    16:                Vimentin, SMA, CD31, CD34, CD39
    17:                Vimentin, CD31, CD34, CD39, SMA
    18:       Vimentin, FABP4, Fibronectin, CD45, CD20
    19:          CD45, CD3, CD4, Vimentin, Fibronectin
    20:                    CD45, CD3, CD8, EpCAM, EGFR
    21:                 CD45, Vimentin, CD4, CD16, CD3
    22:                 HLA-DR, CCR7, CD45, CD4, ICAM1
    23:              CD20, CD45, CD45RA, Vimentin, CD4
    24:        CD38, CD45, Fibronectin, CD39, Vimentin
    25:                    CD16, CD45, CD4, CD68, CD39
    26:                 CD45, HLA-DR, CD16, CD11c, CD4
    27:             CD45, CD4, CD45RA, CD123, Vimentin
    28:       Vimentin, Fibronectin, CD45, CD16, ICAM1
    29:                 CD15, VISTA, CD27, EpCAM, CD38
    30:     Fibronectin, IL-1b, Vimentin, LAMP1, FABP4
    31:                IL-18, CD27, CD45RA, p53, PD-L2
                                               protein
                                                <char>

**Checking the names.** The names are checked against two or three
literature markers per type, chosen before looking at the clusters. Dot
size is the share of a type’s cells detecting the gene; color is the
gene’s mean normalized expression in the type, with the color scale
capped.

``` r

canonical_types <- list(
    tumor         = c("EPCAM", "KRT19", "FOXA1"), HER2          = c("ERBB2", "GRB7"),
    hypoxia       = c("CA9", "NDRG1", "VEGFA"),   interferon    = c("STAT1", "CXCL10", "GBP1"),
    proliferating = c("MKI67", "TOP2A", "CENPF"), fibroblast    = c("COL1A1", "LUM", "PDGFRA"),
    pericyte_SMC  = c("ACTA2", "MYH11", "RGS5"),  endothelial   = c("PECAM1", "VWF", "PLVAP"),
    adipocyte     = c("FABP4", "CD36", "ADIPOQ"), T_cell        = c("CD3E", "CD2", "TRAC"),
    CD8_T         = c("CD8A", "GZMK", "CCL5"),    DC            = c("CCR7", "LAMP3", "CD1C"),
    B_cell        = c("MS4A1", "CD79A", "CD19"),  plasma        = c("JCHAIN", "MZB1", "IGKC"),
    macrophage    = c("CD68", "CD163", "C1QC"),   pDC           = c("IRF8", "PLD4", "LILRA4"),
    mast          = c("CPA3", "TPSB2", "KIT"),    Treg          = c("FOXP3", "CTLA4", "TIGIT"),
    NK            = c("GNLY", "KLRD1", "NKG7"),   neutrophil    = c("CSF3R", "CXCL8", "S100A8"))

celltype_genes <- intersect(unlist(canonical_types[c("tumor", "HER2", "hypoxia", "interferon", "proliferating",
                                                     "fibroblast", "pericyte_SMC", "endothelial", "adipocyte",
                                                     "T_cell", "CD8_T", "DC", "B_cell", "plasma", "macrophage",
                                                     "pDC", "mast")], use.names = FALSE),
                            featIDs(g, feat_type = "rna"))

dotPlot(g, feat_type = "rna", feats = rev(celltype_genes), cluster_column = "celltype_block",
        cluster_custom_order = celltype_order, expression_values = "normalized",
        gradient_style = "sequential", gradient_limits = c(0.25, 1.5),
        dot_color_gradient = c("#EDEDED", "#D73027"), dot_scale = 5, axis_text = 8,
        theme_param = list(axis.text.x = element_text(angle = 45, hjust = 1)),
        save_param = list(save_name = "dotplot_celltypes"))
```

![](images/cosmx_breast_multiomic_giottodisk/11_dotplot.png)

The same check on protein, with the panel’s lineage and state targets:
the mean CLR value per cell type, z-scored across types.

``` r

celltype_proteins <- c("EpCAM", "Her2", "IDO1", "PD-L1", "Ki-67", "Fibronectin", "Vimentin", "SMA", "CD31",
                       "CD34", "FABP4", "CD45", "CD3", "CD4", "CD8", "CCR7", "HLA-DR", "CD20", "CD19",
                       "CD138", "CD68", "CD163", "CD11c", "CD123")

plotMetaDataHeatmap(g, feat_type = "protein", expression_values = "normalized",
                    metadata_cols = "celltype_block", selected_feats = celltype_proteins,
                    custom_cluster_order = celltype_order,
                    custom_feat_order = rev(celltype_proteins), show_values = "zscores_rescaled",
                    x_text_size = 9, y_text_size = 8,
                    save_param = list(save_name = "heatmap_protein_celltypes"))
```

![](images/cosmx_breast_multiomic_giottodisk/12_protein-heatmap.png)

``` r

celltype_colors <- c(
    "tumor" = "#BE0032", "tumor (HER2-high)" = "#E68FAC", "tumor (hypoxic)" = "#882D17",
    "tumor (interferon)" = "#B3446C", "tumor (cycling)" = "#F99379",
    "necrotic core (low RNA)" = "#222222", "tissue edge (low RNA)" = "#848482", "CAF" = "#0067A5",
    "activated fibroblast" = "#A1CAF1", "pericyte / vSMC" = "#604E97", "endothelial" = "#875692",
    "adipocyte / immune (mixed)" = "#F3C300", "CD4 and CD8 T" = "#008856", "CD8 T" = "#8DB600",
    "cycling T / myeloid" = "#2B3D26", "mixed immune (CCR7+)" = "#00CED1", "B cell" = "#F38400",
    "plasma" = "#C2B280", "macrophage" = "#654522", "macrophage (APOE+)" = "#E25822",
    "pDC" = "#DCD300", "mast" = "#000080", "unresolved" = "#D9D9D9")

plotUMAP(g, feat_type = "rna", dim_reduction_name = "umap_block",
         cell_color = "celltype_block", cell_color_code = celltype_colors, point_size = 0.8,
         point_border_stroke = 0, point_alpha = 0.7, legend_symbol_size = 3, show_center_label = FALSE,
         title = "block-weighted PCs: cell types",
         save_param = list(save_name = "umap_block_celltypes"))
```

![](images/cosmx_breast_multiomic_giottodisk/13_celltype-umap.png)

The spatial map (below) colors the cells by broad lineage:
`epithelial (tumor)`, `low_RNA (tumor core)`, `low_RNA (tissue edge)`,
`fibroblast`, `pericyte_SMC`, `endothelial`,
`adipocyte / immune (mixed)`, `NK_T` (T and NK cells), `B_plasma` (B and
plasma cells), `myeloid` (macrophages and dendritic cells, including
pDCs), `mast` and `unresolved`. The two boxed FOVs are drawn up close
below.

``` r

type_colors <- c(
    "epithelial (tumor)" = "#E41A1C", "low_RNA (tumor core)" = "#8C510A",
    "low_RNA (tissue edge)" = "#737373", fibroblast = "#377EB8", pericyte_SMC = "#00CED1",
    endothelial = "#984EA3", "adipocyte / immune (mixed)" = "#FFD92F", NK_T = "#4DAF4A",
    B_plasma = "#F781BF", myeloid = "#FF7F00", mast = "#000080", unresolved = "#D9D9D9")

fov_boxes <- merge(pDataDT(g, feat_type = "rna")[fov %in% c(83, 132), .(cell_ID, fov)],
                   getSpatialLocations(g, output = "data.table"), by = "cell_ID")[
    , .(xmin = min(sdimx), xmax = max(sdimx), ymin = min(sdimy), ymax = max(sdimy)), by = fov]

spatPlot2D(g, feat_type = "rna", cell_color = "celltype_block_broad", cell_color_code = type_colors,
           point_size = 0.6, point_border_stroke = 0, legend_symbol_size = 3, title = "cell types",
           show_plot = FALSE, return_plot = TRUE, save_param = list(save_name = "spatial_celltypes")) +
    ggplot2::annotate("rect", xmin = fov_boxes$xmin, xmax = fov_boxes$xmax, ymin = fov_boxes$ymin,
                      ymax = fov_boxes$ymax, fill = NA, color = "black", linewidth = 0.6) +
    ggplot2::annotate("text", x = fov_boxes$xmin, y = fov_boxes$ymax, label = paste("FOV", fov_boxes$fov),
                      hjust = 0, vjust = -0.4, size = 3.5)
```

![](images/cosmx_breast_multiomic_giottodisk/14_celltype-spatial.png)

### 11.1 Two fields of view up close

The two FOVs boxed on the map, drawn on Bruker’s composite stain image
(left) and with each cell filled by its broad label (right). In FOV 83,
tumor nests surround cores of `low_RNA (tumor core)` cells, where the
stain shows few nuclei: the dying centers of the nests. FOV 132 is a
tumor nest with T/NK cells, myeloid cells and fibroblasts packed around
it.

``` r

reader <- importCosMx(cosmx_dir = RNA_DIR, slide = 1, version = "v6", micron = TRUE)

for (f in c(83, 132)) {
    reader$fovs <- f
    gf <- addGiottoLargeImage(g, largeImages = reader$load_images(verbose = FALSE), verbose = FALSE)
    img <- list_images(gf)$name
    e <- ext(getGiottoImage(gf, name = img))
    p_img <- spatInSituPlotPoints(gf, feat_type = "rna", show_image = TRUE, image_name = img, polygon_feat_type = "cell",
                                  xlim = c(e$xmin, e$xmax), ylim = c(e$ymin, e$ymax),
                                  polygon_alpha = 0, polygon_line_size = 0, background_color = "white",
                                  show_plot = FALSE, return_plot = TRUE, save_plot = FALSE)
    p_type <- spatInSituPlotPoints(gf, feat_type = "rna", show_image = TRUE, image_name = img, polygon_feat_type = "cell",
                                   xlim = c(e$xmin, e$xmax), ylim = c(e$ymin, e$ymax),
                                   polygon_fill = "celltype_block_broad", polygon_fill_as_factor = TRUE,
                                   polygon_fill_code = type_colors, polygon_alpha = 0.65,
                                   polygon_color = "white", polygon_line_size = 0.05, legend_text = 9,
                                   background_color = "white", show_plot = FALSE, return_plot = TRUE,
                                   save_plot = FALSE)
    print(cowplot::plot_grid(p_img, p_type, nrow = 1, rel_widths = c(1, 1.35),
                             labels = c(sprintf("FOV %d", f), "")))
}

rm(gf)
```

![](images/cosmx_breast_multiomic_giottodisk/15_fov-closeups.png)![](images/cosmx_breast_multiomic_giottodisk/16_fov-closeups.png)

``` r

g <- saveGiotto(g, name = "annotated", overwrite = TRUE, verbose = FALSE)
```

## 12 Immune cells

The immune cells (`NK_T`, `B_plasma`, `myeloid` and `mast` labels) are
taken as a subset and analyzed on their own with block-weighted PCs:
variable genes, RNA and protein PCA, block PCs, Leiden, and immune types
named by hand from the markers. Immune types that the whole-slide
clusters merge (NK cells, CD8 T cell states, macrophage subtypes)
separate here.

``` r

immune_broad <- c("NK_T", "B_plasma", "myeloid", "mast")

immune_cells <- pDataDT(g, feat_type = "rna")[celltype_block_broad %in% immune_broad, cell_ID]

gi <- subsetGiotto(g, feat_type = "rna", cell_ids = immune_cells)

length(immune_cells)
```

    [1] 43809

``` r

gi <- calculateHVF(gi, feat_type = "rna", method = "var_p_resid", n_top_feats = 2000,
                   show_plot = FALSE, save_plot = FALSE, return_plot = FALSE, verbose = FALSE)

gi <- runPCA(gi, feat_type = "rna", feats_to_use = "hvf", scale_unit = TRUE, center = TRUE,
             ncp = 30, method = "auto", set_seed = TRUE, seed_number = SEED, verbose = FALSE)

gi <- runPCA(gi, feat_type = "protein", expression_values = "normalized", feats_to_use = NULL,
             scale_unit = TRUE, ncp = 30, method = "auto", set_seed = TRUE,
             seed_number = SEED, verbose = FALSE)

gi <- runBlockPCA(gi, feat_types = c("rna", "protein"), reduction_names = c("pca", "protein.pca"),
                  dimensions_to_use = list(1:30, 1:30), name = "block_immune",
                  integrated_k = 30, integrated_network_name = "immune",
                  integrated_snn = "giotto", engine = "hnsw", n_threads = 4L)

gi <- runIntegratedUMAP(gi, graph = "knn", network_name = "immune", k = 30, min_dist = 0.05,
                        spread = 1, name = "umap_immune", seed = SEED, n_threads = 4)

gi <- doLeidenCluster(gi, feat_type = "rna", nn_network_to_use = "sNN", network_name = "immune",
                      resolution = 1, n_iterations = 20, set_seed = TRUE, seed_number = SEED,
                      name = "immune_cluster")

gi <- addCellMetadata(gi, feat_type = "protein",
                      new_metadata = pDataDT(gi, feat_type = "rna")[, .(cell_ID, immune_cluster)],
                      by_column = TRUE, column_cell_ID = "cell_ID")
```

The markers of the immune clusters, against the other immune cells, as
for the whole slide:

``` r

scran_immune_rna <- findScranMarkers_one_vs_all(gi, feat_type = "rna", cluster_column = "immune_cluster",
                                                expression_values = "normalized", verbose = FALSE)
immune_rna <- scran_immune_rna[, .(feats, cluster = as.character(cluster), logFC, p_value = p.value, FDR,
                                   ranking)]
immune_rna <- immune_rna[logFC >= 0.25 & FDR <= 0.05][order(cluster, ranking)]

scran_immune_protein <- findScranMarkers_one_vs_all(gi, feat_type = "protein", cluster_column = "immune_cluster",
                                                    expression_values = "normalized", verbose = FALSE)
immune_protein <- scran_immune_protein[, .(feats, cluster = as.character(cluster), logFC, p_value = p.value,
                                           FDR, ranking)]
immune_protein <- immune_protein[logFC > 0 & FDR <= 0.05][order(cluster, ranking)]

immune_sizes <- pDataDT(gi, feat_type = "rna")[, .(cells = .N), by = .(cluster = as.character(immune_cluster))]

cat(sprintf("%s marker genes across %d of %d immune clusters; %s marker proteins across %d clusters\n",
            format(nrow(immune_rna), big.mark = ","), uniqueN(immune_rna$cluster), nrow(immune_sizes),
            format(nrow(immune_protein), big.mark = ","), uniqueN(immune_protein$cluster)))
```

    649 marker genes across 19 of 20 immune clusters; 200 marker proteins across 20 clusters

The immune clusters are named mainly from their proteins, since CD4, CD8
and PD-1 RNA is detected in few cells; clusters of the same type share a
name (20 clusters, 15 types). Tregs form no cluster of their own: the
CD4 T cluster that holds the Treg genes (FOXP3, IL2RA, CTLA4) is
`CD4 T / Treg`. Names with `(mixed)` hold two cell types, such as CD8 T
cells among macrophages, with macrophage proteins and RNA (CD11c,
HLA-DR, APOE); `not immune (tumor)` holds tumor cells the whole-slide
labels counted as immune. The CXCL13+ CD8 T cells lie in tumor nests and
carry tumor RNA (MUCL1, AZGP1). The macrophage types differ by SPP1, by
FOLR2 and CD14, and by HLA-DR.

``` r

immune_types <- list(
    "CD4 T / Treg" = c(1, 4), "CD8 T / macrophage (mixed)" = 7, "CD8 T (CXCL13+)" = c(2, 9),
    "cycling T" = 6, "NK / γδ T" = 17, "CCR7+ T / mregDC (mixed)" = 11, "T cell / endothelial (mixed)" = 10, "pDC" = 12, "B cell" = 5,
    "plasma" = 13, "macrophage (SPP1+)" = 3, "macrophage (FOLR2+ CD14+)" = c(8, 18),
    "macrophage (HLA-DR high)" = c(14, 15, 20), "mast" = 16, "not immune (tumor)" = 19)

labels_immune <- as.data.table(stack(immune_types))[, .(cluster = values, label = as.character(ind))]

for (ft in c("rna", "protein")) {
    gi <- annotateGiotto(gi, feat_type = ft, cluster_column = "immune_cluster",
                         annotation_vector = setNames(labels_immune$label, labels_immune$cluster),
                         name = "immune_type")
}

immune_order <- names(immune_types)
```

Markers of each immune cluster, in the order of the immune types below

``` r

immune_top <- Reduce(function(x, y) merge(x, y, by = "cluster", all.x = TRUE), list(
    immune_sizes,
    labels_immune[, .(cluster = as.character(cluster), label)],
    immune_rna[order(ranking), .(RNA = paste(head(feats, 10), collapse = ", ")), by = "cluster"],
    immune_protein[order(ranking), .(protein = paste(head(feats, 5), collapse = ", ")), by = "cluster"]))

immune_top[order(match(label, immune_order), as.integer(cluster))]
```

        cluster cells                        label
         <char> <int>                       <char>
     1:       1  3924                 CD4 T / Treg
     2:       4  5402                 CD4 T / Treg
     3:       7  2439   CD8 T / macrophage (mixed)
     4:       2  3512              CD8 T (CXCL13+)
     5:       9  1520              CD8 T (CXCL13+)
     6:       6  1356                    cycling T
     7:      17   406                    NK / γδ T
     8:      11  2509     CCR7+ T / mregDC (mixed)
     9:      10   607 T cell / endothelial (mixed)
    10:      12   244                          pDC
    11:       5  3594                       B cell
    12:      13  3459                       plasma
    13:       3  2673           macrophage (SPP1+)
    14:       8  4047    macrophage (FOLR2+ CD14+)
    15:      18  2823    macrophage (FOLR2+ CD14+)
    16:      14   845     macrophage (HLA-DR high)
    17:      15  3145     macrophage (HLA-DR high)
    18:      20   713     macrophage (HLA-DR high)
    19:      16   460                         mast
    20:      19   131           not immune (tumor)
        cluster cells                        label
         <char> <int>                       <char>
                                                                              RNA
                                                                           <char>
     1:                                                                      <NA>
     2:        COL1A1, COL3A1, COL1A2, SPARC, FN1, LUM, AEBP1, POSTN, MYH9, TRBC1
     3:         APOE, LYZ, CTSD, APOC1, HLA-DRA, HLA-DRB1, GPNMB, CD74, B2M, CTSB
     4:       MUCL1, AZGP1, PIP, PTMA, PABPC1, TMSB10, RPL37A, KRT19, APOD, RPL7A
     5:     MUCL1, PTMA, TMSB10, RPS27, RPL19, PABPC1, RPL41, S100A9, RPS7, RPLP2
     6:      H4C14, H3C2, H4C12, H4C11, H2BC4, H3C15, H3C10, H2AC18, H1-2, H2AC11
     7:        GNLY, KLRC2, CCL5, NKG7, RPS27, TRDC, IL2RB, RPS11, ZNF683, COL1A1
     8:    TMSB4X, RPS27, MARCKSL1, RPL28, BTG1, PFN1, TMSB10, BIRC3, LSP1, FSCN1
     9:  SPARC, COL4A1, IGFBP7, VIM, PLVAP, COL4A2, TMSB4X, PTMA, COL1A1, SPARCL1
    10:       PTGDS, IRF8, PLAC8, MPEG1, CCDC50, CD74, LYZ, RPS3A, GZMB, HLA-DRB1
    11:     COL1A1, COL3A1, COL1A2, RPS27, RPLP2, SPARC, POSTN, LUM, RPL19, MS4A1
    12:        IGHA1, IGKC, IGHG1, JCHAIN, DERL3, IGLL5, XBP1, SSR4, MZB1, TXNDC5
    13:       APOE, LYZ, CTSD, CTSB, IFI30, HLA-DRB1, APOC1, HLA-DRA, CD74, GPNMB
    14:   HLA-DRB1, CD74, HLA-DRA, RNASE1, C1QC, CTSB, C1QA, C1QB, HLA-DPA1, SAT1
    15:                                                          HLA-DRB1, RNASE1
    16: APOE, HLA-DRB1, LYZ, HLA-DRA, CD74, APOC1, CTSD, HLA-DQB1, HLA-DPA1, C1QC
    17:       APOE, LYZ, CTSD, HLA-DRA, HLA-DRB1, APOC1, CD74, GPNMB, CTSB, IFI30
    18:        APOE, CTSD, HLA-DRB1, HLA-DRA, LYZ, GPNMB, CTSB, IFI30, C1QC, CD74
    19:          TPSB2, CPA3, MS4A2, VWA5A, CLU, TPSD1, SLC18A2, GATA2, KIT, DUX4
    20:                            DUX4, TAF11L5, TAF11L3, FAM90A7, USP17L21, CLC
                                                                              RNA
                                                                           <char>
                                           protein
                                            <char>
     1:      Fibronectin, CD3, SMA, Vimentin, ICOS
     2:                CD3, CD4, CD45, STING, ICOS
     3:              CD3, CD8, CD45, CD11c, HLA-DR
     4:  EpCAM, EGFR, CD127, pan-RAS, Beta-catenin
     5:                ICAM1, CD3, CD45, CD8, IDO1
     6:           Vimentin, SMA, Ki-67, CD34, ICOS
     7:             CD56, CD45RA, CD16, CD45, GZMA
     8:              CCR7, CD3, CD4, ICAM1, HLA-DR
     9:           CD31, Vimentin, CD34, SMA, B7-H3
    10:             CD45RA, CD123, CD45, GZMB, CD4
    11:         CD20, CD45RA, CD19, Vimentin, CD40
    12:       CD38, CD31, CD27, CD138, Fibronectin
    13:            ICAM1, CD68, CD127, LAMP1, CD16
    14:               CD16, CD68, CD14, CD163, SMA
    15:        Fibronectin, CD14, CD16, CD163, SMA
    16:           HLA-DR, CD11c, ICAM1, CD40, CD68
    17:           CD11c, HLA-DR, CD68, Tim-3, CD16
    18:      Vimentin, FABP4, CD138, HLA-DR, CD127
    19: LAMP1, Fibronectin, Vimentin, B7-H3, FABP4
    20:            EpCAM, CD15, VISTA, LAMP1, GZMA
                                           protein
                                            <char>

**Checking the immune names**, as for the whole slide: genes chosen in
advance for each immune type (dot plot as above, capped at 0.1 and 1
because the T cell markers are weaker), then immune proteins (mean CLR,
z-scored across types), both in the order of the types.

``` r

immune_genes <- intersect(c(canonical_types$T_cell, canonical_types$Treg, canonical_types$CD8_T,
                            "PDCD1", "CXCL13", "LAG3", canonical_types$proliferating, canonical_types$NK,
                            canonical_types$DC, canonical_types$pDC, canonical_types$B_cell,
                            canonical_types$plasma, canonical_types$macrophage, "SPP1", "FOLR2", "CD14",
                            "HLA-DRA", canonical_types$mast),
                          featIDs(gi, feat_type = "rna"))

dotPlot(gi, feat_type = "rna", feats = rev(immune_genes), cluster_column = "immune_type",
        cluster_custom_order = immune_order,
        expression_values = "normalized", gradient_style = "sequential",
        gradient_limits = c(0.1, 1), dot_color_gradient = c("#EDEDED", "#D73027"),
        dot_scale = 5, axis_text = 8,
        theme_param = list(axis.text.x = element_text(angle = 45, hjust = 1)),
        save_param = list(save_name = "dotplot_immune_types"))
```

![](images/cosmx_breast_multiomic_giottodisk/17_immune-dotplot.png)

``` r

immune_proteins <- c("CD3", "CD4", "FOXP3", "ICOS", "CD8", "PD-1", "LAG3", "Tim-3", "GZMB", "Ki-67", "CD56",
                     "CCR7", "HLA-DR", "CD123", "CD20", "CD19", "CD38", "CD138", "CD68", "CD163", "CD11c",
                     "CD14", "CD16", "CD11b")

plotMetaDataHeatmap(gi, feat_type = "protein", expression_values = "normalized",
                    metadata_cols = "immune_type", selected_feats = immune_proteins,
                    custom_cluster_order = immune_order, custom_feat_order = rev(immune_proteins),
                    show_values = "zscores_rescaled", x_text_size = 9, y_text_size = 8,
                    save_param = list(save_name = "heatmap_protein_immune_types"))
```

![](images/cosmx_breast_multiomic_giottodisk/18_immune-protein-heatmap.png)

Each immune type has a fixed color; the cells that are not immune are
gray.

``` r

immune_colors <- c(
    "CD4 T / Treg" = "#66C2A5", "CD8 T / macrophage (mixed)" = "#006D2C", "CD8 T (CXCL13+)" = "#41AB5D",
    "cycling T" = "#1B9E77", "NK / γδ T" = "#6A3D9A", "CCR7+ T / mregDC (mixed)" = "#08306B",
    "T cell / endothelial (mixed)" = "#A6D854", "pDC" = "#17BECF", "B cell" = "#FB8072",
    "plasma" = "#FDB462", "macrophage (SPP1+)" = "#E31A1C", "macrophage (FOLR2+ CD14+)" = "#D95F02",
    "macrophage (HLA-DR high)" = "#BF812D", "mast" = "#E7298A", "not immune (tumor)" = "#969696")

plotUMAP(gi, feat_type = "rna", dim_reduction_name = "umap_immune",
         cell_color = "immune_type", cell_color_code = immune_colors, point_size = 0.8,
         point_border_stroke = 0, point_alpha = 0.7, title = "immune types",
         save_param = list(save_name = "umap_immune_types"))

spatPlot2D(gi, feat_type = "rna", cell_color = "immune_type", cell_color_code = immune_colors,
           point_size = 0.6, point_border_stroke = 0, legend_symbol_size = 3,
           title = "immune types in the tissue",
           save_param = list(save_name = "spatial_immune_types"))
```

![](images/cosmx_breast_multiomic_giottodisk/19_immune-plots.png)![](images/cosmx_breast_multiomic_giottodisk/20_immune-plots.png)

``` r

saveGiotto(gi, name = "immune", overwrite = TRUE, verbose = FALSE)

immune_celltypes <- pDataDT(gi, feat_type = "rna")[, .(cell_ID, immune_type)]
rm(gi)

invisible(gc())
```

## 13 Spatial domains (HMRF)

Cell types say what each cell is; spatial domains say what kind of
tissue it sits in. A domain is a region whose cells look alike and are
surrounded by similar cells, so one domain can hold several cell types:
a tumor nest domain holds the tumor cells and the immune cells inside
the nest, a stroma domain the fibroblasts, vessels and immune cells
around them. Domains divide the slide into a few tissue compartments
that can be named, compared, and used as units in later analyses.

[`findSpatialDomains()`](https://giottosuite.com/dev/reference/findSpatialDomains.md)
finds them here with a hidden Markov random field (HMRF, [Zhu et
al. 2018](https://doi.org/10.1038/nbt.4260)): a Gaussian mixture of `k`
domains over the cells’ values, with a prior, of strength `beta`, that
cells touching in the Delaunay network share a domain.

HMRF runs on the joint block PCs, so RNA and protein both shape the
domains. Each PC is scaled first (`zscore = "feature"`), so the first
PCs do not dominate. Twelve domains (`k`) describe the cells’
neighborhoods nearly as well as eighteen and are easier to name; a
weaker prior (`beta` 2 or 5) gave patchier domains, closer to the cell
types.

``` r

g <- createSpatialNetwork(g, feat_type = "rna", method = "Delaunay", verbose = FALSE)

g <- findSpatialDomains(g, method = "hmrf", feat_type = "rna", dim_reduction_to_use = "blockpca",
                        dim_reduction_name = "block", k = 12, beta = 10, zscore = "feature",
                        name = "domain")

cm <- pDataDT(g, feat_type = "rna")

cat(sprintf("%d domains\n", uniqueN(cm$domain)))
```

    12 domains

### 13.1 Naming the domains

Each domain is named from what it is made of (the composition below) and
its RNA and protein markers against all other cells. The tumor nests
split by the programs of their tumor cells: MUCL1 and AZGP1 in one, APOD
and the lipogenic FASN in the other. The necrotic tumor cores and the
cells at the tissue edge have little RNA. The stroma splits by its main
cells: fibroblasts, APOE+ macrophages, T cells, B cells (CD20; a
lymphoid aggregate), endothelial cells and pericytes, and a mixed immune
stroma of T cells, macrophages and plasma cells.

``` r

domain_rna <- findScranMarkers_one_vs_all(g, feat_type = "rna", cluster_column = "domain",
                                          expression_values = "normalized", verbose = FALSE)

g <- addCellMetadata(g, feat_type = "protein",
                     new_metadata = pDataDT(g, feat_type = "rna")[, .(cell_ID, domain)],
                     by_column = TRUE, column_cell_ID = "cell_ID")

domain_protein <- findScranMarkers_one_vs_all(g, feat_type = "protein", cluster_column = "domain",
                                              expression_values = "normalized", verbose = FALSE)

merge(domain_rna[logFC > 0][order(cluster, ranking), .(RNA = paste(head(feats, 6), collapse = ", ")),
                            by = .(domain = as.character(cluster))],
      domain_protein[logFC > 0][order(cluster, ranking), .(protein = paste(head(feats, 4), collapse = ", ")),
                                by = .(domain = as.character(cluster))],
      by = "domain")[order(as.integer(domain))]
```

        domain                                                 RNA
        <char>                                              <char>
     1:      1             HLA-B, CD74, TMSB4X, B2M, HLA-DRB1, LYZ
     2:      2 DUX4, TAF11L3, FAM90A7, USP17L21, FAM90A10, TAF11L5
     3:      3     DUX4, TAF11L3, TAF11L5, FAM90A7, SPP1, FAM90A10
     4:      4              MUCL1, AZGP1, PIP, PABPC1, PTMA, KRT19
     5:      5           COL1A1, IGHA1, IGKC, COL3A1, COL1A2, CD74
     6:      6           COL1A1, COL3A1, COL1A2, SPARC, FN1, AEBP1
     7:      7            CD74, HLA-B, B2M, COL1A1, TMSB4X, COL3A1
     8:      8           SPARC, COL4A1, IGFBP7, VIM, PLVAP, COL4A2
     9:      9          SPARC, COL3A1, COL1A1, COL4A1, VIM, IGFBP7
    10:     10         APOE, FABP4, HLA-DRB1, HLA-DRA, RPS26, CST3
    11:     11            APOE, LYZ, CD74, HLA-DRB1, HLA-DRA, CTSD
    12:     12             APOD, MUCL1, AZGP1, FASN, SERHL2, KRT19
                                      protein
                                       <char>
     1:                 CD45, ICAM1, CD3, CD4
     2:   Fibronectin, IL-1b, Vimentin, LAMP1
     3:              CD15, CD27, VISTA, EpCAM
     4:           EGFR, CD127, pan-RAS, EpCAM
     5:     CD45, Fibronectin, CD16, Vimentin
     6:      Vimentin, Fibronectin, SMA, CD39
     7:             CD20, CD45, Vimentin, CD4
     8:            Vimentin, CD31, CD34, CD39
     9:             Vimentin, SMA, CD31, CD34
    10:    Vimentin, FABP4, Fibronectin, CD45
    11:             CD45, HLA-DR, CD16, CD11c
    12: EpCAM, CD127, NF-kB p65, Beta-catenin

``` r

domain_types <- list(
    "T cell-rich stroma" = 1, "tissue edge (low RNA)" = 2, "necrotic tumor core" = 3,
    "tumor nest (MUCL1+ AZGP1+)" = 4, "immune-rich stroma" = 5, "fibrotic stroma" = 6,
    "lymphoid aggregate (B cell-rich)" = 7, "vessels (endothelial)" = 8, "perivascular" = 9, "adipose" = 10,
    "macrophage-rich stroma" = 11, "tumor nest (APOD+ FASN+)" = 12)

domain_labels <- stack(domain_types)

for (ft in c("rna", "protein")) {
    g <- annotateGiotto(g, feat_type = ft, cluster_column = "domain",
                        annotation_vector = setNames(as.character(domain_labels$ind), domain_labels$values),
                        name = "domain_label")
}

domain_colors <- c(
    "necrotic tumor core" = "#7F1D1D", "tumor nest (MUCL1+ AZGP1+)" = "#F38400",
    "tumor nest (APOD+ FASN+)" = "#FFC20A", "tissue edge (low RNA)" = "#848482",
    "fibrotic stroma" = "#008856", "macrophage-rich stroma" = "#654522",
    "immune-rich stroma" = "#604E97", "T cell-rich stroma" = "#B3446C",
    "lymphoid aggregate (B cell-rich)" = "#1A1A1A", "vessels (endothelial)" = "#A1CAF1",
    "perivascular" = "#0067A5", "adipose" = "#8DB600")

pDataDT(g, feat_type = "rna")[, .(cells = .N, domains = paste(sort(as.integer(unique(domain))), collapse = ", ")),
                              by = domain_label][order(-cells)]
```

                            domain_label cells domains
                                  <char> <int>  <char>
     1:       tumor nest (MUCL1+ AZGP1+) 37918       4
     2:         tumor nest (APOD+ FASN+) 29736      12
     3:               immune-rich stroma 18885       5
     4:              necrotic tumor core 11121       3
     5:           macrophage-rich stroma 10000      11
     6:                  fibrotic stroma  8373       6
     7: lymphoid aggregate (B cell-rich)  7546       7
     8:                     perivascular  7177       9
     9:                          adipose  4851      10
    10:            vessels (endothelial)  4508       8
    11:               T cell-rich stroma  3371       1
    12:            tissue edge (low RNA)  2207       2

**The named domains in the tissue.** The boxed window (1.2 mm) at the
left edge is then drawn with the cell polygons: the lymphoid aggregate
forms a ring inside the adipose tissue, between the tissue edge and the
APOD+ FASN+ tumor nests with their necrotic cores; vessels and
perivascular cells run along the nests at the top.

``` r

ZOOM_DOMAINS <- list(x = c(1140, 2340), y = c(11819, 13019))

domain_map <- spatPlot2D(g, feat_type = "rna", cell_color = "domain_label", cell_color_code = domain_colors,
                         point_size = 0.5, point_border_stroke = 0, coord_fix_ratio = 1,
                         background_color = "white", legend_symbol_size = 3,
                         title = "HMRF domains (joint RNA + protein)", show_plot = FALSE,
                         return_plot = TRUE, save_param = list(save_name = "hmrf_domains"))

domain_map + ggplot2::annotate("rect", xmin = ZOOM_DOMAINS$x[1], xmax = ZOOM_DOMAINS$x[2],
                               ymin = ZOOM_DOMAINS$y[1], ymax = ZOOM_DOMAINS$y[2],
                               fill = NA, color = "black", linewidth = 0.6)
```

![](images/cosmx_breast_multiomic_giottodisk/21_domain-map.png)

``` r

spatInSituPlotPoints(g, feat_type = "rna", xlim = ZOOM_DOMAINS$x, ylim = ZOOM_DOMAINS$y, polygon_feat_type = "cell",
                     show_polygon = TRUE, polygon_fill = "domain_label", polygon_fill_as_factor = TRUE,
                     polygon_fill_code = domain_colors, polygon_color = "white", polygon_line_size = 0.05,
                     polygon_alpha = 1, legend_text = 9, background_color = "white",
                     save_param = list(save_name = "hmrf_domains_zoom"))
```

![](images/cosmx_breast_multiomic_giottodisk/22_domain-zoom.png)

What each domain is made of, by broad cell type. Domains are ordered by
the similarity of their composition, with that clustering drawn
alongside.

``` r

composition_plot <- GiottoVisuals::plotLabelComposition(
    g, feat_type = "rna", groups = "domain_label", labels = "celltype_block_broad",
    label_color_code = type_colors, show_dendrogram = TRUE, value_text_size = 3.6, show_plot = FALSE,
    return_plot = TRUE, save_param = list(save_name = "hmrf_composition"))

composition_plot + ggplot2::theme(axis.text = ggplot2::element_text(size = 13),
                                  axis.title = ggplot2::element_text(size = 14),
                                  legend.text = ggplot2::element_text(size = 13),
                                  legend.title = ggplot2::element_text(size = 14))
```

![](images/cosmx_breast_multiomic_giottodisk/23_hmrf-composition.png)

## 14 Cell contacts

The domains say which cells share a kind of tissue. This section looks
at the cells that touch: which cell types are in contact more or less
often than chance, and which genes change in a cell where another cell
type is near.

### 14.1 Which cell types touch

[`cellProximityMotifs()`](https://giottosuite.com/dev/reference/cellProximityMotifs.md)
counts the contacts between each pair of broad cell types (`size = 2`)
in the Delaunay network built for the domains, and compares each count
with a null in which the labels are shuffled over the cells
(`n_perm = 1000`). The counts stream from the network stored in the
vault (`smotif`, with its Rust engine `smotifrs`).

``` r

contacts <- cellProximityMotifs(g, feat_type = "rna", cluster_column = "celltype_block_broad",
                                spatial_network_name = "Delaunay_network", size = 2,
                                n_perm = 1000, seed_number = SEED)
```

``` r

plotMotifEnrichment(g, contacts, save_param = list(save_name = "contact_pairs"))
```

![](images/cosmx_breast_multiomic_giottodisk/24_contact-pairs-plot.png)

Cells mostly touch their own type (top right). Among pairs of different
types, vessels are the clearest: endothelial cells touch pericytes and
smooth muscle cells 7.5 times as often as chance. In the stroma,
fibroblasts touch myeloid cells (2.0 times) and T/NK cells (1.7 times),
and T/NK cells touch myeloid cells (1.5 times). Tumor cells touch every
other type less often than chance, T/NK cells 0.41 times and myeloid
cells 0.18 times as often.

The first table below lists the six pairs of different types that touch
more often than chance, the second the six that touch least often, all
of them with tumor cells. All twelve share the same `p_adj` (0.0023)
because none of the 1,000 shuffles came as far from chance, so `z`
orders them.

``` r

mixed_pairs <- contacts[sapply(color_tuple, uniqueN) == 2]

head(mixed_pairs[order(-z), .(motif_id, observed, expected, fold, z, p_adj)], 6)

head(mixed_pairs[order(z), .(motif_id, observed, expected, fold, z, p_adj)], 6)
```

                                  motif_id observed  expected     fold         z
                                    <char>    <num>     <num>    <num>     <num>
    1: size2_edge_endothelial-pericyte_SMC     6859   909.301 7.543157 207.11989
    2:       size2_edge_fibroblast-myeloid    14126  7187.820 1.965269  85.39403
    3:          size2_edge_fibroblast-NK_T    14433  8304.404 1.737993  72.52183
    4:             size2_edge_myeloid-NK_T    17768 11724.625 1.515443  61.96682
    5:            size2_edge_B_plasma-NK_T     9597  6114.322 1.569593  46.19377
    6:         size2_edge_B_plasma-myeloid     7957  5294.113 1.502990  38.09618
             p_adj
             <num>
    1: 0.002291826
    2: 0.002291826
    3: 0.002291826
    4: 0.002291826
    5: 0.002291826
    6: 0.002291826
                                                       motif_id observed expected
                                                         <char>    <num>    <num>
    1:                    size2_edge_epithelial (tumor)-myeloid     7440 41809.42
    2:                   size2_edge_B_plasma-epithelial (tumor)     1861 21819.06
    3:                 size2_edge_epithelial (tumor)-fibroblast     6234 29609.97
    4:                       size2_edge_epithelial (tumor)-NK_T    20027 48298.38
    5: size2_edge_adipocyte / immune (mixed)-epithelial (tumor)      239 12747.78
    6:                size2_edge_endothelial-epithelial (tumor)     1730 12891.77
             fold         z       p_adj
            <num>     <num>       <num>
    1: 0.17795033 -206.9293 0.002291826
    2: 0.08529239 -167.1435 0.002291826
    3: 0.21053722 -165.6487 0.002291826
    4: 0.41465162 -158.7432 0.002291826
    5: 0.01874836 -138.0567 0.002291826
    6: 0.13419411 -121.7199 0.002291826

The contacts between tumor and T/NK cells that do occur lie along the
borders of the tumor nests, densest at the lower left of the section.

``` r

spatMotifPlot(g, feat_type = "rna", motif_id = "size2_edge_epithelial (tumor)-NK_T", cluster_column = "celltype_block_broad",
              spatial_network_name = "Delaunay_network", size = 2,
              max_per_class = 1e6, density_threshold = 1e6, point_size = 0.3,
              save_param = list(save_name = "contact_tumor_nkt"))
```

![](images/cosmx_breast_multiomic_giottodisk/25_contact-map.png)

The immune types from the subclustering show which T/NK cells make these
contacts. Of the 7,199 T/NK cells that touch a tumor cell, 60.0% are
CXCL13+ CD8 T cells, against 3.8% of the other 11,495; `CD4 T / Treg`
cells are 25.5% against 58.3% (the table gives the percent of each
group).

``` r

tumor_cells <- pDataDT(g, feat_type = "rna")[celltype_block_broad == "epithelial (tumor)", cell_ID]
delaunay <- getSpatialNetwork(g, name = "Delaunay_network", output = "networkDT")
touching_tumor <- delaunay[from %in% tumor_cells | to %in% tumor_cells, c(from, to)]

nkt <- merge(pDataDT(g, feat_type = "rna")[celltype_block_broad == "NK_T", .(cell_ID)], immune_celltypes, by = "cell_ID")
nkt[, contact := fifelse(cell_ID %in% touching_tumor, "touching tumor", "not touching")]
nkt[, .N, by = contact]

dcast(nkt[, .N, by = .(contact, immune_type)][, pct := round(100 * N / sum(N), 1), by = contact],
      immune_type ~ contact, value.var = "pct", fill = 0)[order(-`touching tumor`)]
```

              contact     N
               <char> <int>
    1:   not touching 11495
    2: touching tumor  7199
                         immune_type not touching touching tumor
                              <char>        <num>          <num>
     1:              CD8 T (CXCL13+)          3.8           60.0
     2:                 CD4 T / Treg         58.3           25.5
     3:                    cycling T          7.7            5.0
     4:     CCR7+ T / mregDC (mixed)         14.0            2.8
     5: T cell / endothelial (mixed)          2.8            1.7
     6:                    NK / γδ T          2.5            1.3
     7:           macrophage (SPP1+)          0.7            1.3
     8:    macrophage (FOLR2+ CD14+)          2.9            0.9
     9:           not immune (tumor)          0.8            0.6
    10:                       B cell          0.7            0.3
    11:   CD8 T / macrophage (mixed)          2.0            0.3
    12:     macrophage (HLA-DR high)          3.2            0.2
    13:                          pDC          0.1            0.1
    14:                         mast          0.1            0.0
    15:                       plasma          0.4            0.0

### 14.2 What changes where cell types meet

[`findInteractionChangedFeats()`](https://giottosuite.com/dev/reference/findInteractionChangedFeats.md)
asks, for every receiver and sender cell type and every gene, whether
the receiver’s expression changes with its exposure to the sender at
three scales: touching cells (`contact`), cells within 75 µm
(`paracrine`, a Gaussian weight with `sigma_p = 25` µm, cut at 3
`sigma_p`) and the neighborhood out to 450 µm (`niche`, `sigma_n = 150`
µm, cut at 3 `sigma_n`). Both are the defaults, written out in the call
below. Its method, `edgeicg`, models the transcripts a cell picks up
from the cells it touches (the leak) and removes them before testing, so
a tumor gene counted in a T cell that touches tumor cells is not
reported as switched on. It reads the raw counts from the vault and the
touching cells from the cell polygons.

The 2,000 variable genes are tested (`selected_feats`); they include the
interferon response genes used below. The leak is fitted on all 18,942
genes (`leak_genes = "all"`, the default; the fit keeps 18,941 of them,
as printed below), so it does not depend on which genes are tested.
`spatial_covariates = TRUE` takes smooth trends across the section out
of the niche scale. `region_column` also estimates every effect within
each HMRF domain and tests whether it differs between them.
`window_cells` reads the counts in windows of 25,000 cells (about 50,000
by default), which lowers the memory and leaves the results unchanged.

``` r

invisible(gc())  # free memory left over from earlier sections before the largest step

icf_feats <- fDataDT(g, feat_type = "rna")[hvf == "yes", feat_ID]

icf <- findInteractionChangedFeats(g, feat_type = "rna", cluster_column = "celltype_block_broad",
                                   selected_feats = icf_feats, leak_genes = "all",
                                   sigma_p = 25, sigma_n = 150, spatial_covariates = TRUE,
                                   region_column = "domain_label", window_cells = 25000)

icf$edgeicg
```

    EdgeICG: 145693 cells, 12 types, 2000 genes, 121 pairs (pass1 44 s, pass2 75 s, pass3 6 s, region 1 s)
      leak fitted on: all (18941 genes)
      hits: q < 0.05 and |log2 FC| >= 0.25 (q < 0.05 alone)
      contact   993 (1774)
      paracrine 459 (877)
      niche     628 (896), screen
                attributed (receiver, gene): 377
      region-dependent (q_het < 0.05) over 12 regions: contact 1339, paracrine 1148, niche 718

Each hit gets a class: `sender_marker` and `other_marker` genes mark the
sender or a third type, so they are more likely transcripts the leak
model did not fully remove; `own_down` genes fall in the receiver next
to a sender that expresses them much less (mixed or mis-segmented
cells); `clean` hits are the candidate interactions.

``` r

icf_hits <- as.data.table(icf$ICFscores)

dcast(icf_hits[p.adj < 0.05], scale ~ class, fun.aggregate = length, value.var = "feats")
```

    Key: <scale>
           scale clean other_marker own_down sender_marker
          <char> <int>        <int>    <int>         <int>
    1:   contact   518          147      145           183
    2:     niche   452           68       78            30
    3: paracrine   293           73       43            50

**The clean hits for each pair of cell types.** Rows are the cell types
whose genes change (receivers), columns the cell types nearby (senders).
Bigger dots mean more genes; red means most of them go up with more of
the sender nearby, blue that most go down. The first part of this
section shows that T/NK cells rarely touch tumor cells; the dots below
count genes that change in the cells that do have them nearby, not how
many such cells there are. Tumor cells have the most hits, and next to
T/NK cells their genes go up, within about 75 µm and across the wider
neighborhood; the rest of this section follows them. The large blue dot
(T/NK cells touching tumor cells) shows which T cells sit there, mostly
CXCL13+ CD8 T cells (table above), not genes the T cells switch off.

``` r

plotICFOverview(g, icf, scale = c("contact", "paracrine", "niche"), show_plot = FALSE, return_plot = TRUE,
                save_param = list(save_name = "icf_overview")) +
    ggplot2::labs(x = "sender (neighbor type)")
```

![](images/cosmx_breast_multiomic_giottodisk/26_icf-overview.png)

**Interferon response near T cells.** Tumor cells with more T/NK cells
within about 75 µm switch on interferon response genes. Between tumor
cells at the 10th and the 90th percentile of that exposure, CXCL10 rises
about 6-fold, GBP1, CXCL11 and IDO1 about 2-fold, STAT1 and IRF1 1.6 to
1.8-fold. These are the genes interferon gamma, which activated T cells
release, turns on. Most of them also rise in tumor cells that touch T/NK
cells; over the wider neighborhood only STAT1 and IDO1 remain, both
attributed to the T/NK cells (`top_sender`).

``` r

icf_hits[cell_type == "epithelial (tumor)" & int_cell_type == "NK_T" & scale == "paracrine" &
         class == "clean" & feats %in% c("CXCL10", "CXCL11", "IDO1", "IRF1", "STAT1", "GBP1"),
         .(feats, log2fc = round(log2fc, 2), p.adj = signif(p.adj, 2))][order(-log2fc)]
```

        feats log2fc   p.adj
       <char>  <num>   <num>
    1: CXCL10   2.67 2.7e-25
    2:   GBP1   1.13 3.7e-26
    3: CXCL11   1.12 5.9e-10
    4:   IDO1   1.06 3.2e-08
    5:  STAT1   0.81 2.2e-89
    6:   IRF1   0.70 2.6e-22

[`plotICFExposure()`](https://giottosuite.com/dev/reference/plotICF_edgeicg.md)
draws these genes against the exposure: each point is the mean of the
tumor cells in one exposure bin, the first point the unexposed tumor
cells.

``` r

invisible(gc())  # free memory left over from the ICF run; the plot recomputes every cell's exposure

plotICFExposure(g, icf, receiver = "epithelial (tumor)", sender = "NK_T",
                feats = c("CXCL10", "CXCL11", "IDO1", "IRF1"), scale = "paracrine", feat_type = "rna",
                show_plot = FALSE, return_plot = TRUE, save_param = list(save_name = "icf_ifn_exposure")) +
    ggplot2::labs(x = "paracrine exposure to NK_T (share of the neighborhood)")
```

![](images/cosmx_breast_multiomic_giottodisk/27_icf-exposure.png)

**In which domains?**
[`plotICFRegion()`](https://giottosuite.com/dev/reference/plotICF_edgeicg.md)
shows the effect within each HMRF domain that holds enough tumor cells
near T/NK cells, with a 95% interval; filled points are significant in
that domain. CXCL10, IRF1 and STAT1 rise in both kinds of tumor nest,
STAT1 also in the necrotic cores (`shared`: the domains do not differ
significantly). IDO1 rises only in the APOD+ FASN+ nests (`specific`),
as does CXCL11.

``` r

plotICFRegion(g, icf, receiver = "epithelial (tumor)", sender = "NK_T",
              feats = c("CXCL10", "IDO1", "IRF1", "STAT1"), scale = "paracrine",
              regions = c("tumor nest (MUCL1+ AZGP1+)", "tumor nest (APOD+ FASN+)", "necrotic tumor core"),
              save_param = list(save_name = "icf_ifn_regions"))
```

![](images/cosmx_breast_multiomic_giottodisk/28_icf-regions.png)

**Where it happens.** A 600 µm window where T/NK cells run between tumor
nests: the cell types (top), then the tumor cells colored by CXCL10 RNA
and by HLA-DR protein (another interferon gamma target; other cells
gray, colors capped at the 99th percentile). Tumor cells with CXCL10 sit
at the nest edges next to T/NK cells. HLA-DR protein is high across the
nests the T/NK cells reach and low in the large nest at the right, which
they do not.

``` r

ZOOM_IFN <- list(x = c(2550, 3150), y = c(11850, 12450))
tumor_ids <- pDataDT(g, feat_type = "rna")[celltype_block_broad == "epithelial (tumor)", cell_ID]
ifn_vals <- merge(
    spatValues(g, feats = "CXCL10", feat_type = "rna", expression_values = "normalized", verbose = FALSE),
    spatValues(g, feats = "HLA-DR", feat_type = "protein", expression_values = "normalized", verbose = FALSE),
    by = "cell_ID")
setnames(ifn_vals, c("cell_ID", "tumor_CXCL10", "tumor_HLADR"))
ifn_vals[!cell_ID %in% tumor_ids, c("tumor_CXCL10", "tumor_HLADR") := NA_real_]
g <- addCellMetadata(g, feat_type = "rna", new_metadata = ifn_vals, by_column = TRUE, column_cell_ID = "cell_ID")

p_types <- spatInSituPlotPoints(g, feat_type = "rna", xlim = ZOOM_IFN$x, ylim = ZOOM_IFN$y, polygon_feat_type = "cell", show_polygon = TRUE,
                                polygon_fill = "celltype_block_broad", polygon_fill_as_factor = TRUE,
                                polygon_fill_code = type_colors, polygon_alpha = 1, polygon_color = "white",
                                polygon_line_size = 0.05, legend_text = 8, background_color = "white",
                                show_plot = FALSE, return_plot = TRUE, save_plot = FALSE)

p_rna <- spatInSituPlotPoints(g, feat_type = "rna", xlim = ZOOM_IFN$x, ylim = ZOOM_IFN$y, polygon_feat_type = "cell", show_polygon = TRUE,
                              polygon_fill = "tumor_CXCL10", polygon_fill_as_factor = FALSE, polygon_alpha = 1,
                              polygon_color = "white", polygon_line_size = 0.05, background_color = "white",
                              show_plot = FALSE, return_plot = TRUE, save_plot = FALSE) +
    ggplot2::scale_fill_viridis_c(limits = c(0, quantile(ifn_vals$tumor_CXCL10, 0.99, na.rm = TRUE)),
                                  oob = scales::squish, na.value = "gray88") +
    ggplot2::ggtitle("CXCL10 RNA in tumor cells")

p_prot <- spatInSituPlotPoints(g, feat_type = "rna", xlim = ZOOM_IFN$x, ylim = ZOOM_IFN$y, polygon_feat_type = "cell", show_polygon = TRUE,
                               polygon_fill = "tumor_HLADR", polygon_fill_as_factor = FALSE, polygon_alpha = 1,
                               polygon_color = "white", polygon_line_size = 0.05, background_color = "white",
                               show_plot = FALSE, return_plot = TRUE, save_plot = FALSE) +
    ggplot2::scale_fill_viridis_c(limits = c(0, quantile(ifn_vals$tumor_HLADR, 0.99, na.rm = TRUE)),
                                  oob = scales::squish, na.value = "gray88") +
    ggplot2::ggtitle("HLA-DR protein in tumor cells")

cowplot::plot_grid(p_types, cowplot::plot_grid(p_rna, p_prot, nrow = 1), ncol = 1)
```

![](images/cosmx_breast_multiomic_giottodisk/29_icf-window.png)

**Does the protein agree?** HLA-DR and IDO1 are interferon gamma targets
on the protein panel. On the protein layer (each protein as a share of
the cell’s total protein signal), both rise from the unexposed tumor
cells to the most exposed: HLA-DR about 4-fold, IDO1 about 3-fold. CD45,
which tumor cells do not make, rises too (3.6-fold) and EpCAM falls, so
part of each increase is signal from the neighboring immune cells
(`edgeicg` models this leak only for RNA). Allowing for that, HLA-DR
stays clearly higher, across whole nests in the window above, and IDO1
slightly: the protein supports the RNA result but does not confirm it on
its own.

``` r

invisible(gc())  # free memory left over from the RNA exposure plot

plotICFExposure(g, icf, receiver = "epithelial (tumor)", sender = "NK_T",
                feats = c("HLA-DR", "IDO1", "CD45", "EpCAM"), scale = "paracrine", feat_type = "protein",
                show_plot = FALSE, return_plot = TRUE, save_param = list(save_name = "icf_ifn_protein")) +
    ggplot2::labs(x = "paracrine exposure to NK_T (share of the neighborhood)",
                  y = "share of the cell's protein signal (%)")
```

![](images/cosmx_breast_multiomic_giottodisk/30_icf-exposure-protein.png)

**In short.** T/NK cells are kept out of the tumor nests. The ones at
the border are mostly CXCL13+ CD8 T cells. Tumor cells near them turn on
interferon genes (CXCL10 about 6-fold).

## 15 Further reading

- [CosMx Whole Transcriptome: Human Colon
  Cancer](https://giottosuite.com/dev/articles/cosmx_colon_wtx_giottodisk.md),
  for the RNA-only CosMx workflow with the same disk-backed reader,
  including transcript-level analyses this tutorial leaves out
- [Xenium Human Breast Cancer: Biomarker
  Panel](https://giottosuite.com/dev/articles/xenium_human_breast_cancer_giottodisk.md),
  for breast cancer on another platform, with cellular niches and
  spatial motifs instead of HMRF domains
- [Interaction-changed
  features](https://giottosuite.com/dev/articles/interaction_changed_features.md),
  for which genes change where cell types touch, with transcripts leaked
  from the touching neighbor removed

## 16 Run time and memory

This page was built on a computer with 18 cores and 64 GB of memory,
with the 2 workers for reading set in [Setup](#setup) and 4 threads. It
took about 15 minutes and at most 13 GB of memory. Cell contacts take
the longest, about 5 minutes, and the most memory, 13 GB while
[`findInteractionChangedFeats()`](https://giottosuite.com/dev/reference/findInteractionChangedFeats.md)
runs. Reading the data comes next, at 8 GB; every other section needs at
most 6 GB.

![Wall time and peak memory of each
section.](images/cosmx_breast_multiomic_giottodisk/31_run-cost.png)

Wall time and peak memory of each section.

Memory is the physical memory of the R session and its parallel workers
together, as a task manager reports it, sampled once a second; each bar
is the highest value during that section.

## 17 Session info

``` r

sessionInfo()
```

    R version 4.6.1 (2026-06-24)
    Platform: aarch64-apple-darwin23
    Running under: macOS Golden Gate 27.0.1

    Matrix products: default
    BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

    locale:
    [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

    time zone: America/New_York
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] ggplot2_4.0.5       data.table_1.18.6.1 GiottoDisk_0.0.0.9 
    [4] Giotto_4.3.11       GiottoClass_0.8.9   arrow_26.0.1.1     

    loaded via a namespace (and not attached):
      [1] RColorBrewer_1.1-3          ggdendro_0.2.0             
      [3] jsonlite_2.0.0              wk_0.9.5                   
      [5] magrittr_2.0.5              farver_2.1.2               
      [7] rmarkdown_2.32              vctrs_0.7.4                
      [9] edgeicgrs_0.1.0             GiottoUtils_0.2.12         
     [11] terra_1.9-60                htmltools_0.5.9            
     [13] S4Arrays_1.14.0             BiocNeighbors_2.8.0        
     [15] SparseArray_1.14.0          sass_0.5.0                 
     [17] parallelly_1.50.0           bslib_0.12.0               
     [19] htmlwidgets_1.6.4           plotly_4.12.1              
     [21] cachem_1.1.0                igraph_2.3.4               
     [23] lifecycle_1.0.5             pkgconfig_2.0.3            
     [25] rsvd_2.0.0                  Matrix_1.7-5               
     [27] R6_2.6.1                    fastmap_1.2.0              
     [29] MatrixGenerics_1.26.0       future_1.83.0              
     [31] magic_1.6-1-1               digest_0.6.39              
     [33] colorspace_2.1-4            S4Vectors_0.52.1           
     [35] dqrng_0.4.1                 RSpectra_0.16-2            
     [37] irlba_2.4.1                 GenomicRanges_1.66.0       
     [39] beachmat_2.30.0             labeling_0.4.3             
     [41] progressr_1.1.0             httr_1.4.9                 
     [43] abind_1.4-8                 compiler_4.6.1             
     [45] bit64_4.8.6                 withr_3.0.3                
     [47] smotif_0.3.0                S7_1.0.1                   
     [49] smotifrs_0.3.0              backports_1.5.1            
     [51] spatialHMRF_0.1.2           BiocParallel_1.47.0        
     [53] R.utils_2.13.0              sedonadb_0.5.0.9000        
     [55] MASS_7.3-65                 DelayedArray_0.40.0        
     [57] cosmxscan_0.1.0             bluster_1.24.0             
     [59] gtools_3.9.5                GiottoVisuals_0.2.16       
     [61] tools_4.6.1                 otel_0.3.0                 
     [63] future.apply_1.21.0         R.oo_1.27.1                
     [65] glue_1.8.1                  dbscan_1.3.0               
     [67] grid_4.6.1                  checkmate_2.3.4            
     [69] cluster_2.1.8.2             generics_0.1.4             
     [71] gtable_0.3.6                R.methodsS3_1.8.2          
     [73] tidyr_1.3.2                 BiocSingular_1.30.0        
     [75] ScaledMatrix_1.22.0         metapod_1.22.0             
     [77] XVector_0.54.0              BiocGenerics_0.60.1        
     [79] tilework_1.0.0.9000         RANN_2.6.3                 
     [81] ggrepel_0.9.8               pillar_1.11.1              
     [83] nanoarrow_0.9.0             RcppHNSW_0.7.0             
     [85] limma_4.0.0                 splines_4.6.1              
     [87] dplyr_1.2.1                 lattice_0.22-9             
     [89] bit_4.6.0                   tidyselect_1.2.1           
     [91] SingleCellExperiment_1.36.0 scuttle_1.24.0             
     [93] knitr_1.52                  IRanges_2.48.0             
     [95] Seqinfo_1.4.0               edgeR_5.0.0                
     [97] SummarizedExperiment_1.44.0 scattermore_1.2            
     [99] stats4_4.6.1                xfun_0.63                  
    [101] Biobase_2.74.1              statmod_1.5.2              
    [103] matrixStats_1.5.0           yaml_2.3.12                
    [105] GiottoKernels_0.3.1         evaluate_1.0.5             
    [107] codetools_0.2-20            edgeicg_0.3.3              
    [109] tibble_3.3.1                colorRamp2_0.1.1           
    [111] cli_3.6.6                   uwot_0.2.5                 
    [113] geometry_0.5.2              jquerylib_0.1.4            
    [115] Rcpp_1.1.2                  globals_0.20.0             
    [117] parallel_4.6.1              assertthat_0.2.1           
    [119] scran_1.42.0                listenv_1.1.0              
    [121] geoarrow_0.4.4              viridisLite_0.4.3          
    [123] scales_1.4.0                purrr_1.2.2                
    [125] rlang_1.3.0                 cowplot_1.2.0
