# Integrate ONTraC Analysis

## 1 Overview

ONTraC (Ordered Niche Trajectory Construction) is a niche-centered,
machine learning method for constructing spatially continuous
trajectories. It treats a niche, rather than an individual cell, as the
basic unit: a multicellular, spatially localized region where different
cell types coexist and interact. ONTraC combines the cell-type
composition around each cell with its spatial neighbours in a graph
neural network. Its output, the niche trajectory, places every niche,
and every cell, on one axis of the tissue microenvironment.

![](images/ontrac/0-ONTraCWorkFlow.png)

This tutorial runs ONTraC with
[`runONTraC()`](https://giotto-suite.github.io/GiottoConnect/reference/runONTraC.html)
from GiottoConnect on a crop of the [10x Xenium human lung cancer
FFPE](https://www.10xgenomics.com/datasets/preview-data-ffpe-human-lung-cancer-with-xenium-multimodal-cell-segmentation-1-standard)
dataset. It names the cell types from clusters, then shows the niche
clusters, how they connect, and the niche trajectory score of each cell.
After the 208 MB download, the whole tutorial runs in about a minute and
uses less than 3 GB of memory; see [Run time and
memory](#run-time-and-memory).

- [ONTraC paper](https://doi.org/10.1186/s13059-025-03588-5) (Wang et
  al., *Genome Biology* 2025)
- [ONTraC GitHub repository](https://github.com/gyuanlab/ONTraC)

## 2 Installation

Install Giotto Suite once, as on the
[Installation](https://giottosuite.com/dev/articles/installation.md)
page.

``` r

# Install Giotto Suite once (see the Installation page)
install.packages("GiottoUtils",
    repos = c("https://giotto-suite.r-universe.dev", "https://cloud.r-project.org"))
GiottoUtils::suite_install(ref = "disk_full", install_arrow = TRUE)
```

ONTraC is a Python package.
[`runONTraC()`](https://giotto-suite.github.io/GiottoConnect/reference/runONTraC.html)
installs it in an environment of its own the first time it runs, so
there is nothing else to set up; see [Python in Giotto
Suite](https://giottosuite.com/dev/articles/python.md).

## 3 Dataset explanation

The 10x Xenium human lung cancer FFPE sample was profiled with the Human
Multi-Tissue and Cancer panel (377 genes) and segmented by the Xenium
pipeline. This tutorial uses a crop of about 1.0 × 0.8 mm with 7,655
cells, prepared for the 2024 Giotto workshop. It holds airway
epithelium, tumour, stroma and lymphoid aggregates, which makes it a
small but varied tissue for niche analysis.

The crop is a 208 MB zip on
[Zenodo](https://zenodo.org/records/13207308).
[`getSpatialDataset()`](https://giotto-suite.github.io/GiottoData/reference/getSpatialDataset.html)
downloads and unzips it:

| File | Contents |
|:---|:---|
| `cell_feature_matrix/` | expression matrix from the Xenium pipeline (`.mtx`) |
| `cells.parquet` | cell centroids and metadata |
| `cell_boundaries.parquet`, `nucleus_boundaries.parquet` | segmentation |
| `transcripts.parquet` | detected transcripts (not used here) |
| `morphology_focus/` | DAPI and stain images (not used here) |

## 4 Setup

``` r

library(Giotto)
library(GiottoVisuals) # ridgePlot(), plotLabelComposition()
library(GiottoConnect)
library(GiottoData)

data_dir    <- Sys.getenv("ONTRAC_DATA_DIR", "data")       # download goes here
results_dir <- Sys.getenv("ONTRAC_RESULTS_DIR", "results") # figures go here

instructions <- createGiottoInstructions(
    save_dir = results_dir,
    save_plot = TRUE,
    show_plot = TRUE,
    return_plot = FALSE
)
```

## 5 Read the data

The expression matrix from the Xenium pipeline is all this tutorial
needs, so the transcripts and images are not loaded.

``` r

xen_dir <- getSpatialDataset("xenium_mini_lung", directory = data_dir)

g <- createGiottoXeniumObject(xen_dir,
    load_transcripts = FALSE,
    load_expression = TRUE,
    load_cellmeta = TRUE,
    load_images = NULL,
    instructions = instructions
)
```

## 6 Cell types

ONTraC needs a cell type for every cell. Here they come from Leiden
clusters of the expression data, named by their marker genes. The panel
is targeted, so all genes are used for PCA rather than a selection of
variable ones.

``` r

g <- addStatistics(g, expression_values = "raw")
g <- filterGiotto(g,
    expression_threshold = 1,
    feat_det_in_min_cells = 10,
    min_det_feats_per_cell = 10
)
g <- normalizeGiotto(g)

g <- runPCA(g, feats_to_use = NULL, ncp = 30, verbose = FALSE)
g <- createNearestNetwork(g,
    type = "kNN",
    dimensions_to_use = 1:20,
    k = 30,
    verbose = FALSE
)
g <- runUMAP(g, dimensions_to_use = 1:20, n_neighbors = 30, min_dist = 0.3)
g <- doLeidenCluster(g,
    nn_network_to_use = "kNN",
    network_name = "kNN.pca",
    resolution = 0.5,
    n_iterations = 20,
    objective_function = "modularity",
    verbose = FALSE
)
```


    Feature type:  rna 
    Number of cells removed:  391  out of  7655 
    Number of feats removed:  4  out of  377

The top eight markers of each cluster:

``` r

markers <- findMarkers_one_vs_all(g,
    method = "scran",
    cluster_column = "leiden_clus",
    min_feats = 5,
    verbose = FALSE
)
markers[, .(top = paste(head(feats, 8), collapse = ", ")), by = cluster]
```

        cluster                                                            top
         <char>                                                         <char>
     1:       1 SNTN, C1orf194, CYP4B1, C20orf85, TSPAN19, DNAAF1, CLIC6, TMC5
     2:       2               TRAC, IL7R, CXCR4, PTPRC, CD3E, CCL5, CD2, CYTIP
     3:       3           KIT, CPA3, IL1RL1, MS4A2, SLC18A2, GATA2, VWA5A, LIF
     4:       4           MALL, CYP2B6, CAPN8, TCIM, EPCAM, TFPI, GPRC5A, KRT7
     5:       5          MS4A6A, MRC1, CD163, MS4A4A, AIF1, IGSF6, CD14, MPEG1
     6:       6         LTBP2, PDGFRA, FBLN1, PTGDS, FBN1, INMT, PDGFRB, PMP22
     7:       7           MS4A1, CXCR4, BANK1, CD79A, PTPRC, CD19, IRF8, CYTIP
     8:       8   MZB1, TENT5C, SLAMF7, PECAM1, FKBP11, PRDM1, TNFRSF17, CD79A
     9:       9        VWF, PECAM1, CAVIN1, ADGRL4, CD93, MMRN1, CLEC14A, CD34
    10:      10          MYH11, ACTA2, MYLK, ADAMTS1, CNN1, DES, KCNMA1, ACTG2

*Leiden cluster numbers can change between package versions. Check the
markers before reusing this mapping on your own run.*

``` r

cell_types <- c(
    "1"  = "Ciliated epithelium", # SNTN, C1orf194, CYP4B1
    "2"  = "T cell",              # TRAC, IL7R, CD3E
    "3"  = "Mast cell",           # KIT, CPA3, MS4A2
    "4"  = "Epithelial / tumour", # EPCAM, KRT7, GPRC5A
    "5"  = "Macrophage",          # MRC1, CD163, CD14
    "6"  = "Fibroblast",          # PDGFRA, FBLN1, FBN1
    "7"  = "B cell",              # MS4A1, CD79A, CD19
    "8"  = "Plasma cell",         # MZB1, SLAMF7, TNFRSF17
    "9"  = "Endothelial",         # VWF, PECAM1, CD34
    "10" = "Smooth muscle"        # MYH11, ACTA2, DES
)
g <- annotateGiotto(g,
    annotation_vector = cell_types,
    cluster_column = "leiden_clus",
    name = "cell_type"
)
```

``` r

spatPlot2D(g,
    cell_color = "cell_type",
    point_size = 0.8,
    point_border_stroke = NA,
    save_param = list(save_name = "1_cell_types")
)
```

![](images/ontrac/02_cell-types.png)

## 7 Run ONTraC

[`runONTraC()`](https://giotto-suite.github.io/GiottoConnect/reference/runONTraC.html)
builds ONTraC’s input from the cell types and spatial locations, runs
it, and stores the results in the object. With several samples,
`sample_column` keeps them apart. To run on an NVIDIA GPU, use
`ontracParam(device = "cuda")`.

``` r

g <- runONTraC(g,
    cell_type = "cell_type",
    param = ontracParam(k = 6L, seed = 42L)
)
```

It adds:

- cell metadata `ontrac_NTScore` (the niche trajectory score of each
  cell) and `ontrac_niche_cluster` (its most likely niche cluster,
  ordered by NT score);
- a spatial enrichment `ontrac` with each cell’s niche cluster
  probabilities.

If you use ONTraC, please cite [Wang et
al. 2025](https://doi.org/10.1186/s13059-025-03588-5).

## 8 Visualization

``` r

niche_clusters <- levels(pDataDT(g)$ontrac_niche_cluster)
niche_clusters
```

    [1] "NicheCluster_3" "NicheCluster_0" "NicheCluster_5" "NicheCluster_1" "NicheCluster_2"
    [6] "NicheCluster_4"

### 8.1 Niche cluster probability

``` r

spatCellPlot2D(g,
    spat_enr_names = "ontrac",
    cell_annotation_values = niche_clusters,
    gradient_limits = c(0, 1),
    point_size = 0.3,
    cow_n_col = 2,
    save_param = list(save_name = "2_niche_prob", base_width = 8, base_height = 10)
)
```

![](images/ontrac/03_niche-prob.png)

### 8.2 Niche cluster of each cell

``` r

spatPlot2D(g,
    cell_color = "ontrac_niche_cluster",
    point_size = 0.8,
    point_border_stroke = NA,
    save_param = list(save_name = "3_niche_cluster")
)
```

![](images/ontrac/04_niche-cluster.png)

### 8.3 Niche cluster connectivity

``` r

plotONTraCConnectivity(g, save_param = list(save_name = "4_connectivity"))
```

![](images/ontrac/05_connectivity.png)

### 8.4 NT (niche trajectory) score

``` r

spatPlot2D(g,
    cell_color = "ontrac_NTScore",
    color_as_factor = FALSE,
    cell_color_gradient = "turbo",
    point_size = 0.8,
    point_border_stroke = NA,
    save_param = list(save_name = "5_nt_score")
)
```

![](images/ontrac/06_nt-score.png)

``` r

ridgePlot(g,
    feats = "ontrac_NTScore",
    group_by = "cell_type",
    group_order = "median",
    save_param = list(save_name = "6_nt_score_ridge")
)
```

![](images/ontrac/07_nt-score-ridge.png)

### 8.5 Cell type composition of the niche clusters

``` r

plotLabelComposition(g,
    groups = "ontrac_niche_cluster",
    labels = "cell_type",
    save_param = list(save_name = "7_composition")
)
```

![](images/ontrac/08_composition.png)

## 9 Further reading

- [Detection of spatially variable
  genes](https://giottosuite.com/dev/articles/spatial_genes.md) uses a
  smaller crop of the same lung sample to find spatially variable genes
  and co-expression modules.
- [Adding methods and
  tools](https://giottosuite.com/dev/articles/extending_giotto.md) shows
  how
  [`runONTraC()`](https://giotto-suite.github.io/GiottoConnect/reference/runONTraC.html)
  is built on top of Giotto, as a pattern for wrapping other tools.
- [Python in Giotto
  Suite](https://giottosuite.com/dev/articles/python.md) explains where
  ONTraC’s Python environment lives and how to use your own.

## 10 Run time and memory

How long each section took and the most memory it used, on the computer
that built this page, an Apple M4 Max with 16 cores and 128 GB of
memory. No parallel workers are needed. Memory is what macOS counts for
the R session and the Python process ONTraC runs in, sampled once a
second; each value is the highest during that section.

| Section       | Time | Memory |
|:--------------|-----:|-------:|
| Setup         |  4 s | 1.1 GB |
| Read the data |  1 s | 1.3 GB |
| Cell types    |  4 s | 1.7 GB |
| Run ONTraC    | 52 s | 2.9 GB |
| Visualization |  3 s | 1.4 GB |

Downloading the 208 MB crop is not included: it took 17 minutes from
Zenodo here, and depends on your connection. The first
[`runONTraC()`](https://giotto-suite.github.io/GiottoConnect/reference/runONTraC.html)
also installs ONTraC’s Python environment once, which adds a few
minutes.

## 11 Session info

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
    [1] GiottoData_0.3.8     GiottoConnect_0.1.0  GiottoVisuals_0.2.16 Giotto_4.3.7        
    [5] GiottoClass_0.8.0   

    loaded via a namespace (and not attached):
      [1] RColorBrewer_1.1-3          ggdendro_0.2.0              jsonlite_2.0.0             
      [4] magrittr_2.0.4              magick_2.9.1                farver_2.1.2               
      [7] rmarkdown_2.31              ragg_1.5.2                  vctrs_0.7.2                
     [10] memoise_2.0.1               GiottoUtils_0.2.12          terra_1.9-11               
     [13] htmltools_0.5.9             S4Arrays_1.10.1             BiocNeighbors_2.4.0        
     [16] SparseArray_1.10.9          sass_0.4.10                 bslib_0.10.0               
     [19] htmlwidgets_1.6.4           plotly_4.12.0               cachem_1.1.0               
     [22] igraph_2.2.2                lifecycle_1.0.5             pkgconfig_2.0.3            
     [25] rsvd_1.0.5                  Matrix_1.7-5                R6_2.6.1                   
     [28] fastmap_1.2.0               MatrixGenerics_1.22.0       digest_0.6.39              
     [31] colorspace_2.1-2            S4Vectors_0.48.0            ps_1.9.1                   
     [34] dqrng_0.4.1                 RSpectra_0.16-2             irlba_2.3.7                
     [37] textshaping_1.0.5           GenomicRanges_1.62.1        beachmat_2.26.0            
     [40] labeling_0.4.3              progressr_0.18.0            httr_1.4.8                 
     [43] polyclip_1.10-7             abind_1.4-8                 compiler_4.5.3             
     [46] bit64_4.6.0-1               withr_3.0.2                 S7_0.2.1                   
     [49] backports_1.5.0             BiocParallel_1.44.0         viridis_0.6.5              
     [52] ggforce_0.5.0               R.utils_2.13.0              MASS_7.3-65                
     [55] DelayedArray_0.36.0         rjson_0.2.23                bluster_1.20.0             
     [58] gtools_3.9.5                tools_4.5.3                 otel_0.2.0                 
     [61] R.oo_1.27.1                 glue_1.8.0                  callr_3.7.6                
     [64] dbscan_1.2.4                grid_4.5.3                  checkmate_2.3.4            
     [67] cluster_2.1.8.2             generics_0.1.4              gtable_0.3.6               
     [70] R.methodsS3_1.8.2           tidyr_1.3.2                 data.table_1.18.2.1        
     [73] BiocSingular_1.26.1         tidygraph_1.3.1             ScaledMatrix_1.18.0        
     [76] metapod_1.18.0              XVector_0.50.0              BiocGenerics_0.56.0        
     [79] ggrepel_0.9.8               pillar_1.11.1               limma_3.66.0               
     [82] dplyr_1.2.0                 tweenr_2.0.3                lattice_0.22-9             
     [85] bit_4.6.0                   tidyselect_1.2.1            SingleCellExperiment_1.32.0
     [88] locfit_1.5-9.12             scuttle_1.20.0              knitr_1.51                 
     [91] gridExtra_2.3               IRanges_2.44.0              Seqinfo_1.0.0              
     [94] edgeR_4.8.2                 SummarizedExperiment_1.40.0 scattermore_1.2            
     [97] stats4_4.5.3                xfun_0.57                   graphlayouts_1.2.3         
    [100] Biobase_2.70.0              statmod_1.5.2               matrixStats_1.5.0          
    [103] lazyeval_0.2.2              yaml_2.3.12                 evaluate_1.0.5             
    [106] codetools_0.2-20            ggraph_2.2.2                tibble_3.3.1               
    [109] colorRamp2_0.1.0            cli_3.6.5                   uwot_0.2.4                 
    [112] arrow_23.0.1.2              reticulate_1.45.0           systemfonts_1.3.2          
    [115] processx_3.8.6              jquerylib_0.1.4             dichromat_2.0-0.1          
    [118] Rcpp_1.1.1                  png_0.1-9                   parallel_4.5.3             
    [121] ggplot2_4.0.2               assertthat_0.2.1            scran_1.38.1               
    [124] SpatialExperiment_1.20.0    viridisLite_0.4.3           ggridges_0.5.7             
    [127] scales_1.4.0                purrr_1.2.1                 rlang_1.3.0                
    [130] cowplot_1.2.0
