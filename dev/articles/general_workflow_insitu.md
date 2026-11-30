# General workflow: in situ imaging-based data

In situ imaging-based technologies (MERSCOPE, CosMx, Xenium) detect
individual transcripts and segment the cells. The raw data are a table
of transcript positions and a set of cell outlines (polygons);
expression per cell is obtained by counting the transcripts inside each
outline.

This page runs the main steps of a spatial workflow on a small MERSCOPE
dataset of the mouse brain (about 80,000 transcripts, 498 cells, 337
genes) from GiottoData. The dataset is small so every step runs in
seconds; the results are not meant to be biologically meaningful. The
[grid
workflow](https://giottosuite.com/dev/articles/general_workflow_grid.md)
runs the same steps on spot-based data. The whole page runs in about 15
seconds with at most 3.1 GB of memory (Apple M4 Max, one R session).

## 1 Load the data

``` r

# Install Giotto Suite once (see the Installation page)
install.packages("GiottoUtils",
    repos = c("https://giotto-suite.r-universe.dev", "https://cloud.r-project.org"))
GiottoUtils::suite_install(ref = "disk_full", install_arrow = TRUE)
```

The mini object already contains processed results. To show the steps
from the start, we take its three raw parts, the transcripts, the cell
outlines and a DAPI image, and build a new object from them. With your
own data, the vendor readers such as
[`importMerscope()`](https://giottosuite.com/dev/reference/importMerscope.md),
[`importCosMx()`](https://giottosuite.com/dev/reference/importCosMx.md)
and
[`importXenium()`](https://giottosuite.com/dev/reference/importXenium.md)
give you the same parts (see [import
utilities](https://giottosuite.com/dev/articles/import_utilities.md)).

``` r

library(Giotto)
library(GiottoData)

mini <- loadGiottoMini("vizgen")
transcripts <- getFeatureInfo(mini, feat_type = "rna", return_giottoPoints = TRUE)
cells <- getPolygonInfo(mini, name = "z0", return_giottoPolygon = TRUE)
dapi <- getGiottoImage(mini, name = "dapi_z0")

g <- createGiottoObjectSubcellular(
    gpoints = list(rna = transcripts),
    gpolygons = list(cell = cells),
    images = list(dapi))

spatInSituPlotPoints(g, feats = list(rna = c("Gfap", "Slc17a7", "Olig1", "Cldn5")),
    show_image = TRUE, image_name = "dapi_z0", point_size = 0.4,
    show_polygon = TRUE, polygon_color = "white", polygon_line_size = 0.1)
```

![](images/general_workflow_insitu/01_points.png)

## 2 Aggregate transcripts into cells

[`calculateOverlap()`](https://giotto-suite.github.io/GiottoClass/reference/calculateOverlap.html)
finds the cell outline that contains each transcript, and
[`overlapToMatrix()`](https://giotto-suite.github.io/GiottoClass/reference/overlapToMatrix.html)
counts them into a cell by gene expression matrix.

``` r

g <- calculateOverlap(g, spat_info = "cell", feat_info = "rna")
g <- overlapToMatrix(g, spat_info = "cell", feat_info = "rna", name = "raw")
```

## 3 Quality control

Besides the detected genes and total counts per cell from
[`addStatistics()`](https://giottosuite.com/dev/reference/addStatistics.md),
imaging data have two extra checks. The cell area flags segmentation
errors, such as fragments a few µm² in size. The `Blank-` probes are
negative controls that measure background; they are removed before
analysis.

``` r

g <- addStatistics(g, expression_values = "raw")

cell_area <- expanse(getPolygonInfo(g, name = "cell", return_giottoPolygon = TRUE))
g <- addCellMetadata(g, new_metadata = cell_area, by_column = TRUE,
    column_cell_ID = "cell_ID")

spatInSituPlotPoints(g, feats = NULL, show_image = TRUE, image_name = "dapi_z0",
    show_polygon = TRUE, polygon_fill = "total_expr",
    polygon_fill_as_factor = FALSE, polygon_alpha = 0.8,
    polygon_line_size = 0.1)
```

![](images/general_workflow_insitu/02_qc.png)

``` r

keep_cells <- pDataDT(g)[area >= 10, cell_ID]
keep_genes <- grep("^Blank-", featIDs(g), value = TRUE, invert = TRUE)
g <- subsetGiotto(g, cell_ids = keep_cells, feat_ids = keep_genes)

g <- filterGiotto(g, expression_threshold = 1, feat_det_in_min_cells = 5,
    min_det_feats_per_cell = 5)
```

The thresholds are lower than for spot-based data: a gene panel of a few
hundred genes detects far fewer genes per cell than whole-transcriptome
sequencing does per spot.

## 4 Normalization

``` r

g <- normalizeGiotto(g)
```

## 5 Dimension reduction

Gene panels are designed to contain informative genes, so the PCA uses
all of them instead of a highly variable subset (`feats_to_use = NULL`).
With whole transcriptome panels, such as CosMx 6K or Xenium 5K, select
highly variable genes first as in the [grid
workflow](https://giottosuite.com/dev/articles/general_workflow_grid.md).

``` r

g <- runPCA(g, feats_to_use = NULL, ncp = 30)

screePlot(g, ncp = 30)
```

![](images/general_workflow_insitu/03_scree.png)

The nearest neighbour network is built first:
[`runUMAP()`](https://giottosuite.com/dev/reference/runUMAP.md) reuses
it for the embedding and
[`doLeidenCluster()`](https://giottosuite.com/dev/reference/doLeidenCluster.md)
clusters on it.

``` r

g <- createNearestNetwork(g, type = "kNN", dimensions_to_use = 1:10, k = 15)
g <- runUMAP(g, dimensions_to_use = 1:10, n_neighbors = 15)
```

## 6 Clustering

``` r

g <- doLeidenCluster(g, nn_network_to_use = "kNN", network_name = "kNN.pca",
    resolution = 0.5)

plotUMAP(g, cell_color = "leiden_clus", point_size = 2)
```

![](images/general_workflow_insitu/04_umap.png)

With cell outlines, clusters can be shown as filled cells on the image.

``` r

spatInSituPlotPoints(g, feats = NULL, show_image = TRUE, image_name = "dapi_z0",
    show_polygon = TRUE, polygon_fill = "leiden_clus",
    polygon_fill_as_factor = TRUE, polygon_alpha = 0.8,
    polygon_line_size = 0.1)
```

![](images/general_workflow_insitu/05_clusters.png)

## 7 Marker genes

[`findMarkers_one_vs_all()`](https://giottosuite.com/dev/reference/findMarkers_one_vs_all.md)
compares each cluster with all other cells. The dot plot shows the top
two markers per cluster: dot size is the percentage of cells that
express the gene, color the mean expression.

``` r

markers <- findMarkers_one_vs_all(g, method = "gini",
    expression_values = "normalized", cluster_column = "leiden_clus",
    min_feats = 5)
top_markers <- markers[, head(.SD, 2), by = "cluster"]

dotPlot(g, feats = unique(top_markers$feats), cluster_column = "leiden_clus")
```

![](images/general_workflow_insitu/06_markers.png)

## 8 Spatially variable genes

Spatial analyses need a spatial network, which connects each cell to its
neighbours.
[`binSpect()`](https://giottosuite.com/dev/reference/binSpect.md) then
ranks genes by how often neighbouring cells both express them, the same
way as on spots.

``` r

g <- createSpatialNetwork(g, method = "Delaunay")

spatial_genes <- binSpect(g)

spatFeatPlot2D(g, feats = spatial_genes$feats[1:4],
    expression_values = "scaled", point_size = 1.5, cow_n_col = 2)
```

![](images/general_workflow_insitu/07_spatial_genes.png)

[`binSpect()`](https://giottosuite.com/dev/reference/binSpect.md) gives
one score per gene for the whole tissue. A local statistic such as local
Moran’s I gives one value per cell instead, and
[`localAutoCorClusters()`](https://giottosuite.com/dev/reference/localAutoCorClusters.md)
turns it into a map: high-high cells express the gene together with
their neighbours, low-low cells lack it together with them, and high-low
or low-high cells differ from their neighbours.

``` r

top_gene <- spatial_genes$feats[1]
g <- runLocalAutoCor(g, method = "moran", feats = top_gene)
g <- localAutoCorClusters(g, feats = top_gene, method = "moran")

lisa_colors <- c("high-high" = "#d7301f", "low-low" = "#2171b5",
    "high-low" = "#fc8d59", "low-high" = "#6baed6",
    "not significant" = "grey85")
spatInSituPlotPoints(g, feats = NULL, show_image = TRUE, image_name = "dapi_z0",
    show_polygon = TRUE, polygon_fill = paste0("local_moran_cluster_", top_gene),
    polygon_fill_as_factor = TRUE, polygon_fill_code = lisa_colors,
    polygon_alpha = 0.8, polygon_line_size = 0.1)
```

![](images/general_workflow_insitu/08_lisa.png)

See [spatial
genes](https://giottosuite.com/dev/articles/spatial_genes.md) for the
other methods, Getis-Ord hot spots, and co-expression modules of spatial
genes.

## 9 Spatial domains

Expression clusters group cells by type. Spatial domains are regions of
tissue.
[`findSpatialDomains()`](https://giottosuite.com/dev/reference/findSpatialDomains.md)
fits a hidden Markov random field (HMRF): it splits the cells into `k`
domains, with a prior that neighbouring cells share a domain.

HMRF works best on a few spatially informed values per cell. Here these
are NMF factors of the most spatial genes from
[`binSpect()`](https://giottosuite.com/dev/reference/binSpect.md) above,
made in a separate step and stored as a dimension reduction. Expression
or enrichment scores can be given instead (`feats_to_use`,
`spat_enr_name`).

``` r

# 10 NMF factors of the 200 most spatial genes
g <- runNMF(g, feats_to_use = head(spatial_genes$feats, 200), k = 10,
    seed_number = 1234, name = "nmf_spatial")

# domains from those factors
g <- findSpatialDomains(g, dim_reduction_to_use = "nmf",
    dim_reduction_name = "nmf_spatial", k = 5, name = "domain")

spatInSituPlotPoints(g, feats = NULL, show_image = TRUE, image_name = "dapi_z0",
    show_polygon = TRUE, polygon_fill = "domain",
    polygon_fill_as_factor = TRUE, polygon_alpha = 0.8,
    polygon_line_size = 0.1)
```

![](images/general_workflow_insitu/09_domains.png)

`beta` sets how strongly neighbours pull towards the same domain
(default 2). See [spatial
domains](https://giottosuite.com/dev/articles/spatial_domains.md) to
choose `k` and `beta`, and for BANKSY (`method = "banksy"`), the other
method.

## 10 Cell neighbourhoods

At single-cell resolution we can ask which cell types are neighbours
more or less often than expected by chance.
[`cellProximityMotifs()`](https://giottosuite.com/dev/reference/cellProximityMotifs.md)
counts the pairs of neighbouring clusters in the spatial network built
above, and compares them with random relabelings of the cells.

``` r

proximities <- cellProximityMotifs(g, spatial_network_name = "Delaunay_network",
    cluster_column = "leiden_clus", size = 2L, n_perm = 1000L)

plotMotifEnrichment(g, proximities)
```

![](images/general_workflow_insitu/10_proximity.png)

Pairs to the right of zero (for example 2-2) are neighbours more often
than expected, pairs to the left less often. See the [Atera breast
cancer
tutorial](https://giottosuite.com/dev/articles/atera_human_breast_cancer.md)
for motifs of more than two cells, and [interaction changed
features](https://giottosuite.com/dev/articles/interaction_changed_features.md)
for genes whose expression changes next to another cell type.

## 11 Scale up

The same steps run on full slides with hundreds of thousands of cells
when the object is stored on disk with GiottoDisk. These tutorials run
them on complete datasets:

- [MERSCOPE human colon
  cancer](https://giottosuite.com/dev/articles/merscope_human_colon_cancer_giottodisk.md)
- [CosMx human colon, whole
  transcriptome](https://giottosuite.com/dev/articles/cosmx_colon_wtx_giottodisk.md)
- [Xenium human breast
  cancer](https://giottosuite.com/dev/articles/xenium_human_breast_cancer_giottodisk.md)

## 12 Further reading

- [Feature
  aggregation](https://giottosuite.com/dev/articles/feature_aggregation.md):
  how the counts Giotto aggregates from transcripts compare with the
  vendor’s own cell matrix.
- [Cell type
  annotation](https://giottosuite.com/dev/articles/cell_typing_cluster_tree.md):
  name the clusters found here.
- [Interaction changed
  features](https://giottosuite.com/dev/articles/interaction_changed_features.md):
  genes whose expression in a cell changes next to another cell type.
- [Seurat](https://giottosuite.com/dev/articles/interoperability_seurat.md),
  [AnnData](https://giottosuite.com/dev/articles/interoperability_anndata.md)
  and
  [SpatialExperiment](https://giottosuite.com/dev/articles/interoperability_spatialexperiment.md):
  continue in another ecosystem, or bring its results back into Giotto.

## 13 Session info

sessionInfo()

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
    [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

    time zone: America/New_York
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] GiottoData_0.3.8  Giotto_4.3.9      GiottoClass_0.8.0

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1      viridisLite_0.4.3     dplyr_1.2.1          
     [4] farver_2.1.2          GiottoVisuals_0.2.16  tilework_1.0.0.9000  
     [7] R.utils_2.13.0        S7_1.0.0              fastmap_1.2.0        
    [10] bluster_1.20.0        digest_0.6.39         rsvd_2.0.0           
    [13] lifecycle_1.0.5       cluster_2.1.8.2       terra_1.9-60         
    [16] magrittr_2.0.5        dbscan_1.3.0          compiler_4.5.3       
    [19] rlang_1.3.0           tools_4.5.3           igraph_2.3.4         
    [22] geometry_0.5.2        data.table_1.18.6.1   S4Arrays_1.10.1      
    [25] labeling_0.4.3        htmlwidgets_1.6.4     DelayedArray_0.36.1  
    [28] RColorBrewer_1.1-3    smotifrs_0.2.0        abind_1.4-8          
    [31] BiocParallel_1.44.0   withr_3.0.3           purrr_1.2.2          
    [34] BiocGenerics_0.56.0   R.oo_1.27.1           grid_4.5.3           
    [37] stats4_4.5.3          beachmat_2.26.0       colorspace_2.1-4     
    [40] progressr_1.1.0       ggplot2_4.0.4         scales_1.4.0         
    [43] gtools_3.9.5          dichromat_2.0-0.1     cli_3.6.6            
    [46] spatialHMRF_0.1.1     generics_0.1.4        RSpectra_0.16-2      
    [49] httr_1.4.9            GiottoDisk_0.0.0.8    magic_1.6-1-1        
    [52] parallel_4.5.3        XVector_0.50.0        matrixStats_1.5.0    
    [55] vctrs_0.7.3           Matrix_1.7-5          jsonlite_2.0.0       
    [58] BiocSingular_1.26.1   IRanges_2.44.0        S4Vectors_0.48.1     
    [61] BiocNeighbors_2.4.0   ggrepel_0.9.8         irlba_2.4.1          
    [64] scattermore_1.2       GiottoUtils_0.2.12    plotly_4.12.1        
    [67] tidyr_1.3.2           glue_1.8.1            codetools_0.2-20     
    [70] cowplot_1.2.0         uwot_0.2.5            gtable_0.3.6         
    [73] ScaledMatrix_1.18.0   tibble_3.3.1          pillar_1.11.1        
    [76] htmltools_0.5.9       R6_2.6.1              lattice_0.22-9       
    [79] Biobase_2.70.0        R.methodsS3_1.8.2     backports_1.5.1      
    [82] Rcpp_1.1.2            SparseArray_1.10.10   checkmate_2.3.4      
    [85] smotif_0.2.0          colorRamp2_0.1.1      MatrixGenerics_1.22.0
    [88] pkgconfig_2.0.3      
