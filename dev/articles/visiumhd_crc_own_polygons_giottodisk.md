# Visium HD Human Colorectal Cancer: 2 µm Bins into Your Own Polygons

## 1 Overview

This tutorial starts from the finest Visium HD grid, the 2 µm bins, and
sums them into polygons of your own: a segmentation you made, regions
you drew, or any other set of shapes. It then filters, normalizes,
clusters and plots the result in an on-disk GiottoDisk project, names
the clusters with marker gene signatures, re-aggregates the same bins
into a hexagon grid, and estimates the cell type mix of each hexagon
from the cells. The whole tutorial took about 5 minutes with 8 parallel
workers; [Run time and memory](#run-time-and-memory) shows the time and
memory of each step.

Here Space Ranger’s own cell segmentation stands in for “your polygons”,
so the result can be checked against Space Ranger’s cell matrix. Two
related tutorials start from the [segmented
cells](https://giottosuite.com/dev/articles/visiumhd_crc_cells_giottodisk.md)
and from the [8 µm
bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md).

## 2 Installation

Install Giotto Suite once, as on the
[Installation](https://giottosuite.com/dev/articles/installation.md)
page. This includes GiottoDisk and the optional packages this tutorial
uses.

``` r

# Install Giotto Suite once (see the Installation page)
install.packages("GiottoUtils",
    repos = c("https://giotto-suite.r-universe.dev", "https://cloud.r-project.org"))
GiottoUtils::suite_install(ref = "disk_full", install_arrow = TRUE)
```

## 3 Dataset explanation

10x Genomics’ [Visium HD Spatial Gene Expression Library, Human
Colorectal Cancer
(FFPE)](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-crc-v4),
processed with Space Ranger 4.0.1. The binned outputs hold the 2 µm
bins; the segmented outputs hold Space Ranger’s cell outlines, used here
as the polygons.

### 3.1 Download links

`curl` links from 10x Genomics

    base=https://cf.10xgenomics.com/samples/spatial-exp/4.0.1/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer
    mkdir outs && cd outs
    curl -O ${base}_binned_outputs.tar.gz      # 15.9 GB
    curl -O ${base}_segmented_outputs.tar.gz   #  9.5 GB, for the cell outlines
    tar -xzf Visium_HD_Human_Colon_Cancer_binned_outputs.tar.gz
    tar -xzf Visium_HD_Human_Colon_Cancer_segmented_outputs.tar.gz

  

With your own polygons, only the binned outputs are needed.

## 4 Setup

``` r

library(arrow) # this must be libraried before terra or GiottoClass
library(Giotto)
library(GiottoDisk)

data_dir    <- "path/to/outs"
project_dir <- "path/to/visiumhd_crc_polygons_project"
polygons    <- file.path(data_dir, "segmented_outputs", "cell_segmentations.geojson")

# parallel workers for writing the 2 um bins; each holds about as much
# memory as this R session, so use fewer on a laptop
future::plan(future::multisession, workers = 8)
# GiottoDisk sizes its working memory to a fraction of the free RAM (0.25 by
# default). Lower it on a busy machine; raise it on a dedicated one.
options(giottodisk.chunk_ram_frac = 0.25)
```

## 5 Read the 2 µm bins

`sourceCreate()` sets up a `gDirSource`: a managed project directory
that holds the object on disk. `setArtifactDumpDir()` points the
expression and spatial writes at it.

``` r

# declare a Giotto directory backend to use
gdsrc <- GiottoDisk::sourceCreate(project_dir, type = "gDirSource")
# point data content writes to the backend's artifact subdirectory
GiottoDisk::setArtifactDumpDir(gdsrc)
```

[`createGiottoVisiumHDObjectBin()`](https://giottosuite.com/dev/reference/createGiottoVisiumHDObjectBin.md)
with `load_transcripts = TRUE` reads the 2 µm bins as points: one point
per bin with counts, kept on disk together with the bins’ gene counts.
No 2 µm spatial unit is created, because the points are summed into the
polygons below.

``` r

g <- createGiottoVisiumHDObjectBin(file.path(data_dir, "binned_outputs"),
    bin = 2,
    load_transcripts = TRUE, # the 2 um bins as points
    load_expression  = FALSE,
    load_spatlocs    = FALSE,
    load_metadata    = FALSE,
    backend = gdsrc          # creates the object as a backed project
)
g
```

    An object of class giotto 
    >Active feat_type:  rna
    dimensions    : 18982, NA (features, cells)
    [SUBCELLULAR INFO]
    features      : rna 
    [AGGREGATE INFO]
    attached images ------------------
    images      : image 


    Use objHistory() to see steps and params used

The bins are written, so the workers can go: the steps below run in this
session, and stopping the workers frees their memory.

``` r

future::plan(future::sequential)
```

## 6 Add your polygons

Any file
[`terra::vect()`](https://rspatial.github.io/terra/reference/vect.html)
reads works here (GeoJSON, shapefile, GeoPackage). Two things to check
for your own polygons:

- the ID column must be character; Space Ranger’s `cell_id` is an
  integer, so it is renamed like Space Ranger’s cell barcodes;
- the polygons must use the same coordinates as the bins. Space Ranger
  writes full-resolution pixels with y counting down, and Giotto’s
  Visium HD readers flip y to negative, so the polygons are flipped the
  same way.

``` r

sv <- terra::vect(polygons)
sv$cell_id <- sprintf("cellid_%09d-1", as.integer(sv$cell_id))

cells <- createGiottoPolygon(sv, name = "cell", verbose = FALSE)
cells <- flip(cells, y0 = 0)

# the polygon centroids become the spatial locations of the new unit
g <- setGiotto(g, cells, centroids_to_spatlocs = TRUE, verbose = FALSE)
cat(format(length(spatIDs(cells)), big.mark = ","), "polygons\n")
```

    220,704 polygons

The polygons over the H&E image, zoomed in:

``` r

sl <- getSpatialLocations(g, spat_unit = "cell", output = "data.table")
roi_x <- stats::median(sl$sdimx)
roi_y <- stats::median(sl$sdimy)
half <- 2200 # pixels; about 0.6 mm at 0.27 um per pixel

spatInSituPlotPoints(g,
    show_image = TRUE,
    feats = NULL,
    show_polygon = TRUE,
    polygon_feat_type = "cell",
    polygon_color = "yellow",
    polygon_alpha = 0,
    polygon_line_size = 0.2,
    xlim = c(roi_x - half, roi_x + half),
    ylim = c(roi_y - half, roi_y + half)
)
```

![](images/visiumhd_crc_own_polygons_giottodisk/01_polygons-roi.png)

The 2 µm bins of two marker genes in part of the same region: CEACAM5
marks tumor epithelium, MUC2 goblet cells.

``` r

spatInSituPlotPoints(g,
    feats = list(rna = c("CEACAM5", "MUC2")),
    feats_color_code = c(CEACAM5 = "orange", MUC2 = "cyan"),
    use_overlap = FALSE,
    point_size = 0.3,
    show_polygon = TRUE,
    polygon_feat_type = "cell",
    polygon_color = "grey60",
    polygon_alpha = 0,
    polygon_line_size = 0.1,
    xlim = c(roi_x - half / 3, roi_x + half / 3),
    ylim = c(roi_y - half / 3, roi_y + half / 3)
)
```

![](images/visiumhd_crc_own_polygons_giottodisk/02_bins-roi.png)

## 7 Aggregate

[`calculateOverlap()`](https://giotto-suite.github.io/GiottoClass/reference/calculateOverlap.html)
finds the polygon each 2 µm bin falls in, and
[`overlapToMatrix()`](https://giotto-suite.github.io/GiottoClass/reference/overlapToMatrix.html)
sums the bins’ counts per polygon into a new expression matrix for the
`cell` unit.

``` r

g <- calculateOverlap(g, spat_info = "cell", feat_info = "rna")
g <- overlapToMatrix(g, spat_info = "cell", feat_info = "rna", name = "raw")
g
```

    An object of class giotto 
    >Active spat_unit:  cell 
    >Active feat_type:  rna 
    dimensions    : 18982, 220704 (features, cells)
    [SUBCELLULAR INFO]
    polygons      : cell 
    features      : rna 
    [AGGREGATE INFO]
    expression -----------------------
      [cell][rna] raw
    spatial locations ----------------
      [cell] raw
    attached images ------------------
    images      : image 


    Use objHistory() to see steps and params used

``` r

# The return value is needed since saveGiotto makes changes during the write
g <- saveGiotto(g, name = "aggregated")
```

      backend : `gDirSource`
      path    : path/to/visiumhd_crc_polygons_project

## 8 Quality control and filtering

``` r

g <- addStatistics(g, spat_unit = "cell", expression_values = "raw")
cx <- pDataDT(g, spat_unit = "cell")
cat(sprintf("%s cells | median %d counts, %d features per cell\n",
    format(nrow(cx), big.mark = ","),
    median(cx$total_expr), median(cx$nr_feats))
)
```

    220,704 cells | median 779 counts, 590 features per cell

Because the polygons here are Space Ranger’s, the per-cell totals can be
checked against Space Ranger’s own cell matrix. They agree except for
bins on a cell boundary: here a bin goes to the polygon its center falls
in, while Space Ranger assigns bins with its own rule.

``` r

m_sr <- get10Xmatrix_h5(file.path(data_dir, "segmented_outputs",
                                  "raw_feature_cell_matrix.h5"))[[1]]
sr_total <- Matrix::colSums(m_sr)[cx$cell_ID]
cat(sprintf("%s of %s cells differ from Space Ranger's total; all counts: %s here, %s in Space Ranger\n",
    format(sum(cx$total_expr != sr_total), big.mark = ","),
    format(nrow(cx), big.mark = ","),
    format(sum(cx$total_expr), big.mark = ","),
    format(sum(sr_total), big.mark = ",")))
```

    2 of 220,704 cells differ from Space Ranger's total; all counts: 244,415,501 here, 244,415,408 in Space Ranger

``` r

g <- filterGiotto(g,
    spat_unit = "cell",
    expression_threshold   = 1,
    feat_det_in_min_cells  = 10,
    min_det_feats_per_cell = 50,
    verbose = FALSE
)
cat(sprintf("%s cells x %s features retained\n",
    format(length(spatIDs(g, spat_unit = "cell")), big.mark = ","),
    format(nrow(fDataDT(g, spat_unit = "cell")), big.mark = ","))
)
```

    218,779 cells x 18,847 features retained

## 9 Normalize, reduce and cluster

``` r

g <- normalizeGiotto(g,
    spat_unit = "cell",
    scalefactor = 1e4,
    logbase = exp(1),
    log_offset = 1,
    scale_feats = FALSE,
    scale_cells = FALSE,
    verbose = FALSE
)
g <- calculateHVF(g,
    spat_unit = "cell",
    method = "cov_loess",
    n_top_feats = 2000,
    verbose = FALSE
)
g <- runPCA(g,
    spat_unit = "cell",
    feats_to_use = "hvf",
    ncp = 50,
    scale_unit = TRUE,
    center = TRUE,
    verbose = FALSE
)
screePlot(g, spat_unit = "cell", ncp = 50)
```

![](images/visiumhd_crc_own_polygons_giottodisk/04_normalize.png)

The kNN network is built first.
[`runUMAP()`](https://giottosuite.com/dev/reference/runUMAP.md) then
reuses it instead of searching for neighbors again, and Leiden clusters
on the same network.

``` r

dims_to_use <- 1:15

g <- createNearestNetwork(g,
    spat_unit = "cell",
    type = "kNN",
    dimensions_to_use = dims_to_use,
    k = 30,
    engine = "hnsw",
    verbose = FALSE
)
g <- runUMAP(g,
    spat_unit = "cell",
    dimensions_to_use = dims_to_use,
    n_neighbors = 30,
    min_dist = 0.3,
    verbose = FALSE
)
g <- doLeidenCluster(g,
    spat_unit = "cell",
    nn_network_to_use = "kNN",
    network_name = "kNN.pca",
    resolution = 0.6,
    n_iterations = 20,
    objective_function = "modularity",
    verbose = FALSE
)
clusters <- GiottoUtils::mixedsort(unique(pDataDT(g, spat_unit = "cell")$leiden_clus))
cat(length(clusters), "clusters\n")
# one color per cluster, shared by the plots below
clus_colors <- stats::setNames(getDistinctColors(length(clusters)), clusters)

g <- saveGiotto(g, name = "clustered")
```

    21 clusters
      backend : `gDirSource`
      path    : path/to/visiumhd_crc_polygons_project

``` r

plotUMAP(g,
    spat_unit = "cell",
    cell_color = "leiden_clus",
    color_as_factor = TRUE,
    cell_color_code = clus_colors,
    point_border_stroke = 0,
    point_size = 0.1
)
```

![](images/visiumhd_crc_own_polygons_giottodisk/05_umap.png)

``` r

spatPlot2D(g,
    spat_unit = "cell",
    cell_color = "leiden_clus",
    color_as_factor = TRUE,
    cell_color_code = clus_colors,
    point_border_stroke = 0,
    point_size = 0.3,
    background_color = "black"
)
```

![](images/visiumhd_crc_own_polygons_giottodisk/06_spatial.png)

``` r

spatInSituPlotPoints(g,
    show_image = TRUE,
    feats = NULL,
    show_polygon = TRUE,
    polygon_feat_type = "cell",
    polygon_fill = "leiden_clus",
    polygon_fill_as_factor = TRUE,
    polygon_fill_code = clus_colors,
    polygon_line_size = 0.1,
    polygon_alpha = 0.6,
    xlim = c(roi_x - half, roi_x + half),
    ylim = c(roi_y - half, roi_y + half)
)
```

![](images/visiumhd_crc_own_polygons_giottodisk/07_roi.png)

The object is saved to the project directory and can be reloaded with
`loadGiotto(project_dir, name = "clustered")`.

The clustering uses the same settings as the [segmented
cells](https://giottosuite.com/dev/articles/visiumhd_crc_cells_giottodisk.md)
tutorial. Because the polygons here are Space Ranger’s cells, it gives
nearly the same clusters: an adjusted Rand index of 0.92 between the
two, with 96% of the cells in the matching cluster. The rest differ
because the neighbor search and Leiden start from random points.

## 10 Name the clusters with signatures

PAGE scores each cell for a short list of marker genes per cell type.
The same signatures are used in the [segmented
cells](https://giottosuite.com/dev/articles/visiumhd_crc_cells_giottodisk.md)
and [8 µm
bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
tutorials. Each cluster is named after the signature with the highest
mean score in its cells, a quick first annotation that the deconvolution
below uses. The scores are put on one scale first: signatures of rare
cell types, such as mast cells, otherwise reach higher scores than the
others.

``` r

signatures <- list(
    tumor_epithelium = c("CEACAM5", "CEACAM6", "EPCAM", "KRT20", "CDH17", "LGALS4"),
    goblet           = c("MUC2", "CLCA1", "SPINK4", "FCGBP", "ZG16", "TFF3"),
    enterocyte       = c("CA1", "CA2", "SLC26A3", "GUCA2A", "AQP8", "CA4"),
    fibroblast       = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "SFRP2"),
    smooth_muscle    = c("DES", "ACTG2", "MYH11", "CNN1", "SYNPO2"),
    endothelial      = c("PECAM1", "VWF", "CDH5", "PLVAP", "RAMP2"),
    plasma_B         = c("JCHAIN", "IGHA1", "MZB1", "IGKC", "CD79A"),
    T_cell           = c("CD3E", "CD3D", "CD2", "TRAC", "CD247"),
    myeloid          = c("CD68", "CD163", "C1QA", "C1QB", "LYZ", "AIF1"),
    mast             = c("TPSAB1", "CPA3", "MS4A2", "KIT", "HDC"),
    neutrophil       = c("S100A8", "S100A9", "CXCL8", "FCGR3B", "CSF3R", "G0S2")
)
sign_matrix <- makeSignMatrixPAGE(names(signatures), signatures)

g <- runPAGEEnrich(g,
    spat_unit = "cell",
    sign_matrix = sign_matrix,
    expression_values = "normalized",
    min_overlap_genes = 3,
    verbose = FALSE
)
```

``` r

page_scores <- getSpatialEnrichment(g, spat_unit = "cell", name = "PAGE",
    output = "data.table")
scored <- setdiff(names(page_scores), "cell_ID")
page <- merge(page_scores,
    pDataDT(g, spat_unit = "cell")[, .(cell_ID, leiden_clus)], by = "cell_ID")
# one scale for all signatures: z-score each one across the cells
page[, (scored) := lapply(.SD, function(x) as.numeric(scale(x))), .SDcols = scored]
page_mean <- page[, lapply(.SD, mean), by = "leiden_clus", .SDcols = scored]
page_mean[, cell_type := scored[max.col(as.matrix(.SD), "first")],
    .SDcols = scored]
cluster_types <- page_mean[order(leiden_clus), .(leiden_clus, cell_type)]
cluster_types

cell_types <- merge(page[, .(cell_ID, leiden_clus)], cluster_types,
    by = "leiden_clus")
g <- addCellMetadata(g,
    spat_unit = "cell",
    new_metadata = cell_types[, .(cell_ID, cell_type)],
    by_column = TRUE,
    column_cell_ID = "cell_ID"
)
# one color per cell type, shared by the plots below
type_colors <- c(
    tumor_epithelium = "#d62728", goblet = "#ff7f0e", enterocyte = "#ffbb78",
    fibroblast = "#2ca02c", smooth_muscle = "#98df8a", endothelial = "#17becf",
    plasma_B = "#1f77b4", T_cell = "#aec7e8", myeloid = "#9467bd",
    mast = "#e377c2", neutrophil = "#bcbd22"
)
```

        leiden_clus        cell_type
              <num>           <char>
     1:           1 tumor_epithelium
     2:           2 tumor_epithelium
     3:           3       neutrophil
     4:           4 tumor_epithelium
     5:           5 tumor_epithelium
     6:           6      endothelial
     7:           7          myeloid
     8:           8 tumor_epithelium
     9:           9 tumor_epithelium
    10:          10 tumor_epithelium
    11:          11         plasma_B
    12:          12       fibroblast
    13:          13             mast
    14:          14 tumor_epithelium
    15:          15       neutrophil
    16:          16 tumor_epithelium
    17:          17 tumor_epithelium
    18:          18           goblet
    19:          19       enterocyte
    20:          20           goblet
    21:          21    smooth_muscle

Most clusters are tumor epithelium, as in the segmented cells tutorial.
Each of the others matches one signature; the two neutrophil clusters
correspond to the neutrophil clusters of the cluster tree there.

## 11 Re-aggregate into a grid

Any set of polygons can be aggregated from the same 2 µm bins, not only
cells.
[`tessellate()`](https://giotto-suite.github.io/GiottoClass/reference/tessellate.html)
makes a grid of hexagons (or squares or triangles) over the bins. Each
grid becomes a new spatial unit next to `cell`, so the bins can be
re-aggregated at any size without reading the data again.

Space Ranger records the pixel size, so the grid can be set in µm.
`shape_size` is the width of one hexagon, in the same pixel units as the
bins:

``` r

scalefactors <- jsonlite::fromJSON(file.path(
    data_dir, "binned_outputs", "square_002um", "spatial", "scalefactors_json.json"
))
um_to_px <- 1 / scalefactors$microns_per_pixel
```

``` r

bins_ext <- ext(getFeatureInfo(g, feat_type = "rna", return_giottoPoints = TRUE))

for (size_um in c(20, 50)) {
    unit <- paste0("hex", size_um)
    hex <- tessellate(
        extent = bins_ext,
        shape = "hexagon",
        shape_size = size_um * um_to_px,
        name = unit
    )
    g <- setGiotto(g, hex, centroids_to_spatlocs = TRUE, verbose = FALSE)
    g <- calculateOverlap(g, spat_info = unit, feat_info = "rna")
    g <- overlapToMatrix(g, spat_info = unit, feat_info = "rna", name = "raw")
    g <- normalizeGiotto(g,
        spat_unit = unit,
        scale_feats = FALSE,
        scale_cells = FALSE,
        verbose = FALSE
    )
    cat(unit, ":", format(length(spatIDs(g, spat_unit = unit)), big.mark = ","),
        "hexagons\n")
}
```

    hex20 : 132,353 hexagons
    hex50 : 21,060 hexagons

The extent comes from the bins rather than from `g`, because the extent
of `g` also covers the whole H&E image.

MUC2 in the cells and in both grids, in the zoom region from above:

``` r

for (unit in c("cell", "hex20", "hex50")) {
    print(spatInSituPlotPoints(g,
        show_image = TRUE,
        feats = NULL,
        show_polygon = TRUE,
        polygon_feat_type = unit,
        polygon_fill = "MUC2",
        expression_values = "normalized",
        polygon_fill_as_factor = FALSE,
        polygon_fill_gradient_style = "sequential",
        polygon_line_size = 0.1,
        polygon_alpha = 0.8,
        xlim = c(roi_x - half, roi_x + half),
        ylim = c(roi_y - half, roi_y + half),
        show_plot = FALSE,
        return_plot = TRUE
    ) + ggplot2::ggtitle(paste("MUC2,", unit)))
}
```

![](images/visiumhd_crc_own_polygons_giottodisk/08_grid-roi.png)![](images/visiumhd_crc_own_polygons_giottodisk/09_grid-roi.png)![](images/visiumhd_crc_own_polygons_giottodisk/10_grid-roi.png)

## 12 Deconvolve the grid

A 50 µm hexagon holds several cells. spatialDWLS estimates the share of
each cell type in each hexagon from a reference: the mean expression of
each cell type. Here the reference comes from the cells in the same
object, named above, so no separate single-cell dataset is needed. **If
you use it, please cite the original paper:** Dong and Yuan, *Genome
Biology* 22, 145 (2021).

The reference uses the signature genes. They are few, so their
expression is read into memory;
[`expm1()`](https://rdrr.io/r/base/Log.html) undoes the log of the
normalized values. Cell types with less than 1% of the cells are left
out: here that is the small enterocyte cluster, whose profile on these
genes is too close to tumor epithelium for DWLS to tell them apart.

``` r

cell_meta <- pDataDT(g, spat_unit = "cell")
type_share <- prop.table(table(cell_meta$cell_type))
ref_types <- names(type_share)[type_share >= 0.01]

sign_genes <- intersect(unlist(signatures[ref_types]),
    fDataDT(g, spat_unit = "cell")$feat_ID)
cell_expr <- getExpression(g, spat_unit = "cell", values = "normalized",
    output = "exprObj")[]
ref <- as(cell_expr[sign_genes, ], "dgCMatrix")
ref@x <- expm1(ref@x)

ref_cell_types <- cell_meta$cell_type[match(colnames(ref), cell_meta$cell_ID)]
in_ref <- ref_cell_types %in% ref_types
dwls_matrix <- makeSignMatrixDWLSfromMatrix(ref[, in_ref],
    sign_gene = sign_genes,
    cell_type_vector = ref_cell_types[in_ref]
)
```

spatialDWLS first clusters the hexagons and uses the clusters to choose
the likely cell types per hexagon, so the hexagons get their own quick
clustering:

``` r

g <- calculateHVF(g, spat_unit = "hex50", method = "cov_loess",
    n_top_feats = 2000, show_plot = FALSE, verbose = FALSE)
g <- runPCA(g, spat_unit = "hex50", feats_to_use = "hvf", ncp = 30,
    verbose = FALSE)
g <- createNearestNetwork(g, spat_unit = "hex50", type = "kNN",
    dimensions_to_use = 1:15, k = 15, verbose = FALSE)
g <- doLeidenCluster(g, spat_unit = "hex50", nn_network_to_use = "kNN",
    network_name = "kNN.pca", resolution = 0.4, verbose = FALSE)
```

``` r

g <- runDWLSDeconv(g,
    spat_unit = "hex50",
    sign_matrix = dwls_matrix,
    expression_values = "normalized",
    logbase = exp(1), # normalizeGiotto() above used the natural log
    cluster_column = "leiden_clus"
)
dwls <- getSpatialEnrichment(g, spat_unit = "hex50", name = "DWLS",
    output = "data.table")
types <- setdiff(names(dwls), "cell_ID")
dwls[, top_type := types[max.col(as.matrix(.SD), "first")], .SDcols = types]
g <- addCellMetadata(g,
    spat_unit = "hex50",
    new_metadata = dwls[, .(cell_ID, dwls_top = top_type)],
    by_column = TRUE,
    column_cell_ID = "cell_ID"
)
# hexagons with too few counts get no estimate
cat(sum(is.na(dwls[[types[1]]])), "of", nrow(dwls), "hexagons without an estimate\n")
round(colMeans(dwls[, ..types], na.rm = TRUE), 3)
```

    408 of 21060 hexagons without an estimate
    tumor_epithelium       neutrophil      endothelial          myeloid         plasma_B       fibroblast             mast           goblet 
               0.456            0.020            0.049            0.075            0.088            0.176            0.004            0.061 
       smooth_muscle 
               0.070

408 hexagons have too few counts for an estimate. Over the others, tumor
epithelium makes up 46% of the average hexagon, close to its 44% share
of the cells. The shares are per hexagon, not per cell, so areas with
few cells weigh more than their cell count: fibroblasts make up 18% of
the average hexagon, but 7% of the cells.

Each hexagon colored by its largest cell type, next to the cells’ types,
in the zoom region:

``` r

for (unit in c("cell", "hex50")) {
    print(spatInSituPlotPoints(g,
        show_image = FALSE,
        feats = NULL,
        show_polygon = TRUE,
        polygon_feat_type = unit,
        polygon_fill = if (unit == "cell") "cell_type" else "dwls_top",
        polygon_fill_as_factor = TRUE,
        polygon_fill_code = type_colors,
        polygon_line_size = 0.1,
        polygon_alpha = 1,
        background_color = "black",
        xlim = c(roi_x - half, roi_x + half),
        ylim = c(roi_y - half, roi_y + half),
        show_plot = FALSE,
        return_plot = TRUE
    ) + ggplot2::ggtitle(unit))
}
```

![](images/visiumhd_crc_own_polygons_giottodisk/11_dwls-roi.png)![](images/visiumhd_crc_own_polygons_giottodisk/12_dwls-roi.png)

The share of tumor epithelium in each hexagon, over the whole section:

``` r

spatCellPlot2D(g,
    spat_unit = "hex50",
    spat_enr_names = "DWLS",
    cell_annotation_values = "tumor_epithelium",
    gradient_style = "sequential",
    point_size = 0.6,
    point_border_stroke = 0,
    background_color = "black"
)
```

![](images/visiumhd_crc_own_polygons_giottodisk/13_dwls-tumor.png)

``` r

g <- saveGiotto(g, name = "grid")
```

      backend : `gDirSource`
      path    : path/to/visiumhd_crc_polygons_project

## 13 Compare with the other Visium HD tutorials

The polygons here are Space Ranger’s cells, so the [segmented
cells](https://giottosuite.com/dev/articles/visiumhd_crc_cells_giottodisk.md)
tutorial analyzes the same cells, names them with a cluster tree instead
of the signatures, and goes on to spatial domains and cell-cell
interactions. The [8 µm
bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
tutorial scores the same signatures on Space Ranger’s 8 µm grid. All
three zoom into the same region, so their figures can be compared side
by side.

## 14 Further reading

- [Visium HD colorectal cancer: segmented
  cells](https://giottosuite.com/dev/articles/visiumhd_crc_cells_giottodisk.md),
  with cell typing from a cluster tree
- [Visium HD colorectal cancer: 8 µm
  bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
- The in-memory [Visium HD colorectal cancer
  tutorial](https://giottosuite.com/dev/articles/VisiumHD_Human_Colorectal_Cancer.md),
  which also finds spatially variable genes and co-expression modules on
  a hexagon grid

## 15 Run time and memory

How long each section of this tutorial took and the most memory it used,
on an Apple M4 Max with 16 cores and 128 GB of memory, with 8 workers
and GiottoDisk told that 64 GB is free, so it reads the data in the
windows it would use on a 64 GB computer. About 5 minutes in total.

![](images/visiumhd_crc_own_polygons_giottodisk/14_runcost.png)

Memory is what macOS counts for the R session and its workers together
(the Memory column of Activity Monitor), sampled once a second; each bar
is the highest value during that section. The 64 GB is the memory
GiottoDisk sizes its reads to; nothing caps the memory of the processes
themselves. Fewer workers in [Setup](#setup) lower it.

Time and memory per section

| Section                    |    Time | Memory |
|:---------------------------|--------:|-------:|
| Read the 2 µm bins         |    33 s |  18 GB |
| Add your polygons          |    11 s | 6.8 GB |
| Aggregate                  |    24 s |  12 GB |
| QC and filtering           |    19 s |  12 GB |
| Normalize, reduce, cluster | 1.4 min |  12 GB |
| Name the clusters          |    22 s |  13 GB |
| Hexagon grid               |    34 s |  13 GB |
| Deconvolve the grid        |    58 s | 7.6 GB |

## 16 Session info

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
    [1] GiottoDisk_0.0.0.8 Giotto_4.3.9       GiottoClass_0.8.0  arrow_26.0.1.1    

    loaded via a namespace (and not attached):
      [1] DBI_1.3.0                   colorRamp2_0.1.0            rlang_1.3.0                 magrittr_2.0.5             
      [5] otel_0.2.0                  GiottoUtils_0.2.12          matrixStats_1.5.0           compiler_4.5.3             
      [9] vctrs_0.7.3                 hdf5r_1.3.12                quadprog_1.5-8              wk_0.9.5                   
     [13] pkgconfig_2.0.3             SpatialExperiment_1.20.0    fastmap_1.2.0               dbplyr_2.5.2               
     [17] backports_1.5.0             magick_2.9.1                XVector_0.50.0              labeling_0.4.3             
     [21] rmarkdown_2.31              ps_1.9.1                    purrr_1.2.2                 bit_4.6.0                  
     [25] xfun_0.57                   bluster_1.20.0              cachem_1.1.0                beachmat_2.26.0            
     [29] jsonlite_2.0.0              blob_1.3.0                  DelayedArray_0.36.0         BiocParallel_1.44.0        
     [33] terra_1.9-11                irlba_2.3.7                 parallel_4.5.3              cluster_2.1.8.2            
     [37] R6_2.6.1                    bslib_0.10.0                RColorBrewer_1.1-3          parallelly_1.47.0          
     [41] GenomicRanges_1.62.1        jquerylib_0.1.4             scattermore_1.2             Rcpp_1.1.1                 
     [45] Seqinfo_1.0.0               assertthat_0.2.1            SummarizedExperiment_1.40.0 knitr_1.51                 
     [49] future.apply_1.20.2         R.utils_2.13.0              IRanges_2.44.0              Matrix_1.7-5               
     [53] igraph_2.3.4                tidyselect_1.2.1            dichromat_2.0-0.1           abind_1.4-8                
     [57] yaml_2.3.12                 codetools_0.2-20            processx_3.8.6              listenv_0.10.1             
     [61] lattice_0.22-9              tibble_3.3.1                withr_3.0.3                 Biobase_2.70.0             
     [65] S7_0.2.1                    spatialDWLS_0.1.1           evaluate_1.0.5              future_1.70.0              
     [69] pillar_1.11.1               MatrixGenerics_1.22.0       checkmate_2.3.4             stats4_4.5.3               
     [73] GiottoKernels_0.3.0         dbscan_1.2.4                plotly_4.12.0               generics_0.1.4             
     [77] RcppHNSW_0.6.0              nanoarrow_0.9.0             S4Vectors_0.48.0            ggplot2_4.0.2              
     [81] scales_1.4.0                gtools_3.9.5                globals_0.19.1              glue_1.8.1                 
     [85] lazyeval_0.2.2              tools_4.5.3                 GiottoVisuals_0.2.16        tilework_1.0.0             
     [89] BiocNeighbors_2.4.0         data.table_1.18.6.1         ScaledMatrix_1.18.0         cowplot_1.2.0              
     [93] grid_4.5.3                  tidyr_1.3.2                 colorspace_2.1-2            SingleCellExperiment_1.32.0
     [97] duckdb_1.5.1                BiocSingular_1.26.1         cli_3.6.6                   rsvd_1.0.5                 
    [101] S4Arrays_1.10.1             viridisLite_0.4.3           dplyr_1.2.0                 uwot_0.2.4                 
    [105] gtable_0.3.6                R.methodsS3_1.8.2           sass_0.4.10                 digest_0.6.39              
    [109] progressr_0.18.0            BiocGenerics_0.56.0         SparseArray_1.10.9          ggrepel_0.9.8              
    [113] rjson_0.2.23                htmlwidgets_1.6.4           farver_2.1.2                R.oo_1.27.1                
    [117] htmltools_0.5.9             lifecycle_1.0.5             httr_1.4.8                  bit64_4.8.6
