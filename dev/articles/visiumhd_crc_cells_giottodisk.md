# Visium HD Human Colorectal Cancer: Segmented Cells

## 1 Overview

This tutorial starts from the cells that Space Ranger segmented. It
reads them into an on-disk GiottoDisk project, clusters them, and names
the clusters with a cluster tree, following [Cell typing with a cluster
tree](https://giottosuite.com/dev/articles/cell_typing_cluster_tree.md).
It then looks at the tissue’s spatial organization: spatially variable
genes, signature enrichment, spatial domains and the cell types that sit
next to each other. The whole tutorial took about 6 minutes with 8
parallel workers; [Run time and memory](#run-time-and-memory) shows the
time and memory of each step.

On a disk-backed object the expression matrix and the cell and nucleus
polygons live as parquet files in a project directory, so the same
Giotto commands run on data larger than memory. Two related tutorials
start from the [8 µm
bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
and from [the 2 µm bins and your own
polygons](https://giottosuite.com/dev/articles/visiumhd_crc_own_polygons_giottodisk.md).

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
processed with Space Ranger 4.0.1. Space Ranger 4 finds the nuclei in
the H&E image and expands each nucleus by a fixed distance to outline
its cell; no other stain is used. Each 2 µm bin is then assigned to the
cell it falls in, giving a cell by gene matrix and the cell and nucleus
outlines.

### 3.1 Download links

`curl` links from 10x Genomics

    base=https://cf.10xgenomics.com/samples/spatial-exp/4.0.1/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer
    mkdir outs && cd outs
    curl -O ${base}_segmented_outputs.tar.gz   # 9.5 GB
    tar -xzf Visium_HD_Human_Colon_Cancer_segmented_outputs.tar.gz

  

This gives `outs/segmented_outputs/`: the cell matrix, the cell and
nucleus `.geojson` outlines and the `spatial/` images.

## 4 Setup

``` r

library(arrow) # this must be libraried before terra or GiottoClass
library(Giotto)
library(GiottoDisk)

data_dir    <- "path/to/outs"
project_dir <- "path/to/visiumhd_crc_cells_project"

# set an appropriate amount of parallel workers for your computer
future::plan(future::multisession, workers = 8)
```

## 5 Read the data

`sourceCreate()` sets up a `gDirSource`: a managed project directory
that holds the object on disk. `setArtifactDumpDir()` points the
expression and spatial writes at it.

``` r

# declare a Giotto directory backend to use
gdsrc <- GiottoDisk::sourceCreate(project_dir, type = "gDirSource")
# point data content writes to the backend's artifact subdirectory
GiottoDisk::setArtifactDumpDir(gdsrc)
```

[`createGiottoVisiumHDObjectCell()`](https://giottosuite.com/dev/reference/createGiottoVisiumHDObjectCell.md)
reads the segmented outputs: the cell matrix, the cell and nucleus
polygons, and the H&E image. Passing the backend to `backend` creates
the object as a disk-backed project.

``` r

g <- createGiottoVisiumHDObjectCell(file.path(data_dir, "segmented_outputs"),
    backend = gdsrc # creates the object as a backed project
)
g
```

    An object of class giotto 
    >Active spat_unit:  cell 
    >Active feat_type:  rna 
    dimensions    : 18980, 220704 (features, cells)
    [SUBCELLULAR INFO]
    polygons      : cell nucleus 
    [AGGREGATE INFO]
    expression -----------------------
      [cell][rna] raw
    spatial locations ----------------
      [cell] raw
      [nucleus] raw
    attached images ------------------
    images      : image 


    Use objHistory() to see steps and params used

The expression matrix and the polygons are disk stores:

``` r

class(getExpression(g, output = "exprObj")[])
class(getPolygonInfo(g, "cell", return_giottoPolygon = TRUE)[])
```

    [1] "parquetExprStore"
    attr(,"package")
    [1] "GiottoDisk"
    [1] "parquetGeomStore"
    attr(,"package")
    [1] "GiottoDisk"

### 5.1 Save

Backed Giotto projects write named snapshots of the analysis state to
the project directory, which can be treated as checkpoints.

``` r

# The return value is needed since saveGiotto makes changes during the write
g <- saveGiotto(g, name = "ingest")
```

      backend : `gDirSource`
      path    : path/to/visiumhd_crc_cells_project

## 6 Quality control and filtering

``` r

g <- addStatistics(g, expression_values = "raw")
cx <- pDataDT(g)
cat(sprintf("%s cells | median %d counts, %d features per cell\n",
    format(nrow(cx), big.mark = ","),
    median(cx$total_expr), median(cx$nr_feats))
)
```

    220,704 cells | median 779 counts, 590 features per cell

``` r

g <- filterGiotto(g,
    expression_threshold   = 1,
    feat_det_in_min_cells  = 10,
    min_det_feats_per_cell = 50,
    verbose = FALSE
)
cat(sprintf("%s cells x %s features retained\n",
    format(length(spatIDs(g)), big.mark = ","),
    format(nrow(fDataDT(g)), big.mark = ","))
)
```

    218,779 cells x 18,847 features retained

## 7 Normalize and select features

``` r

g <- normalizeGiotto(g,
    scalefactor = 1e4,
    logbase = exp(1),
    log_offset = 1,
    scale_feats = FALSE,
    scale_cells = FALSE,
    verbose = FALSE
)
g <- calculateHVF(g,
    method = "cov_loess",
    n_top_feats = 2000,
    verbose = FALSE
)
```

## 8 Dimension reduction

``` r

g <- runPCA(g,
    feats_to_use = "hvf",
    ncp = 50,
    scale_unit = TRUE,
    center = TRUE,
    verbose = FALSE
)
screePlot(g, ncp = 50)
```

![](images/visiumhd_crc_cells_giottodisk/02_pca.png)

The scree plot flattens after about 15 PCs, so those are used below.

## 9 Clustering

The kNN network is built first.
[`runUMAP()`](https://giottosuite.com/dev/reference/runUMAP.md) then
reuses it instead of searching for neighbors again, and Leiden clusters
on the same network. The resolution is set on the high side: the cluster
tree below groups the clusters again, so it is better to split too much
than too little.

``` r

dims_to_use <- 1:15

g <- createNearestNetwork(g,
    type = "kNN",
    dimensions_to_use = dims_to_use,
    k = 30,
    engine = "hnsw",
    verbose = FALSE
)
g <- runUMAP(g,
    dimensions_to_use = dims_to_use,
    n_neighbors = 30,
    min_dist = 0.3,
    verbose = FALSE
)
g <- doLeidenCluster(g,
    nn_network_to_use = "kNN",
    network_name = "kNN.pca",
    resolution = 0.6,
    n_iterations = 20,
    objective_function = "modularity",
    verbose = FALSE
)
table(pDataDT(g)$leiden_clus)
clusters <- GiottoUtils::mixedsort(unique(as.character(pDataDT(g)$leiden_clus)))
# one color per cluster, shared by the plots below
clus_colors <- stats::setNames(getDistinctColors(length(clusters)), clusters)

g <- saveGiotto(g, name = "clustered")
```


        1     2     3     4     5     6     7     8     9    10    11    12    13    14    15    16    17    18    19    20    21 
    11362 10806  6976  7670 14623  4165  3784 17228 31940 26600 17560  9043  7215  3804  8726  3679  3159   543  4065 14766 11065
      backend : `gDirSource`
      path    : path/to/visiumhd_crc_cells_project

``` r

plotUMAP(g,
    cell_color = "leiden_clus",
    color_as_factor = TRUE,
    cell_color_code = clus_colors,
    point_border_stroke = 0,
    point_size = 0.1
)
```

![](images/visiumhd_crc_cells_giottodisk/03_umap.png)

``` r

spatPlot2D(g,
    cell_color = "leiden_clus",
    color_as_factor = TRUE,
    cell_color_code = clus_colors,
    point_border_stroke = 0,
    point_size = 0.3,
    background_color = "black"
)
```

![](images/visiumhd_crc_cells_giottodisk/04_spatial-clusters.png)

## 10 Cell typing with a cluster tree

The steps below follow [Cell typing with a cluster
tree](https://giottosuite.com/dev/articles/cell_typing_cluster_tree.md),
which explains each of them in more detail.

### 10.1 Build the cluster tree

``` r

CLUS <- "leiden_clus"
hvf  <- fDataDT(g)[hvf == "yes"]$feat_ID

tree <- calculateClusterTree(g,
    cluster_column = CLUS,
    feats = hvf,
    cor = "pearson",
    distance = "average"
)
plot(tree, hang = -1)
```

![](images/visiumhd_crc_cells_giottodisk/05_tree.png)

### 10.2 Markers

``` r

mk <- findMarkers_one_vs_all(g,
    method = "scran",
    cluster_column = CLUS,
    min_feats = 10,
    verbose = FALSE
)
gi <- findGiniMarkers_one_vs_all(g,
    cluster_column = CLUS,
    min_feats = 10,
    verbose = FALSE
)
nm <- findClusterTreeMarkers(g,
    cluster_column = CLUS,
    tree = tree,
    method = "scran",
    verbose = FALSE
)
```

### 10.3 Assemble the annotation prompt

[`writeClusterTreeQuery()`](https://giottosuite.com/dev/reference/writeClusterTreeQuery.md)
writes the tree, the per-cluster markers and the markers of each split
into one prompt for a language model, together with a description of the
sample.

``` r

prompt_file <- file.path(tempdir(), "visiumhd_crc_celltyping_prompt.txt")

q <- writeClusterTreeQuery(g,
    cluster_column = CLUS,
    tree = tree,
    markers = mk,
    gini_markers = gi,
    node_markers = nm,
    context = list(
        tissue = "human colon",
        disease = "colorectal adenocarcinoma",
        assay = "Visium HD whole-transcriptome probe panel, FFPE section, segmented cells"
    ),
    file_name = prompt_file
)
cat(length(q), "lines\n")
```

    354 lines

### 10.4 Apply the annotation

The model answers with a label for each cluster and for each node of the
tree, saved here as `crc_cell_types.json`. Check the answer against the
markers above before using it. Ten clusters carry the tumor epithelial
markers (CEACAM5, CEACAM6, EPCAM) and are flagged as low specificity.
Most of them correlate with a neighboring cell type, because segmented
cells on Visium HD pick up counts from the cells around them, so they
are named by the signal they share.

`crc_cell_types.json`

    {
      "nodes": [
        {
          "node": 20,
          "short": "all cells",
          "label": "all cells"
        },
        {
          "node": 19,
          "short": "main tissue",
          "label": "main tissue compartments"
        },
        {
          "node": 5,
          "short": "surface tumor epithelium",
          "label": "KRT20+ surface-like tumor epithelium and colonocytes"
        },
        {
          "node": 13,
          "short": "inflamed tumor",
          "label": "tumor epithelium with neutrophils and erythrocytes"
        },
        {
          "node": 1,
          "short": "tumor and neutrophils",
          "label": "tumor epithelium and neutrophils"
        },
        {
          "node": 18,
          "short": "mucosa, tumor and stroma",
          "label": "mucosa, tumor, stroma and immune cells"
        },
        {
          "node": 9,
          "short": "secretory and REG3A+ epithelium",
          "label": "secretory and REG3A+ epithelium"
        },
        {
          "node": 3,
          "short": "secretory epithelium",
          "label": "secretory epithelium of the normal mucosa"
        },
        {
          "node": 17,
          "short": "tumor, stroma and muscle",
          "label": "tumor, stroma, immune cells and smooth muscle"
        },
        {
          "node": 2,
          "short": "smooth muscle niche",
          "label": "smooth muscle and adjacent tumor cells"
        },
        {
          "node": 16,
          "short": "tumor and microenvironment",
          "label": "tumor epithelium and its microenvironment"
        },
        {
          "node": 15,
          "short": "tumor, immune and stroma",
          "label": "tumor epithelium mixed with immune and stromal cells"
        },
        {
          "node": 12,
          "short": "tumor and immune cells",
          "label": "tumor epithelium and immune cells"
        },
        {
          "node": 10,
          "short": "tumor and plasma/mast cells",
          "label": "tumor epithelium, plasma cells and mast cells"
        },
        {
          "node": 6,
          "short": "plasma and mast cells",
          "label": "plasma cells and mast cells"
        },
        {
          "node": 11,
          "short": "tumor and macrophages",
          "label": "tumor epithelium and macrophages"
        },
        {
          "node": 7,
          "short": "macrophage niche",
          "label": "macrophages and adjacent tumor cells"
        },
        {
          "node": 14,
          "short": "tumor stroma",
          "label": "fibroblasts, endothelium and adjacent tumor cells"
        },
        {
          "node": 4,
          "short": "vascular niche",
          "label": "endothelial cells and adjacent tumor cells"
        },
        {
          "node": 8,
          "short": "fibroblast niche",
          "label": "cancer-associated fibroblasts and adjacent tumor cells"
        }
      ],
      "clusters": [
        {
          "cluster": "1",
          "cell_type": "tumor epithelium, KRT20+ surface-like",
          "confidence": "medium",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "KRT20",
            "DUOX2",
            "LCN2",
            "CXCL8"
          ],
          "merge_with": null
        },
        {
          "cluster": "2",
          "cell_type": "tumor epithelium, neutrophil-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "EPCAM",
            "LCN2",
            "CXCL8"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "3",
          "cell_type": "tumor epithelium",
          "confidence": "medium",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "MUC12",
            "EPCAM",
            "KRT8",
            "KRT18"
          ],
          "merge_with": null
        },
        {
          "cluster": "4",
          "cell_type": "tumor epithelium, fibroblast-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "EPCAM",
            "COL1A1",
            "COL3A1"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "5",
          "cell_type": "cancer-associated fibroblasts",
          "confidence": "high",
          "markers": [
            "COL1A1",
            "COL3A1",
            "THBS2",
            "COL10A1",
            "COMP",
            "COL11A1",
            "SFRP4"
          ],
          "merge_with": null
        },
        {
          "cluster": "6",
          "cell_type": "neutrophils",
          "confidence": "high",
          "markers": [
            "CXCL8",
            "S100A8",
            "S100A9",
            "CSF3R",
            "IL1B",
            "G0S2",
            "AQP9"
          ],
          "merge_with": null
        },
        {
          "cluster": "7",
          "cell_type": "tumor epithelium, smooth muscle-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "EPCAM",
            "TAGLN",
            "DES"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "8",
          "cell_type": "endothelial cells",
          "confidence": "medium",
          "markers": [
            "PECAM1",
            "VWF",
            "PLVAP",
            "AQP1",
            "ENG",
            "ACKR1"
          ],
          "merge_with": null
        },
        {
          "cluster": "9",
          "cell_type": "macrophages",
          "confidence": "medium",
          "markers": [
            "CD74",
            "LYZ",
            "C1QA",
            "C1QB",
            "C1QC",
            "MMP12",
            "CCL18"
          ],
          "merge_with": null
        },
        {
          "cluster": "10",
          "cell_type": "tumor epithelium, plasma cell-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "MUC12",
            "EPCAM"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "11",
          "cell_type": "plasma cells",
          "confidence": "high",
          "markers": [
            "JCHAIN",
            "IGKC",
            "IGHA1",
            "MZB1",
            "XBP1",
            "TXNDC5"
          ],
          "merge_with": null
        },
        {
          "cluster": "12",
          "cell_type": "tumor epithelium, macrophage-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "EPCAM",
            "CD74"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "13",
          "cell_type": "tumor epithelium, endothelium-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "EPCAM",
            "PECAM1"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "14",
          "cell_type": "mast cells",
          "confidence": "high",
          "markers": [
            "TPSAB1",
            "TPSB2",
            "CPA3",
            "KIT",
            "MS4A2",
            "HDC"
          ],
          "merge_with": null
        },
        {
          "cluster": "15",
          "cell_type": "tumor epithelium, immune-mixed",
          "confidence": "low",
          "markers": [
            "CEACAM5",
            "CEACAM6",
            "MUC12",
            "EPCAM"
          ],
          "merge_with": "3"
        },
        {
          "cluster": "16",
          "cell_type": "erythrocytes",
          "confidence": "high",
          "markers": [
            "HBB",
            "HBA1",
            "HBA2",
            "HBD"
          ],
          "merge_with": null
        },
        {
          "cluster": "17",
          "cell_type": "enteroendocrine cells",
          "confidence": "high",
          "markers": [
            "CHGA",
            "CHGB",
            "TPH1",
            "PYY"
          ],
          "merge_with": null
        },
        {
          "cluster": "18",
          "cell_type": "colonocytes, SLC26A3+",
          "confidence": "medium",
          "markers": [
            "SLC26A3",
            "FABP1",
            "CEACAM5"
          ],
          "merge_with": null
        },
        {
          "cluster": "19",
          "cell_type": "tumor epithelium, REG3A+",
          "confidence": "low",
          "markers": [
            "CEACAM6",
            "MYC",
            "LAPTM4B",
            "KLF5",
            "REG3A"
          ],
          "merge_with": null
        },
        {
          "cluster": "20",
          "cell_type": "goblet and crypt epithelium",
          "confidence": "high",
          "markers": [
            "MUC2",
            "FCGBP",
            "CLCA1",
            "PIGR",
            "OLFM4",
            "TFF3"
          ],
          "merge_with": null
        },
        {
          "cluster": "21",
          "cell_type": "smooth muscle",
          "confidence": "high",
          "markers": [
            "DES",
            "TAGLN",
            "MYH11",
            "ACTG2",
            "CNN1"
          ],
          "merge_with": null
        }
      ]
    }

  

[`annotateClusterTree()`](https://giottosuite.com/dev/reference/annotateClusterTree.md)
turns the tree into cell type columns at several levels of detail: `k`
is the number of groups at each level. Annotating the tree at 5, 10, 15
and 20 groups shows how the broad compartments split into cell types and
niches further down the tree.

``` r

labels_json <- "crc_cell_types.json" # the model's answer, saved as a file
ans <- jsonlite::fromJSON(labels_json, simplifyVector = FALSE)

labels <- list(
    clusters = stats::setNames(
        vapply(ans$clusters, function(x) x$cell_type, ""),
        vapply(ans$clusters, function(x) as.character(x$cluster), "")
    ),
    nodes = stats::setNames(
        vapply(ans$nodes, function(x) x$short, ""),
        vapply(ans$nodes, function(x) as.character(x$node), "")
    )
)
lvls <- GiottoUtils::mixedsort(unique(as.character(pDataDT(g)[[CLUS]])))

g <- annotateClusterTree(g,
    tree = tree,
    labels = labels,
    cluster_column = CLUS,
    k = c(5, 10, 15, 20, length(lvls))
)
table(g$cell_types_k5)
```


                     inflamed tumor secretory and REG3A+ epithelium             smooth muscle niche        surface tumor epithelium 
                              18650                           21990                           14849                           11905 
         tumor and microenvironment 
                             151385

``` r

GiottoVisuals::plotClusterTree(g,
    cluster_column = CLUS,
    tree = tree,
    labels = labels,
    k = c(5, 10, 15, 20),
    gini_markers = gi,
    node_labels = FALSE
)
```

![](images/visiumhd_crc_cells_giottodisk/06_tree-annotated.png)

`k` sets the number of groups. The tree can also be cut by how different
the clusters are: with `h`, clusters that are more than that fraction
dissimilar (1 - correlation, averaged between the two groups) stay
apart. The same `h` then means the same thing in another dataset, while
the number of groups it gives depends on the data. Here no two clusters
are within 5% of each other, so `h = 0.05` keeps all of them:

``` r

g <- annotateClusterTree(g,
    tree = tree,
    labels = labels,
    cluster_column = CLUS,
    h = c(0.05, 0.2, 0.4)
)
```

``` r

GiottoVisuals::plotClusterTree(g,
    cluster_column = CLUS,
    tree = tree,
    labels = labels,
    h = c(0.05, 0.2, 0.4),
    gini_markers = gi,
    node_labels = FALSE
)
```

![](images/visiumhd_crc_cells_giottodisk/07_tree-annotated-h.png)

## 11 Results

``` r

spatPlot2D(g,
    color_as_factor = TRUE,
    cell_color = "cell_types_k5",
    point_border_stroke = 0,
    point_size = 0.3,
    background_color = "black",
    theme_param = list(legend.position = "bottom")
)
```

![](images/visiumhd_crc_cells_giottodisk/08_spatial-k5.png)

One color per type, reused in the zoom below:

``` r

k20_types <- sort(unique(g$cell_types_k20))
k20_colors <- stats::setNames(getDistinctColors(length(k20_types)), k20_types)

spatPlot2D(g,
    color_as_factor = TRUE,
    cell_color = "cell_types_k20",
    cell_color_code = k20_colors,
    point_border_stroke = 0,
    point_size = 0.3,
    background_color = "black",
    theme_param = list(legend.position = "right")
)
```

![](images/visiumhd_crc_cells_giottodisk/09_spatial-k20.png)

Zoom into a region with the cell polygons, filled by cell type, over the
H&E image:

``` r

sl <- getSpatialLocations(g, output = "data.table")
roi_x <- stats::median(sl$sdimx)
roi_y <- stats::median(sl$sdimy)
half <- 2200 # pixels; about 0.6 mm at 0.27 um per pixel

spatInSituPlotPoints(g,
    show_image = TRUE,
    feats = NULL,
    show_polygon = TRUE,
    polygon_feat_type = "cell",
    polygon_fill = "cell_types_k20",
    polygon_fill_as_factor = TRUE,
    polygon_fill_code = k20_colors,
    polygon_line_size = 0.1,
    polygon_alpha = 0.6,
    xlim = c(roi_x - half, roi_x + half),
    ylim = c(roi_y - half, roi_y + half)
)
```

![](images/visiumhd_crc_cells_giottodisk/10_roi.png)

The same region, with the cells filled by the normalized expression of a
few marker genes instead:

``` r

marker_genes <- c("CEACAM5", "MUC2", "COL1A1", "DES", "CD74", "JCHAIN")

for (gene in marker_genes) {
    print(spatInSituPlotPoints(g,
        show_image = TRUE,
        feats = NULL,
        show_polygon = TRUE,
        polygon_feat_type = "cell",
        polygon_fill = gene,
        expression_values = "normalized",
        polygon_fill_as_factor = FALSE,
        polygon_fill_gradient_style = "sequential",
        polygon_line_size = 0.1,
        polygon_alpha = 0.8,
        xlim = c(roi_x - half, roi_x + half),
        ylim = c(roi_y - half, roi_y + half),
        show_plot = FALSE,
        return_plot = TRUE
    ) + ggplot2::ggtitle(gene))
}
```

![](images/visiumhd_crc_cells_giottodisk/11_roi-genes.png)![](images/visiumhd_crc_cells_giottodisk/12_roi-genes.png)![](images/visiumhd_crc_cells_giottodisk/13_roi-genes.png)![](images/visiumhd_crc_cells_giottodisk/14_roi-genes.png)![](images/visiumhd_crc_cells_giottodisk/15_roi-genes.png)![](images/visiumhd_crc_cells_giottodisk/16_roi-genes.png)

``` r

g <- saveGiotto(g, name = "annotated")
```

      backend : `gDirSource`
      path    : path/to/visiumhd_crc_cells_project

The object is saved to the project directory and can be reloaded with
`loadGiotto(project_dir, name = "annotated")`.

## 12 Spatially variable genes

A spatial network links each cell to its neighbors. The Delaunay network
connects every cell to the cells that share an edge of the triangulation
of the cell centers.

``` r

g <- createSpatialNetwork(g,
    method = "Delaunay",
    delaunay_method = "delaunayn_geometry",
    verbose = FALSE
)
```

Moran’s I measures whether a gene’s expression is more similar between
neighboring cells than expected by chance.
[`spatialAutoCor()`](https://giottosuite.com/dev/reference/spatialAutoCor.md)
computes it for every gene on the disk-backed expression.

``` r

moran <- spatialAutoCor(g,
    method = "moran",
    spatial_network_name = "Delaunay_network",
    return_gobject = FALSE
)
# 10x marks some probes as DEPRECATED_; leave them out
moran <- moran[!startsWith(feats, "DEPRECATED_")]
head(moran[, .(feats, statistic, z, adj.p.value)], 10)
```

          feats statistic        z adj.p.value
         <char>     <num>    <num>       <num>
     1:    PIGR 0.8113040 635.3816           0
     2:    IGKC 0.7906627 619.2075           0
     3:   OLFM4 0.7290126 570.9474           0
     4:  JCHAIN 0.7196050 563.5636           0
     5:   FCGBP 0.7123169 557.8635           0
     6:   IGHG3 0.7069230 553.6570           0
     7:   IGHG1 0.6945733 543.9590           0
     8:   IGLC3 0.6897898 540.2158           0
     9: CEACAM6 0.6794722 532.1276           0
    10: CEACAM5 0.6728224 526.9198           0

The genes with the highest Moran’s I mark the normal mucosa in the
middle of the section: its epithelium (PIGR, the crypt stem cell marker
OLFM4, the goblet cell protein FCGBP) and the plasma cells around the
crypts (IGKC, JCHAIN, IGHG3).

``` r

spatFeatPlot2D(g,
    expression_values = "normalized",
    feats = moran$feats[1:6],
    gradient_style = "sequential",
    point_size = 0.3,
    point_border_stroke = 0,
    background_color = "black",
    cow_n_col = 2,
    return_plot = FALSE
)
```

![](images/visiumhd_crc_cells_giottodisk/17_moran-top.png)

## 13 Spatial enrichment

PAGE scores each cell for a short list of marker genes per cell type.
The same signatures are used in the [8 µm
bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
and [own
polygons](https://giottosuite.com/dev/articles/visiumhd_crc_own_polygons_giottodisk.md)
tutorials, so the scores can be compared between them.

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
    sign_matrix = sign_matrix,
    expression_values = "normalized",
    min_overlap_genes = 3,
    verbose = FALSE
)
```

Each signature’s color scale is capped at the 1st and 99th percentile of
its scores:

``` r

page_scores <- getSpatialEnrichment(g, name = "PAGE", output = "data.table")

for (sig in c("tumor_epithelium", "goblet", "fibroblast", "plasma_B")) {
    v <- page_scores[[sig]]
    print(spatCellPlot2D(g,
        spat_enr_names = "PAGE",
        cell_annotation_values = sig,
        gradient_style = "sequential",
        gradient_limits = stats::quantile(v, c(0.01, 0.99)),
        point_size = 0.3,
        point_border_stroke = 0,
        background_color = "black",
        show_plot = FALSE,
        return_plot = TRUE
    ))
}
```

![](images/visiumhd_crc_cells_giottodisk/18_page-spatial.png)![](images/visiumhd_crc_cells_giottodisk/19_page-spatial.png)![](images/visiumhd_crc_cells_giottodisk/20_page-spatial.png)![](images/visiumhd_crc_cells_giottodisk/21_page-spatial.png)

To check the cluster tree’s names against these independent gene sets,
ask, for each signature, which cell type scores highest on average:

``` r

page <- merge(page_scores, pDataDT(g)[, .(cell_ID, cell_types_k20)],
    by = "cell_ID")
scored <- intersect(names(signatures), names(page))
page_mean <- page[, lapply(.SD, mean), by = "cell_types_k20", .SDcols = scored]
data.table::data.table(
    signature = scored,
    top_cell_type = vapply(scored, function(s) {
        page_mean$cell_types_k20[which.max(page_mean[[s]])]
    }, character(1L)),
    second = vapply(scored, function(s) {
        page_mean$cell_types_k20[order(-page_mean[[s]])[2]]
    }, character(1L))
)
```

               signature                         top_cell_type                        second
                  <char>                                <char>                        <char>
     1: tumor_epithelium tumor epithelium, KRT20+ surface-like         colonocytes, SLC26A3+
     2:           goblet           goblet and crypt epithelium         enteroendocrine cells
     3:       enterocyte           goblet and crypt epithelium         colonocytes, SLC26A3+
     4:       fibroblast         cancer-associated fibroblasts             endothelial cells
     5:    smooth_muscle                         smooth muscle cancer-associated fibroblasts
     6:      endothelial                     endothelial cells                  erythrocytes
     7:         plasma_B                          plasma cells                    mast cells
     8:           T_cell                           macrophages cancer-associated fibroblasts
     9:          myeloid                           macrophages cancer-associated fibroblasts
    10:             mast                            mast cells                  plasma cells
    11:       neutrophil                 tumor and neutrophils                  erythrocytes

Most signatures score highest in the cell type they describe. Two do
not. The enterocyte signature scores highest in goblet and crypt
epithelium, with the SLC26A3+ colonocytes second, because the normal
crypts hold both. The T cell signature scores highest in macrophages,
because the cluster tree has no T cell cluster: T cells are small and
scattered, and segmented cells on Visium HD pick up counts from the
cells around them.

## 14 Spatial domains

[`runHMRF()`](https://giottosuite.com/dev/reference/runHMRF.md) finds
spatial domains with a hidden Markov random field: each cell’s domain
depends on its own values and on the domains of its neighbors in the
spatial network. HMRF works best on a few spatially informed values per
cell, made in separate steps: here 10 NMF factors of the 1,000 genes
with the highest Moran’s I above, stored as a dimension reduction. The
PAGE scores (`spat_enr_name = "PAGE"`) or expression (`feats_to_use`)
can be given instead. `k` is the number of domains and `beta` how
strongly neighbors pull a cell into their domain; `beta = 0` ignores the
neighbors. One call fits the whole grid of settings. **If you use it,
please cite the original paper:** Zhu et al., *Nature Biotechnology* 36,
1183–1190 (2018).

``` r

# 10 NMF factors of the 1,000 most spatial genes; the selected genes are read
# from the disk-backed expression
g <- runNMF(g,
    feats_to_use = head(moran$feats, 1000),
    k = 10,
    seed_number = 1234,
    name = "nmf_spatial",
    verbose = FALSE
)

# HMRF on those factors
g <- runHMRF(g,
    dim_reduction_to_use = "nmf",
    dim_reduction_name = "nmf_spatial",
    spatial_network_name = "Delaunay_network",
    k = c(6, 8),
    betas = c(0, 5, 10),
    name = "hmrf"
)
hmrfSummary(g)
```

           setting     k  beta      loglik confidence coherence smallest_domain iterations
            <char> <num> <num>       <num>      <num>     <num>           <num>      <int>
    1:  hmrf_k6_b0     6     0 -10103365.2  0.9155366 0.6730366      0.08029107          1
    2:  hmrf_k6_b5     6     5  -4592142.2  0.9940417 0.8901600      0.10691154         13
    3: hmrf_k6_b10     6    10    983276.3  0.9970033 0.9054983      0.10713094         10
    4:  hmrf_k8_b0     8     0  -9391831.4  0.9251986 0.4435554      0.04903121         51
    5:  hmrf_k8_b5     8     5  -4624150.3  0.9929616 0.8771468      0.09673689         20
    6: hmrf_k8_b10     8    10    820448.4  0.9956254 0.8898991      0.10202990         32

[`hmrfSummary()`](https://giottosuite.com/dev/reference/hmrfSummary.md)
compares the settings. `confidence` is the mean of each cell’s highest
domain probability, `coherence` the share of neighboring cells that are
in the same domain, and `smallest_domain` the share of cells in the
smallest domain. With `k = 8`, fewer than half of neighboring cells
(44%) share a domain without the neighbors (`beta = 0`); with
`beta = 10` 89% do, while every domain still holds about 10% of the
cells or more. The plots compare `k = 8` without and with the neighbors:

``` r

# one color per domain, shared by the plots below
hmrf_colors <- stats::setNames(getDistinctColors(8), 1:8)

for (key in c("hmrf_k8_b0", "hmrf_k8_b10")) {
    print(spatPlot2D(g,
        cell_color = key,
        color_as_factor = TRUE,
        cell_color_code = hmrf_colors,
        point_size = 0.3,
        point_border_stroke = 0,
        background_color = "black",
        show_plot = FALSE,
        return_plot = TRUE
    ) + ggplot2::ggtitle(key))
}
```

![](images/visiumhd_crc_cells_giottodisk/22_hmrf-spatial.png)![](images/visiumhd_crc_cells_giottodisk/23_hmrf-spatial.png)

The domains in the zoom region, over the H&E image:

``` r

spatInSituPlotPoints(g,
    show_image = TRUE,
    feats = NULL,
    show_polygon = TRUE,
    polygon_feat_type = "cell",
    polygon_fill = "hmrf_k8_b10",
    polygon_fill_as_factor = TRUE,
    polygon_fill_code = hmrf_colors,
    polygon_line_size = 0.1,
    polygon_alpha = 0.6,
    xlim = c(roi_x - half, roi_x + half),
    ylim = c(roi_y - half, roi_y + half)
)
```

![](images/visiumhd_crc_cells_giottodisk/24_hmrf-roi.png)

``` r

g <- saveGiotto(g, name = "spatial")
```

      backend : `gDirSource`
      path    : path/to/visiumhd_crc_cells_project

## 15 Cell-cell interactions

[`cellProximityMotifs()`](https://giottosuite.com/dev/reference/cellProximityMotifs.md)
counts which cell types are neighbors in the spatial network more or
less often than expected when the labels are shuffled. Pairs of
neighbors (`size = 2`) give the classic proximity enrichment:

``` r

pairs <- cellProximityMotifs(g,
    spatial_network_name = "Delaunay_network",
    cluster_column = "cell_types_k20",
    size = 2L,
    n_perm = 1000L
)
```

``` r

plotMotifEnrichment(g, pairs)
```

![](images/visiumhd_crc_cells_giottodisk/25_motifs-pairs-plot.png)

Each cell type is most enriched next to its own kind. The most enriched
pairs are macrophages, goblet and crypt epithelium, and smooth muscle
next to their own type; plasma cells and cancer-associated fibroblasts
also group together.

Motifs of three cells (`size = 3`) with the conditional null hold the
observed pairs fixed, so a triplet that is still enriched is enriched
beyond what its pairs already explain:

``` r

triplets <- cellProximityMotifs(g,
    spatial_network_name = "Delaunay_network",
    cluster_column = "cell_types_k20",
    size = 3L,
    null = "conditional",
    n_perm = 1000L
)
head(triplets[order(-z), .(motif_id, observed, expected, fold, p_adj)], 10)
```

                                                                                                                          motif_id observed
                                                                                                                            <char>    <num>
     1:                                                                           size3_open_macrophages-plasma cells-plasma cells     6683
     2: size3_open_tumor epithelium, plasma cell-mixed-tumor epithelium, KRT20+ surface-like-tumor epithelium, KRT20+ surface-like     2519
     3:                   size3_open_tumor and neutrophils-tumor epithelium, plasma cell-mixed-tumor epithelium, plasma cell-mixed     4054
     4:                        size3_open_tumor epithelium-tumor epithelium, plasma cell-mixed-tumor epithelium, plasma cell-mixed     4892
     5:  size3_open_tumor epithelium, fibroblast-mixed-tumor epithelium, KRT20+ surface-like-tumor epithelium, KRT20+ surface-like      795
     6:                           size3_open_tumor epithelium, plasma cell-mixed-tumor epithelium, REG3A+-tumor epithelium, REG3A+      516
     7:  size3_open_tumor epithelium, macrophage-mixed-tumor epithelium, KRT20+ surface-like-tumor epithelium, KRT20+ surface-like      797
     8:                                                                               size3_open_macrophages-mast cells-mast cells      321
     9:                      size3_open_tumor epithelium, immune-mixed-cancer-associated fibroblasts-cancer-associated fibroblasts       77
    10:               size3_open_tumor and neutrophils-tumor epithelium, KRT20+ surface-like-tumor epithelium, KRT20+ surface-like     1818
        expected     fold      p_adj
           <num>    <num>      <num>
     1: 4346.819 1.537446 0.01081937
     2: 1532.623 1.643587 0.01081937
     3: 2767.671 1.464769 0.01081937
     4: 4104.712 1.191801 0.01081937
     5:  501.437 1.585443 0.01081937
     6:  269.630 1.913734 0.01081937
     7:  510.864 1.560102 0.01081937
     8:  144.748 2.217647 0.01081937
     9:   16.274 4.731474 0.01081937
    10: 1117.098 1.627431 0.01081937

In an open motif the first cell type listed is the center that links the
other two. The glyphs draw the top-ranked triplets:

``` r

plotMotifGlyphs(g, triplets, cell_color_code = k20_colors)
```

![](images/visiumhd_crc_cells_giottodisk/26_motifs-triplets-plot.png)

The top triplet is a macrophage between two plasma cells, about 1.5
times as often as its pairs predict. Its occurrences follow the mucosa,
where plasma cells and macrophages fill the space between the crypts:

``` r

spatMotifPlot(g,
    motif_id = triplets[order(-z)]$motif_id[1],
    cluster_column = "cell_types_k20",
    spatial_network_name = "Delaunay_network"
)
```

![](images/visiumhd_crc_cells_giottodisk/27_motifs-spatial.png)

``` r

g <- saveGiotto(g, name = "analyzed")
```

      backend : `gDirSource`
      path    : path/to/visiumhd_crc_cells_project

## 16 Compare with the other Visium HD tutorials

The [8 µm
bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
tutorial scores the same signatures and fits the same HMRF settings on
Space Ranger’s 8 µm grid; its domains are smoother (95% against 91% of
neighbors in the same domain at `k = 8`, `beta = 10`), because each bin
already averages over parts of several cells. The [own
polygons](https://giottosuite.com/dev/articles/visiumhd_crc_own_polygons_giottodisk.md)
tutorial sums the 2 µm bins into the same cell outlines, gets nearly the
same clusters, and then estimates the cell type mix of 50 µm hexagons
from those cells. All three zoom into the same region, so their figures
can be compared side by side.

## 17 Further reading

- [Visium HD colorectal cancer: 8 µm
  bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md)
- [Visium HD colorectal cancer: 2 µm bins into your own
  polygons](https://giottosuite.com/dev/articles/visiumhd_crc_own_polygons_giottodisk.md)
- [Cell typing with a cluster
  tree](https://giottosuite.com/dev/articles/cell_typing_cluster_tree.md),
  with each step of the annotation in detail
- The in-memory [Visium HD colorectal cancer
  tutorial](https://giottosuite.com/dev/articles/VisiumHD_Human_Colorectal_Cancer.md)

## 18 Run time and memory

How long each section of this tutorial took and the most memory it used,
on an Apple M4 Max with 16 cores and 128 GB of memory, with 8 workers
and GiottoDisk told that 64 GB is free, so it reads the data in the
windows it would use on a 64 GB computer. About 6 minutes in total.

![](images/visiumhd_crc_cells_giottodisk/28_runcost.png)

Memory is what macOS counts for the R session and its workers together
(the Memory column of Activity Monitor), sampled once a second; each bar
is the highest value during that section. The 64 GB is the memory
GiottoDisk sizes its reads to; nothing caps the memory of the processes
themselves. Fewer workers in [Setup](#setup) lower it.

Time and memory per section

| Section                    |    Time | Memory |
|:---------------------------|--------:|-------:|
| Read the data              |    24 s |  18 GB |
| Save the first snapshot    |     2 s | 9.3 GB |
| QC and filtering           |     5 s | 9.3 GB |
| Normalize, select features |     7 s | 9.3 GB |
| Dimension reduction        |     9 s | 9.2 GB |
| Clustering                 |    60 s | 9.8 GB |
| Cell typing (cluster tree) |    33 s |  10 GB |
| Cell type plots            |    45 s |  10 GB |
| Spatially variable genes   |    22 s |  10 GB |
| Spatial enrichment         |    32 s |  15 GB |
| Spatial domains            | 1.8 min |  15 GB |
| Cell-cell interactions     |    18 s | 9.2 GB |

## 19 Session info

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
      [1] RColorBrewer_1.1-3          ggdendro_0.2.0              jsonlite_2.0.0              wk_0.9.5                   
      [5] magrittr_2.0.5              magick_2.9.1                farver_2.1.2                rmarkdown_2.31             
      [9] vctrs_0.7.3                 GiottoUtils_0.2.12          terra_1.9-11                htmltools_0.5.9            
     [13] S4Arrays_1.10.1             BiocNeighbors_2.4.0         SparseArray_1.10.9          sass_0.4.10                
     [17] parallelly_1.47.0           bslib_0.10.0                htmlwidgets_1.6.4           plotly_4.12.0              
     [21] cachem_1.1.0                igraph_2.3.4                lifecycle_1.0.5             pkgconfig_2.0.3            
     [25] rsvd_1.0.5                  Matrix_1.7-5                R6_2.6.1                    fastmap_1.2.0              
     [29] MatrixGenerics_1.22.0       future_1.70.0               magic_1.6-1                 digest_0.6.39              
     [33] colorspace_2.1-2            S4Vectors_0.48.0            ps_1.9.1                    dqrng_0.4.1                
     [37] irlba_2.3.7                 GenomicRanges_1.62.1        beachmat_2.26.0             labeling_0.4.3             
     [41] progressr_0.18.0            httr_1.4.8                  abind_1.4-8                 compiler_4.5.3             
     [45] smotif_0.2.0                bit64_4.8.6                 withr_3.0.3                 smotifrs_0.2.0             
     [49] S7_0.2.1                    backports_1.5.0             spatialHMRF_0.1.2           BiocParallel_1.44.0        
     [53] DBI_1.3.0                   R.utils_2.13.0              duckdb_1.5.1                MASS_7.3-65                
     [57] DelayedArray_0.36.0         rjson_0.2.23                bluster_1.20.0              gtools_3.9.5               
     [61] GiottoVisuals_0.2.16        tools_4.5.3                 otel_0.2.0                  future.apply_1.20.2        
     [65] R.oo_1.27.1                 glue_1.8.1                  grid_4.5.3                  checkmate_2.3.4            
     [69] cluster_2.1.8.2             generics_0.1.4              hdf5r_1.3.12                gtable_0.3.6               
     [73] R.methodsS3_1.8.2           tidyr_1.3.2                 RcppML_0.3.7.1              data.table_1.18.6.1        
     [77] BiocSingular_1.26.1         ScaledMatrix_1.18.0         metapod_1.18.0              XVector_0.50.0             
     [81] BiocGenerics_0.56.0         tilework_1.0.0              ggrepel_0.9.8               pillar_1.11.1              
     [85] nanoarrow_0.9.0             RcppHNSW_0.6.0              limma_3.66.0                dplyr_1.2.0                
     [89] lattice_0.22-9              bit_4.6.0                   tidyselect_1.2.1            SingleCellExperiment_1.32.0
     [93] locfit_1.5-9.12             scuttle_1.20.0              knitr_1.51                  IRanges_2.44.0             
     [97] Seqinfo_1.0.0               edgeR_4.8.2                 SummarizedExperiment_1.40.0 scattermore_1.2            
    [101] stats4_4.5.3                xfun_0.57                   Biobase_2.70.0              statmod_1.5.2              
    [105] matrixStats_1.5.0           lazyeval_0.2.2              yaml_2.3.12                 GiottoKernels_0.3.0        
    [109] evaluate_1.0.5              codetools_0.2-20            tibble_3.3.1                colorRamp2_0.1.0           
    [113] cli_3.6.6                   uwot_0.2.4                  geometry_0.5.2              processx_3.8.6             
    [117] jquerylib_0.1.4             dichromat_2.0-0.1           Rcpp_1.1.1                  globals_0.19.1             
    [121] dbplyr_2.5.2                parallel_4.5.3              ggplot2_4.0.2               assertthat_0.2.1           
    [125] scran_1.38.1                listenv_0.10.1              SpatialExperiment_1.20.0    viridisLite_0.4.3          
    [129] scales_1.4.0                purrr_1.2.2                 rlang_1.3.0                 cowplot_1.2.0
