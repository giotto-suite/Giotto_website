# Ligand-receptor co-location

## 1 Overview

A ligand-receptor pair is a candidate for communication between two cell
types when the ligand is expressed in one and the receptor in the other.
Expression alone calls thousands of such pairs, because it ignores where
the cells are.
[`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md)
with the default method `"lrmap"` asks a spatial question instead: do
the sender cells that express the ligand sit closer to the receiver
cells that express the receptor than the two cell types do anyway?

This tutorial runs that test on a 4 x 4 mm region of the [10x Atera
human breast
cancer](https://giottosuite.com/dev/articles/atera_human_breast_cancer.md)
section, with the ligand-receptor pairs of
[CellPhoneDB](https://www.cellphonedb.org/). You end with a table of
ligand-receptor pairs called per sender and receiver cell type at three
distances, and plots to inspect them on the tissue.

A related question, how a neighbouring cell type changes a cell’s
expression, is covered in [Interaction-changed
features](https://giottosuite.com/dev/articles/interaction_changed_features.md).

The crop takes about 3 minutes with 4 workers and at most 9 GB of
memory, see [Run time and memory](#run-time-and-memory).

## 2 Install packages

``` r

# Install Giotto Suite once (see the Installation page)
install.packages("GiottoUtils",
    repos = c("https://giotto-suite.r-universe.dev", "https://cloud.r-project.org"))
GiottoUtils::suite_install(ref = "disk_full", install_arrow = TRUE)
```

`disk_full` installs [lrmap](https://github.com/drieslab/lrmap) and its
optional Rust kernels, `lrmaprs`. The parallel plan below uses
`future.mirai`:

``` r

install.packages("future.mirai")
```

## 3 Dataset

The starting point is the annotated GiottoDisk project built in the
[Atera human breast
cancer](https://giottosuite.com/dev/articles/atera_human_breast_cancer.md)
tutorial: 10x Atera whole-transcriptome data of an invasive breast
carcinoma, 18,090 genes measured in cells segmented by the vendor and
named from their Leiden cluster markers. Run that tutorial to the
`saveGiotto(g, name = "annotated")` step first.

## 4 Setup

``` r

library(arrow)
library(Giotto)
library(GiottoDisk)
library(data.table)

# the project directory of the Atera breast cancer tutorial
project_dir <- Sys.getenv("ATERA_BREAST_PROJECT", "atera_project")

# set an appropriate amount of parallel workers for your computer
future::plan(future.mirai::mirai_multisession, workers = 4)
```

## 5 Load and crop

``` r

g <- loadGiotto(project_dir, name = "annotated")
```

A 4 x 4 mm window holds tumor nests, ducts lined by myoepithelial cells,
stroma and immune infiltrates, so most cell types meet. Smaller windows
leave too few cells of the rarer types for the test to call anything.

``` r

g <- subsetGiottoLocs(g,
    x_min = 1750, x_max = 5750,
    y_min = -4952, y_max = -952
)
cat(ncol(getExpression(g)), "cells in the window\n")

type_colors <- c(
    "tumor, luminal" = "#c51b7d", "tumor, ANKRD30A+" = "#f1b6da",
    "tumor, PIP+" = "#7a0177", "luminal progenitors" = "#ff7f00",
    "myoepithelial cells" = "#e6ab02",
    "fibroblasts" = "#33a02c", "CAFs" = "#b2df8a",
    "endothelial cells" = "#e31a1c", "lymphatic endothelial cells" = "#fb9a99",
    "T cells" = "#17becf", "B cells" = "#1f78b4", "plasma cells" = "#a6cee3",
    "macrophages" = "#6a3d9a", "mast cells" = "#b15928", "adipocytes" = "#ffff99"
)
```

    56905 cells in the window

``` r

spatPlot2D(g,
    cell_color = "cell_type",
    color_as_factor = TRUE,
    cell_color_code = type_colors,
    point_border_stroke = 0,
    point_size = 0.3,
    background_color = "black"
)
```

![](images/ligand_receptor/01_crop-cell-types.png)

## 6 Ligand-receptor pairs

lrmap takes a table with a `ligand` and a `receptor` column. A ligand or
receptor made of several proteins lists its genes in `ligand_subunits`
or `receptor_subunits`, joined by `_`; lrmap scores a complex ligand by
its least expressed subunit and a complex receptor by the mean of its
subunits.

The table below is built from the CellPhoneDB v5 database files, keeping
the ligand-receptor interactions. If you use it, please cite CellPhoneDB
([Troulé et al. 2025](https://doi.org/10.1038/s41596-024-01137-1)).

``` r

cpdb <- "https://raw.githubusercontent.com/ventolab/cellphonedb-data/v5.0.0/data/"
inter <- fread(paste0(cpdb, "interaction_input.csv"))
complex <- fread(paste0(cpdb, "complex_input.csv"))
genes <- fread(paste0(cpdb, "gene_input.csv"))

# protein (UniProt) and complex names to gene symbols
u2g <- genes[!duplicated(uniprot), setNames(gene_name, uniprot)]
cx_genes <- complex[, paste(na.omit(u2g[unlist(.SD)]), collapse = "_"),
    by = complex_name, .SDcols = paste0("uniprot_", 1:5)]
part2g <- c(u2g, setNames(cx_genes$V1, cx_genes$complex_name))

lr_table <- inter[directionality == "Ligand-Receptor", .(
    ligand = fifelse(partner_a %in% names(u2g), u2g[partner_a], partner_a),
    receptor = fifelse(partner_b %in% names(u2g), u2g[partner_b], partner_b),
    ligand_subunits = part2g[partner_a],
    receptor_subunits = part2g[partner_b]
)]
lr_table <- lr_table[nzchar(ligand_subunits) & nzchar(receptor_subunits)]
cat(nrow(lr_table), "ligand-receptor pairs,",
    lr_table[grepl("_", ligand_subunits) | grepl("_", receptor_subunits), .N],
    "with a complex\n")
```

    2508 ligand-receptor pairs, 1592 with a complex

## 7 Run lrmap

lrmap scores every sender cell type, receiver cell type and
ligand-receptor pair at three distances:

- **contact**: the 8 nearest cells, which in practice are the touching
  ones
- **paracrine**: a Gaussian neighbourhood with a 25 µm width
- **niche**: a 150 µm neighbourhood, the region around a cell

The ligand signal around each receiver cell is compared against 200
random shifts of the sender cells across the tissue. The default test
keeps the cell types where they are on average and asks whether the
*ligand-expressing* senders sit nearer the *receptor-expressing*
receivers, so a call means more than “these two cell types are
neighbours”. Transcripts that leak between touching cells in segmented
data are estimated and removed first.

The fourth scale, `"expression"`, is the expression-only reference: mean
ligand in the sender type times mean receptor in the receiver type, with
no spatial information. It is there for the comparison at the end.

``` r

p <- cccParam("lrmap",
    scales = c("contact", "paracrine", "niche", "expression"),
    threads = 4
)
res <- spatCellCellcom(g,
    cluster_column = "cell_type",
    lr_table = lr_table,
    param = p
)
```

A pair is called at a scale when its adjusted p-value is below 0.05 and
the signal is at least 1.25 times what the shifted senders give
(`fold_type`). The plots use the same thresholds.

``` r

calls <- res[scale != "expression" & p.adj_type < 0.05 & fold_type >= 1.25]
calls[, .N, by = scale]
```

           scale     N
          <char> <int>
    1:   contact    28
    2: paracrine    80
    3:     niche    69

The strongest calls are macrophages signalling to T cells through CCL22
and CXCL9 (receptors CCR4 and DPP4), and fibroblasts signalling to
myoepithelial cells through BMP7 and its receptor complexes:

``` r

calls[order(p.adj_type),
    .(LR_comb, lig_cell_type, rec_cell_type, scale,
        fold = round(fold_type, 1), q = signif(p.adj_type, 2))][1:15]
```

                          LR_comb       lig_cell_type       rec_cell_type     scale
                           <char>              <char>              <char>    <char>
     1:                CCL22-CCR4         macrophages             T cells     niche
     2:                CCL22-CCR4         macrophages             T cells paracrine
     3:          BMP7-BMR1B_AVR2A         fibroblasts myoepithelial cells paracrine
     4:         BMP7-BMPR1B_BMPR2         fibroblasts myoepithelial cells paracrine
     5:                CCL22-DPP4         macrophages             T cells     niche
     6:              APP-TNFRSF21 myoepithelial cells         fibroblasts paracrine
     7:                CXCL9-DPP4         macrophages             T cells     niche
     8:          BMP7-BMR1B_AVR2A         fibroblasts myoepithelial cells     niche
     9:         BMP7-BMPR1B_BMPR2         fibroblasts myoepithelial cells     niche
    10:          BMP7-BMR1B_AVR2A         fibroblasts myoepithelial cells   contact
    11:         BMP7-BMPR1B_BMPR2         fibroblasts myoepithelial cells   contact
    12:                CCL22-CCR4         macrophages             T cells   contact
    13: Cholesterol_byDHCR24-RORC         macrophages      tumor, luminal paracrine
    14:                HBEGF-EGFR   endothelial cells myoepithelial cells paracrine
    15:        VEGFB-FLT1_complex      tumor, luminal   endothelial cells paracrine
         fold       q
        <num>   <num>
     1:   5.5 1.3e-14
     2:   8.2 3.0e-13
     3:   2.6 9.1e-09
     4:   2.4 1.4e-07
     5:   5.4 4.9e-06
     6:   1.5 5.6e-06
     7:   5.3 7.7e-06
     8:   1.8 1.5e-05
     9:   1.7 2.4e-05
    10:   3.0 4.6e-05
    11:   2.9 4.6e-05
    12:  11.7 4.6e-05
    13:   2.1 7.1e-05
    14:   1.8 7.3e-05
    15:   1.6 8.6e-05

## 8 Inspect the calls

### 8.1 Overview

[`plotLRmapOverview()`](https://giottosuite.com/dev/reference/plotLRmap.md)
counts the called pairs per sender (rows) and receiver (columns) at each
scale.

``` r

plotLRmapOverview(g, res)
```

![](images/ligand_receptor/02_overview.png)

### 8.2 One pair on the tissue

[`plotLRmapPair()`](https://giottosuite.com/dev/reference/plotLRmap.md)
shows a single pair. `view = "tissue"` colours every receiver cell by
its local score: its receptor expression times the ligand it is exposed
to from sender cells at the chosen scale. Here, macrophages expressing
CCL22 and T cells expressing its receptor CCR4:

``` r

plotLRmapPair(g, res,
    sender = "macrophages", receiver = "T cells",
    ligand = "CCL22", receptor = "CCR4",
    scale = "paracrine"
)
```

![](images/ligand_receptor/03_pair-tissue.png)

`view = "zoom"` shows the 500 µm window with the highest summed score,
the ligand in the sender cells and the receptor in the receiver cells:

``` r

plotLRmapPair(g, res,
    sender = "macrophages", receiver = "T cells",
    ligand = "CCL22", receptor = "CCR4",
    scale = "paracrine", view = "zoom"
)
```

![](images/ligand_receptor/04_pair-zoom.png)

### 8.3 Against expression alone

[`plotLRmapCompare()`](https://giottosuite.com/dev/reference/plotLRmap.md)
splits the expression-only calls into those the spatial test supports,
those where the two cell types do sit together but the pair adds nothing
beyond that, and those between cell types that never meet.

``` r

plotLRmapCompare(g, res)
```

![](images/ligand_receptor/05_compare.png)

Of the 6,368 pairs called on expression alone, 77 (1%) are supported
spatially. Three quarters are between cell types that never sit near
each other in this region.

## 9 Further reading

- [Atera human breast
  cancer](https://giottosuite.com/dev/articles/atera_human_breast_cancer.md):
  how the project and its cell types were built
- [Interaction-changed
  features](https://giottosuite.com/dev/articles/interaction_changed_features.md):
  how a neighbouring cell type changes a cell’s expression, the
  downstream question once a pair is called

## 10 Run time and memory

How long each section took and the most memory it used, on the computer
that built this page, an Apple M4 Max with 16 cores and 128 GB of
memory, with the 4 workers of [Setup](#setup). About 3 minutes in total,
nearly all of it in lrmap’s 200 shifts per scale; fewer workers and
`threads` make it slower but smaller.

| Section               |        Time |     Memory |
|:----------------------|------------:|-----------:|
| Load and crop         |         7 s |     4.3 GB |
| Ligand-receptor pairs |         1 s |     4.3 GB |
| Run lrmap             |     2.7 min |     9.4 GB |
| Inspect the calls     |         3 s |     7.5 GB |
| **Total**             | **2.9 min** | **9.4 GB** |

Memory is the resident memory of the R session and its workers together,
sampled once a second; each value is the highest during that section.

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
    [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

    time zone: America/New_York
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] data.table_1.18.6.1 GiottoDisk_0.0.0.8  Giotto_4.3.9       
    [4] GiottoClass_0.8.0   arrow_26.0.1.1     

    loaded via a namespace (and not attached):
     [1] colorRamp2_0.1.1      rlang_1.3.0           magrittr_2.0.5       
     [4] otel_0.3.0            GiottoUtils_0.2.12    matrixStats_1.5.0    
     [7] compiler_4.5.3        vctrs_0.7.3           pkgconfig_2.0.3      
    [10] fastmap_1.2.0         backports_1.5.1       XVector_0.50.0       
    [13] labeling_0.4.3        rmarkdown_2.32        purrr_1.2.2          
    [16] bit_4.6.0             xfun_0.62             bluster_1.20.0       
    [19] cachem_1.1.0          beachmat_2.26.0       jsonlite_2.0.0       
    [22] DelayedArray_0.36.1   BiocParallel_1.44.0   terra_1.9-60         
    [25] irlba_2.4.1           parallel_4.5.3        cluster_2.1.8.2      
    [28] R6_2.6.1              bslib_0.12.0          RColorBrewer_1.1-3   
    [31] parallelly_1.50.0     jquerylib_0.1.4       scattermore_1.2      
    [34] Rcpp_1.1.2            assertthat_0.2.1      knitr_1.52           
    [37] IRanges_2.44.0        Matrix_1.7-5          igraph_2.3.4         
    [40] tidyselect_1.2.1      dichromat_2.0-0.1     abind_1.4-8          
    [43] yaml_2.3.12           codetools_0.2-20      listenv_1.1.0        
    [46] lattice_0.22-9        tibble_3.3.1          withr_3.0.3          
    [49] S7_1.0.0              evaluate_1.0.5        future.mirai_1.1.0   
    [52] future_1.82.0         pillar_1.11.1         MatrixGenerics_1.22.0
    [55] checkmate_2.3.4       stats4_4.5.3          plotly_4.12.1        
    [58] generics_0.1.4        lrmaprs_0.1.0         S4Vectors_0.48.1     
    [61] ggplot2_4.0.4         mirai_2.7.4           scales_1.4.0         
    [64] gtools_3.9.5          globals_0.20.0        glue_1.8.1           
    [67] tools_4.5.3           GiottoVisuals_0.2.16  tilework_1.0.0.9000  
    [70] BiocNeighbors_2.4.0   ScaledMatrix_1.18.0   RANN_2.6.3           
    [73] cowplot_1.2.0         grid_4.5.3            tidyr_1.3.2          
    [76] colorspace_2.1-4      BiocSingular_1.26.1   lrmap_0.1.0          
    [79] cli_3.6.6             rsvd_2.0.0            S4Arrays_1.10.1      
    [82] viridisLite_0.4.3     dplyr_1.2.1           gtable_0.3.6         
    [85] sass_0.5.0            digest_0.6.39         BiocGenerics_0.56.0  
    [88] SparseArray_1.10.10   ggrepel_0.9.8         nanonext_1.10.4      
    [91] htmlwidgets_1.6.4     farver_2.1.2          htmltools_0.5.9      
    [94] lifecycle_1.0.5       httr_1.4.9            bit64_4.8.6
