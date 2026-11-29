# A general Giotto workflow

Most spatial analyses share the same core steps, whatever the
technology: quality control, normalization, dimension reduction and
clustering, followed by spatial analyses such as spatially variable
genes. How the data are measured changes a few of these steps, so the
workflow is shown twice, each on a small dataset that runs in about ten
seconds.

![Spatial domains found by the two tutorials: Visium spots on the tissue
image and MERSCOPE cell outlines on the DAPI
image](images/general_workflow/01_overview.png)

*The spatial domains each tutorial finds: spots of a Visium slide (left)
and segmented cells of a MERSCOPE slide (right), both from the mouse
brain.*

|  | Grid and spot-based | In situ imaging-based |
|----|----|----|
| **Technologies** | Visium, Visium HD, Stereo-seq | MERSCOPE, CosMx, Xenium |
| **What is measured** | Counts per capture spot or bin, which can hold several cells | Individual transcripts and segmented cell outlines |
| **Steps specific to the data** | Spot quality on the tissue image; cell type scores per spot | Counting transcripts into cells; cell area and negative control probes; neighbouring cell types |
| **Example dataset** | Visium mouse brain, 624 spots | MERSCOPE mouse brain, 498 cells |
| **Tutorial** | [**Grid workflow**](https://giottosuite.com/dev/articles/general_workflow_grid.md) | [**In situ workflow**](https://giottosuite.com/dev/articles/general_workflow_insitu.md) |

Both tutorials follow the same steps, in the same order:

1.  Load the data
2.  Quality control and filtering
3.  Normalization (and highly variable genes for whole-transcriptome
    data)
4.  Dimension reduction: PCA, a nearest neighbour network and UMAP
5.  Leiden clustering
6.  Marker genes per cluster
7.  Spatially variable genes, and where each pattern is (local Moran’s
    I)
8.  Spatial domains
9.  One analysis specific to the data: cell types per spot, or which
    cell types are neighbours
10. Scale up: links to the same steps on full datasets with GiottoDisk

To start from your own data, see [object
creation](https://giottosuite.com/dev/articles/object_creation.md) and
the [example datasets](https://giottosuite.com/dev/articles/datasets.md)
for your technology. To move a Giotto object to another ecosystem and
back, see the interoperability tutorials for
[Seurat](https://giottosuite.com/dev/articles/interoperability_seurat.md),
[AnnData](https://giottosuite.com/dev/articles/interoperability_anndata.md)
and
[SpatialExperiment](https://giottosuite.com/dev/articles/interoperability_spatialexperiment.md).
