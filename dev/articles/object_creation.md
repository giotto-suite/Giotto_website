# Giotto Object Creation

## Spatial Omic Datatypes

Spatial omics data can be provided either as aggregated data or raw
features information.

  

Aggregated Data

Feature information that has been calculated for a particular set of
spatial locations.  
These are commonly presented as an expression matrix paired with a set
of xy(z) coordinates in tabular or matrix format.

![Aggregated Data](images/object_creation/Giotto_Datatypes-agg.png)

Raw Features

Feature information about the tissue that has not been aggregated. These
features can be paired with a spatial unit to enable aggregate
data-based analyses.  
Raw features can include molecule detections with an ID and xy(z)
coordinates in tabular format (e.g., transcripts), or a matrix of
intensity values, typically in image format.

![Raw Features](images/object_creation/Giotto_Datatypes-ft.png)

Spatial Unit

Spatial units provide functional context to raw features, allowing them
to be aggregated and treated as units of study. These can be artificial
(e.g., spatial bins), biological (e.g., cell or nuclear segmentations),
or technical (e.g., arrays of spots reflecting the assay’s
construction).  
Annotations can either be provided as 2D raster image/matrix-like format
where the integer values of matrix cells or raster pixels both identify
and define the region covered by each annotation, or as a vector-type
format where the vertices of the polygons are provided.

![Spatial Unit](images/object_creation/Giotto_Datatypes-su.png)

Raw features and spatial units can be combined to generate aggregated
datasets, but the reverse transformation is generally not possible.

**See also:** [feature
aggregation](https://giottosuite.com/dev/articles/feature_aggregation.md)

  
  

## Creating a Spatial-Omics Giotto Analysis Object

Giotto Suite can work with any of the above types of spatial omic data,
and has the flexibility to handle multiple of these modalities when the
data is available. See the following for instructions on setting up a
custom `giotto` object with the respective input data.

[](https://giottosuite.com/dev/articles/obj_create_agg.md)

**Matrix and Spatial Locations**

![](images/object_creation/1_spatplot_aggregate.png)
[](https://giottosuite.com/dev/articles/obj_create_pnts.md)

**Feature detection (points) and cell annotations (vector polygons)**

![](images/object_creation/4_align.png)
[](https://giottosuite.com/dev/articles/obj_create_img.md)

**Staining images and cell annotations (raster mask/polygons)**

![](images/object_creation/9_align2.png)

## Other Datatypes and Methods

[**Single Cell
Datasets**![](images/object_creation/other-sc.png)](https://giottosuite.com/dev/articles/obj_create_sc.md)[**Generic
Piecewise Giotto Object
Assembly**![](images/object_creation/other-mod.png)](https://giottosuite.com/dev/articles/obj_create_mod.md)

## Convenience functions

Giotto Suite provides functions that create a `giotto` object directly
from the output folder of a platform, from another analysis ecosystem,
or from an example dataset. They find the files in the expected folder
structure, read them in the right format and create the object in one
call.

### Spatial platforms

Each platform has a `createGiotto*Object()` function that returns a
`giotto` object, and an `import*()` function that returns a reader. The
reader loads single parts (transcripts, polygons, expression, images,
metadata) and creates the object with its `create_gobject()` function,
so you can change how each part is read.

| Platform | Create the object | Reader | Tutorials |
|:---|:---|:---|:---|
| 10x Visium | [`createGiottoVisiumObject()`](https://giottosuite.com/dev/reference/createGiottoVisiumObject.md) | [`importVisium()`](https://giottosuite.com/dev/reference/importVisium.md) | [mouse brain](https://giottosuite.com/dev/articles/visium_mouse_brain.md), [CytAssist lung cancer](https://giottosuite.com/dev/articles/visium_cytassist_lungcancer.md) |
| 10x Visium HD | [`createGiottoVisiumHDObjectBin()`](https://giottosuite.com/dev/reference/createGiottoVisiumHDObjectBin.md), [`createGiottoVisiumHDObjectCell()`](https://giottosuite.com/dev/reference/createGiottoVisiumHDObjectCell.md), [`createGiottoVisiumHDObject()`](https://giottosuite.com/dev/reference/createGiottoVisiumHDObject.md) | [`importVisiumHD()`](https://giottosuite.com/dev/reference/importVisiumHD.md) | [8 µm bins](https://giottosuite.com/dev/articles/visiumhd_crc_bins_giottodisk.md), [segmented cells](https://giottosuite.com/dev/articles/visiumhd_crc_cells_giottodisk.md), [own polygons](https://giottosuite.com/dev/articles/visiumhd_crc_own_polygons_giottodisk.md) |
| 10x Xenium | [`createGiottoXeniumObject()`](https://giottosuite.com/dev/reference/createGiottoXeniumObject.md) | [`importXenium()`](https://giottosuite.com/dev/reference/importXenium.md) | [human breast cancer](https://giottosuite.com/dev/articles/xenium_human_breast_cancer_giottodisk.md) |
| 10x Atera | [`createGiottoAteraObject()`](https://giottosuite.com/dev/reference/createGiottoAteraObject.md) | [`importAtera()`](https://giottosuite.com/dev/reference/importAtera.md) | [human kidney](https://giottosuite.com/dev/articles/atera_human_kidney.md), [human breast cancer](https://giottosuite.com/dev/articles/atera_human_breast_cancer.md) |
| NanoString CosMx | [`createGiottoCosMxObject()`](https://giottosuite.com/dev/reference/createGiottoCosMxObject.md) | [`importCosMx()`](https://giottosuite.com/dev/reference/importCosMx.md) | [pancreas](https://giottosuite.com/dev/articles/cosmx_pancreas.md), [colon WTX](https://giottosuite.com/dev/articles/cosmx_colon_wtx_giottodisk.md), [reader walkthrough](https://giottosuite.com/dev/articles/import_utilities.md) |
| Vizgen MERSCOPE | [`createGiottoMerscopeObject()`](https://giottosuite.com/dev/reference/createGiottoMerscopeObject.md) | [`importMerscope()`](https://giottosuite.com/dev/reference/importMerscope.md) | [human colon cancer](https://giottosuite.com/dev/articles/merscope_human_colon_cancer_giottodisk.md) |
| STOmics Stereo-seq | [`createGiottoStereoSeqObjectBin()`](https://giottosuite.com/dev/reference/createGiottoStereoSeqObjectBin.md), [`createGiottoStereoSeqObjectCell()`](https://giottosuite.com/dev/reference/createGiottoStereoSeqObjectCell.md), [`createGiottoStereoSeqObject()`](https://giottosuite.com/dev/reference/createGiottoStereoSeqObject.md) | [`importStereoSeq()`](https://giottosuite.com/dev/reference/importStereoSeq.md) | [importer](https://giottosuite.com/dev/articles/stereoseq_importer.md), [testis bins](https://giottosuite.com/dev/articles/stereoseq_testis_bins_giottodisk.md), [testis cells](https://giottosuite.com/dev/articles/stereoseq_testis_cells_giottodisk.md) |

``` r

library(Giotto)

g <- createGiottoXeniumObject("path/to/xenium_outs")

# or part by part through the reader
xen <- importXenium("path/to/xenium_outs")
tx <- xen$load_transcripts()
g <- xen$create_gobject()
```

### Large datasets on disk

With [GiottoDisk](https://github.com/giotto-suite/GiottoDisk) installed,
the same functions create an object whose data stay on disk: pass a
project created with `sourceCreate()` as `backend`. The object works
with the same downstream functions, and memory use stays bounded however
large the dataset is. All platforms above support it, and
`importH5adDisk()` reads an `.h5ad` file onto disk.

``` r

library(Giotto)
library(GiottoDisk)

src <- sourceCreate("path/to/project_dir")
g <- createGiottoXeniumObject("path/to/xenium_outs", backend = src)
```

### Other analysis ecosystems

[GiottoConnect](https://github.com/giotto-suite/GiottoConnect) converts
objects from and to other ecosystems.

| Ecosystem | To Giotto | From Giotto | Tutorial |
|:---|:---|:---|:---|
| AnnData (scanpy, squidpy) | [`anndataToGiotto()`](https://giotto-suite.github.io/GiottoConnect/reference/anndataToGiotto.html) | [`giottoToAnnData()`](https://giotto-suite.github.io/GiottoConnect/reference/giottoToAnnData.html) | [AnnData](https://giottosuite.com/dev/articles/interoperability_anndata.md) |
| Seurat | [`seuratToGiotto()`](https://giotto-suite.github.io/GiottoConnect/reference/seuratToGiotto.html) | [`giottoToSeurat()`](https://giotto-suite.github.io/GiottoConnect/reference/giottoToSeurat.html) | [Seurat](https://giottosuite.com/dev/articles/interoperability_seurat.md) |
| SpatialExperiment | [`spatialExperimentToGiotto()`](https://giotto-suite.github.io/GiottoConnect/reference/spatialExperimentToGiotto.html) | [`giottoToSpatialExperiment()`](https://giotto-suite.github.io/GiottoConnect/reference/giottoToSpatialExperiment.html) | [SpatialExperiment](https://giottosuite.com/dev/articles/interoperability_spatialexperiment.md) |
| SpatialData | [`spatialdataToGiotto()`](https://giotto-suite.github.io/GiottoConnect/reference/spatialdataToGiotto.html) |  | [SpatialData](https://giottosuite.com/dev/articles/interoperability_spatialdata.md) |
| ArchR | [`archrToGiotto()`](https://giotto-suite.github.io/GiottoConnect/reference/archrToGiotto.html) |  |  |

### Example datasets

[GiottoData](https://github.com/giotto-suite/GiottoData) contains small
example objects for many platforms, ready for analysis.
[`loadGiottoMini()`](https://giotto-suite.github.io/GiottoData/reference/loadGiottoMini.html)
loads one, for example `loadGiottoMini("visium")` or
`loadGiottoMini("vizgen")`; see
[`?loadGiottoMini`](https://giotto-suite.github.io/GiottoData/reference/loadGiottoMini.html)
for the full list.

### Reading single data types

For a custom object, these functions read single data types in the
format
[`createGiottoObject()`](https://giotto-suite.github.io/GiottoClass/reference/create_giotto.html)
and
[`createGiottoObjectSubcellular()`](https://giotto-suite.github.io/GiottoClass/reference/create_giotto.html)
expect:

- **Expression:**
  [`readExprMatrix()`](https://giotto-suite.github.io/GiottoClass/reference/readExprMatrix.html),
  [`get10Xmatrix()`](https://giottosuite.com/dev/reference/get10Xmatrix.md),
  [`get10Xmatrix_h5()`](https://giottosuite.com/dev/reference/get10Xmatrix_h5.md)
- **Points:**
  [`createGiottoPoints()`](https://giotto-suite.github.io/GiottoClass/reference/createGiottoPoints.html)
- **Polygons:**
  [`createGiottoPolygonsFromMask()`](https://giotto-suite.github.io/GiottoClass/reference/createGiottoPolygon.html),
  [`createGiottoPolygonsFromGeoJSON()`](https://giotto-suite.github.io/GiottoClass/reference/createGiottoPolygon.html),
  [`createGiottoPolygonsFromDfr()`](https://giotto-suite.github.io/GiottoClass/reference/createGiottoPolygon.html),
  and for Vizgen
  [`readPolygonVizgenParquet()`](https://giottosuite.com/dev/reference/readPolygonVizgenParquet.md)
  and
  [`readPolygonFilesVizgenHDF5()`](https://giottosuite.com/dev/reference/readPolygonFilesVizgenHDF5.md)
- **Images:**
  [`createGiottoLargeImage()`](https://giotto-suite.github.io/GiottoClass/reference/createGiottoLargeImage.html),
  [`createGiottoLargeImageList()`](https://giotto-suite.github.io/GiottoClass/reference/createGiottoLargeImageList.html),
  [`read10xAffineImage()`](https://giottosuite.com/dev/reference/read10xAffineImage.md)
  (10x images with an alignment matrix)

See [generic piecewise object
assembly](https://giottosuite.com/dev/articles/obj_create_mod.md) for
how they fit together.

## Customizing the Giotto Object

By providing values to other
[`createGiottoObject()`](https://giotto-suite.github.io/GiottoClass/reference/create_giotto.html)
or
[`createGiottoObjectSubcellular()`](https://giotto-suite.github.io/GiottoClass/reference/create_giotto.html)
parameters, it is possible to add:

- **Cell** or **feature (gene) metadata**: see
  [addCellMetadata](https://giotto-suite.github.io/GiottoClass/reference/addCellMetadata.html)
  and
  [addFeatMetadata](https://giotto-suite.github.io/GiottoClass/reference/addFeatMetadata.html)
- **Spatial networks**: see [Spatial
  networks](https://giottosuite.com/dev/articles/networks.md)
- **Dimension reduction**: see [Dimension
  reduction](https://giottosuite.com/dev/articles/dimension_reduction.md)
- **Images**: see
  [createGiottoLargeImage](https://giotto-suite.github.io/GiottoClass/reference/createGiottoLargeImage.html)
- **giottoInstructions**: see [Create and change Giotto
  instructions](https://giottosuite.com/dev/articles/instructions.md)

For a more in-depth look at the `giotto` object structure, take a look
at the [introduction to giotto
classes](https://giottosuite.com/dev/articles/structure.md)
