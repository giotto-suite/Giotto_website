# Giotto Suite ecosystem

Giotto Suite is a set of R packages for representing and analyzing
spatial omics data. Each package has one job, so the suite can be
extended without changing its core. This page introduces each package
and what it is for.

Analysis

[**Giotto**readers and analysis workflows](#giotto)
[**GiottoLens**interactive viewer](#giottolens)

Core tools

[**GiottoUtils**shared utilities and installer](#giottoutils)
[**GiottoClass**the giotto object](#giottoclass)
[**GiottoVisuals**plotting](#giottovisuals)

Scalability

[**GiottoDisk**larger-than-memory data](#giottodisk)
[**GiottoKernels**compiled kernels](#compiled-backends)
[**GiottoIngest**fast import](#compiled-backends)

Downstream analysis

[**spatialDWLS**deconvolution](#downstream-analysis)
[**spatialHMRF**spatial domains](#downstream-analysis)
[**smotif**spatial motifs](#downstream-analysis) [**edgeICG**interaction
changed genes](#downstream-analysis) [**lrmap**ligand-receptor
co-location](#downstream-analysis)

Data and interoperability

[**GiottoData**example datasets](#giottodata) [**GiottoConnect**other
ecosystems and external tools](#giottoconnect)

core packages, always installed

The `disk_full` install on the
[Installation](https://giottosuite.com/dev/articles/installation.md)
page installs every package on this page except spatialHMRF, lrmap and
the [experimental packages](#experimental-packages).

## Analysis

### Giotto

[Giotto](https://giotto-suite.github.io/Giotto_website/) is the analysis
package built on the others. It contains the readers for each technology
and the analysis workflows: quality control, normalization, dimension
reduction, clustering, spatial genes, spatial domains, cell type
enrichment and deconvolution, and cell-cell interactions. Loading Giotto
also loads the core tools below.

### GiottoLens

[GiottoLens](https://github.com/giotto-suite/GiottoLens) is an
interactive viewer for GiottoDisk-backed data. It shows every cell and
transcript at full resolution in linked panels and talks to the R
session in both directions: selections in the viewer come back to R, and
R can drive the viewer. See the [GiottoLens
tutorial](https://giottosuite.com/dev/articles/giottolens.md).

## Core tools

The core tools are always installed and loaded together with Giotto. You
only install one of them separately to test a specific version or its
`dev` branch.

### GiottoUtils

[GiottoUtils](https://giotto-suite.github.io/GiottoUtils/) provides the
functions the other packages share internally, such as messages,
argument checks and data wrangling helpers. It also contains
`suite_install()`, which installs the suite. Otherwise you do not need
to use it directly.

### GiottoClass

[GiottoClass](https://giotto-suite.github.io/GiottoClass/) defines the
`giotto` object and its subobjects: expression, spatial locations,
polygons, transcripts, images, networks and more. It contains object
creation, data access and spatial operations such as aggregating
transcripts into cells.

### GiottoVisuals

[GiottoVisuals](https://giotto-suite.github.io/GiottoVisuals/) contains
the plotting functions: spatial, dimension reduction and expression
plots, at both the cell and the transcript level, together with color
scales and plot saving.

## Scalability

### GiottoDisk

[GiottoDisk](https://giotto-suite.github.io/GiottoDisk/) keeps datasets
larger than memory on disk, from import to analysis. Expression,
polygons and transcripts are stored in a project folder and read in
chunks, while the `giotto` object and the analysis functions stay the
same. On [Browse
datasets](https://giottosuite.com/dev/articles/datasets.md), filter on
GiottoDisk for the tutorials that run full slides this way.

### Compiled backends

Optional Rust backends make some steps faster. Nothing requires them:
every step has an R implementation, and installing a backend changes
speed, not results.

- [GiottoKernels](https://github.com/giotto-suite/GiottoKernels) holds
  the inner loops of compute-heavy steps.
- [GiottoIngest](https://github.com/giotto-suite/GiottoIngest) speeds up
  importing vendor output into GiottoDisk.
- [cosmxscan](https://github.com/drieslab/cosmxscan) reads CosMx count
  matrices quickly.

## Downstream analysis

Some analysis methods live in their own packages, so they can be
developed and cited on their own. You call them through Giotto functions
and do not need to load them yourself.

| Package | Method | Giotto function |
|----|----|----|
| [spatialDWLS](https://drieslab.github.io/spatialDWLS/) | cell type deconvolution | [`runDWLSDeconv()`](https://giottosuite.com/dev/reference/runDWLSDeconv.md) |
| [spatialHMRF](https://github.com/drieslab/spatialHMRF) | spatial domains with a hidden Markov random field | [`runHMRF()`](https://giottosuite.com/dev/reference/runHMRF.md) |
| [smotif](https://github.com/drieslab/smotif) | cell proximity and spatial motifs | [`cellProximityMotifs()`](https://giottosuite.com/dev/reference/cellProximityMotifs.md) |
| [edgeicg](https://github.com/drieslab/edgeicg) | interaction changed genes (edgeICG) | [`findInteractionChangedFeats()`](https://giottosuite.com/dev/reference/findInteractionChangedFeats.md) |
| [lrmap](https://github.com/drieslab/lrmap) | ligand-receptor co-location between cell types (in development) | [`spatCellCellcom()`](https://giottosuite.com/dev/reference/spatCellCellcom.md) |

spatialHMRF and lrmap are not part of the `disk_full` install yet.
Install them with `pak::pak("drieslab/spatialHMRF")` and
`pak::pak("drieslab/lrmap")`.

## Data and interoperability

### GiottoData

[GiottoData](https://giotto-suite.github.io/GiottoData/) provides small
example `giotto` objects from different technologies, used throughout
the tutorials to try each step in seconds. It also downloads larger
public datasets, either curated for Giotto or from
[SODB](https://gene.ai.tencent.com/SpatialOmics/). The scripts that
built the mini objects are in the repository, so you can reuse them.

### GiottoConnect

[GiottoConnect](https://giotto-suite.github.io/GiottoConnect/) connects
Giotto with other ecosystems and tools. It converts Seurat, AnnData
(`.h5ad`) and SpatialExperiment objects to and from Giotto, reads
SpatialData, and runs external methods on a `giotto` object: SPARK-X,
nnSVG, MAST, Scrublet, ONTraC, BANKSY, BayesSpace and CellChat. Python
tools install their own environment on first use (see [Python in Giotto
Suite](https://giottosuite.com/dev/articles/python.md)).

## Experimental packages

These packages are in development and are not installed by default.

- [GiottoDB](https://giotto-suite.github.io/GiottoDB/) explores on-disk
  processing through databases.
- [GiottoSeq](https://giotto-suite.github.io/GiottoSeq/) adds
  sequence-based spatial omics analysis.
