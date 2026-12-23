# spicyR ![spicyR hex sticker](inst/spicyR.png)

![R](https://img.shields.io/badge/R-%E2%89%A54.6-blue)![Bioconductor](https://img.shields.io/badge/Bioconductor-3.24-brightgreen)![licence](https://img.shields.io/badge/licence-GPL%20(%E2%89%A52)-lightgrey)

**Test whether cell types co-localise differently between groups of
patients.**

Do T cells gather around tumour cells more in one group of patients than
in another? spicyR tests this for every pair of cell types in imaging
and spatial transcriptomics data, comparing groups of patients or
relating co-localisation to survival. For each image it asks what
fraction of the cells of one type have a cell of another type within a
radius, and compares that with what you would expect if the cells had
been labelled at random, using the cells actually present. Holes, air
spaces and uneven cell density therefore do not by themselves create a
signal. Patients, not images or cells, are the units of the test. It
needs the type and position of every cell (for example imaging mass
cytometry, CODEX, MIBI, Xenium or CosMx), not spot-based data.

![Left, tumour cells marked by whether a T cell lies within 25 µm, with
the circle drawn around two of them. Right, box plots of the extra
fraction of tumour cells next to T cells, one point per patient, higher
in ER-positive than ER-negative
tumours.](reference/figures/spicyR_overview.png)

Left, tumour cells marked by whether a T cell lies within 25 µm, with
the circle drawn around two of them. Right, box plots of the extra
fraction of tumour cells next to T cells, one point per patient, higher
in ER-positive than ER-negative tumours.

## Quick start

``` r

library(spicyR)

spe <- SpatialDatasets::spe_Ali_2020()                          # breast cancer imaging mass cytometry
spe <- spe[, spe$ER.Status %in% c("neg", "pos")]
res <- spicy(spe, condition = "ER.Status", subject = "metabricId", r = 25,   # reference group: "neg"
             imageID = "file_id", cellType = "description")
topPairs(res)                                       # the most significant pairs
signifPlot(res)                                     # every pair at a glance
spicyBoxPlot(res, from = "T cells", to = "HR- Ki67+")   # proliferating tumour cells next to T cells
```

For your own data,
[`spicy()`](https://sydneybiox.github.io/spicyR/dev/reference/spicy.md)
accepts a `SpatialExperiment`, a `SingleCellExperiment` or a
`data.frame`. It looks for the columns `imageID` and `cellType` (name
yours with `imageID =` and `cellType =`) and takes coordinates from
`spatialCoords()`, or from columns `x` and `y`. The radius `r` is in the
units of the coordinates (the default, 50, suits micrometres).

**Reading a pair.** `from` → `to` is about the `to` cells: `T cells` →
`HR- Ki67+` asks how often proliferating tumour cells have a T cell
nearby. The effect is the extra fraction of `to` cells with a `from`
cell nearby, beyond what you would expect if the cells were mixed at
random (`effect = "count"` gives the number of extra `from` cells around
each `to` cell instead).

## What you get

- A table with one row per pair of cell types: the extra fraction of
  `to` cells next to `from` cells in each group, the difference, a
  p-value and an FDR-adjusted p-value. Each `to` cell counts once,
  however many `from` cells are beside it, so more tightly packed `from`
  cells do not inflate the effect.
- A plot of every pair at once, the per-image values behind any pair
  (interactive, to find the images worth looking at), and a plot of any
  image.
- The same test with covariates, several radii, more than two groups, or
  a survival outcome.

## Installation

spicyR 2, described here, is in Bioconductor 3.24 and later (R 4.6):

``` r

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("spicyR")
```

The latest development version is on GitHub:
`BiocManager::install("SydneyBioX/spicyR")`. Earlier Bioconductor
releases install spicyR 1.x.

## Coming from spicyR 1.x

spicyR 2.0 changes the default test to spicyR v2. The image-level test
of earlier versions (spicyR v1), which compares a per-image summary of
the L-function with a mixed model, is still available, with the same
results, as `spicy(..., method = "image")`.
[`topPairs()`](https://sydneybiox.github.io/spicyR/dev/reference/topPairs.md),
[`signifPlot()`](https://sydneybiox.github.io/spicyR/dev/reference/signifPlot.md),
[`spicyBoxPlot()`](https://sydneybiox.github.io/spicyR/dev/reference/spicyBoxPlot.md)
and
[`bind()`](https://sydneybiox.github.io/spicyR/dev/reference/bind.md)
work with both.

## Learn more

- [Introduction to
  spicyR](https://sydneybiox.github.io/spicyR/articles/spicyR.html): a
  full analysis of breast cancer imaging mass cytometry data.
- [The original image-level
  test](https://sydneybiox.github.io/spicyR/articles/image_method.html).
- [spicyr](https://sydneybiox.github.io/spicyr-py), the same analysis in
  Python, for SpatialData and AnnData objects.

## Citation

The default test of spicyR 2:

> Dohadwalla S, Rao S, Ameen F, Willie E, Ormerod JT, Patrick E (2026).
> spicyR enables robust, well-powered co-localisation tests in large
> spatial omics cohorts. *bioRxiv*.
> [doi:10.64898/2026.11.17.767438](https://doi.org/10.64898/2026.11.17.767438)

The original image-level test, `spicy(..., method = "image")`, the
default before spicyR 2:

> Canete NP, Iyengar SS, Ormerod JT, Baharlou H, Harman AN, Patrick E
> (2022). spicyR: spatial analysis of in situ cytometry data in R.
> *Bioinformatics* 38(11), 3099–3105.
> [doi:10.1093/bioinformatics/btac268](https://doi.org/10.1093/bioinformatics/btac268)

`citation("spicyR")` gives both, with BibTeX.

## Contact

Questions and bug reports: [GitHub
issues](https://github.com/SydneyBioX/spicyR/issues) or
<ellis.patrick@sydney.edu.au>. For developers:
[CONTRIBUTING](https://sydneybiox.github.io/spicyR/dev/CONTRIBUTING.md).

Authors: Nicolas Canete, Ellis Patrick, Sadiq Dohadwalla, Elijah Willie,
Nicholas Robertson, Alex Qin, Farhan Ameen and Shreya Rao. Licence: GPL
(\>= 2).
