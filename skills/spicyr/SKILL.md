---
name: spicyr
description: Tests whether cell types co-localise differently between groups of patients, or with survival, in imaging and spatial transcriptomics data with single-cell positions (IMC, CODEX, MIBI, Xenium, CosMx, MERSCOPE). Use when comparing the spatial arrangement of cells between conditions, such as cell-type colocalization (co-localisation), cell proximity, neighbourhoods (neighborhoods), spatial cell-cell interactions, immune infiltration or exclusion, for example "are CD8 T cells closer to tumour cells in responders?". Covers spicyR in R/Bioconductor and spicyr in Python (AnnData, SpatialData, pandas), for spatial omics, spatial proteomics and multiplexed imaging.
license: GPL-2.0-or-later
compatibility: R 4.6 with Bioconductor 3.24 or later (spicyR 2), or Python 3.10 or later (spicyr 2).
---

# spicyR: does co-localisation differ between groups of patients?

## When to use it

Use it when you have the position and type of every cell, images from several patients, and a question that compares
patients: two or more groups, a continuous variable, or survival.

It tests patients, not cells or images, and compares each image with random mixing of the cells actually present. In
its authors' benchmark (simulations and 74 analyses of 42 public datasets), spicyR 2 controlled false discoveries, had
more power than spicyR 1, and was more robust than most other methods to tears, holes and differences in cell number
([Dohadwalla et al. 2026](https://doi.org/10.64898/2026.11.17.767438), preprint).

Do not use it for spot-based data such as Visium, or to describe a single image or a single patient.

If the question is about co-localisation within a parent population (are CD8 T cells near the tumour, given where the
other immune cells are?), use `Statial::kontextualTest()` in R.

## Before you run it

- **Patients:** give the patient column as `subject`. Without it, every image is treated as a different patient.
- **Radius:** `r` is in the units of the coordinates. The default, 50, suits micrometres. If the coordinates are in
  pixels, convert them. Choose `r` before seeing results; 20 to 50 µm covers close neighbours.
- **Reference group:** set it with `ref`. Differences are the other group minus the reference.

## Python

```bash
pip install "spicyr[plot,anndata]"
```

```python
import spicyr

res = spicyr.spicy(
    cells,                                # DataFrame, AnnData or SpatialData, one row per cell
    condition="response", ref="non-responder",
    subject="patient", image_id="image", cell_type="cell_type",
    spatial_coords=("x", "y"),            # DataFrame columns; AnnData uses obsm["spatial"]
    r=20,
)
res.top_pairs()                                 # most significant pairs
res.top_pairs(from_="Tumour", to="CD8 T")       # one pair
res.signif_plot()                               # every pair
res.box_plot("Tumour", "CD8 T")                 # one point per image
```

## R

```r
BiocManager::install("spicyR")   # must be version 2 or later: packageVersion("spicyR")
library(spicyR)

res <- spicy(
  cells,                         # data.frame, SpatialExperiment or SingleCellExperiment
  condition = "response", ref = "non-responder",
  subject = "patient", imageID = "image", cellType = "cell_type",
  spatialCoords = c("x", "y"),
  r = 20
)
topPairs(res)
topPairs(res, from = "Tumour", to = "CD8 T")
signifPlot(res)
spicyBoxPlot(res, from = "Tumour", to = "CD8 T")
```

## Reading the table

`from → to` is about the `to` cells: how often they have a `from` cell within `r`, compared with what you would expect
if the cells in the image were mixed at random. For "are CD8 T cells near tumour cells?", read `from = Tumour`,
`to = CD8 T`. The reverse row asks a different question.

- `excess_ref`, `excess_comp`: the effect in the reference group and in the other group. Above 0, more `to` cells have
  a `from` cell nearby than expected; below 0, fewer.
- `excess_difference`: the other group minus the reference.
- `p_value`, and `p_adj` adjusted across all pairs tested. Use `p_adj` when you looked at every pair.

## Reporting a result

Say it like this:

- "More CD8 T cells had a tumour cell within 20 µm than expected, and this excess was larger in responders than in
  non-responders."
- For negative effects: "Fewer CD8 T cells had a tumour cell within 20 µm than expected."

Give the radius, the number of patients in each group, the effect in each group and the p-value. Do not say that the
cells attract, interact with or move towards each other: the test shows where cells are, not why.

## Code written for spicyR 1

Older examples use an earlier test. Do not copy these:

| Old | Now |
|---|---|
| `Rs = c(20, 50)` | `r = 20` |
| `sigma = 50` | leave it out; it selects the original test |
| `BPPARAM`, `nCores` | `cores` |
| `imageIDCol`, `cellTypeCol`, `spatialCoordCols` | `imageID`, `cellType`, `spatialCoords` |
| `method = "image"` | leave it out, unless you need to reproduce a spicyR 1 analysis |
| `spicy(alternateResult = Kontextual(...))` | `Statial::kontextualTest()` |

## More

- R: https://sydneybiox.github.io/spicyR/articles/spicyR.html
- Python: https://sydneybiox.github.io/spicyr-py/tutorial.html
