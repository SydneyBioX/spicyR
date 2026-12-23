#' Test for changes in the co-localisation of cell types between conditions
#'
#' `spicy()` tests, for every ordered pair of cell types `from` → `to`, whether the co-localisation of
#' the two types differs between conditions, or is associated with survival. A pair asks whether `to`
#' cells are placed near `from` cells more than other cells are.
#'
#' **`method = "cell"` (the default).** In each image, the share of `to` cells with at least one `from`
#' cell within radius `r` is compared with its exact expectation q if the `to` cells were a random choice
#' among the cells that are not `from` cells. The effect (`effect = "fraction"`, the default) is the
#' **fraction of `to` cells placed next to (or kept away from) `from` cells**. For a pair that attracts
#' (more `to` cells next to `from` cells than q over all images together) it is (observed share - q) / (1 - q):
#' if a fraction f of the `to` cells were moved next to `from` cells, the effect is f. For a pair that avoids
#' it is (observed share - q) / q: if a fraction f of the `to` cells that would have a `from` cell nearby were
#' moved away, the effect is -f. Either way it does not depend on how densely the `from` cells are
#' packed. It does not depend on how many there are either when the `to` cells are otherwise mixed at random; when both
#' types share a part of the tissue, it also grows with the number of `from` cells. The side is chosen once per pair from all images with a condition, without the
#' conditions, and is reported in the `side` column. `effect = "count"` gives the number of extra `from`
#' cells within `r` of each `to` cell instead; it also reflects how many `from` cells surround a `to` cell
#' (depth of infiltration), but it grows with how densely the `from` cells are packed, so a change in
#' packing alone can appear as a change in co-localisation. Images are combined within patients and
#' patients within conditions by a frailty GEE with a second random effect for the images of a patient (each image
#' is weighted by 1 / (its sampling variance + the between-image variance), so one large image cannot outweigh the
#' patient's other images), and the difference between conditions is tested with a
#' CR2 cluster-robust variance on Satterthwaite degrees of freedom, with **patients (`subject`) as the
#' units**. The difference is adjusted for any `covariates`, and, with `adjustAbundance = TRUE`, for the
#' log share of the `from` type in each image; the unadjusted test is then reported alongside
#' (`unadjusted_*` columns).
#'
#' An adjustment that differs between a patient's images (the `from` type's share, or an image-level covariate)
#' can relate to the effect differently within a patient than between patients. Each such column therefore gets a
#' second column, its plain average over the patient's images: the conditions are compared at equal patient averages,
#' and the reported effect of the adjustment (`<column>_effect`) is its slope within patients. For example, with
#' images of 10% and 30% `from` cells in one patient, the average 20% describes the patient and the 10% and 30%
#' the slope within it. The between-image variance is then estimated within patients from what the adjustments leave
#' (each patient's own mean free; `tau2_image`), and the patient variance (`tau2`) from the patients' average effects
#' and adjustments, each by Paule-Mandel. An adjustment with one value per patient (for example age) gets no
#' second column. Adjustment cannot fully remove a confounder that is measured with noise: when the adjustment varies
#' mostly within patients, patients have few images and it differs by condition, some bias remains.
#'
#' When nearly every cell has a `from` cell within `r` (q close to 1), there is little room for attraction and
#' an attracting pair's images carry little information; a smaller `r` is more informative.
#'
#' The extra fraction is bounded: an image of an avoiding pair with no `to` cell next to a `from` cell has the
#' effect -1, and an image of an attracting pair with every `to` cell next to one has +1. A patient is informative at
#' a radius when at least one of its images is not at -1 or +1. A radius where one condition has no informative
#' patient is not tested: that condition's patients all have the same effect, so its spread is exactly 0 and the
#' standard error would rest on the other condition alone. Its p-value is `NA` (with adjustment, `adjusted_for` is
#' `"none (no_information)"`), and it is left out of the combination over radii. With more than two conditions, a
#' pair where any condition has no informative patient is not tested.
#'
#' The standard error of the difference is the sum of each condition's own CR2 variance, on Satterthwaite degrees of
#' freedom; with adjustment, the CR2 variance of the adjusted design. `variance = "hartung_knapp"` keeps its own
#' variance.
#'
#' Without adjustment, the CR2 t of two conditions is corrected for skewness (a one-term Edgeworth expansion, Hall's
#' transformation) before its p-value is taken: with conditions of unequal size, right-skewed patient effects make
#' the t of the smaller condition's mean skewed, with too many small p-values on one side. The skewness comes from
#' the patients' residuals, pooled over both conditions and weighted as in the test, and is shrunk by its own
#' uncertainty, so that the correction fades out in small studies; it also vanishes for
#' conditions of equal size and weight, and is not applied when a condition has fewer than 3 patients. The difference, standard error and df are unchanged.
#'
#' For a self-pair (`from` = `to`) every cell can carry the label, so random labelling moves both the cells counted
#' and their neighbours. Its variance is the random-labelling variance of the self-pair (for the radius graph and for
#' the k nearest neighbours), not the variance of a pair of two types. For the extra fraction this variance
#' depends on how many neighbours each pair of nearby cells shares, which takes time in proportion to the number of
#' cells times the square of the number of neighbours per cell. With a radius, the shared neighbours are by default
#' counted from `selfVarianceCells` randomly chosen cells of each image and scaled up (`selfVariance = "sampled"`),
#' an unbiased estimate of the variance; the sample is fixed by the image, so results are reproducible.
#' `selfVariance = "exact"` counts them for every cell; `"geometric"` takes two cells to share their local density
#' times the area where their two discs overlap; `"geometricSampled"` corrects that with the sampled cells. The count
#' effect and the k nearest neighbours always use the exact variance.
#'
#' With the extra fraction, an image whose room on the pair's side (the `to` cells without a `from` neighbour
#' expected by chance for an attracting pair, those with one for an avoiding pair) is below one cell is not used:
#' its effect could not show the pair's side, and could be large in the other direction. The side is chosen first,
#' from every image.
#'
#' A patient's weight within its condition grows with the information of its images, so one or two patients can
#' carry nearly all of a condition's weight. A radius where a condition's effective patients (Kish's
#' (sum w)^2 / sum w^2 of the patients' weights w) fall below the smaller of 3 and half the number of its patients
#' that contribute at that radius is not tested: its p-value is `NA` (with adjustment, `adjusted_for` is
#' `"none (few_effective_units)"`), and it is left out of the combination over radii. A condition of 3 patients with
#' equal weights can therefore be tested. With more than two conditions, a pair where any condition falls below this
#' is not tested.
#'
#' Images with a missing condition are left out of every step: the choice of the side, the between-image
#' variance and the tests.
#'
#' A test (of any condition) is not done when its Satterthwaite degrees of freedom are below 1 or not finite
#' (`not_tested` is `"too_few_df"`): its p-value is `NA` and it is left out of the BH adjustment.
#'
#' **Survival.** With a `survival::Surv` outcome, a null Cox model of the outcome on the `covariates` gives each
#' patient's martingale residual M, and the effect is regressed on M (with the covariates, and with
#' `adjustAbundance = TRUE` the log share of the `from` type) by the same frailty model, CR2 variance and
#' Satterthwaite df; its numerator is Cox's score statistic. The covariates are on both sides: in the null Cox model
#' (an image-level covariate as its average over the patient's images) and in the model of the effect. Patients with
#' no outcome (or with a covariate missing in all their images) are left out before anything else, so the result is
#' that of the data without them. A survival outcome is tested at one radius. A pair is tested when, among its
#' informative patients (those with an outcome and an image row for the pair), there is at least one death
#' (`"no_deaths"`) and one survivor (`"no_survivors"`), and at least q + 2 patients (`"too_few_units"`), q being the
#' number of columns of the patient design: 2 (intercept and M), plus one per covariate column, plus one more for
#' each column that varies between a patient's images (the abundance share always does): 4 patients without
#' covariates, 5 with one patient-level covariate, 6 with the abundance share. `n_deaths` reports the informative
#' patients' deaths; with fewer than 3 the test has little power. The hazard ratio (`hazard_ratio_sd`, per standard
#' deviation of the effect; `log_hr_per_unit`, per unit) is from a Cox model of the outcome on each patient's
#' shrunken effect (from the frailty model of the effect on the covariates, without M) and the covariates; its
#' standard error `log_hr_se` is model-based and approximate (it ignores that the shrunken effect is estimated), so
#' the score test's `p_value` is the only p-value of a pair.
#' A column that varies between a patient's images (the abundance share, or an image-level covariate) enters
#' both frailty models with its patient average, as for the condition tests (see above): the between-image
#' variance is then re-estimated within patients (`tau2_image`) and `tau2` from the patients' averages.
#'
#' **`method = "image"` (the original spicyR test).** A per-image L-function summary of each pair is
#' compared between conditions with a weighted linear model, or a mixed model when `subject` is given
#' (Canete et al. 2022). With `cellWeights` (see [getPairwise()]), cells enter each label with a weight,
#' for example the confidence of a classifier, instead of through a single cell type.
#'
#' @param cells A `data.frame`, `SingleCellExperiment` or `SpatialExperiment` with one row (column) per
#'   cell, or (cell method) the path of a SpatialData or AnnData Zarr store (read with the Rarr package). From a
#'   store, the columns are read a block of rows at a time and the coordinates a batch of whole images at a time,
#'   so the table is never held in memory; the results are those of the same cells given as a `data.frame`.
#'   Column names then refer to the table's `obs`; `imageID` defaults to the table's region key and
#'   `spatialCoords` to its `obsm` array `"spatial"`. A `SpatialData` object (spatialdataR) read from a store
#'   is read from that store in the same way; one built in memory is analysed from its table.
#' @param condition The column of the image-level condition (from a store, a column of `imageInfo`): two groups;
#'   more than two groups (cell method: each level against the reference, and an overall test of all of them); a
#'   number with more than two values, taken as continuous (cell method: the slope of the effect on it); or a
#'   `survival::Surv` column for a survival outcome. Give a factor to compare numeric values as groups.
#' @param subject The column of the patient (unit) of each image. Images of one patient are combined;
#'   if omitted, every image is its own patient.
#' @param covariates Image- or patient-level columns to adjust for (cell method: added to the design of
#'   the excess, with the patient average of an image-level one (see Details), and the effect of each is reported
#'   as `<column>_effect` and `<column>_p_value`, for an image-level one its slope within patients; survival: added
#'   to the null Cox model and to the model of the effect, see Details).
#' @param imageID,cellType,spatialCoords Column names of the image, cell type and coordinates. For a Zarr
#'   store, `spatialCoords` is either two `obs` columns or the name of one `obsm` array (its first two columns).
#' @param r Radius (or radii) of the neighbourhood, in the units of the coordinates. Cell method: one
#'   radius (default 50, which suits micrometres), or several to be combined by `combine` (two conditions only; a survival outcome takes one
#'   radius). Image method: the radii of the L function (default 20, 50 and 100).
#' @param from,to Cell types to test (all ordered pairs by default).
#' @param method `"cell"` (spicyR v2, the default) or `"image"` (spicyR v1, the original spicyR test).
#' @param effect Cell method: `"fraction"` (the default), the extra fraction of `to` cells with at least
#'   one `from` cell within `r`; or `"count"`, the number of extra `from` cells within `r` of each `to` cell.
#'   `"allocation"`, the earlier name of `"fraction"`, is also accepted.
#'   With `k`, "within `r`" means among the cell's `k` nearest neighbours.
#' @param k Cell method: use the `k` nearest neighbours instead of a radius.
#' @param combine Cell method with several radii: `"davies"` (the default: Davies' upper bound on the max-T
#'   p-value, a closed form that is never smaller than the exact p-value and takes microseconds for any number of
#'   radii; slightly conservative, about 1.1 times the exact p-value with 4 radii and 1.3 to 1.4 times with 8 to 16),
#'   `"maxT"` (the exact max-T p-value with the sandwich correlation across radii) or `"cauchy"` (Cauchy combination).
#'   Both `"davies"` and `"maxT"` use the largest |z| over the radii; Davies' bound needs only the correlations of
#'   neighbouring radii, the exact p-value all of them. The max-T p-value is the multivariate normal probability
#'   that the largest |z| over the radii is at least the one observed, computed as a sum of first-exceedance terms
#'   by the quasi-Monte Carlo method of Genz and Bretz to a relative error of about 0.1\% (by quadrature for two
#'   radii); the same inputs always give the same value. A radius whose correlation with a smaller kept radius
#'   exceeds 0.995 is left out. Choose one radius from the relationship of interest when you can; when the scale is
#'   unknown, we recommend about 4 radii spanning the range of interest, none below about one cell diameter: many
#'   closely spaced radii add little information (neighbouring radii are highly correlated), cost some power, make
#'   the correlation hard to estimate with few patients and, with max-T, are slower (with 25 radii, about a second
#'   per pair against a few milliseconds with 4); radii below a cell diameter can be liberal in large cohorts. With
#'   max-T, `$cellResults` has `maxT_converged`: `TRUE` when the pair's p-value met the 0.1\% error target, `FALSE`
#'   when the integrator stopped at its limit of points first (its error may then be larger).
#' @param adjustAbundance Cell method: adjust the test for the log share of the `from` type in each image
#'   (default `FALSE`), and for its patient average when patients have several images (see Details). Its effect
#'   is reported as `abundance_effect` (then the slope within patients). It does not separate more `from`
#'   cells from more densely packed ones, and it removes real effects when the share tracks the condition.
#' @param variance Cell method: `"cr2"` (the default: each condition's CR2 variance, on Satterthwaite df, see
#'   Details) or `"hartung_knapp"` (the model-based variance, scaled by
#'   the Pearson statistic when that exceeds its df and never below CR2, on m - 2 df).
#' @param ref Cell method: the reference level of `condition` (not for a continuous condition).
#' @param cores Number of threads (cell method) or cores (image method).
#' @param tableKey Cell method with a SpatialData store or object: the name of the cell table in `tables/` (by
#'   default the only table, or the one called `"table"`).
#' @param imageInfo Cell method: a table with one row per image, for `condition`, `subject`, `covariates` or a
#'   survival outcome that are not columns of the cell table: a `data.frame` whose `imageID` column, or else its
#'   row names, gives the image IDs, or the name of a table of the SpatialData store or object. Every image of the
#'   cells needs a row, and every row an image. A `survival::Surv` column given as `condition` makes a survival
#'   analysis, also from a store.
#' @param selfVariance Cell method, extra fraction with a radius: how a self-pair's variance counts the
#'   neighbours shared by nearby cells: `"sampled"` (the default), `"exact"`, `"geometricSampled"` or `"geometric"`
#'   (see Details). With soft `cellWeights`, `"exact"` gives the exact moments of the pairs tested under random
#'   labelling of all cells, and any other value the closed form described under `cellWeights`.
#' @param selfVarianceCells The number of cells sampled in each image for `selfVariance = "sampled"` or
#'   `"geometricSampled"` (every cell when an image has no more).
#' @param cellWeights Optional cell weights in \[0, 1\], in the order of `cells`: a numeric vector with one weight
#'   per cell for its own cell type (for example a quality score), or a matrix (or sparse `Matrix`) of soft cell type
#'   membership with one row per cell and one named column per label (for example a classifier's confidence). With
#'   a matrix, `from` and `to` name its columns, and labels may overlap (a group and its subtypes). Cell method: a
#'   `to` cell counts with its weight, and its score is the chance that it has a `from` neighbour within `r` if each
#'   cell were a `from` cell with probability its `from` weight (allocation), or the summed `from` weight of its
#'   neighbours (count). The null shuffles the `to` weights over the cells whose `from` weight is below 1 (so a cell
#'   of the `from` type with weight 0.6 is a candidate with the remaining 0.4), and its exact mean and variance
#'   replace those of random labelling; weights of 1 give the results of the cell types. The abundance share is the
#'   `from` label's summed weight over the image's cells. A label with itself, and a pair where some `to` cells have
#'   `from` weight 1 (for example a group and one of its subtypes), are tested instead under random labelling of all the
#'   image's cells, each cell keeping its pair of `from` and `to` weights and never its own neighbour, with the mean
#'   and variance of the score under that permutation (fraction: by default from a closed form that corrects every
#'   pair of cells exactly for sampling without replacement, exact for up to two cells and second order in 1 / cells;
#'   `selfVariance = "exact"` computes them exactly, at a cost of cells x neighbourhood size^2 per image; count:
#'   exact) (for the count effect, as for a self-pair of cell types,
#'   the expected score is a share of the summed `from` weight around all the cells, the share that gives the
#'   difference a mean of 0). With 0/1 weights a label with itself gives the self-pair of that cell type (fraction:
#'   with the variance of `selfVariance`). One cell with `from` weight 1 and a `to` weight above 0 in any image is
#'   enough to test a pair this way in every image. One radius and cells in memory. Image method: see
#'   [getPairwise()].
#' @param alpha Cell method with more than two conditions: the level of the gate for the follow-up comparisons (pairs
#'   whose `overall_p_adj` is at most `alpha` are followed up; see [topFollowUps()]). Default 0.05.
#' @param ... Arguments of the image method: `sigma`, `alternateResult`, `minLambda`, `weights`,
#'   `weightsByPair`, `weightFactor`, `weightZThreshold`, `window`, `window.length`, `edgeCorrect`,
#'   `includeZeroCells`, `verbose`, `BPPARAM`. Supplying `alternateResult` selects the image method.
#' @return A `SpicyResults` object. `topPairs()`, `signifPlot()`, `spicyBoxPlot()` and `bind()` work
#'   for both methods. For the cell method, `$cellResults` holds the full table: for the extra fraction,
#'   the pair's `side` (`"attract"` or `"avoid"`, which sets the scale of the effect), the effect in each
#'   condition (`excess_ref`, `excess_comp`, at the average covariates), the difference
#'   (`excess_difference`), its standard error, df, p-value and BH-adjusted p-value, the frailty variance, the
#'   between-image variance (`tau2_image`; of the adjusted test when it was adjusted for a column that differs
#'   between a patient's images) and, when the test was adjusted, what for (`adjusted_for`), the effect
#'   and p-value of each adjustment, and the unadjusted test (`unadjusted_difference`, `unadjusted_p_value`, `unadjusted_p_adj`).
#'   With more than two groups, one row per pair and level against the reference, and the overall test of the pair
#'   (`overall_F` on `overall_df1` and `overall_df2` df, `overall_p_value`, `overall_p_adj`: the CR2 Wald test of
#'   every level equal to the reference, with the HTZ small-sample F of Tipton and Pustejovsky 2015; Pustejovsky and
#'   Tipton 2018, eqs. 12-13: the approximate Hotelling's T^2 test that all the condition means are equal, which does
#'   not depend on the reference; with two levels it is the t-test, F = t^2). A pair is tested only when every level
#'   passes the rules below. For the pairs called by the overall test (`overall_p_adj` at most `alpha`),
#'   `$followUpResults` compares every two levels, each by the two-condition test on the patients of those two levels,
#'   Bonferroni-corrected within the pair at the Benjamini-Bogomolov level (see [topFollowUps()]). With a continuous
#'   condition, one row per pair: the effect at the condition's mean (`excess_mean`) and its slope per unit of the
#'   condition (`excess_slope`), with its CR2 standard error and Satterthwaite df, in place of the two groups' columns.
#'   With a survival outcome, one row per pair: the score test (`score_coefficient`, the coefficient of M, with
#'   `score_se`, `score_df`, `p_value`, `p_adj`), the hazard ratio (`hazard_ratio_sd`, `log_hr_sd`, `log_hr_se`,
#'   `log_hr_per_unit`), `tau2`, the informative patients' deaths (`n_deaths`) and, with `adjustAbundance = TRUE`,
#'   the test without the abundance share (`unadjusted_p_value`, `unadjusted_hazard_ratio_sd`, `unadjusted_p_adj`).
#'   For a survival outcome, a continuous condition, more than two conditions and adjusted tests (`covariates` or
#'   `adjustAbundance`), at one radius, `$unitInfluence` holds, for every row of `$cellResults` and every patient
#'   (column; every image without `subject`), the patient's CR2 contribution to the test of `p_value` (the score
#'   coefficient, the slope, or the difference from the reference): with `variance = "cr2"` their squares sum to its
#'   squared standard error, and the cross-products of two rows estimate the covariance of their estimates (see
#'   [testCorrelation()]). A patient with no outcome, or with no image row in a pair, contributes 0; the row of a pair
#'   not tested is `NA`.
#'   Every requested pair has a row: `not_tested` gives why a pair (or, in `$radiusResults`, a radius) was not tested
#'   (`"one_patient_per_group"`, `"no_information"`, `"few_effective_units"`, `"no_variation"` or `"too_few_df"`; for a
#'   continuous condition also `"too_few_units"` or `"design_not_full_rank"` (the condition does not vary); for
#'   survival also `"no_deaths"`, `"no_survivors"` or `"too_few_units"`; `NA` when it was), and its p-value is then
#'   `NA` and not counted in the BH adjustment. `$effect` records which effect was estimated.
#'   `$pairwiseAssoc` holds each pair's effect in every image and `$imageWeights` each image's share of its
#'   condition's information in the pair's test; with two conditions, `$conditionInformation` holds that information
#'   for each pair (one column per condition: the sum of the weights of its patients). With adjustment or several radii these
#'   three are those of the unadjusted test at the radius nearest the median. [testCorrelation()] uses them to
#'   estimate the correlation between the pairs' tests.
#' @references Dohadwalla S, Rao S, Ameen F, Willie E, Ormerod JT, Patrick E (2026). spicyR enables robust,
#'   well-powered co-localisation tests in large spatial omics cohorts. bioRxiv.
#'   \doi{10.64898/2026.11.17.767438} (the default test)
#'
#'   Canete NP et al. (2022). spicyR: spatial analysis of in situ cytometry data in R.
#'   Bioinformatics 38(11), 3099-3105. \doi{10.1093/bioinformatics/btac268} (`method = "image"`)
#'
#'   Bell RM, McCaffrey DF (2002). Bias reduction in standard errors for linear regression with multi-stage
#'   samples. Survey Methodology 28(2), 169-181.
#'
#'   Pustejovsky JE, Tipton E (2018). Small-sample methods for cluster-robust variance estimation and hypothesis
#'   testing in fixed effects models. Journal of Business & Economic Statistics 36(4), 672-683.
#'   \doi{10.1080/07350015.2016.1247004}
#'
#'   Tipton E, Pustejovsky JE (2015). Small-sample adjustments for tests of moderators and model fit using robust
#'   variance estimation in meta-regression. Journal of Educational and Behavioral Statistics 40(6), 604-634.
#'   \doi{10.3102/1076998615606099}
#'
#'   Paule RC, Mandel J (1982). Consensus values and weighting factors. Journal of Research of the National
#'   Bureau of Standards 87(5), 377-385. \doi{10.6028/jres.087.022}
#'
#'   Hartung J, Knapp G (2001). A refined method for the meta-analysis of controlled clinical trials with binary
#'   outcome. Statistics in Medicine 20(24), 3875-3889. \doi{10.1002/sim.1009}
#'
#'   Liu Y, Xie J (2020). Cauchy combination test: a powerful test with analytic p-value calculation under
#'   arbitrary dependency structures. Journal of the American Statistical Association 115(529), 393-402.
#'   \doi{10.1080/01621459.2018.1554485}
#' @examples
#' data("diabetesData")
#' # spicyR v2: patients ("case") are the units
#' # the extra fraction of Th cells, and of beta cells, with a Tc cell within 50 units
#' res <- spicy(diabetesData, condition = "stage", subject = "case", r = 50,
#'              from = "Tc", to = c("Th", "beta"))
#' topPairs(res)
#' res$cellResults
#'
#' # the extra number of Tc cells within 50 units of each Th cell
#' resCount <- spicy(diabetesData, condition = "stage", subject = "case", r = 50,
#'                   from = "Tc", to = "Th", effect = "count")
#'
#' # the original image-level test
#' resImage <- spicy(diabetesData, condition = "stage", subject = "case",
#'                   from = "Tc", to = "Th", method = "image")
#' topPairs(resImage)
#' @aliases spicy
#' @export
#' @concept test
spicy <- function(cells,
                  condition,
                  subject = NULL,
                  covariates = NULL,
                  imageID = "imageID",
                  cellType = "cellType",
                  spatialCoords = c("x", "y"),
                  r = NULL,
                  from = NULL,
                  to = NULL,
                  method = c("cell", "image"),
                  effect = c("fraction", "count", "allocation"),
                  k = NULL,
                  combine = c("davies", "maxT", "cauchy"),
                  adjustAbundance = FALSE,
                  variance = c("cr2", "hartung_knapp"),
                  ref = NULL,
                  cores = 1,
                  tableKey = NULL,
                  imageInfo = NULL,
                  cellWeights = NULL,
                  selfVariance = c("sampled", "exact", "geometricSampled", "geometric"),
                  selfVarianceCells = 50,
                  alpha = 0.05,
                  ...) {
  dots <- list(...)
  if (.is_class(cells, "SpatialData")) {   # spatialdataR: its table's store, or the table in memory
    sd <- .spatialdata_input(cells, tableKey, imageInfo)
    if (!is.null(sd$path)) { cells <- sd$path; tableKey <- sd$table } else {
      cells <- sd$cells; imageInfo <- sd$info
      if (missing(imageID) && !is.null(sd$region_key)) imageID <- sd$region_key
    }
  }
  from_store <- .is_store(cells)
  if (missing(method) && !is.null(dots$alternateResult)) {
    method <- "image"
    message("`alternateResult` given: using method = \"image\" (the original spicyR test).")
  } else if (missing(method) && !is.null(dots$sigma)) {
    method <- "image"
    message("`sigma` belongs to the original spicyR test, so that test is used (method = \"image\"). For the current test, ",
            "leave out `sigma` and give one radius, e.g. r = ", .first_radius(r, dots$Rs), ".")
  }
  method <- match.arg(method)
  if (from_store && method == "image")
    stop("a SpatialData store is read by method = \"cell\"; for method = \"image\" give the cells as a data.frame.",
         call. = FALSE)
  if (method == "image" && !missing(effect)) message("`effect` is used by method = \"cell\" only; ignored.")
  if (method == "image") {
    return(do.call(.spicyImage, c(list(cells = cells, condition = condition, subject = subject, covariates = covariates,
                                       imageID = imageID, cellType = cellType, spatialCoords = spatialCoords,
                                       r = r, from = from, to = to, cores = cores,
                                       cellWeights = cellWeights), dots)))
  }
  gone <- intersect(names(dots), c("frailty", "labelClustering", "imageHeterogeneity"))
  if (length(gone)) stop("`", gone[1], "` is not an argument of spicy(): the cell method always uses the patient ",
                         "frailty and the image random effect, without label-clustering inflation.", call. = FALSE)
  # spicyR 1 arguments: the workers are taken from `BPPARAM`/`nCores`; the cell method has no window
  for (old in intersect(c("BPPARAM", "nCores"), names(dots))) {
    warning("`", old, "` is deprecated; use `cores` (the number of workers) instead.", call. = FALSE)
    if (missing(cores) && !is.null(dots[[old]])) cores <- .n_workers(dots[[old]])
    dots[[old]] <- NULL
  }
  win <- intersect(c("window", "window.length"), names(dots))
  if (length(win)) {
    warning("`", paste(win, collapse = "`, `"), "` ignored: method = \"cell\" counts the cells within `r` of ",
            "each cell and uses no window.", call. = FALSE)
    dots[win] <- NULL
  }
  if (is.null(dots$sigma)) dots$sigma <- NULL
  if (!is.null(dots$Rs))
    stop("`Rs` is now `r`: use r = ", .first_radius(dots$Rs), " (one radius is enough).", call. = FALSE)
  if (length(dots)) {
    old <- intersect(names(dots), names(formals(.spicyImage)))
    new <- setdiff(names(dots), old)
    stop(if (length(new)) paste0("unknown arguments: ", paste(new, collapse = ", "), ". "),
         if (length(old)) paste0("not used by the current test: ", paste(old, collapse = ", "), ". Leave them out. ",
                                 "They belong to method = \"image\", the original spicyR test."), call. = FALSE)
  }
  combine <- match.arg(combine); variance <- match.arg(variance); effect <- match.arg(effect)
  if (effect == "allocation") effect <- "fraction"
  if (is.null(r) && is.null(k)) r <- 50
  weighted <- !is.null(cellWeights)
  if (weighted && (from_store || !is.null(k) || length(r) != 1L))
    stop("`cellWeights` needs the cells as a data.frame or SingleCellExperiment, and one radius `r` (no `k`).",
         call. = FALSE)
  if (!is.null(k) && length(r)) { message("`k` given: using the k nearest neighbours; `r` is ignored."); r <- NULL }

  # image-level columns that are not columns of the cell table come from imageInfo (one row per image)
  need <- unique(c(condition, subject, covariates))
  if (is.character(imageInfo) && length(imageInfo) == 1L) {
    if (!from_store) stop("`imageInfo` names a table of a SpatialData store or object; give a data.frame here.",
                          call. = FALSE)
    imageInfo <- .store_obs_frame(cells, imageInfo)
  }
  if (from_store) {
    # a SpatialData store: the cell table is read a block of rows at a time, the cells a batch of whole images at a time
    st <- .store_table(cells, tableKey)
    if (missing(imageID) && !is.null(st$attrs$region_key)) imageID <- st$attrs$region_key
    if (missing(spatialCoords) && "spatial" %in% st$obsm) spatialCoords <- "spatial"
    info_cols <- intersect(setdiff(need, st$obs_columns), names(imageInfo))
    if (!is.null(subject) && !subject %in% c(st$obs_columns, info_cols)) stop("`subject` column not found.", call. = FALSE)
    miss <- setdiff(covariates, c(st$obs_columns, info_cols))
    if (length(miss)) stop("covariates not found: ", paste(miss, collapse = ", "), call. = FALSE)
    survival <- condition %in% info_cols && inherits(imageInfo[[condition]], "Surv")
    ctx <- .cell_context_store(st, if (!condition %in% info_cols) condition,
                               if (!is.null(subject) && !subject %in% info_cols) subject, setdiff(covariates, info_cols), imageID, cellType, .store_coord_spec(st, spatialCoords),
                               ref = ref)
  } else {
    .check_reserved_names(need, imageID, cellType)
    # the cells stay in input order (no sorted copy); .cell_context() takes the types in the sorted order
    cells <- .format_data(cells, imageID, cellType, spatialCoords, FALSE, ids = FALSE, sort = FALSE)
    info_cols <- intersect(setdiff(need, names(cells)), names(imageInfo))
    if (!is.null(subject) && !subject %in% c(names(cells), info_cols)) stop("`subject` column not found.", call. = FALSE)
    survival <- inherits(if (condition %in% info_cols) imageInfo[[condition]] else cells[[condition]], "Surv")
    if (survival && !condition %in% info_cols) {
      sv <- cells[[condition]]; cells$.time <- sv[, 1]; cells$.event <- sv[, 2]; cells[[condition]] <- NULL
    }
    ctx <- .cell_context(cells, if (!survival && !condition %in% info_cols) condition,
                         if (!is.null(subject) && !subject %in% info_cols) subject, "imageID", "cellType", c("x", "y"),
                         ref = ref, survival = survival, by_image = TRUE, dataset = weighted)
    if (weighted) memb <- .membership(cellWeights, nrow(cells), cells$cellType)
  }
  if (!is.null(imageInfo))
    ctx <- .cell_image_info(ctx, .image_info_table(imageInfo, ctx$image_labels, imageID), info_cols, condition,
                            subject, ref, survival)
  selfVariance <- match.arg(selfVariance)
  if (!is.numeric(selfVarianceCells) || length(selfVarianceCells) != 1L || !is.finite(selfVarianceCells) || selfVarianceCells < 1)
    stop("`selfVarianceCells` must be a positive number of cells.", call. = FALSE)
  ctx$self_var <- list(method = selfVariance, cells = as.integer(selfVarianceCells))
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("`alpha` must be a number between 0 and 1.", call. = FALSE)
  ctx$alpha <- alpha
  pheno <- ctx$pheno
  types <- if (weighted) memb$labels else ctx$type_labels
  bad <- setdiff(c(from, to), types)
  if (length(bad)) stop(if (weighted) "not a column of `cellWeights`: " else "cell type not found: ",
                        paste(bad, collapse = ", "), call. = FALSE)
  # from -> to: are `to` cells placed next to `from` cells (fraction: the extra fraction of `to` cells with a `from`
  # cell within r; count: extra `from` cells within r of each `to` cell), beyond the `to` cells being a random subset
  # of the cells that are not `from` cells. This is the core's own (counted, centre) order, so pairs pass through.
  pairs <- enumerate_pairs(from, to, types, "binomial")

  Z_extra <- NULL
  if (!is.null(covariates)) {
    miss <- setdiff(covariates, names(pheno))
    if (length(miss)) stop("covariates not found: ", paste(miss, collapse = ", "), call. = FALSE)
    # one row per image, NA where a covariate is missing (those images are left out of the covariate model)
    Z_extra <- .covariate_columns(covariates, pheno)
  }

  radii <- if (is.null(k)) sort(unique(r)) else NA
  if (length(radii) > 1L && survival)
    stop("a survival outcome is tested at one radius: give one `r`.", call. = FALSE)
  if (length(radii) > 1L && (length(ctx$levels) > 2L || isTRUE(ctx$continuous)))
    stop("several radii are supported for two conditions; give one `r`.", call. = FALSE)
  if (survival) {
    # the null Cox model; patients with no outcome are left out of every step (the side, tau2_image and the tests)
    sv <- .cell_survival_setup(ctx, pheno, Z_extra)
    ctx <- .cell_survival_images(ctx, sv)
  }
  if (weighted) {
    res <- .cell_weighted(ctx, memb, pairs, radii, effect, variance, adjustAbundance, Z_extra, survival,
                          if (survival) sv)
  } else if (survival) {
    res <- .cell_survival(ctx, pairs, radii, k, sv, Z_extra, cores, adjustAbundance, effect)
  } else {
    # several radii: one neighbour search at the largest radius gives every radius's graph
    graphs <- if (length(radii) > 1L) .cell_graphs_radii(ctx, radii, effect) else
      list(.cell_graph(ctx, pairs, r = if (is.na(radii)) NULL else radii, k = k, label_clustering = FALSE,
                       n_threads = cores, effect = effect))
    if (length(ctx$levels) > 2L || isTRUE(ctx$continuous)) {   # one radius: each pair's design in turn
      g <- graphs[[1]]; g$image_heterogeneity <- TRUE
      fits <- lapply(pairs, function(p) .cell_pair_test(ctx, g, p[1], p[2], TRUE, variance, adjustAbundance, Z_extra))
      res <- list(table = .cell_table(fits, ctx, adjustAbundance || !is.null(covariates)), fits = fits)
    } else res <- .cell_pairs(ctx, graphs, pairs, variance, adjustAbundance, Z_extra, radii, combine, cores)
  }
  out <- .cell_results(res, ctx, pheno, condition, subject, survival, radii, k, effect)
  if (!survival) out$variance <- variance
  out
}

## Two conditions: every pair at every radius in one call to the core (stats_pair_tests: per pair and radius the
## image rows, the image random effect, the frailty test and the adjusted design, as .cell_pair_test() does for one,
## and with several radii their combination), then the tables. Several radii: per-radius tables, and one row per pair
## with the combined p-value (the main test and, when adjusted, the unadjusted test); the other columns are those of
## the radius chosen by max-T. The image rows are those of the radius nearest the median.
.cell_pairs <- function(ctx, graphs, pairs, variance, adjust, Z_extra, radii, combine, n_threads = 1L) {
  allocation <- graphs[[1]]$effect %in% c("fraction", "allocation")
  K <- length(graphs)
  keep <- if (K > 1L) which.min(abs(radii - stats::median(radii))) else 1L
  from <- vapply(pairs, `[`, "", 1L); to <- vapply(pairs, `[`, "", 2L)
  x <- stats_pair_tests(lapply(graphs, `[[`, if (allocation) "any" else "totals"),
                        lapply(graphs, `[[`, if (allocation) "self_expected" else "sq"), lapply(graphs, `[[`, "self_var"),
                        allocation, graphs[[1]]$knn,
                        ctx$counts, graphs[[1]]$psi, match(from, ctx$type_labels) - 1L, match(to, ctx$type_labels) - 1L,
                        ctx$image_unit, ctx$image_group, length(ctx$unit_labels), TRUE, TRUE, variance, adjust,
                        if (is.null(Z_extra)) matrix(0, 0, 0) else Z_extra, keep, if (K > 1L) combine else "none",
                        as.integer(n_threads))
  adjusted <- adjust || !is.null(Z_extra)
  # the effect columns of a radius where no pair's design was fitted (e.g. none with variation): those of the first
  # radius where one was, so that every radius has the same columns
  en <- lapply(seq_len(K), function(k) .cell_pairs_enames(x, k, adjust, colnames(Z_extra)))
  en0 <- Find(Negate(is.null), en)
  tabs <- lapply(seq_len(K), function(k) .cell_pairs_table(x, k, from, to, allocation, adjust, colnames(Z_extra),
                                                         if (is.null(en[[k]])) en0 else en[[k]]))
  fits <- lapply(seq_along(pairs), function(i) list(from = from[i], to = to[i], rows = x$rows[[i]],
                                                    test = list(p = x$p[1, i], influence = x$influence[[i]]),
                                                    unadjusted = list(image_weight = x$image_weight[[i]],
                                                                      group_weight = x$group_weight[[i]])))
  if (K == 1L) return(list(table = tabs[[1]], fits = fits))
  long <- do.call(rbind, Map(function(t, rr) if (!is.null(t)) cbind(r = rr, t), tabs, radii))
  # the rows of `long`: radius by radius, every pair; one row per pair, that of its chosen radius. A pair tested at
  # no radius keeps a row of NAs, with the reasons it was not tested at each radius.
  P <- length(pairs)
  best <- x$best
  tab <- long[(ifelse(is.na(best), keep, best) - 1L) * P + seq_len(P), , drop = FALSE]
  tab$p_value <- x$comb_p; tab$p_value_best_radius <- x$comb_p_best
  # max-T: whether its p-value met the integrator's error target (relative error about 1e-3; NA when no radius was tested)
  if (combine == "maxT") tab$maxT_converged <- x$comb_converged
  if (adjusted) tab$unadjusted_p_value <- x$comb_u_p
  none <- is.na(best)
  if (any(none)) {
    num <- vapply(tab, is.numeric, TRUE); num[c("r")] <- TRUE
    tab[none, num] <- NA
    if (allocation) tab$side[none] <- NA_character_
    tab$not_tested[none] <- vapply(which(none), function(j) {
      w <- unique(x$not_tested[, j]); w <- w[nzchar(w)]
      if (length(w)) paste(w, collapse = "; ") else NA_character_ }, "")
  }
  tab$p_adj <- stats::p.adjust(tab$p_value, "BH")
  if (adjusted) tab$unadjusted_p_adj <- stats::p.adjust(tab$unadjusted_p_value, "BH")
  for (col in c("unadjusted_difference", "unadjusted_se", "unadjusted_df")) tab[[col]] <- NULL
  rownames(tab) <- paste(tab$from, tab$to, sep = "__")
  list(table = .cell_order_columns(tab), fits = fits, radius_table = long)
}

## The added columns (abundance first, then the covariates) of the pairs adjusted at radius k, as named in their fits;
## NULL when none was.
.cell_pairs_enames <- function(x, k, adjust, zn) {
  s <- which(x$ok[k, ] == 1L)
  if (!length(s) || !(adjust || !is.null(zn))) return(NULL)
  d <- x$design[k, s]; ab <- x$abundance[k, s] == 1L; dk <- which(d == 1L)
  if (length(dk)) unique(c(if (ab[dk[1]]) "abundance", zn, if (any(ab[dk])) "abundance"))
}

## The table of one radius from stats_pair_tests() (the columns and rows .cell_table() gives for the same fits).
.cell_pairs_table <- function(x, k, from, to, allocation, adjust, zn, enames = .cell_pairs_enames(x, k, adjust, zn)) {
  # every requested pair, tested or not (not_tested: why not; NA when it was)
  s <- seq_along(from)
  if (!length(s)) return(NULL)
  at <- function(m) m[k, s]
  tab <- data.frame(from = from[s], to = to[s], excess_ref = at(x$coef_ref), excess_comp = at(x$coef_comp),
                    excess_difference = at(x$difference), se = at(x$se), df = at(x$df), p_value = at(x$p),
                    tau2 = at(x$tau2), stringsAsFactors = FALSE)
  if (allocation) tab$side <- ifelse(at(x$ok) == 1L, c("avoid", "attract")[(at(x$side) > 0L) + 1L], NA_character_)
  tab$tau2_image <- at(x$tau2_image)
  nt <- at(x$not_tested); tab$not_tested <- ifelse(nzchar(nt), nt, NA_character_)
  if (adjust || !is.null(zn)) {
    d <- at(x$design); ab <- at(x$abundance) == 1L
    with_ab <- adjust & (ab | "abundance" %in% zn)
    lab <- if (is.null(zn)) ifelse(with_ab, "abundance", "") else ifelse(with_ab, "abundance+covariates", "covariates")
    tab$adjusted_for <- ifelse(d == 1L, lab, ifelse(d == 2L, paste0("none (", at(x$design_reason), ")"), "none"))
    # the effect of each added column (abundance first, then the covariates), as named in the fits adjusted
    for (nm in enames) {
      j <- if (nm == "abundance") ifelse(ab, 1L, 1L + match(nm, zn)) else rep(1L + match(nm, zn), length(s))
      e <- d == 1L & !is.na(j)
      i3 <- cbind(j, k, s)[e, , drop = FALSE]
      v <- rep(NA_real_, length(s)); v[e] <- x$effect[i3]; tab[[paste0(nm, "_effect")]] <- v
      v <- rep(NA_real_, length(s)); v[e] <- x$effect_p[i3]; tab[[paste0(nm, "_p_value")]] <- v
    }
    tab$unadjusted_difference <- at(x$u_difference); tab$unadjusted_se <- at(x$u_se); tab$unadjusted_df <- at(x$u_df)
    tab$unadjusted_p_value <- at(x$u_p)
  }
  tab$p_adj <- stats::p.adjust(tab$p_value, "BH")
  if (adjust || !is.null(zn)) tab$unadjusted_p_adj <- stats::p.adjust(tab$unadjusted_p_value, "BH")
  rownames(tab) <- paste(tab$from, tab$to, sep = "__")
  .cell_order_columns(tab)
}

## Survival: score test and the hazard ratio of the shrunken excess, per pair, at one radius (or k).
.cell_survival <- function(ctx, pairs, r, k, sv, Z_extra, cores, adjust, effect = "fraction") {
  g <- .cell_graph(ctx, pairs, r = if (is.na(r)) NULL else r, k = k, label_clustering = FALSE, n_threads = cores,
                   effect = effect)
  g$image_heterogeneity <- TRUE
  fits <- lapply(pairs, function(p) .cell_survival_test(ctx, .cell_rows(ctx, g, p[1], p[2]), p[1], p[2], sv, adjust, Z_extra))
  list(table = .cell_survival_table(fits, adjust, !is.null(Z_extra)), fits = fits)
}

## The null Cox model and its martingale residuals, one per patient. Its covariates W are the covariates' columns
## (Z_extra, images x columns, NA where missing) averaged over each patient's images: a patient-level covariate's value,
## and the patient's mean of an image-level one. The same W enter the hazard ratio's Cox model. A patient with no
## outcome, or with a covariate missing in every image, has no residual and takes no part in any test (has_outcome).
.cell_survival_setup <- function(ctx, pheno, Z_extra = NULL) {
  m <- length(ctx$unit_labels)
  unit_first <- match(seq_len(m) - 1L, ctx$image_unit)
  time <- pheno$.time[unit_first]; event <- as.integer(pheno$.event[unit_first])
  if (any(tapply(pheno$.time, ctx$image_unit, function(z) length(unique(z))) > 1L) ||
      any(tapply(pheno$.event, ctx$image_unit, function(z) length(unique(z))) > 1L))
    stop("the survival outcome must be constant within each subject.", call. = FALSE)
  W <- if (is.null(Z_extra)) matrix(0, m, 0) else {
    uf <- factor(ctx$image_unit, levels = seq_len(m) - 1L)
    matrix(vapply(seq_len(ncol(Z_extra)), function(j) as.vector(tapply(Z_extra[, j], uf, mean, na.rm = TRUE)), numeric(m)),
           m, ncol(Z_extra), dimnames = list(NULL, colnames(Z_extra))) }
  ok_u <- is.finite(time) & !is.na(event) & stats::complete.cases(W)
  if (!any(ok_u)) stop("no patient has a survival outcome (and every covariate).", call. = FALSE)
  null <- stats_cox_fit(time[ok_u], event[ok_u], W[ok_u, , drop = FALSE])
  if (!null$ok) stop("the null Cox model did not converge.", call. = FALSE)
  M <- rep(NA_real_, m); M[ok_u] <- null$martingale
  W[!ok_u, ] <- NA_real_
  list(M = M, time = time, event = event, W = W, has_outcome = ok_u)
}

## The context with the images of patients with no outcome taken out (as images with a missing condition): they give
## no row, so they play no part in a pair's side or its tau2_image.
.cell_survival_images <- function(ctx, sv) {
  ctx$image_group <- ifelse(sv$has_outcome[ctx$image_unit + 1L], 0L, NA_integer_)
  ctx
}

## The survival test of one pair on given image rows: the score test on (1, M_i, the abundance share, the covariates)
## and the hazard ratio (the core's survival_test), and the same without the abundance share (unadjusted_*). Rows of
## patients with no outcome are left out (spicy() leaves them out before the side and the image random effect).
.cell_survival_test <- function(ctx, rows, f, t, sv, adjust, Z_extra = NULL) {
  m <- length(ctx$unit_labels)
  keep <- sv$has_outcome[rows$unit + 1L]
  if (!all(keep)) {
    r0 <- rows; rows <- rows[keep, , drop = FALSE]
    for (nm in c("side", "tau2_image", "share")) attr(rows, nm) <- attr(r0, nm)
  }
  ze <- if (is.null(Z_extra)) matrix(0, nrow(rows), 0) else Z_extra[rows$img + 1L, , drop = FALSE]
  u <- stats_survival_test(rows, rows$unit, m, sv$M, sv$time, sv$event, ze, sv$W)
  x <- if (adjust) .cell_share(ctx, rows, f) else numeric(0)
  # the adjusted test only where the unadjusted one was done (not where the excess has no variation: no_variation)
  s <- if (u$ok && length(x) && stats::var(x) > 0)
    stats_survival_test(rows, rows$unit, m, sv$M, sv$time, sv$event, cbind(abundance = x, ze), sv$W) else u
  # with a covariate that varies within patients the core fits A/B's adjusted design: its image variance (B2) is the
  # test's tau2_image (.cell_add_side), as for the condition tests
  list(from = f, to = t, ok = s$ok, reason = s$reason, rows = rows, surv = s, unadjusted_surv = u,
       adjusted_for = paste(c(if (!identical(s, u)) "abundance", if (!is.null(Z_extra)) "covariates"), collapse = "+"),
       tau2_image = if (isTRUE(is.finite(s$omega2))) s$omega2)
}

## One row per pair, tested or not (not_tested: why not, NA when it was; a pair not tested has every test column NA).
.cell_survival_table <- function(fits, adjust, has_covariates) {
  tab <- .cell_rbind_fill(lapply(fits, function(o) {
    s <- o$surv; ok <- isTRUE(o$ok); u <- o$unadjusted_surv
    v <- function(z) if (ok) z else NA_real_
    row <- data.frame(from = o$from, to = o$to, score_coefficient = v(s$score_coef), score_se = v(s$score_se),
                      score_df = v(s$score_df), p_value = v(s$score_p), hazard_ratio_sd = v(s$hr_sd),
                      log_hr_sd = v(s$log_hr_sd), log_hr_se = v(s$hr_se), log_hr_per_unit = v(s$log_hr_unit),
                      tau2 = v(s$tau2), n_deaths = if (is.null(s$n_deaths)) NA_integer_ else as.integer(s$n_deaths),
                      not_tested = if (ok) NA_character_ else if (length(o$reason) && nzchar(o$reason)) o$reason else "not_tested",
                      adjusted_for = if (nzchar(o$adjusted_for)) o$adjusted_for else "none",
                      unadjusted_p_value = v(u$score_p), unadjusted_hazard_ratio_sd = v(u$hr_sd),
                      stringsAsFactors = FALSE)
    if (!is.null(o$parent)) row <- cbind(row[1:2], parent = o$parent, row[-(1:2)])
    row <- .cell_add_side(row, o)
    if (!ok && !is.null(row$side)) row$side <- NA_character_
    row }))
  if (!is.null(tab)) {
    tab$p_adj <- stats::p.adjust(tab$p_value, "BH"); tab$unadjusted_p_adj <- stats::p.adjust(tab$unadjusted_p_value, "BH")
    # the unadjusted columns are the test without the abundance adjustment (covariates are on both sides of both)
    if (!adjust) tab[grep("^unadjusted_", names(tab), value = TRUE)] <- NULL
    if (!adjust && !has_covariates) tab$adjusted_for <- NULL
    rownames(tab) <- .cell_labels(tab)
  }
  tab
}

## Assemble a SpicyResults object that topPairs(), signifPlot(), spicyBoxPlot() and bind() understand.
.cell_results <- function(res, ctx, pheno, condition, subject, survival, radii, k, effect = "count") {
  tab <- res$table
  follow_ups <- attr(tab, "follow_ups"); if (!is.null(tab)) attr(tab, "follow_ups") <- NULL
  num <- vapply(tab, is.double, TRUE); tab[num] <- lapply(tab[num], function(z) { z[is.nan(z)] <- NA_real_; z })
  if (is.null(tab)) stop("no pair could be tested (each condition needs at least two patients with both cell types, ",
                         "and enough effective patients).",
                         call. = FALSE)
  out <- list(method = "cell", cellResults = tab)
  if (!survival && length(ctx$levels) > 2L) {
    # wide matrices: one column per level against the reference, as the image method's model terms
    key <- .cell_labels(tab); labels <- unique(key)
    wide <- function(col) { d <- data.frame(row.names = labels)
      d[["(Intercept)"]] <- if (col == "excess_difference") tab$excess_ref[match(labels, key)] else NA_real_
      for (l in ctx$levels[-1]) { k <- tab$level == l; d[[paste0("condition", l)]] <- tab[[col]][k][match(labels, key[k])] }
      d }
    out$coefficient <- wide("excess_difference"); out$p.value <- wide("p_value"); out$se <- wide("se"); out$df <- wide("df")
    out$statistic <- out$coefficient; out$statistic[, -1] <- out$coefficient[, -1] / out$se[, -1]; out$statistic[, 1] <- NA
    out$condition <- factor(ctx$levels[ctx$image_group + 1L], levels = ctx$levels)
    # the gated follow-up comparisons of the pairs called by the overall test
    out$followUpResults <- follow_ups
    out$alpha <- if (is.null(ctx$alpha)) 0.05 else ctx$alpha
    tab <- tab[match(labels, key), ]
  } else {
  labels <- rownames(tab)
  term <- if (survival || isTRUE(ctx$continuous)) "condition" else paste0("condition", ctx$levels[2])
  mk <- function(a, b) { d <- data.frame(a, b); names(d) <- c("(Intercept)", term); rownames(d) <- labels; d }
  if (survival) {
    out$coefficient <- mk(NA_real_, tab$log_hr_sd); out$p.value <- mk(NA_real_, tab$p_value)
    out$se <- mk(NA_real_, tab$score_se); out$statistic <- mk(NA_real_, tab$score_coefficient / tab$score_se)
    out$df <- mk(NA_real_, tab$score_df)
    out$survivalOutcome <- survival::Surv(pheno$.time, pheno$.event)
  } else if (isTRUE(ctx$continuous)) {
    # the excess at the condition's mean, and its slope per unit of the condition
    out$coefficient <- mk(tab$excess_mean, tab$excess_slope); out$p.value <- mk(NA_real_, tab$p_value)
    out$se <- mk(NA_real_, tab$se); out$statistic <- mk(NA_real_, tab$excess_slope / tab$se)
    out$df <- mk(NA_real_, tab$df)
    out$condition <- ctx$x
  } else {
    out$coefficient <- mk(tab$excess_ref, tab$excess_difference); out$p.value <- mk(NA_real_, tab$p_value)
    out$se <- mk(NA_real_, tab$se); out$statistic <- mk(NA_real_, tab$excess_difference / tab$se)
    out$df <- mk(NA_real_, tab$df)
    out$condition <- factor(ctx$levels[ctx$image_group + 1L], levels = ctx$levels)
  }
  }
  labels <- .cell_labels(tab)
  if (!is.null(res$radius_table)) out$radiusResults <- res$radius_table
  out$comparisons <- data.frame(from = tab$from, to = tab$to, labels = labels)
  if (!is.null(tab$parent)) { out$comparisons$parent <- tab$parent; out$isKontextual <- TRUE }
  out$pairwiseAssoc <- .cell_image_excess(res$fits, ctx)[labels]
  out$imageWeights <- .cell_image_weight(res$fits, ctx)[labels]
  # each patient's contribution to every test that pairwiseAssoc, imageWeights and conditionInformation do not give
  # (they give the unadjusted test of two conditions); one radius
  if (is.null(res$radius_table) && (survival || isTRUE(ctx$continuous) || length(ctx$levels) > 2L ||
                                    !is.null(res$table$adjusted_for)))
    out$unitInfluence <- .cell_unit_influence(res$fits, ctx)[rownames(res$table), , drop = FALSE]
  if (!survival && !isTRUE(ctx$continuous) && length(ctx$levels) == 2L)
    out$conditionInformation <- .cell_condition_information(res$fits, ctx)[labels, , drop = FALSE]
  out$imageIDs <- ctx$image_labels
  out$imageID <- ctx$image_labels
  if (!is.null(subject)) out$subject <- as.character(pheno[[subject]])
  out$nCells <- ctx$n_cells
  out$alternateResult <- FALSE
  out$r <- if (is.null(k)) radii else NULL
  out$k <- k
  out$effect <- effect
  methods::new("SpicyResults", out)
}

# The first radius the user gave (as `r` or spicyR 1's `Rs`), to suggest in a message; 50, the default, if none.
.first_radius <- function(...) {
  given <- unlist(list(...))
  if (length(given)) given[1] else 50
}
