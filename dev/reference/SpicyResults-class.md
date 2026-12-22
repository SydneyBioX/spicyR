# The results of spicy()

[`spicy()`](https://sydneybiox.github.io/spicyR/dev/reference/spicy.md)
returns a `SpicyResults` object: a list with the elements below. Use
[`topPairs()`](https://sydneybiox.github.io/spicyR/dev/reference/topPairs.md),
[`signifPlot()`](https://sydneybiox.github.io/spicyR/dev/reference/signifPlot.md),
[`spicyBoxPlot()`](https://sydneybiox.github.io/spicyR/dev/reference/spicyBoxPlot.md)
and
[`bind()`](https://sydneybiox.github.io/spicyR/dev/reference/bind.md) on
it, or take elements with `$`.

## Details

Elements for the cell method (`method = "cell"`, the default):

- `cellResults`:

  the full table, one row per pair (and per level with more than two
  conditions): `excess_ref`, `excess_comp`, `excess_difference`, `se`,
  `df`, `p_value`, `p_adj`, `tau2`; with covariates or
  `adjustAbundance = TRUE`, what the test was adjusted for
  (`adjusted_for`), the effect and p-value of each adjustment
  (`<covariate>_effect`, `<covariate>_p_value`, `abundance_effect`) and
  the unadjusted test (`unadjusted_difference`, `unadjusted_se`,
  `unadjusted_df`, `unadjusted_p_value`, `unadjusted_p_adj`). For
  survival: `score_coefficient`, `p_value`, `p_adj`, `hazard_ratio_sd`,
  `log_hr_se` (model-based and approximate), `n_deaths`, `not_tested`
  and, with `adjustAbundance = TRUE`, the p-value and hazard ratio
  without it. With several radii: `r`, the radius with the strongest
  evidence, and `p_value_best_radius`; with `combine = "maxT"`,
  `maxT_converged` (whether the max-T p-value met its error target, a
  relative error of about 0.001).

- `radiusResults`:

  with several radii, the table at every radius.

- `followUpResults`, `alpha`:

  with more than two conditions, the follow-up comparisons of two levels
  for the pairs called by the overall test at level `alpha` (see
  [`topFollowUps`](https://sydneybiox.github.io/spicyR/dev/reference/topFollowUps.md)).

- `pairwiseAssoc`:

  a list with, for every pair, the effect in every image (`NA` where the
  pair could not be measured).

- `effect`:

  `"fraction"` (the extra fraction of `to` cells with a `from` cell
  within `r`), `"count"` (the extra `from` cells within `r` of each `to`
  cell), or `"kontextual"` (Statial's Kontextual test).

- `imageWeights`:

  a list with, for every pair, each image's weight in the test: its
  share of its condition's information (sums to 1 within each
  condition).

- `conditionInformation`:

  with two conditions, a matrix with one row per pair and one column per
  condition: the condition's information in the pair's test (the sum of
  the weights of its patients), so that an image's weight times it is
  the image's weight on the scale of the model (see
  [`testCorrelation`](https://sydneybiox.github.io/spicyR/dev/reference/testCorrelation.md)).

- `unitInfluence`:

  with a survival outcome, a continuous condition, more than two
  conditions or an adjusted test, at one radius: a matrix with one row
  per row of `cellResults` and one column per patient (per image without
  a `subject`), the CR2 contribution of the patient to the test of
  `p_value` (with `variance = "cr2"`, their squares sum to the square of
  its standard error, `se` or `score_se`; 0 for a patient with no
  outcome or no image row in the pair, `NA` for a pair not tested; see
  [`testCorrelation`](https://sydneybiox.github.io/spicyR/dev/reference/testCorrelation.md)).

- `coefficient`, `p.value`, `se`, `statistic`, `df`:

  matrices with one row per pair, as for the image method: the reference
  excess and the differences, and their tests.

- `condition`, `imageID`, `subject`, `nCells`, `r`, `k`:

  the condition and patient of every image, the cell counts, and the
  settings of the analysis.

For the image method (`method = "image"`) the object holds the matrices
`coefficient`, `p.value`, `se`, `statistic` and `df`, and
`pairwiseAssoc`, as in spicyR 1.x.

## See also

[`spicy`](https://sydneybiox.github.io/spicyR/dev/reference/spicy.md),
[`topPairs`](https://sydneybiox.github.io/spicyR/dev/reference/topPairs.md),
[`bind`](https://sydneybiox.github.io/spicyR/dev/reference/bind.md)
