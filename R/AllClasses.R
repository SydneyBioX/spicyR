#' The results of spicy()
#'
#' \code{spicy()} returns a \code{SpicyResults} object: a list with the elements below. Use \code{topPairs()},
#' \code{signifPlot()}, \code{spicyBoxPlot()} and \code{bind()} on it, or take elements with \code{$}.
#'
#' Elements for the cell method (\code{method = "cell"}, the default):
#' \describe{
#'   \item{\code{cellResults}}{the full table, one row per pair (and per level with more than two conditions):
#'     \code{excess_ref}, \code{excess_comp}, \code{excess_difference}, \code{se}, \code{df}, \code{p_value},
#'     \code{p_adj}, \code{tau2}; with covariates or \code{adjustAbundance = TRUE}, what the test was adjusted
#'     for (\code{adjusted_for}), the effect and p-value of each adjustment (\code{<covariate>_effect},
#'     \code{<covariate>_p_value}, \code{abundance_effect}) and the unadjusted test (\code{unadjusted_difference},
#'     \code{unadjusted_se}, \code{unadjusted_df}, \code{unadjusted_p_value}, \code{unadjusted_p_adj}). For
#'     survival: \code{score_coefficient}, \code{p_value}, \code{p_adj}, \code{hazard_ratio_sd},
#'     \code{log_hr_se} (model-based and approximate), \code{n_deaths}, \code{not_tested} and, with
#'     \code{adjustAbundance = TRUE}, the p-value and hazard ratio without it. With several radii: \code{r}, the radius with the strongest evidence, and
#'     \code{p_value_best_radius}; with \code{combine = "maxT"}, \code{maxT_converged} (whether the max-T p-value met
#'     its error target, a relative error of about 0.001).}
#'   \item{\code{radiusResults}}{with several radii, the table at every radius.}
#'   \item{\code{followUpResults}, \code{alpha}}{with more than two conditions, the follow-up comparisons of two
#'     levels for the pairs called by the overall test at level \code{alpha} (see \code{\link{topFollowUps}}).}
#'   \item{\code{pairwiseAssoc}}{a list with, for every pair, the effect in every image (\code{NA} where the pair
#'     could not be measured).}
#'   \item{\code{effect}}{\code{"fraction"} (the extra fraction of \code{to} cells with a \code{from} cell
#'     within \code{r}), \code{"count"} (the extra \code{from} cells within \code{r} of each \code{to} cell), or
#'     \code{"kontextual"} (Statial's Kontextual test).}
#'   \item{\code{imageWeights}}{a list with, for every pair, each image's weight in the test: its share of its
#'     condition's information (sums to 1 within each condition).}
#'   \item{\code{conditionInformation}}{with two conditions, a matrix with one row per pair and one column per
#'     condition: the condition's information in the pair's test (the sum of the weights of its patients), so that an image's
#'     weight times it is the image's weight on the scale of the model (see \code{\link{testCorrelation}}).}
#'   \item{\code{unitInfluence}}{with a survival outcome, a continuous condition, more than two conditions or an adjusted
#'     test, at one radius: a matrix with one row per row of \code{cellResults} and one column per patient (per image
#'     without a \code{subject}), the CR2 contribution of the patient to the test of \code{p_value} (with
#'     \code{variance = "cr2"}, their squares sum to the square of its standard error, \code{se} or \code{score_se}; 0
#'     for a patient with no outcome or no image row in the pair, \code{NA} for a pair not tested; see
#'     \code{\link{testCorrelation}}).}
#'   \item{\code{coefficient}, \code{p.value}, \code{se}, \code{statistic}, \code{df}}{matrices with one row per
#'     pair, as for the image method: the reference excess and the differences, and their tests.}
#'   \item{\code{condition}, \code{imageID}, \code{subject}, \code{nCells}, \code{r}, \code{k}}{the condition and
#'     patient of every image, the cell counts, and the settings of the analysis.}
#' }
#' For the image method (\code{method = "image"}) the object holds the matrices \code{coefficient},
#' \code{p.value}, \code{se}, \code{statistic} and \code{df}, and \code{pairwiseAssoc}, as in spicyR 1.x.
#'
#' @seealso \code{\link{spicy}}, \code{\link{topPairs}}, \code{\link{bind}}
#' @name SpicyResults-class
#' @concept test
#' @aliases SpicyResults
#' @exportClass SpicyResults
setClass("SpicyResults", contains = "list")
