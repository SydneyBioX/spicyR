## spicyR Cell (method = "cell"): the C++ core against the plain-R reference written from the Supplementary's
## definitions (helper-reference.R), and the package's interface.

cells <- sim_cells()
types <- sort(unique(cells$cellType))
grid <- expand.grid(from = types, to = types, stringsAsFactors = FALSE)

## The cell method through its internal steps, with the label-clustering inflation available (spicy() has it off)
cell_internal <- function(cells, r, effect, label_clustering, variance, image_heterogeneity = TRUE) {
  ctx <- spicyR:::.cell_context(cells, "condition", "patient", "imageID", "cellType", c("x", "y"), dataset = TRUE)
  ctx$self_var <- list(method = "exact", cells = 50L)   # the reference computes the exact self-pair variance
  pairs <- lapply(seq_len(nrow(grid)), function(i) c(grid$from[i], grid$to[i]))
  g <- spicyR:::.cell_graph(ctx, pairs, r = r, label_clustering = label_clustering, effect = effect)
  g$image_heterogeneity <- image_heterogeneity
  fits <- lapply(pairs, function(p) spicyR:::.cell_pair_test(ctx, g, p[1], p[2], TRUE, variance, FALSE))
  spicyR:::.cell_table(fits, ctx, FALSE)
}

test_that("spicy() is the internal cell method with the frailty and image random effect, without inflation", {
  for (ef in c("fraction", "count")) {
    res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, effect = ef,
                                    selfVariance = "exact"))$cellResults
    int <- cell_internal(cells, 30, ef, FALSE, "cr2")
    m <- merge(res, int, by = c("from", "to"))
    expect_equal(nrow(m), nrow(grid))
    expect_equal(m$p_value.x, m$p_value.y, tolerance = 1e-12)
  }
  expect_error(spicy(cells, "condition", subject = "patient", labelClustering = TRUE), "not an argument")
})

test_that("the cell method matches the plain-R reference for every pair", {
  for (ef in c("fraction", "count")) for (lc in c(FALSE, TRUE)) for (vr in c("cr2", "hartung_knapp")) {
    res <- cell_internal(cells, 30, ef, lc, vr)
    # the reference is in (counted, centre) order, which is the user's from -> to
    ref <- ref_spicy_cell(transform(cells, subject = patient), grid, 30, lc, vr, effect = ef)
    ref <- data.frame(from = ref$from, to = ref$to, p_ref = ref$p_value, d_ref = ref$excess_difference)
    m <- merge(res, ref, by = c("from", "to"))
    expect_equal(nrow(m), nrow(grid))
    expect_identical(is.na(m$p_value), is.na(m$p_ref))
    expect_lt(max(abs(m$p_value - m$p_ref), na.rm = TRUE), 1e-8)
    expect_lt(max(abs(m$excess_difference - m$d_ref)), 1e-8)
  }
})

test_that("to is the centre (relabelled) type and from the counted type", {
  for (ef in c("fraction", "count")) {
    res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 15, from = "tumour", to = "T",
                                  effect = ef))$cellResults
    # T cells were moved next to tumour cells in group B: more T cells have a tumour cell nearby, and there are more
    # tumour cells around each T cell
    expect_gt(res["tumour__T", "excess_difference"], 0)
    expect_lt(res["tumour__T", "p_value"], 0.01)
  }
})

test_that("allocation: the effect is the fraction of T cells moved next to tumour", {
  # 40% of group B's T cells were moved within 6 units of a tumour cell; at r = 15 nearly all of them have a tumour cell
  # within r, so the extra fraction is a little under 0.4 (the moved cells that already had a tumour cell nearby are
  # not extra)
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 15, from = "tumour", to = "T"))
  expect_identical(res$effect, "fraction")
  x <- res$cellResults["tumour__T", ]
  expect_lt(abs(x$excess_ref), 0.05)
  expect_gt(x$excess_comp, 0.25); expect_lt(x$excess_comp, 0.45)
})

test_that("effect = \"allocation\" is the extra fraction under its earlier name", {
  a <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 15, from = "tumour", to = "T"))
  b <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 15, from = "tumour", to = "T",
                              effect = "fraction"))
  d <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 15, from = "tumour", to = "T",
                              effect = "allocation"))
  expect_identical(b$effect, "fraction"); expect_identical(d$effect, "fraction")
  expect_identical(a$cellResults, b$cellResults); expect_identical(d$cellResults, b$cellResults)
  old <- d; old$effect <- "allocation"
  expect_s3_class(spicyBoxPlot(old, from = "tumour", to = "T"), "ggplot")
  ctx <- spicyR:::.cell_context(cells, "condition", "patient", "imageID", "cellType", c("x", "y"), dataset = TRUE)
  pr <- list(c("tumour", "T"))
  expect_identical(spicyR:::.cell_graph(ctx, pr, r = 15, label_clustering = FALSE, effect = "allocation"),
                   spicyR:::.cell_graph(ctx, pr, r = 15, label_clustering = FALSE, effect = "fraction"))
})

test_that("allocation moments are exact: cross-pairs by enumeration, self-pairs by enumeration of every labelling", {
  set.seed(3)
  z <- data.frame(x = runif(14, 0, 60), y = runif(14, 0, 60), cellType = sample(c("A", "B", "C"), 14, TRUE))
  nb <- ref_neighbours(z$x, z$y, 25)
  ic <- ref_image_counts_alloc(z$cellType, nb, "A", "B")
  en <- ref_rl_enumerate(ic$ck, ic$n_to)
  expect_equal(unname(en[["mean"]]), ic$E, tolerance = 1e-12)
  expect_equal(unname(en[["var"]]), ic$v, tolerance = 1e-12)
  # self-pair: every placement of the A labels among the 14 cells
  ia <- ref_image_counts_alloc(z$cellType, nb, "A", "A"); nA <- sum(z$cellType == "A")
  S <- utils::combn(14, nA)
  O <- apply(S, 2, function(s) sum(rowSums(nb$adj[s, s, drop = FALSE]) > 0))
  expect_equal(mean(O), ia$E, tolerance = 1e-12)
  # and the core's expectation
  ctx1 <- spicyR:::.cell_context(transform(z, imageID = "i", condition = "a"), NULL, NULL, "imageID", "cellType",
                                 c("x", "y"), dataset = TRUE)
  spicyR:::dataset_build_radius_index(ctx1$data, 25)
  se <- spicyR:::dataset_self_any_expected(ctx1$data, FALSE, length(ctx1$type_labels))
  expect_equal(se[match("A", ctx1$type_labels), 1], ia$E, tolerance = 1e-10)
})

test_that("k nearest neighbours: both effects run, and images with at most k cells are skipped", {
  ck <- rbind(cells, data.frame(x = c(1, 2, 3), y = c(1, 2, 3), cellType = c("tumour", "T", "B"),
                                imageID = "tiny", patient = "A01", condition = factor("A", levels = c("A", "B"))))
  for (ef in c("fraction", "count")) {
    res <- suppressMessages(spicy(ck, "condition", subject = "patient", k = 5, from = "tumour", to = "T",
                                  effect = ef))$cellResults
    expect_gt(res["tumour__T", "excess_difference"], 0)
    expect_lt(res["tumour__T", "p_value"], 0.05)
  }
})

test_that("random labelling moments are exact (enumeration)", {
  set.seed(3)
  z <- data.frame(x = runif(14, 0, 60), y = runif(14, 0, 60), cellType = sample(c("A", "B", "C"), 14, TRUE))
  nb <- ref_neighbours(z$x, z$y, 25); ic <- ref_image_counts(z$cellType, nb, "A", "B")
  en <- ref_rl_enumerate(ic$ck, ic$n)
  expect_equal(unname(en[["mean"]]), ic$E, tolerance = 1e-12)
  expect_equal(unname(en[["var"]]), ic$v, tolerance = 1e-12)
})

ctx <- spicyR:::.cell_context(cells, "condition", "patient", "imageID", "cellType", c("x", "y"))
g <- spicyR:::.cell_graph(ctx, list(c("T", "tumour"), c("B", "macro")), r = 30, label_clustering = FALSE)
rows_raw <- spicyR:::.cell_rows(ctx, g, "T", "tumour")
g$image_heterogeneity <- TRUE   # as spicy() by default
rows <- spicyR:::.cell_rows(ctx, g, "T", "tumour")

test_that("images within a patient: the core's rows match the reference", {
  ref <- ref_image_heterogeneity(rows_raw, rows_raw$unit)
  expect_equal(attr(rows, "tau2_image"), attr(ref, "tau2_image"), tolerance = 1e-12)
  for (k in c("O", "E", "n", "v")) expect_equal(rows[[k]], ref[[k]], tolerance = 1e-12)
  # the patient's images agree here (no planted spread), and two images per patient carry a positive tau2 only
  # when their effects differ beyond the sampling variance: check one where they do
  r2 <- rows_raw; r2$O <- r2$O + ifelse(r2$img %% 2 == 0, 1, -1) * 3 * sqrt(r2$v)
  expect_gt(attr(spicyR:::stats_image_heterogeneity_rows(r2, r2$unit), "tau2_image"), 0)
  expect_equal(attr(spicyR:::stats_image_heterogeneity_rows(r2, r2$unit), "tau2_image"),
               attr(ref_image_heterogeneity(r2, r2$unit), "tau2_image"), tolerance = 1e-12)
})

test_that("with one image per patient, the image random effect changes nothing", {
  one <- cells[grepl("_1$", cells$imageID), ]
  a <- cell_internal(one, 30, "fraction", FALSE, "cr2", TRUE)
  b <- cell_internal(one, 30, "fraction", FALSE, "cr2", FALSE)
  expect_equal(a$p_value, b$p_value, tolerance = 1e-10)
  expect_equal(a$excess_difference, b$excess_difference, tolerance = 1e-10)
  expect_true(all(a$tau2_image == 0))
})
m_units <- length(ctx$unit_labels)

test_that("the design path with the two group indicators equals the closed form", {
  a <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, m_units, TRUE, "cr2")
  Z <- cbind(rows$group == 0, rows$group == 1)
  d <- spicyR:::stats_design_test(rows, rows$unit, m_units, Z, c(-1, 1), -1)
  expect_equal(d$tau2, a$tau2, tolerance = 1e-9)
  expect_equal(d$estimate, a$difference, tolerance = 1e-9)
  expect_equal(d$se, a$se, tolerance = 1e-8)
  expect_equal(d$df, a$df, tolerance = 1e-8)
})

test_that("covariates: the design test matches the dense definitions", {
  set.seed(4); zp <- rnorm(m_units)[rows$unit + 1L]; zi <- rnorm(nrow(rows))
  for (z in list(zp, zi)) {
    Z <- cbind(rows$group == 0, rows$group == 1, z - mean(z))
    a <- spicyR:::stats_design_test(rows, rows$unit, m_units, Z, c(-1, 1, 0), 0.01)
    b <- ref_design(rows, rows$unit, Z, c(-1, 1, 0), 0.01)
    expect_equal(c(a$estimate, a$se, a$df, a$p), unname(b), tolerance = 1e-8)
  }
})

test_that("Cox (Efron ties) matches survival::coxph", {
  set.seed(5); n <- 80; X <- cbind(rnorm(n), rbinom(n, 1, 0.4))
  tm <- round(stats::rexp(n, exp(0.4 * X[, 1])) * 5) / 5 + 0.2; ev <- rbinom(n, 1, 0.7)
  f <- survival::coxph(survival::Surv(tm, ev) ~ X); cc <- spicyR:::stats_cox_fit(tm, ev, X)
  expect_equal(cc$beta, unname(stats::coef(f)), tolerance = 1e-10)
  expect_equal(cc$se, unname(sqrt(diag(stats::vcov(f)))), tolerance = 1e-10)
  expect_equal(cc$martingale, unname(stats::residuals(f, "martingale")), tolerance = 1e-10)
  c0 <- spicyR:::stats_cox_fit(tm, ev, matrix(0, n, 0))
  expect_equal(c0$martingale, unname(stats::residuals(survival::coxph(survival::Surv(tm, ev) ~ 1), "martingale")),
               tolerance = 1e-10)
})

test_that("the survival score test is the design test on the martingale residuals", {
  set.seed(6); tm <- stats::rexp(m_units); ev <- rbinom(m_units, 1, 0.8)
  M <- spicyR:::stats_cox_fit(tm, ev, matrix(0, m_units, 0))$martingale
  none <- function(n) matrix(0, n, 0)
  s <- spicyR:::stats_survival_test(rows, rows$unit, m_units, M, tm, ev, none(nrow(rows)), none(m_units))
  d <- spicyR:::stats_design_test(rows, rows$unit, m_units, cbind(1, M[rows$unit + 1L]), c(0, 1), -1)
  expect_true(s$ok)
  expect_equal(s$score_p, d$p, tolerance = 1e-12)
  # adjusted for abundance: the log share varies within patients, so A/B's adjusted design (its patient mean, omega2
  # by B2 from the rows before the image random effect, tau2 on the patient summaries)
  x <- spicyR:::.cell_share(ctx, rows, "T")
  sa <- spicyR:::stats_survival_test(rows, rows$unit, m_units, M, tm, ev, cbind(x), none(m_units))
  raw <- rows; raw$v <- rows$s2
  a <- ref_adjusted_design(raw, rows$unit, cbind(1, M[rows$unit + 1L], x - mean(x)), 2)
  expect_equal(sa$score_p, unname(ref_design(a$rows, rows$unit, a$Z, c(0, 1, 0, 0), a$tau2)[4]), tolerance = 1e-8)
  pheno <- unique(cells[, c("patient", "imageID")])
  cells2 <- cells; i <- match(cells2$patient, unique(cells$patient))
  cells2$os <- survival::Surv(tm[i], ev[i])
  res <- suppressMessages(spicy(cells2, "os", subject = "patient", r = 30, from = "tumour", to = c("T", "B")))
  expect_s4_class(res, "SpicyResults")
  expect_true(all(c("hazard_ratio_sd", "p_value") %in% names(res$cellResults)))
})

test_that("max-T: one radius gives the single-radius p, and the tail matches an exact integral", {
  expect_equal(spicyR:::stats_max_t(matrix(rnorm(10), 10), 2.1, 7)$p, 2 * stats::pt(-2.1, 7), tolerance = 1e-12)
  r <- 0.8; cv <- 3.5
  f <- function(x) stats::dnorm(x) * (stats::pnorm((-cv - r * x) / sqrt(1 - r^2)) + stats::pnorm((-cv + r * x) / sqrt(1 - r^2)))
  exact <- 2 * stats::pnorm(-cv) + stats::integrate(f, -cv, cv, rel.tol = 1e-12)$value
  expect_equal(spicyR:::stats_mvn_outside(c(-cv, -cv), c(cv, cv), matrix(c(1, r, r, 1), 2)), exact, tolerance = 1e-8)
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = c(10, 20, 40), from = "tumour", to = "T",
                                combine = "maxT"))
  expect_true(is.finite(res$cellResults$p_value))
  # the integrator's convergence of the max-T p-value, as stats_max_t() reports it; not a column with davies
  expect_identical(res$cellResults$maxT_converged, TRUE)
  dv <- suppressMessages(spicy(cells, "condition", subject = "patient", r = c(10, 20, 40), from = "tumour", to = "T",
                               combine = "davies"))
  expect_false("maxT_converged" %in% names(dv$cellResults))
  # davies is the default for several radii (1.99.58), and its bound is never below the exact max-T p-value
  dflt <- suppressMessages(spicy(cells, "condition", subject = "patient", r = c(10, 20, 40), from = "tumour", to = "T"))
  expect_identical(dflt$cellResults, dv$cellResults)
  expect_gte(dv$cellResults$p_value, res$cellResults$p_value * (1 - 2e-3))
  expect_equal(nrow(res$radiusResults), 3L)
  expect_true("r" %in% names(topPairs(res)))
  rp <- radiusPlot(res, from = "tumour", to = "T")
  expect_s3_class(rp, "ggplot")
  expect_equal(rp$data$p_value, res$radiusResults$p_value)
  expect_error(radiusPlot(suppressMessages(spicy(cells, "condition", subject = "patient", r = 20, from = "tumour",
                                                 to = "T")), from = "tumour", to = "T"), "several radii")
})

test_that("max-T: the Genz-Bretz quasi-Monte Carlo matches mvtnorm::pmvnorm and repeats exactly", {
  skip_if_not_installed("mvtnorm")
  ar1 <- function(K, rho) rho^abs(outer(seq_len(K), seq_len(K), "-"))
  mats <- list(ar1(3, 0.6), ar1(4, 0.9), ar1(6, 0.5),
               stats::cov2cor(crossprod(matrix(c(3, 1, 0, 2, 1, 2, 2, 0, 1, 1, 3, 1, 0, 2, 1, 2, 1, 1, 0, 3), 5))))
  cvs <- c(2.2, 2.8, 3.1, 2.5)
  for (i in seq_along(mats)) {
    R <- mats[[i]]; K <- nrow(R); cv <- rep(cvs[i], K)
    p <- spicyR:::stats_mvn_outside(-cv, cv, R)
    set.seed(1)
    ref <- 1 - mvtnorm::pmvnorm(-cv, cv, corr = R, algorithm = mvtnorm::GenzBretz(maxpts = 2e6, abseps = 1e-6, releps = 0))[1]
    expect_lt(abs(p - ref), 2e-4)
    expect_identical(spicyR:::stats_mvn_outside(-cv, cv, R), p)
    q <- spicyR:::stats_mvn_outside_qmc(-cv, cv, R)
    expect_identical(q$p, p)
    expect_lt(q$error, 1e-4)
  }
})

test_that("max-T: the first-exceedance sum has a relative error of about 1e-3 for any number of radii", {
  skip_if_not_installed("mvtnorm")
  ar1 <- function(K, rho) rho^abs(outer(seq_len(K), seq_len(K), "-"))
  # reference: the same identity with mvtnorm, each term to a relative error of 1e-5
  ref <- function(cc, R) {
    set.seed(1); s <- 2 * stats::pnorm(-cc)
    alg <- mvtnorm::GenzBretz(maxpts = 5e6, abseps = 0, releps = 1e-5)
    for (k in 2:nrow(R)) s <- s + 2 * mvtnorm::pmvnorm(c(rep(-cc, k - 1), cc), c(rep(cc, k - 1), Inf),
                                                       corr = R[1:k, 1:k, drop = FALSE], algorithm = alg)[1]
    s
  }
  for (K in c(3, 8, 12)) for (cc in c(2.5, 4.5)) {
    R <- ar1(K, 0.9)
    m <- spicyR:::stats_max_abs_tail(cc, R)
    expect_true(m$converged)
    expect_lt(m$error, 1e-3 * m$p)
    expect_lt(abs(m$p / ref(cc, R) - 1), 1e-3)
    expect_identical(spicyR:::stats_max_abs_tail(cc, R)$p, m$p)
  }
  # small p: no absolute floor on p itself (the tail at c = 5.5 is about 4e-8)
  m <- spicyR:::stats_max_abs_tail(5.5, ar1(6, 0.8))
  expect_gt(m$p, 2 * stats::pnorm(-5.5))
  expect_lt(abs(m$p / ref(5.5, ar1(6, 0.8)) - 1), 1e-3)
  # independent radii: 1 - (1 - 2 Phi(-c))^K exactly
  m <- spicyR:::stats_max_abs_tail(3, diag(10))
  expect_lt(abs(m$p / (1 - (1 - 2 * stats::pnorm(-3))^10) - 1), 1e-3)
  # more than six radii in spicy(): the cap is gone; max_t takes the first-exceedance sum
  set.seed(3); m <- 40; K <- 9
  U <- t(apply(matrix(rnorm(m * K), m), 1, cumsum)) + 2 * rnorm(m)
  tt <- seq(1.5, 3, length.out = K); df <- rep(30, K)
  mt <- spicyR:::stats_max_t(U, tt, df)
  expect_true(mt$converged)
  expect_lte(mt$error, 1e-3 * mt$p)
  expect_lte(mt$p, spicyR:::stats_davies(U, tt, df)$p * (1 + 1e-6))
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = seq(5, 40, by = 5), from = "tumour", to = "T"))
  expect_true(is.finite(res$cellResults$p_value))
  expect_equal(nrow(res$radiusResults), 8L)
})

test_that("Davies: one radius gives the single-radius p, matches a plain-R reference and bounds the max-T", {
  expect_equal(spicyR:::stats_davies(matrix(rnorm(10), 10), 2.1, 7)$p, 2 * stats::pt(-2.1, 7), tolerance = 1e-12)
  set.seed(3); m <- 40; K <- 5
  # nested radii: each radius adds neighbours to the previous one, so adjacent radii are highly correlated
  base <- rnorm(m); U <- t(apply(matrix(rnorm(m * K), m), 1, cumsum)) + 2 * base
  tt <- c(1.2, 2.4, 2.9, 2.6, 1.8); df <- rep(30, K)
  R <- stats::cov2cor(crossprod(U)); z <- stats::qnorm(stats::pt(-abs(tt), df), lower.tail = FALSE); cc <- max(z)
  V <- sum(acos(R[cbind(1:(K - 1), 2:K)]))
  ref <- min(1, 2 * stats::pnorm(-cc) + V * exp(-cc^2 / 2) / pi)
  d <- spicyR:::stats_davies(U, tt, df)
  expect_equal(d$p, ref, tolerance = 1e-10)
  expect_equal(d$best, 3L)
  mt <- spicyR:::stats_max_t(U, tt, df)
  expect_gte(d$p, mt$p * (1 - 1e-6))
  expect_lt(d$p / mt$p, 1.25)
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = seq(5, 40, by = 5), combine = "davies",
                                from = "tumour", to = "T"))
  expect_true(is.finite(res$cellResults$p_value))
  expect_equal(nrow(res$radiusResults), 8L)
})

test_that("several radii from one neighbour search equal the single-radius graphs", {
  ctx <- spicyR:::.cell_context(cells, "condition", "patient", "imageID", "cellType", c("x", "y"))
  radii <- c(5, 12.5, 20, 40)
  for (eff in c("fraction", "count")) {
    G <- spicyR:::.cell_graphs_radii(ctx, radii, eff)
    for (i in seq_along(radii)) {
      g1 <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = radii[i], label_clustering = FALSE, effect = eff)
      for (nm in if (eff == "fraction") c("any", "self_expected") else c("totals", "sq")) expect_identical(G[[i]][[nm]], g1[[nm]])
    }
  }
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = radii, combine = "davies", from = "tumour", to = c("T", "B")))
  one <- lapply(radii, function(r) suppressMessages(spicy(cells, "condition", subject = "patient", r = r, from = "tumour", to = c("T", "B")))$cellResults)
  for (i in seq_along(radii)) {
    rr <- res$radiusResults[res$radiusResults$r == radii[i], ]
    expect_equal(rr$p_value[match(one[[i]]$to, rr$to)], one[[i]]$p_value, tolerance = 1e-12)
  }
})

test_that("results work with topPairs, bind, spicyBoxPlot and signifPlot", {
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30))
  tp <- topPairs(res, n = 5)
  expect_equal(nrow(tp), 5L)
  expect_identical(names(tp), c("from", "to", "excess_ref", "excess_comp", "excess_difference", "p_value",
                                "p_adj"))
  expect_false(is.unsorted(tp$p_value))
  expect_identical(topPairs(res, n = NULL, full = TRUE), res$cellResults[order(res$cellResults$p_value), ])
  # chosen pairs, and every pair below a cutoff (not only the first 10)
  one <- topPairs(res, from = "tumour", to = "T")
  expect_identical(rownames(one), "tumour__T")
  expect_true(all(topPairs(res, from = "tumour", n = NULL)$from == "tumour"))
  expect_equal(nrow(topPairs(res, cutoff = 1)), sum(res$cellResults$p_adj <= 1, na.rm = TRUE))
  expect_error(topPairs(res, from = "nothere"), "no pair with from")
  expect_equal(ncol(bind(res)), 3L + nrow(res$cellResults))
  b <- bind(res, from = "tumour", to = "T")
  expect_identical(names(b), c("imageID", "condition", "subject", "effect", "weight"))
  expect_identical(rownames(b), as.character(res$imageID))
  expect_identical(b$effect, res$pairwiseAssoc[["tumour__T"]])
  expect_identical(b$weight, res$imageWeights[["tumour__T"]])
  expect_error(bind(res, from = "tumour", to = "nothere"), "not found")
  expect_s3_class(spicyBoxPlot(res, from = "tumour", to = "T"), "ggplot")
  expect_no_error(signifPlot(res))
})

test_that("more than two conditions give one contrast per level", {
  c3 <- sim_cells(n_pat = 10); c3$condition <- as.character(c3$condition)
  c3$condition[c3$patient %in% sprintf("A%02d", 1:5)] <- "C"
  res <- suppressMessages(spicy(c3, "condition", subject = "patient", r = 30, from = "tumour", to = "T"))
  expect_equal(sort(unique(res$cellResults$level)), c("B", "C"))
  expect_equal(colnames(res$p.value), c("(Intercept)", "conditionB", "conditionC"))
})

test_that("the joint test of several contrasts matches its definition, and one contrast is the t test", {
  set.seed(5); zp <- rnorm(m_units)[rows$unit + 1L]
  g3 <- (rows$unit %% 3)   # three groups of patients
  Z <- cbind(outer(g3, 0:2, `==`) * 1, zp - mean(zp))
  C <- spicyR:::.cell_contrasts(3, 4)[1:2, ]
  for (tau2 in c(0, 0.01)) {
    j <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C, tau2, FALSE)
    expect_equal(c(j$statistic, j$df2, j$p), unname(ref_joint(rows, rows$unit, Z, C, tau2)), tolerance = 1e-8)
    one <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C[2, , drop = FALSE], tau2, FALSE)
    t1 <- spicyR:::stats_design_test(rows, rows$unit, m_units, Z, C[2, ], tau2)
    expect_equal(c(one$statistic, one$df2, one$p), c((t1$estimate / t1$se)^2, t1$df, t1$p), tolerance = 1e-10)
  }
  # Hartung-Knapp: floored at CR2, so one contrast is the Hartung-Knapp t test of design_tests
  hk1 <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C[2, , drop = FALSE], 0.01, TRUE)
  hkt <- spicyR:::stats_design_tests(rows, rows$unit, m_units, Z, C[2, , drop = FALSE], 0.01, TRUE)[[1]]
  expect_equal(c(hk1$statistic, hk1$df2, hk1$p), c((hkt$estimate / hkt$se)^2, hkt$df, hkt$p), tolerance = 1e-10)
  hk <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C, 0.01, TRUE)
  cr <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C, 0.01, FALSE)
  expect_lte(hk$wald, cr$wald + 1e-12)
  # Paule-Mandel tau2 (-1) is the design test's
  j <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C, -1, FALSE)
  expect_equal(j$tau2, spicyR:::stats_design_test(rows, rows$unit, m_units, Z, C[1, ], -1)$tau2, tolerance = 1e-12)
  skip_if_not_installed("clubSandwich")
  # clubSandwich's HTZ on the whitened model (working covariance I)
  t2 <- 0.01; Dw <- rows$n * Z; yw <- rows$O - rows$E
  for (u in unique(rows$unit)) { k <- rows$unit == u
    L <- t(chol(t2 * tcrossprod(rows$n[k]) + diag(rows$v[k], sum(k))))
    Dw[k, ] <- forwardsolve(L, Dw[k, , drop = FALSE]); yw[k] <- forwardsolve(L, yw[k]) }
  w <- clubSandwich::Wald_test(stats::lm(yw ~ 0 + Dw), constraints = C, vcov = "CR2", cluster = rows$unit, test = "HTZ")
  j <- spicyR:::stats_design_joint_test(rows, rows$unit, Z, C, t2, FALSE)
  expect_equal(c(j$statistic, j$df2, j$p), c(w$Fstat, w$df_denom, w$p_val), tolerance = 1e-8)
})

test_that("more than two conditions: the overall test of each pair, adjusted and unadjusted", {
  c3 <- sim_cells(n_pat = 10); c3$condition <- as.character(c3$condition)
  c3$condition[c3$patient %in% sprintf("A%02d", 1:5)] <- "C"
  res <- suppressMessages(spicy(c3, "condition", subject = "patient", r = 30, from = c("tumour", "T"), to = c("T", "B")))
  tab <- res$cellResults
  # one value per pair, the same on each level's row
  expect_true(all(tapply(tab$overall_p_value, paste(tab$from, tab$to), function(z) length(unique(z)) == 1L)))
  expect_true(all(tab$overall_df1 == 2, na.rm = TRUE))
  first <- tab$level == "B"
  expect_equal(tab$overall_p_adj[first], stats::p.adjust(tab$overall_p_value[first], "BH"))
  # the overall test is the joint test of the core on the pair's rows
  ctx3 <- spicyR:::.cell_context(c3, "condition", "patient", "imageID", "cellType", c("x", "y"))
  g3 <- spicyR:::.cell_graph(ctx3, list(c("tumour", "T")), r = 30, label_clustering = FALSE, effect = "fraction"); g3$image_heterogeneity <- TRUE
  r3 <- spicyR:::.cell_rows(ctx3, g3, "tumour", "T")
  Zg <- outer(r3$group, 0:2, `==`) * 1
  j <- spicyR:::stats_design_joint_test(r3, r3$unit, Zg, spicyR:::.cell_contrasts(3, 3), -1, FALSE)
  expect_equal(tab$overall_p_value[tab$from == "tumour" & tab$to == "T"][1], j$p, tolerance = 1e-10)
  adj <- suppressMessages(spicy(c3, "condition", subject = "patient", r = 30, from = "tumour", to = "T",
                                adjustAbundance = TRUE))$cellResults
  expect_equal(adj$unadjusted_overall_p_value[1], j$p, tolerance = 1e-10)
  expect_true(all(c("overall_p_value", "overall_p_adj") %in% names(topPairs(res))))
  expect_output(print(res), "Overall test")
})

test_that("a numeric condition with more than two values is continuous: the slope of the excess", {
  cc <- cells; pat <- unique(cc$patient); set.seed(3); age <- setNames(round(runif(length(pat), 30, 70)), pat)
  cc$age <- age[cc$patient]
  res <- suppressMessages(spicy(cc, "age", subject = "patient", r = 30, from = "tumour", to = "T"))
  tab <- res$cellResults
  expect_true(all(c("excess_mean", "excess_slope", "se", "df", "p_value", "p_adj") %in% names(tab)))
  expect_null(tab$level); expect_null(tab$excess_difference)
  # the design test with the intercept and the centred condition, on the pair's rows
  cx <- spicyR:::.cell_context(cc, "age", "patient", "imageID", "cellType", c("x", "y"))
  expect_true(cx$continuous)
  gx <- spicyR:::.cell_graph(cx, list(c("tumour", "T")), r = 30, label_clustering = FALSE, effect = "fraction"); gx$image_heterogeneity <- TRUE
  rx <- spicyR:::.cell_rows(cx, gx, "tumour", "T"); x <- cx$x[rx$img + 1L]
  d <- spicyR:::stats_design_test(rx, rx$unit, length(cx$unit_labels), cbind(1, x - mean(x)), c(0, 1), -1)
  expect_equal(c(tab$excess_mean, tab$excess_slope, tab$se, tab$df, tab$p_value), c(d$theta[1], d$estimate, d$se, d$df, d$p),
               tolerance = 1e-10)
  # in other units (decades, shifted) the slope scales and the test is unchanged
  cc$age10 <- (cc$age - 50) / 10
  res10 <- suppressMessages(spicy(cc, "age10", subject = "patient", r = 30, from = "tumour", to = "T"))$cellResults
  expect_equal(res10$excess_slope, 10 * tab$excess_slope, tolerance = 1e-8)
  expect_equal(c(res10$excess_mean, res10$p_value, res10$df), c(tab$excess_mean, tab$p_value, tab$df), tolerance = 1e-8)
  # adjusted for abundance and a covariate, with the unadjusted slope alongside
  cc$batch <- c("a", "b")[(match(cc$patient, pat) %% 2) + 1]
  adj <- suppressMessages(spicy(cc, "age", subject = "patient", r = 30, from = "tumour", to = "T", covariates = "batch",
                                adjustAbundance = TRUE))$cellResults
  expect_equal(adj$adjusted_for, "abundance+covariates")
  expect_equal(adj$unadjusted_p_value, tab$p_value, tolerance = 1e-10)
  expect_true(all(c("abundance_effect", "batchb_effect") %in% names(adj)))
  # plots and helpers
  expect_s3_class(spicyBoxPlot(res, from = "tumour", to = "T"), "ggplot")
  expect_no_error(signifPlot(suppressMessages(spicy(cc, "age", subject = "patient", r = 30))))
  expect_true("excess_slope" %in% names(topPairs(res)))
  expect_equal(bind(res)$condition, res$condition)
  expect_output(print(res), "slope on the condition")
  expect_output(print(res), "condition from")
})

test_that("a continuous condition: two values stay groups, and what it cannot be given", {
  cc <- cells; pat <- unique(cc$patient); cc$age <- setNames(seq_along(pat) * 5, pat)[cc$patient]
  # a number with two values is two groups
  cc$two <- ifelse(cc$condition == "A", 0, 1)
  two <- suppressMessages(spicy(cc, "two", subject = "patient", r = 30, from = "tumour", to = "T"))$cellResults
  ref <- suppressMessages(spicy(cc, "condition", subject = "patient", r = 30, from = "tumour", to = "T"))$cellResults
  expect_equal(two$p_value, ref$p_value)
  # a factor of numbers is groups
  cc$agef <- factor(cc$age)
  expect_false(isTRUE(spicyR:::.cell_context(cc, "agef", "patient", "imageID", "cellType", c("x", "y"))$continuous))
  expect_error(spicy(cc, "age", subject = "patient", r = 30, ref = 5), "continuous")
  expect_message(spicy(cc, "age", subject = "patient", r = 30, from = "tumour", to = "T"), "slope per unit")
  rc <- suppressMessages(spicy(cc, "age", subject = "patient", r = 30))
  expect_error(signifPlot(rc, comparisonGroup = "B"), "continuous")
  expect_error(spicy(cc, "age", subject = "patient", r = c(20, 30)), "give one `r`")
  bad <- cc; bad$age[bad$imageID == bad$imageID[1]] <- 99
  expect_error(spicy(bad, "age", subject = "patient", r = 30), "single value|constant within each image")
  # images with a missing value are left out, as if removed
  na <- cc; na$age[na$patient == pat[1]] <- NA
  a <- suppressMessages(spicy(na, "age", subject = "patient", r = 30, from = "tumour", to = "T"))$cellResults
  b <- suppressMessages(spicy(cc[cc$patient != pat[1], ], "age", subject = "patient", r = 30, from = "tumour", to = "T"))$cellResults
  expect_equal(a$p_value, b$p_value, tolerance = 1e-10)
})

test_that("calibrationCheck shuffles a continuous condition", {
  cc <- cells; pat <- unique(cc$patient); cc$age <- setNames(seq_along(pat) * 5, pat)[cc$patient]
  set.seed(1)
  cal <- suppressMessages(calibrationCheck(cc, "age", subject = "patient", nShuffles = 2, r = 30, from = "tumour", to = "T"))
  expect_equal(nrow(cal), 4)
})

test_that("adjustAbundance = TRUE adjusts for abundance (the dense definition), with the unadjusted test alongside", {
  # rows are the core's (counted T, centre tumour), i.e. the pair T -> tumour; the covariate is the share of T, which
  # varies between a patient's images: omega2 within patients after it, its patient mean added, tau2 on the patient
  # summaries (ref_adjusted_design, from the rows before the image random effect)
  share <- spicyR:::.cell_share(ctx, rows, "T")
  Z <- cbind(rows$group == 0, rows$group == 1, share - mean(share))
  a <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, m_units, TRUE, "cr2", FALSE)
  ad <- ref_adjusted_design(rows_raw, rows_raw$unit, Z, 2)
  b <- ref_design(ad$rows, rows$unit, ad$Z, c(-1, 1, 0, 0), ad$tau2, n_groups = 0)
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, from = "T", to = "tumour",
                                adjustAbundance = TRUE))$cellResults
  expect_equal(c(res$excess_difference, res$se, res$df, res$p_value), unname(b), tolerance = 1e-8)
  expect_equal(c(res$tau2, res$tau2_image), c(ad$tau2, ad$omega2), tolerance = 1e-9)
  expect_equal(res$adjusted_for, "abundance")
  expect_equal(res$unadjusted_p_value, a$p, tolerance = 1e-10)
  # the default is unadjusted
  res0 <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, from = "T", to = "tumour"))$cellResults
  expect_equal(res0$p_value, res$unadjusted_p_value, tolerance = 1e-12)
  expect_null(res0$unadjusted_p_value)
})

test_that("several contrasts of one design: influences give the variance, and each covariate has its effect", {
  set.seed(5); zp <- rnorm(m_units)[rows$unit + 1L]; zi <- rnorm(nrow(rows))
  Z <- cbind(rows$group == 0, rows$group == 1, zp - mean(zp), zi - mean(zi))
  C <- rbind(c(-1, 1, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 1))
  d <- spicyR:::stats_design_tests(rows, rows$unit, m_units, Z, C, 0.01, FALSE)
  for (j in 1:3) {
    one <- spicyR:::stats_design_test(rows, rows$unit, m_units, Z, C[j, ], 0.01)
    expect_equal(c(d[[j]]$estimate, d[[j]]$se, d[[j]]$df), c(one$estimate, one$se, one$df), tolerance = 1e-10)
    expect_equal(sum(d[[j]]$influence^2), d[[j]]$se^2, tolerance = 1e-10)
  }
  cz <- cells; cz$age <- zp[match(cz$patient, ctx$unit_labels[rows$unit + 1L])]
  cz$batch <- c("a", "b", "c")[(match(cz$imageID, unique(cz$imageID)) %% 3) + 1]
  res <- suppressMessages(spicy(cz, "condition", subject = "patient", r = 30, from = "tumour", to = "T",
                                covariates = c("age", "batch")))$cellResults
  expect_true(all(c("age_effect", "age_p_value", "batchb_effect", "batchc_p_value") %in% names(res)))
  expect_equal(res$adjusted_for, "covariates")
  res <- suppressMessages(spicy(cz, "condition", subject = "patient", r = 30, from = "tumour", to = "T",
                                covariates = c("age", "batch"), adjustAbundance = TRUE))$cellResults
  expect_true("abundance_effect" %in% names(res))
  expect_equal(res$adjusted_for, "abundance+covariates")
})

test_that("image weights sum to one within each condition", {
  res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, from = "tumour", to = "T"))
  w <- res$imageWeights[["tumour__T"]]
  expect_equal(as.vector(tapply(w, res$condition, sum, na.rm = TRUE)), c(1, 1), tolerance = 1e-10)
})

test_that("a pair's result does not depend on the other pairs requested (psi over every counted type)", {
  for (ef in c("fraction", "count")) {
    full <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, effect = ef,
                                   adjustAbundance = TRUE))$cellResults
    one <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, from = "tumour", to = "T", effect = ef,
                                  adjustAbundance = TRUE))$cellResults
    for (col in c("p_value", "excess_difference", "unadjusted_p_value"))
      expect_equal(one["tumour__T", col], full["tumour__T", col], tolerance = 1e-12)
  }
})

test_that("allocation, avoidance: the effect is minus the fraction moved away, however many from cells there are", {
  # Group A has few `from` cells, group B many. In both, 30% of the `to` cells that random labelling would put next to
  # a `from` cell are placed away from them instead, so the effect is -0.3 in both groups and the difference is ~0.
  set.seed(11)
  one_image <- function(id, patient, cond, n_from, f = 0.3, N = 900, n_to = 150, r = 4) {
    xy <- cbind(runif(N, 0, 100), runif(N, 0, 100))
    type <- rep("other", N); type[sample(N, n_from)] <- "A"
    cand <- which(type != "A")
    D <- as.matrix(stats::dist(xy))
    near <- cand[vapply(cand, function(i) any(D[i, type == "A"] <= r), TRUE)]
    far <- setdiff(cand, near)
    q <- length(near) / length(cand)
    k_near <- round(n_to * q * (1 - f))
    type[c(sample(near, k_near), sample(far, n_to - k_near))] <- "T"
    data.frame(x = xy[, 1], y = xy[, 2], cellType = type, imageID = id, patient = patient,
               condition = factor(cond, levels = c("A", "B")))
  }
  ck <- do.call(rbind, c(lapply(1:4, function(i) one_image(paste0("a", i), paste0("pa", i), "A", 25)),
                         lapply(1:4, function(i) one_image(paste0("b", i), paste0("pb", i), "B", 120))))
  x <- suppressMessages(spicy(ck, "condition", subject = "patient", r = 4, from = "A", to = "T"))$cellResults["A__T", ]
  expect_identical(x$side, "avoid")
  expect_lt(abs(x$excess_ref + 0.3), 0.03)
  expect_lt(abs(x$excess_comp + 0.3), 0.03)
  expect_gt(x$p_value, 0.05)
})

test_that("variance is CR2 by default, whatever the number of patients; Hartung-Knapp on request", {
  pts <- unique(cells[, c("patient", "condition")])
  small <- cells[cells$patient %in% unlist(lapply(split(pts$patient, pts$condition), head, 4)), ]
  def <- suppressMessages(spicy(small, "condition", subject = "patient", r = 15, from = "tumour", to = "T"))
  expect_identical(def$variance, "cr2")
  hk <- suppressMessages(spicy(small, "condition", subject = "patient", r = 15, from = "tumour", to = "T",
                               variance = "hartung_knapp"))
  expect_identical(hk$variance, "hartung_knapp")
  expect_equal(hk$cellResults$df, 6)
  expect_error(spicy(small, "condition", subject = "patient", variance = "auto"))
})

## Images with a missing condition are left out of every step (the side, tau2_image, the tests): the result equals
## that with those images removed. Patients have two images; p01 and p04 have no condition.
mc_data <- function(n_pat = 18, seed = 2) {
  set.seed(seed); n <- 2 * n_pat; pat <- rep(seq_len(n_pat), each = 2)
  im <- data.frame(imageID = sprintf("i%02d", 1:n), patient = sprintf("p%02d", pat), cv = rnorm(n),
                   cond = factor(rep(c("a", "b"), length.out = n_pat)[pat]),
                   cond3 = factor(rep(c("x", "y", "z"), length.out = n_pat)[pat]))
  im$cond[c(1:2, 7:8)] <- NA; im$cond3[c(1:2, 7:8)] <- NA
  cells <- do.call(rbind, lapply(1:n, function(i) {
    m <- sample(300:500, 1)
    data.frame(imageID = im$imageID[i], cellType = sample(c("A", "B", "C"), m, TRUE, c(.5, .3, .2)),
               x = runif(m, 0, 400), y = runif(m, 0, 400)) }))
  list(cells = cells, im = im)
}
mc_pair <- function(d, keep, r = 20, ...) {
  run <- function(cells, im) suppressMessages(spicy(cells, imageInfo = im, cellType = "cellType", r = r, ...))
  full <- run(d$cells, d$im)
  sub <- run(d$cells[d$cells$imageID %in% d$im$imageID[keep], ], d$im[keep, ])
  key <- function(x) x[do.call(order, x[intersect(c("from", "to", "level", "r"), names(x))]), ]
  list(full = key(full$cellResults), sub = key(sub$cellResults),
       rfull = if (!is.null(full$radiusResults)) key(full$radiusResults), rsub = if (!is.null(sub$radiusResults)) key(sub$radiusResults))
}
mc_same <- function(x) {
  expect_true(nrow(x$full) > 0)
  expect_identical(names(x$full), names(x$sub))
  expect_equal(x$full, x$sub, ignore_attr = TRUE)
  if (!is.null(x$rfull)) expect_equal(x$rfull, x$rsub, ignore_attr = TRUE)
}

test_that("images with a missing condition are left out of every step, as if removed", {
  d <- mc_data(); keep <- !is.na(d$im$cond)
  for (effect in c("count", "fraction")) {
    mc_same(mc_pair(d, keep, condition = "cond", effect = effect))
    mc_same(mc_pair(d, keep, condition = "cond", subject = "patient", effect = effect))
    mc_same(mc_pair(d, keep, condition = "cond", subject = "patient", r = c(10, 20, 30), combine = "davies",
                    effect = effect))
  }
})

test_that("images with a missing condition are left out of the adjusted design, several images per patient", {
  d <- mc_data(); keep <- !is.na(d$im$cond)
  for (effect in c("count", "fraction")) {
    x <- mc_pair(d, keep, condition = "cond", subject = "patient", covariates = "cv", effect = effect)
    expect_true(any(x$full$adjusted_for == "covariates"))
    mc_same(x)
    x <- mc_pair(d, keep, condition = "cond", subject = "patient", adjustAbundance = TRUE, effect = effect)
    expect_true(any(x$full$adjusted_for == "abundance"))
    mc_same(x)
    mc_same(mc_pair(d, keep, condition = "cond", subject = "patient", adjustAbundance = TRUE, covariates = "cv",
                    r = c(10, 20, 30), combine = "maxT", effect = effect))
  }
})

test_that("images with a missing condition are left out of the test of three conditions", {
  d <- mc_data(); keep <- !is.na(d$im$cond3)
  for (effect in c("count", "fraction")) {
    mc_same(mc_pair(d, keep, condition = "cond3", subject = "patient", effect = effect))
    mc_same(mc_pair(d, keep, condition = "cond3", subject = "patient", covariates = "cv", effect = effect))
  }
})

## tumour -> T with no variation at two radii: no T cell has a tumour cell within 2 (B cells do), and every T cell has
## one within 10 (the far cells do not); at r = 4 the fraction differs by condition.
nv_cells <- function(n_img = 16, seed = 3) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n_img), function(i) {
    g <- expand.grid(x = seq(10, 90, 20), y = seq(10, 90, 20)); nt <- sample(12:25, 1)
    g <- g[sample(nrow(g), nt), ]; tx <- g$x; ty <- g$y
    near <- function(n, lo, hi) { k <- sample(nt, n, TRUE); a <- runif(n, 0, 2 * pi); d <- runif(n, lo, hi)
      cbind(tx[k] + d * cos(a), ty[k] + d * sin(a)) }
    grp <- if (i <= n_img / 2) "A" else "B"
    nT <- sample(30:50, 1); nc <- round(nT * if (grp == "A") runif(1, 0.2, 0.5) else runif(1, 0.5, 0.8))
    nB <- sample(20:40, 1); nF <- sample(30:50, 1)
    xy <- rbind(cbind(tx, ty), near(nc, 2.5, 3.5), near(nT - nc, 4.5, 5.5), near(nB, 0.2, 1),
                cbind(runif(nF, 300, 400), runif(nF, 300, 400)))
    data.frame(imageID = sprintf("img%02d", i), condition = grp, x = xy[, 1], y = xy[, 2],
               cellType = rep(c("tumour", "T", "B", "far"), c(nt, nT, nB, nF)), age = 40 + (i * 7) %% 13)
  }))
}

test_that("an adjusted design is not fitted at a radius with no variation (empty or saturated)", {
  d <- nv_cells()
  run <- function(cells, r, combine = "davies", ...) suppressMessages(spicy(cells, "condition", r = r, from = "tumour", to = "T",
    covariates = "age", adjustAbundance = TRUE, combine = combine, ...))
  for (cmb in c("davies", "maxT", "cauchy")) {
    res <- run(d, c(2, 4, 10), cmb)
    rr <- res$radiusResults
    # the unadjusted test is 0/0 at r = 2 (no T cell has a tumour neighbour) and r = 10 (every one has)
    expect_identical(rr$adjusted_for[rr$r != 4], rep("none (no_variation)", 2))
    expect_true(all(is.na(rr$p_value[rr$r != 4])))
    expect_identical(rr$adjusted_for[rr$r == 4], "abundance+covariates")
    # nothing of those radii enters the combination: as if only r = 4 were tested
    expect_identical(res$cellResults$r, 4)
    expect_identical(res$cellResults$p_value_best_radius, rr$p_value[rr$r == 4])
  }
  # the combination equals that over the radii with variation
  res <- run(d, c(2, 3, 4, 10))
  expect_identical(res$radiusResults$adjusted_for, c("none (no_variation)", rep("abundance+covariates", 2), "none (no_variation)"))
  ok <- run(d, c(3, 4))
  expect_identical(res$cellResults$p_value, ok$cellResults$p_value)
  expect_identical(res$cellResults$unadjusted_p_value, ok$cellResults$unadjusted_p_value)
  # a covariate perturbed in its last bits leaves the no-variation radii untested and the combination where it was
  for (s in 1:3) {
    set.seed(s); dp <- d; img <- unique(d$imageID)
    a <- setNames((40 + (seq_along(img) * 7) %% 13) * (1 + 1e-10 * rnorm(length(img))), img); dp$age <- unname(a[dp$imageID])
    rp <- run(dp, c(2, 3, 4, 10))
    expect_identical(rp$radiusResults$adjusted_for, res$radiusResults$adjusted_for)
    expect_equal(rp$cellResults$p_value, res$cellResults$p_value, tolerance = 1e-8)
  }
  # one radius, and the per-pair path (.cell_rows_test, as Kontextual uses it)
  for (r in c(2, 10)) {
    x <- run(d, r)$cellResults
    expect_identical(x$adjusted_for, "none (no_variation)")
    expect_true(is.na(x$p_value))
    ctx <- spicyR:::.cell_context(d, "condition", NULL, "imageID", "cellType", c("x", "y"))
    g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = r, label_clustering = FALSE)
    g$image_heterogeneity <- TRUE
    Z <- matrix(d$age[ctx$first] - mean(d$age[ctx$first]), dimnames = list(NULL, "age"))
    o <- spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", TRUE, Z)
    expect_identical(o$adjusted_for, "none (no_variation)")
    expect_true(is.nan(o$test$p))
  }
})

test_that("the design test reports no variation when the response is fitted exactly", {
  set.seed(1)
  n <- 12; rows <- list(img = 0:(n - 1), O = rep(0, n), E = runif(n, 1, 3), n = runif(n, 1, 3), v = runif(n, 0.5, 1))
  rows$O <- rows$E - rows$n   # (O - E) / n = -1 in every image: the condition means fit it exactly
  g <- rep(0:1, each = n / 2); Z <- cbind(g == 0, g == 1, rnorm(n)) * 1
  a <- spicyR:::stats_design_tests(rows, 0:(n - 1), n, Z, rbind(c(-1, 1, 0)), 0, FALSE)
  expect_false(a[[1]]$ok); expect_identical(a[[1]]$reason, "no_variation")
  rows$O <- rows$O + rnorm(n, 0, 1e-6)   # a little variation is tested
  expect_true(spicyR:::stats_design_tests(rows, 0:(n - 1), n, Z, rbind(c(-1, 1, 0)), 0, FALSE)[[1]]$ok)
})

test_that("more than two conditions and survival do not test a pair with no variation", {
  d <- nv_cells(24)
  d$c3 <- c("A", "B", "C")[(as.integer(factor(d$imageID)) %% 3) + 1]
  ctx <- spicyR:::.cell_context(d, "c3", NULL, "imageID", "cellType", c("x", "y"))
  for (r in c(2, 10)) {
    g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = r, label_clustering = FALSE)
    g$image_heterogeneity <- TRUE
    o <- spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", TRUE)
    expect_false(o$ok); expect_identical(o$reason, "no_variation")
    rows <- spicyR:::.cell_rows(ctx, g, "tumour", "T")
    set.seed(2); m <- length(ctx$image_labels)
    s <- spicyR:::stats_survival_test(rows, rows$unit, m, rnorm(m), rexp(m), rbinom(m, 1, 0.7), matrix(0, nrow(rows), 0),
                                      matrix(0, m, 0))
    expect_false(s$ok); expect_identical(s$reason, "no_variation")
  }
  # at r = 4 the pair varies and is tested
  g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = 4, label_clustering = FALSE)
  g$image_heterogeneity <- TRUE
  expect_true(spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", TRUE)$ok)
})

## tumour -> T avoids, and at r = 4 no T cell of condition A has a tumour cell within r (every A image at -1): A has no
## informative patient there. Condition B has some T cells within 4; at r = 4.8 and 5.2 some A T cells are within r.
ni_cells <- function(n_img = 16, seed = 5, levels = c("A", "B")) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n_img), function(i) {
    g <- expand.grid(x = seq(10, 190, 20), y = seq(10, 190, 20)); nt <- sample(15:25, 1)
    g <- g[sample(nrow(g), nt), ]; tx <- g$x; ty <- g$y
    near <- function(n, lo, hi) { k <- sample(nt, n, TRUE); a <- runif(n, 0, 2 * pi); d <- runif(n, lo, hi)
      cbind(tx[k] + d * cos(a), ty[k] + d * sin(a)) }
    grp <- levels[(i - 1) %% length(levels) + 1]
    nT <- sample(30:50, 1); nc <- if (grp == "A") 0 else round(nT * runif(1, 0.05, 0.3))
    nB <- sample(40:60, 1); nF <- sample(30:50, 1)
    xy <- rbind(cbind(tx, ty), near(nc, 2.5, 3.5), near(nT - nc, 4.5, 5.5), near(nB, 0.2, 1),
                cbind(runif(nF, 300, 400), runif(nF, 300, 400)))
    data.frame(imageID = sprintf("img%02d", i), condition = grp, x = xy[, 1], y = xy[, 2],
               cellType = rep(c("tumour", "T", "B", "far"), c(nt, nT, nB, nF)), age = 40 + (i * 7) %% 13)
  }))
}

test_that("a radius where a condition has no informative patient is not tested", {
  d <- ni_cells()
  run <- function(r, ...) suppressMessages(spicy(d, "condition", r = r, from = "tumour", to = "T", ...))
  # the rows at r = 4: every image of A at -1, so A has no informative patient (B has all 8)
  ctx <- spicyR:::.cell_context(d, "condition", NULL, "imageID", "cellType", c("x", "y"))
  g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = 4, label_clustering = FALSE); g$image_heterogeneity <- TRUE
  rows <- spicyR:::.cell_rows(ctx, g, "tumour", "T")
  expect_identical(attr(rows, "side"), "avoid")
  expect_true(all(rows$O[rows$group == 0L] == -1))
  expect_identical(spicyR:::stats_informative_units(rows, rows$unit, rows$group, 2L), c(0L, 8L))
  u <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, length(ctx$unit_labels), TRUE, "cr2", FALSE)
  expect_true(u$ok && u$se > 0 && u$coef_ref == -1)
  # one radius: not tested, unadjusted and adjusted
  x <- run(4)$cellResults
  expect_true(is.na(x$p_value)); expect_identical(x$excess_ref, -1); expect_identical(x$se, u$se)
  expect_identical(x$not_tested, "no_information")
  x <- run(4, covariates = "age", adjustAbundance = TRUE)$cellResults
  expect_identical(x$adjusted_for, "none (no_information)")
  expect_true(is.na(x$p_value)); expect_true(is.na(x$unadjusted_p_value))
  o <- spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", FALSE)
  expect_true(o$ok); expect_true(is.nan(o$test$p))
  Z <- matrix(d$age[ctx$first] - mean(d$age[ctx$first]), dimnames = list(NULL, "age"))
  o <- spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", TRUE, Z)
  expect_identical(o$adjusted_for, "none (no_information)"); expect_true(is.nan(o$test$p))
  # several radii: r = 4 is left out of the combination
  for (cmb in c("davies", "maxT", "cauchy")) for (adj in c(FALSE, TRUE)) {
    a <- run(c(4, 4.8, 5.2), combine = cmb, adjustAbundance = adj)
    b <- run(c(4.8, 5.2), combine = cmb, adjustAbundance = adj)
    rr <- a$radiusResults
    expect_true(is.na(rr$p_value[rr$r == 4])); expect_false(anyNA(rr$p_value[rr$r != 4]))
    if (adj) expect_identical(rr$adjusted_for[rr$r == 4], "none (no_information)")
    expect_identical(a$cellResults$p_value, b$cellResults$p_value)
    expect_identical(a$cellResults$r, b$cellResults$r)
    if (adj) expect_identical(a$cellResults$unadjusted_p_value, b$cellResults$unadjusted_p_value)
  }
  # the count effect has no bound, so no patient is at it (here O = 0 gives -E / n, which varies): tested
  for (r in c(4, 4.8)) {
    gc <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = r, label_clustering = FALSE, effect = "count")
    gc$image_heterogeneity <- TRUE
    rc <- spicyR:::.cell_rows(ctx, gc, "tumour", "T")
    uc <- spicyR:::stats_excess_test(rc, rc$unit, rc$group, length(ctx$unit_labels), TRUE, "cr2", FALSE)
    x <- run(r, effect = "count")$cellResults
    expect_identical(x$p_value, uc$p); expect_false(is.na(x$p_value))
  }
  # more than two conditions: a pair where any condition has no informative patient is not tested
  d3 <- ni_cells(24, levels = c("A", "B", "C"))
  ctx3 <- spicyR:::.cell_context(d3, "condition", NULL, "imageID", "cellType", c("x", "y"))
  for (r in c(4, 4.8)) {
    g3 <- spicyR:::.cell_graph(ctx3, list(c("tumour", "T")), r = r, label_clustering = FALSE); g3$image_heterogeneity <- TRUE
    o <- spicyR:::.cell_pair_test(ctx3, g3, "tumour", "T", TRUE, "cr2", FALSE)
    if (r == 4) { expect_false(o$ok); expect_identical(o$reason, "no_information") } else expect_true(o$ok)
  }
})

## One patient per image; image 1 (condition A) has 30 times the cells of the others at the same density, so at radii
## where the patients do not differ (tau2 = 0) it carries nearly all of A's weight. In every image a patient-specific
## fraction of the T cells sits 8-10 units from a tumour cell: from r = 10 the patients differ, tau2 > 0 caps each
## patient's weight, and A has about 7 effective patients.
ne_cells <- function(seed = 4, n_img = 16, big = 30, n0 = 300, levels = c("A", "B")) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n_img), function(i) {
    m <- if (i == 1) big * n0 else n0; side <- 200 * sqrt(m / n0)
    z <- data.frame(x = runif(m, 0, side), y = runif(m, 0, side),
                    cellType = sample(c("tumour", "T", "other"), m, TRUE, c(.3, .2, .5)))
    tum <- which(z$cellType == "tumour"); tc <- which(z$cellType == "T"); f <- runif(1, 0, 0.6)
    mv <- tc[runif(length(tc)) < f]; h <- sample(tum, length(mv), TRUE)
    a <- runif(length(mv), 0, 2 * pi); dd <- runif(length(mv), 8, 10)
    z$x[mv] <- z$x[h] + dd * cos(a); z$y[mv] <- z$y[h] + dd * sin(a)
    z$imageID <- sprintf("img%02d", i); z$condition <- levels[(i - 1) %% length(levels) + 1]; z$age <- 40 + (i * 7) %% 13
    z }))
}
ne_rows <- function(ctx, r, effect = "fraction") {
  g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = r, label_clustering = FALSE, effect = effect)
  g$image_heterogeneity <- TRUE
  spicyR:::.cell_rows(ctx, g, "tumour", "T")
}
## Kish's effective number of patients per condition, by hand from the image rows
ne_kish <- function(rows, tau2) {
  J <- tapply(rows$n^2 / rows$v, rows$unit, sum); gu <- tapply(rows$group, rows$unit, `[`, 1)
  vapply(0:1, function(g) { w <- J[gu == g] / (1 + tau2 * J[gu == g]); sum(w)^2 / sum(w^2) }, 0)
}

test_that("a radius where a condition has fewer than min(3, m_g / 2) effective patients is not tested", {
  d <- ne_cells()
  run <- function(r, ...) suppressMessages(spicy(d, "condition", r = r, from = "tumour", to = "T", ...))
  ctx <- spicyR:::.cell_context(d, "condition", NULL, "imageID", "cellType", c("x", "y"))
  m <- length(ctx$unit_labels)
  rules <- spicyR:::stats_test_rules(TRUE)
  expect_true(!rules$pooled_dispersion && rules$min_effective_units); expect_identical(rules$min_n_eff, 3)
  for (r in c(5, 12)) {
    rows <- ne_rows(ctx, r)
    u <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, m, TRUE, "cr2", FALSE)
    expect_equal(u$n_eff, ne_kish(rows, u$tau2), tolerance = 1e-12)
    expect_equal(spicyR:::stats_effective_units(rows, rows$unit, rows$group, 2L, u$tau2), u$n_eff, tolerance = 1e-12)
    expect_identical(u$n_units, c(8, 8))
    few <- any(u$n_eff < pmin(3, u$n_units / 2))
    expect_identical(few, r == 5)
    x <- run(r)$cellResults
    expect_identical(is.na(x$p_value), few); expect_equal(x$se, u$se, tolerance = 1e-12)
    expect_identical(x$not_tested, if (few) "few_effective_units" else NA_character_)
    x <- run(r, covariates = "age")$cellResults
    if (few) {
      expect_identical(x$adjusted_for, "none (few_effective_units)")
      expect_true(is.na(x$p_value)); expect_true(is.na(x$unadjusted_p_value))
      g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = r, label_clustering = FALSE); g$image_heterogeneity <- TRUE
      o <- spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", FALSE)
      expect_true(o$ok); expect_true(is.nan(o$test$p))
      Z <- matrix(d$age[ctx$first] - mean(d$age[ctx$first]), dimnames = list(NULL, "age"))
      o <- spicyR:::.cell_pair_test(ctx, g, "tumour", "T", TRUE, "cr2", TRUE, Z)
      expect_identical(o$adjusted_for, "none (few_effective_units)"); expect_true(is.nan(o$test$p))
    } else expect_identical(x$adjusted_for, "covariates")
  }
  # several radii: r = 5 is left out of the combination
  for (cmb in c("davies", "maxT", "cauchy")) for (adj in c(FALSE, TRUE)) {
    a <- run(c(5, 12, 15), combine = cmb, adjustAbundance = adj)
    b <- run(c(12, 15), combine = cmb, adjustAbundance = adj)
    rr <- a$radiusResults
    expect_true(is.na(rr$p_value[rr$r == 5])); expect_false(anyNA(rr$p_value[rr$r != 5]))
    if (adj) expect_identical(rr$adjusted_for[rr$r == 5], "none (few_effective_units)")
    expect_identical(a$cellResults$p_value, b$cellResults$p_value)
    expect_identical(a$cellResults$r, b$cellResults$r)
    if (adj) expect_identical(a$cellResults$unadjusted_p_value, b$cellResults$unadjusted_p_value)
  }
  # the count effect and Kontextual have the same rules
  rc <- spicyR:::stats_test_rules(FALSE)
  expect_true(!rc$pooled_dispersion && rc$min_effective_units)
  rows <- ne_rows(ctx, 5, "count")
  uc <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, m, TRUE, "cr2", rc$pooled_dispersion)
  x <- run(5, effect = "count")$cellResults
  expect_identical(is.na(x$p_value), rc$min_effective_units && any(uc$n_eff < pmin(3, uc$n_units / 2)))
  expect_equal(x$se, uc$se, tolerance = 1e-12)
  # more than two conditions: a pair where any condition has too few effective patients is not tested
  d3 <- ne_cells(seed = 5, n_img = 24, levels = c("A", "B", "C"))
  ctx3 <- spicyR:::.cell_context(d3, "condition", NULL, "imageID", "cellType", c("x", "y"))
  for (r in c(5, 12)) {
    g3 <- spicyR:::.cell_graph(ctx3, list(c("tumour", "T")), r = r, label_clustering = FALSE); g3$image_heterogeneity <- TRUE
    o <- spicyR:::.cell_pair_test(ctx3, g3, "tumour", "T", TRUE, "cr2", FALSE)
    if (r == 5) { expect_false(o$ok); expect_identical(o$reason, "few_effective_units") } else expect_true(o$ok)
  }
})

test_that("a condition of 3 patients is tested when its effective patients reach 1.5", {
  rules <- spicyR:::stats_test_rules(TRUE)
  few <- function(n_eff, m) spicyR:::.cell_few_effective(n_eff, m, rules)
  expect_false(few(c(1.5, 3), c(3, 8))); expect_true(few(c(1.49, 3), c(3, 8)))
  expect_false(few(c(2.5, 3), c(5, 6))); expect_true(few(c(2.9, 3), c(6, 6))); expect_true(few(c(3, 2.9), c(8, 9)))
  d <- ne_cells(n_img = 6, big = 1)
  ctx <- spicyR:::.cell_context(d, "condition", NULL, "imageID", "cellType", c("x", "y"))
  rows <- ne_rows(ctx, 12)
  u <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, length(ctx$unit_labels), TRUE, "cr2", FALSE)
  expect_identical(u$n_units, c(3, 3)); expect_true(all(u$n_eff >= 1.5 & u$n_eff < 3))
  x <- suppressMessages(spicy(d, "condition", r = 12, from = "tumour", to = "T"))$cellResults
  expect_false(is.na(x$p_value)); expect_equal(x$se, u$se, tolerance = 1e-12)
})

test_that("the allocation test uses each condition's own CR2 variance (hand calculation)", {
  d <- ne_cells()
  ctx <- spicyR:::.cell_context(d, "condition", NULL, "imageID", "cellType", c("x", "y"))
  m <- length(ctx$unit_labels); rows <- ne_rows(ctx, 12)
  u0 <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, m, TRUE, "cr2", FALSE)   # CR2: tau2 and df
  # per condition: the frailty fit, its CR2 variance and model variance 1 / B
  J <- tapply(rows$n^2 / rows$v, rows$unit, sum); s <- tapply(rows$n * (rows$O - rows$E) / rows$v, rows$unit, sum)
  gu <- tapply(rows$group, rows$unit, `[`, 1)
  per <- vapply(0:1, function(g) { i <- gu == g; a <- 1 / (1 + u0$tau2 * J[i]); B <- sum(a * J[i])
    beta <- sum(a * s[i]) / B; r <- s[i] - beta * J[i]; h <- a * J[i] / B
    c(beta = beta, V = sum(a^2 * r^2 / (B^2 * (1 - h))), EV = 1 / B, m = sum(i)) }, numeric(4))
  expect_equal(u0$se^2, sum(per["V", ]), tolerance = 1e-10)
  se <- sqrt(sum(per["V", ])); dif <- per["beta", 2] - per["beta", 1]
  # the skewness correction: units' weights W = a J and residuals e = r / J, pooled over both conditions
  W <- J / (1 + u0$tau2 * J); e <- (s - per["beta", gu + 1] * J) / J
  S <- per["EV", gu + 1]^-1; h <- W / S; z <- sqrt(W) * e
  kap <- ref_shrunk_skewness(z, h) *   # shrunk by its own uncertainty (helper-skewness.R)
    (sum(W[gu == 1]^1.5) / (1 / per["EV", 2])^3 - sum(W[gu == 0]^1.5) / (1 / per["EV", 1])^3) / sum(per["EV", ])^1.5
  expect_equal(u0$skewness, unname(kap), tolerance = 1e-10)
  tt <- dif / se; tt <- tt + kap * tt^2 / 3 + kap^2 * tt^3 / 27 + kap / 6
  x <- suppressMessages(spicy(d, "condition", r = 12, from = "tumour", to = "T"))$cellResults
  expect_equal(c(x$excess_difference, x$se, x$df, x$p_value),
               unname(c(dif, se, u0$df, 2 * pt(-abs(tt), u0$df))), tolerance = 1e-10)
  # Hartung-Knapp keeps its own variance
  hk <- suppressMessages(spicy(d, "condition", r = 12, from = "tumour", to = "T", variance = "hartung_knapp"))$cellResults
  uh <- spicyR:::stats_excess_test(rows, rows$unit, rows$group, m, TRUE, "hartung_knapp", FALSE)
  expect_equal(c(hk$se, hk$df, hk$p_value), c(uh$se, uh$df, uh$p), tolerance = 1e-12)
  # adjusted: the CR2 variance of the design, with no pooled dispersion
  xa <- suppressMessages(spicy(d, "condition", r = 12, from = "tumour", to = "T", covariates = "age"))$cellResults
  age <- d$age[match(ctx$image_labels[rows$img + 1L], d$imageID)]
  Z <- cbind(rows$group == 0, rows$group == 1, age - mean(age))
  b <- ref_design(rows, rows$unit, Z, c(-1, 1, 0), xa$tau2, n_groups = 0)
  e <- ref_design(rows, rows$unit, Z, c(0, 0, 1), xa$tau2, n_groups = 0)
  expect_equal(c(xa$excess_difference, xa$se, xa$df, xa$p_value), unname(b), tolerance = 1e-8)
  expect_equal(c(xa$age_effect, xa$age_p_value), unname(e[c("estimate", "p")]), tolerance = 1e-8)
  expect_equal(xa$unadjusted_p_value, x$p_value, tolerance = 1e-12)
})

test_that("every requested pair is in the table, with why it was not tested", {
  d <- sim_cells()
  d$cellType[which(d$patient == "A01")[1:6]] <- "solo"   # a type in one patient of one condition only
  n_types <- length(unique(d$cellType))
  for (rr in list(30, c(15, 30))) for (ef in c("fraction", "count")) for (adj in c(FALSE, TRUE)) {
    x <- suppressMessages(spicy(d, "condition", subject = "patient", r = rr, effect = ef,
                                adjustAbundance = adj))$cellResults
    expect_equal(nrow(x), n_types^2)
    solo <- x$from == "solo" | x$to == "solo"
    expect_true(all(x$not_tested[solo] == "one_patient_per_group"))
    expect_true(all(is.na(x$p_value[solo])) && all(is.na(x$p_adj[solo])))
    expect_true(all(is.na(x$not_tested[!solo]) == !is.na(x$p_value[!solo])))
    # BH counts only the tests done: the same p_adj as without the untested pairs
    expect_equal(x$p_adj[!solo], stats::p.adjust(x$p_value[!solo], "BH"), tolerance = 1e-12)
  }
})

test_that("allocation: images whose chosen room is below one cell are not used (room guard)", {
  ctx <- spicyR:::.cell_context(cells, "condition", "patient", "imageID", "cellType", c("x", "y"))
  for (r in c(5, 30)) {
    g <- spicyR:::.cell_graph(ctx, NULL, r = r, label_clustering = FALSE)
    for (i in seq_len(nrow(grid))) {
      rows <- spicyR:::.cell_rows(ctx, g, grid$from[i], grid$to[i])
      expect_true(all(rows$n >= 1))
    }
  }
})

test_that("selfVariance: sampling every cell is exact; the sample is reproducible and close; cross pairs untouched", {
  fit <- function(...) suppressMessages(spicy(cells, "condition", subject = "patient", r = 30, ...))$cellResults
  n_max <- max(table(cells$imageID))
  ex <- fit(selfVariance = "exact")
  self <- ex$from == ex$to
  expect_true(any(self))
  # a sample of every cell is the exact variance
  all_cells <- fit(selfVariance = "sampled", selfVarianceCells = n_max)
  expect_equal(all_cells$p_value, ex$p_value, tolerance = 1e-12)
  expect_equal(fit(selfVariance = "geometricSampled", selfVarianceCells = n_max)$p_value, ex$p_value, tolerance = 1e-10)
  for (m in c("sampled", "geometricSampled", "geometric")) {
    a <- fit(selfVariance = m, selfVarianceCells = 20)
    # cross pairs do not use the self-pair variance
    expect_identical(a$p_value[!self], ex$p_value[!self])
    expect_lt(max(abs(log(a$p_value[self] / ex$p_value[self])), na.rm = TRUE), 0.25)
  }
  # the sample is fixed by the image: the same results every time
  expect_identical(fit(selfVarianceCells = 20)$p_value, fit(selfVarianceCells = 20)$p_value)
  expect_error(fit(selfVarianceCells = 0), "selfVarianceCells")
  expect_error(fit(selfVariance = "approximate"))
})

test_that("selfVariance = \"sampled\" does not depend on the order of the rows", {
  fit <- function(z) suppressMessages(spicy(z, "condition", subject = "patient", r = 30, selfVarianceCells = 20))$cellResults
  set.seed(5)
  a <- fit(cells)
  b <- fit(cells[sample(nrow(cells)), ])
  expect_identical(b$p_value[order(b$from, b$to)], a$p_value[order(a$from, a$to)])
})

test_that("the cell method warns on spicyR 1's BPPARAM, nCores and window and still stops on other image arguments", {
  d <- sim_cells(seed = 3, n_pat = 4)
  ref <- spicy(d, condition = "condition", subject = "patient", r = 30, from = "tumour", to = "T")
  expect_warning(
    expect_warning(
      res <- spicy(d, condition = "condition", subject = "patient", r = 30, from = "tumour", to = "T",
                   BPPARAM = BiocParallel::SerialParam(), window = "square"),
      "use `cores`"),
    "uses no window")
  expect_equal(res$cellResults$p_value, ref$cellResults$p_value)
  expect_warning(spicy(d, condition = "condition", subject = "patient", r = 30, from = "tumour", to = "T",
                       nCores = 1), "use `cores`")
  expect_error(spicy(d, condition = "condition", subject = "patient", r = 30, from = "tumour", to = "T",
                     minLambda = 0.05), "They belong to method")
})

test_that("arguments of spicyR 1 say what to use now", {
  d <- data.frame(imageID = rep(1:6, each = 60), condition = rep(c("a", "b"), each = 180),
                  cellType = rep(c("A", "B"), 180), x = rep(1:10, 36), y = rep(1:6, each = 10, times = 6))
  expect_error(spicy(d, condition = "condition", Rs = c(3, 5)), "`Rs` is now `r`: use r = 3")
  expect_error(spicy(d, condition = "condition", r = 3, nonsense = 1), "unknown arguments: nonsense")
  expect_silent(spicy(d, condition = "condition", r = 3, sigma = NULL))
  expect_message(try(spicy(d, condition = "condition", r = 3, sigma = 5), silent = TRUE), "leave out `sigma`")
})
