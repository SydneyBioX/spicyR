## Each patient's CR2 contribution to every test ($unitInfluence) for adjusted tests, a continuous condition and more
## than two conditions: against the definitions, the tables, and testCorrelation(). (Survival: test-survival.R.)

icells <- sim_cells(seed = 11, n_pat = 7)
ipats <- unique(icells$patient); iimgs <- unique(icells$imageID)
set.seed(12)
iage <- stats::setNames(round(stats::rnorm(length(ipats), 60, 8)), ipats)
icells$age <- iage[icells$patient]
icells$depth <- stats::setNames(stats::rnorm(length(iimgs)), iimgs)[icells$imageID]   # differs between a patient's images
icells$dose <- icells$age / 10 + stats::setNames(stats::rnorm(length(ipats)), ipats)[icells$patient]
icells$grade <- stats::setNames(c("I", "II", "III")[seq_along(ipats) %% 3 + 1], ipats)[icells$patient]

run <- function(d = icells, condition = "condition", from = c("tumour", "T"), ...)
  suppressMessages(spicy(d, condition, subject = "patient", r = 30, from = from, ...))

## one row per row of the table, NA where not tested, else squares summing to se^2
chk <- function(res) {
  tab <- res$cellResults; P <- res$unitInfluence; ok <- !is.na(tab$p_value)
  expect_true(any(ok))
  expect_identical(rownames(P), rownames(tab))
  expect_true(all(is.na(P[!ok, ]))); expect_false(anyNA(P[ok, ]))
  expect_equal(sqrt(rowSums(P[ok, , drop = FALSE]^2)), tab$se[ok], tolerance = 1e-10, ignore_attr = TRUE)
  R <- testCorrelation(res)
  expect_identical(dimnames(R), list(rownames(tab), rownames(tab)))
  expect_equal(R[ok, ok], tcrossprod(P[ok, , drop = FALSE] / sqrt(rowSums(P[ok, , drop = FALSE]^2))), tolerance = 1e-12)
  expect_true(all(is.na(R[!ok, ])))
  expect_error(testCorrelation(res, "permutation"), "two conditions without adjustment")
}
M <- function(d = icells) {
  m <- outer(d$cellType, sort(unique(d$cellType)), "==") * 1; colnames(m) <- sort(unique(d$cellType))
  cbind(m, lymph = m[, "T"] + m[, "B"])
}

test_that("adjusted tests of two conditions give each patient's contribution", {
  for (ef in c("fraction", "count")) for (cv in list("age", "depth", c("age", "depth"))) for (ab in c(FALSE, TRUE))
    chk(run(effect = ef, covariates = cv, adjustAbundance = ab))
  chk(run(adjustAbundance = TRUE))
  chk(run(k = 8, covariates = "age"))
  # the compiled test of cell types and the test with cellWeights agree
  a <- run(covariates = "age", to = c("T", "macro")); b <- run(covariates = "age", to = c("T", "macro"), cellWeights = M())
  chk(b)
  k <- c("tumour__T", "tumour__macro", "T__macro")
  expect_equal(a$unitInfluence[k, ipats], b$unitInfluence[k, ipats], tolerance = 1e-8)
  # images with a missing covariate are left out: their patient contributes nothing
  d <- icells; d$age[d$patient == "A03"] <- NA
  m <- run(d, covariates = "age"); chk(m)
  expect_true(all(m$unitInfluence[!is.na(m$cellResults$p_value), "A03"] == 0))
})

test_that("a continuous condition and more than two conditions give each patient's contribution", {
  chk(run(condition = "dose")); chk(run(condition = "dose", covariates = "depth", adjustAbundance = TRUE))
  chk(run(condition = "dose", cellWeights = M()))
  a <- run(condition = "grade"); chk(a); chk(run(condition = "grade", covariates = "age", cellWeights = M()))
  # unadjusted: a level's test has no contribution from the patients of the other levels
  ok <- !is.na(a$cellResults$p_value) & a$cellResults$level == "II"
  third <- unique(icells$patient[icells$grade == "III"])
  expect_lt(max(abs(a$unitInfluence[ok, third])), 1e-10 * max(abs(a$unitInfluence[ok, ])))
  # the contributions are linear in the comparison: III - II from the fit with reference II
  b <- run(condition = "grade", ref = "II")
  pairs <- a$comparisons$labels[!is.na(a$cellResults$p_value[a$cellResults$level == "II"])]
  expect_equal(b$unitInfluence[paste0(pairs, "__III"), ipats],
               a$unitInfluence[paste0(pairs, "__III"), ipats] - a$unitInfluence[paste0(pairs, "__II"), ipats],
               tolerance = 1e-6, ignore_attr = TRUE)
})

## The definitions (ref_cr2) on the image rows of one pair: h the rows with the image random effect, Z the design
zeta_of <- function(rows, Z, cvec, tau2) {
  unit <- rows$unit
  idx <- split(seq_len(nrow(rows)), factor(unit, levels = unique(unit)))
  V <- lapply(idx, function(u) diag(rows$v[u], length(u)) + tau2 * tcrossprod(rows$n[u])); W <- lapply(V, solve)
  D <- lapply(idx, function(u) rows$n[u] * Z[u, , drop = FALSE]); Y <- lapply(idx, function(u) rows$O[u] - rows$E[u])
  B <- solve(Reduce(`+`, Map(function(D, W) t(D) %*% W %*% D, D, W)))
  theta <- drop(B %*% Reduce(`+`, Map(function(D, W, y) t(D) %*% W %*% y, D, W, Y)))
  ref_cr2(list(idx = idx, V = V, W = W, D = D, B = B, e = Map(function(D, y) drop(y - D %*% theta), D, Y)), cvec)$zeta
}

test_that("the contributions are the CR2 terms of the design tested, from the definitions", {
  ctx <- spicyR:::.cell_context(icells, "condition", "patient", "imageID", "cellType", c("x", "y"))
  g <- spicyR:::.cell_graph(ctx, list(c("tumour", "T")), r = 30, label_clustering = FALSE); g$image_heterogeneity <- TRUE
  rows <- spicyR:::.cell_rows(ctx, g, "tumour", "T")
  x <- function(nm) { v <- icells[[nm]][match(ctx$image_labels[rows$img + 1L], icells$imageID)] }
  units <- ctx$unit_labels[unique(rows$unit) + 1L]
  cen <- function(z) z - mean(z)
  grp <- cbind(rows$group == 0, rows$group == 1) * 1
  # a covariate of the patient: the between-patient variance under the design
  a <- run(covariates = "age", from = "tumour", to = "T")
  expect_equal(unname(a$unitInfluence["tumour__T", units]),
               zeta_of(rows, cbind(grp, cen(x("age"))), c(-1, 1, 0), a$cellResults$tau2), tolerance = 1e-7)
  # a covariate of the image: the design with its patient mean
  b <- run(covariates = "depth", from = "tumour", to = "T")
  raw <- rows; raw$v <- rows$s2
  ad <- ref_adjusted_design(raw, rows$unit, cbind(grp, cen(x("depth"))), 2)
  expect_equal(unname(b$unitInfluence["tumour__T", units]), zeta_of(ad$rows, ad$Z, c(-1, 1, 0, 0), ad$tau2),
               tolerance = 1e-5)
  # the slope of a continuous condition
  s <- run(condition = "dose", from = "tumour", to = "T")
  ctx2 <- spicyR:::.cell_context(icells, "dose", "patient", "imageID", "cellType", c("x", "y")) |> suppressMessages()
  rows2 <- spicyR:::.cell_rows(ctx2, g, "tumour", "T")
  expect_equal(unname(s$unitInfluence["tumour__T", units]),
               zeta_of(rows2, cbind(1, cen(x("dose"))), c(0, 1), s$cellResults$tau2), tolerance = 1e-7)
})

test_that("fits of two conditions without adjustment, and several radii, have no unitInfluence", {
  expect_null(run()$unitInfluence)
  expect_null(run(cellWeights = M())$unitInfluence)
  two <- suppressMessages(spicy(icells, "condition", subject = "patient", r = c(20, 30), from = "tumour",
                                covariates = "age"))
  expect_null(two$unitInfluence)
  expect_error(testCorrelation(two), "one radius")
})

test_that("testCorrelation() refuses a variance other than CR2 and an earlier fit", {
  hk <- run(covariates = "age", variance = "hartung_knapp")
  expect_error(testCorrelation(hk), "cr2")
  for (old in list(run(covariates = "age"), run(condition = "dose"), run(condition = "grade"))) {
    old$unitInfluence <- NULL
    expect_error(testCorrelation(old), "refit")
  }
})

test_that("a design that cannot be fitted keeps the unadjusted test and its contributions", {
  d <- icells; d$batch <- ifelse(d$condition == "A", "b1", "b2")
  res <- run(d, covariates = "batch"); chk(res)
  expect_true(all(grepl("^none", res$cellResults$adjusted_for)))
  expect_equal(res$cellResults$se, run(d)$cellResults$se)
})

test_that("Kontextual gives them too", {
  pdf <- data.frame(from = c("T", "B"), to = "tumour"); pdf$parent <- list(c("tumour", "B"), c("tumour", "T"))
  chk(kontextualEngine(icells, pdf, condition = "condition", subject = "patient", r = 30, covariates = "age"))
})

test_that("a subject with samples of two conditions is refused, with what to do", {
  d <- icells; d$visit <- ifelse(grepl("_1$", d$imageID), "pre", "post")
  expect_error(run(d, "visit"), "single 'visit' level.*not independent")
  d$visitDay <- as.numeric(d$visit == "post") * 7 + d$age
  expect_error(run(d, "visitDay"), "single value of 'visitDay'.*not independent")
})

test_that("a covariate, condition or subject with the name of a coordinate, image or cell type column is refused", {
  d <- icells; d$px <- d$x; d$py <- d$y; d$x <- d$age; d$img <- d$imageID; d$imageID <- d$age
  go <- function(...) suppressMessages(spicy(d, subject = "patient", r = 30, from = "tumour", to = "T", imageID = "img",
                                             spatialCoords = c("px", "py"), ...))
  expect_error(go(condition = "condition", covariates = "x"), "column name `x`.*rename")
  expect_error(go(condition = "x"), "column name `x`.*rename")
  expect_error(go(condition = "condition", covariates = "imageID"), "column name `imageID`.*rename")
  pdf <- data.frame(from = "T", to = "tumour"); pdf$parent <- list(c("tumour", "B"))
  expect_error(kontextualEngine(d, pdf, condition = "condition", subject = "patient", r = 30, covariates = "x",
                                imageID = "img", spatialCoords = c("px", "py")), "column name `x`.*rename")
  # the default image column can be the subject
  expect_s4_class(suppressMessages(spicy(icells, "condition", subject = "imageID", r = 30, from = "tumour", to = "T")),
                  "SpicyResults")
})
