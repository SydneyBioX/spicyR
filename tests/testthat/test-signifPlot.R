## signifPlot(): the order of the cell types and the limit on the bubble sizes

cells <- sim_cells(n_pat = 8)
res <- suppressMessages(spicy(cells, "condition", subject = "patient", r = 30))
types <- sort(unique(as.character(res$comparisons$from)))

# the pairs whose bubble has a black outline, read from where the outlines are drawn and the labels at those positions
outlined <- function(p) {
  isOutline <- vapply(p$layers, function(l) identical(l$aes_params$colour, "black") && identical(l$aes_params$fill, NA), NA)
  if (!any(isOutline)) return(character(0))
  d <- ggplot2::layer_data(p, which(isOutline)[1])
  mid <- function(v) mean(range(v))
  x <- tapply(d$x, d$group, mid); y <- tapply(d$y, d$group, mid)
  sort(paste(levels(p$data$cellTypeA)[round(y)], levels(p$data$cellTypeB)[round(x)]))
}

test_that("marksToPlot sets the order, and the bubbles stay with their labels", {
  tab <- topPairs(res, n = NULL)
  cutoff <- sort(tab$p_value)[4] * 1.0001   # four pairs outlined, whatever the data
  want <- sort(paste(tab$from, tab$to)[which(tab$p_value < cutoff)])
  p <- signifPlot(res, cutoff = cutoff)
  expect_identical(levels(p$data$cellTypeA), types)
  expect_identical(outlined(p), want)
  ord <- rev(types)[c(2, 1, seq_along(types)[-(1:2)])]
  q <- signifPlot(res, cutoff = cutoff, marksToPlot = ord)
  expect_identical(levels(q$data$cellTypeB), ord)
  expect_identical(levels(q$data$cellTypeA), rev(ord))   # the first at the top, as in the heatmap
  expect_identical(outlined(q), want)
  b <- ggplot2::ggplot_build(q)$layout$panel_params[[1]]
  expect_identical(b$x$get_limits(), ord)
  expect_identical(b$y$get_limits(), rev(ord))
  h <- signifPlot(res, type = "heatmap", marksToPlot = ord)
  expect_identical(levels(h$data$from), rev(ord))
  # some of the types only
  s <- signifPlot(res, marksToPlot = ord[1:2])
  expect_identical(levels(s$data$cellTypeB), ord[1:2])
  expect_equal(nrow(s$data), 4L)
})

test_that("minP limits the bubble sizes and nothing else", {
  few <- res; few$p.value[1, 2] <- 1e-30
  p <- signifPlot(few); q <- signifPlot(few, minP = 0.001)
  same <- setdiff(names(p$data), c("size", "radius"))
  expect_identical(p$data[same], q$data[same])
  expect_equal(q$data$size, pmin(p$data$size, 3))
  expect_equal(q$data$radius[1], 0.5)
  expect_true(all(q$data$radius >= p$data$radius, na.rm = TRUE))
  # the legend says that its largest size stands for smaller p-values too
  lab <- ggplot2::ggplot_build(q)$plot$scales$get_scales("size")$get_labels()
  expect_identical(lab[length(lab)], "3 or more")
  expect_null(p$scales$get_scales("size"))
  # with fdr = TRUE it is the adjusted p-value; a p-value of 0 can be drawn
  zero <- few; zero$p.value[1, 2] <- 0
  z <- signifPlot(zero, fdr = TRUE, minP = 0.01)
  expect_equal(max(z$data$size, na.rm = TRUE), 2)
  expect_equal(z$data$size, -log10(pmax(stats::p.adjust(zero$p.value[, 2], "BH"), 0.01)))
  # no p-value below it: as without it
  expect_identical(signifPlot(res, minP = 1e-300)$data, signifPlot(res)$data)
  for (bad in list(-1, 1, NA_real_, c(0.1, 0.2), "a", NULL)) expect_error(signifPlot(res, minP = bad), "minP")
})

test_that("the order and minP work with survival results", {
  set.seed(9)
  pats <- unique(cells$patient); cs <- cells
  tm <- stats::setNames(rexp(length(pats), 0.1), pats); ev <- stats::setNames(rep(c(1, 1, 0), length.out = length(pats)), pats)
  cs$surv <- survival::Surv(tm[cs$patient], ev[cs$patient])
  s <- suppressMessages(spicy(cs, condition = "surv", subject = "patient", r = 30))
  p <- signifPlot(s); q <- signifPlot(s, marksToPlot = rev(types), minP = 0.5)
  expect_true(any(p$data$p.value < 0.5, na.rm = TRUE))   # some are limited
  expect_identical(levels(p$data$to), types)
  expect_identical(levels(q$data$to), rev(types))
  expect_identical(levels(q$data$from), types)
  expect_equal(q$data$logP, pmin(p$data$logP, -log10(0.5)))
})
