## .format_data() writes the coordinates, image and cell type to x, y, imageID and cellType, over columns of that name

reserved_cells <- function() {
  set.seed(1)
  d <- do.call(rbind, lapply(1:12, function(i) data.frame(
    img = paste0("i", i), patient = paste0("p", i), condition = if (i <= 6) "A" else "B", age = 40 + (i * 7) %% 12,
    cellType = sample(c("T", "tumour", "B"), 150, TRUE), px = runif(150, 0, 300), py = runif(150, 0, 300))))
  d$x <- d$age; d$y <- d$condition; d$imageID <- d$patient
  d
}

test_that("a condition, subject or covariate named as a coordinate, image or cell type column is refused", {
  d <- reserved_cells()
  go <- function(...) suppressMessages(spicy(d, r = 30, from = "tumour", to = "T", imageID = "img",
                                             spatialCoords = c("px", "py"), ...))
  for (m in c("cell", "image")) {
    expect_error(go(condition = "condition", covariates = "x", method = m), "column name `x`.*rename")
    expect_error(go(condition = "y", method = m), "column name `y`.*rename")
    expect_error(go(condition = "condition", subject = "imageID", method = m), "column name `imageID`.*rename")
  }
  pdf <- data.frame(from = "T", to = "tumour"); pdf$parent <- list(c("tumour", "B"))
  expect_error(kontextualEngine(d, pdf, condition = "condition", r = 30, covariates = "x", imageID = "img",
                                spatialCoords = c("px", "py")), "column name `x`.*rename")
})

test_that("other names are accepted, with columns x and y in the data", {
  d <- reserved_cells()
  go <- function(...) suppressMessages(spicy(d, "condition", r = 30, from = "tumour", to = "T",
                                             spatialCoords = c("px", "py"), covariates = "age", ...))
  expect_s4_class(go(imageID = "img", subject = "patient"), "SpicyResults")
  # the default image column can be the subject
  expect_s4_class(go(imageID = "imageID", subject = "imageID"), "SpicyResults")
})

test_that("an unused level of a factor covariate changes nothing, and a constant covariate is refused", {
  d <- reserved_cells(); p <- unique(d$patient); d$batch <- factor(c("b1", "b2")[1 + match(d$patient, p) %% 2])
  run <- function(d) suppressMessages(spicy(d, "condition", subject = "patient", covariates = "batch", r = 30,
                                            imageID = "img", spatialCoords = c("px", "py")))
  a <- run(d); d$batch <- factor(d$batch, levels = c("b1", "unused", "b2")); b <- run(d)
  expect_true(any(a$cellResults$adjusted_for == "covariates")); expect_equal(b$cellResults, a$cellResults)
  pdf <- data.frame(from = "T", to = "tumour"); pdf$parent <- list(c("tumour", "B"))
  kon <- function(d) kontextualEngine(d, pdf, condition = "condition", subject = "patient", r = 30, covariates = "batch",
                                      imageID = "img", spatialCoords = c("px", "py"))
  expect_equal(kon(d), kon(droplevels(d)))
  d$batch <- "b1"; expect_error(run(d), "single value.*batch"); expect_error(kon(d), "single value.*batch")
})
