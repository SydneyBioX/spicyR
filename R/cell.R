## spicyR v2: the R side of the cell-level analysis. Everything numeric happens in the C++ core
## (src/core); these functions only prepare inputs, call it and assemble tables. The Python twin
## (spicyr) mirrors them line for line. Written with AI assistance (Claude, Anthropic), directed by the
## authors; see NEWS.

## Levels present in a condition column: in level order for a factor, else sorted in C-locale order (as the
## Python twin; R's default sort depends on the locale).
.cell_levels <- function(col) {
  if (is.factor(col)) { present <- unique(as.character(col[!is.na(col)])); return(levels(col)[levels(col) %in% present]) }
  sort(unique(as.character(col[!is.na(col)])), method = "radix")
}

## Every ordered (from, to) pair, from-major (both directions are fitted: the excess is directional).
enumerate_pairs <- function(from, to, all_types, family, parent = NULL) {
  if (is.character(from) && length(from) == 1L && is.character(to) && length(to) == 1L)
    return(list(c(from, to)))
  # Kontextual is directional too, and needs `to` in the context
  if (!is.null(parent)) {
    from_types <- if (is.null(from)) all_types else unique(from)
    to_types <- if (is.null(to)) parent else unique(to)
    return(unlist(lapply(from_types, function(f) lapply(to_types, function(t) c(f, t))),
                  recursive = FALSE))
  }
  # the kNN effect is directional (A->B != B->A), so fit every ordered pair
  if (family == "binomial") {
    from_types <- if (is.null(from)) all_types else unique(from)
    to_types <- if (is.null(to)) all_types else unique(to)
    return(unlist(lapply(from_types, function(f) lapply(to_types, function(t) c(f, t))),
                  recursive = FALSE))
  }
  types <- if (!is.null(from) || !is.null(to)) unique(c(from, to)) else all_types
  cross <- if (length(types) >= 2L)
    utils::combn(types, 2L, simplify = FALSE) else list()
  c(cross, lapply(types, function(t) c(t, t)))
}

## Units: patients if `subject` maps several images to one patient, else images. sv: the subject of each image (NULL
## for none); n_sub: the number of subjects over all the cells (as the images' values when constant within images).
.cell_units <- function(ctx, sv, n_sub = length(unique(as.character(sv)))) {
  if (is.null(sv) || n_sub == ctx$n_images) {
    ctx$unit_labels <- ctx$image_labels; ctx$image_unit <- seq_len(ctx$n_images) - 1L
  } else {
    sub <- as.character(sv)
    ctx$unit_labels <- unique(sub); ctx$image_unit <- match(sub, ctx$unit_labels) - 1L
  }
  ctx
}

## The condition of each image (cv), its levels present (lev; `ref` first) and the image groups. check(): the caller's
## check that the condition is constant within images, after the levels are checked. A numeric condition with more
## than two values is continuous: ctx$x holds its value per image, and every image with a value is in group 0.
.cell_condition <- function(ctx, cv, condition, ref = NULL, lev = .cell_levels(cv), check = function() NULL) {
  if (is.numeric(cv) && length(lev) > 2L) {
    if (!is.null(ref)) stop("`ref` is for a condition with groups; '", condition, "' is continuous (a number with more ",
                            "than two values). Make it a factor to compare its values as groups.", call. = FALSE)
    check()
    message("'", condition, "' is a number with ", length(lev), " values: testing the slope per unit of it ",
            "(make it a factor to compare its values as groups).")
    ctx$continuous <- TRUE
    ctx$x <- as.numeric(cv)
    ctx$image_group <- ifelse(is.na(cv), NA_integer_, 0L)
    return(.cell_check_groups(ctx, condition))
  }
  if (length(lev) < 2L)
    stop("`condition` needs at least two levels; found ", length(lev), ".", call. = FALSE)
  if (!is.null(ref)) {
    if (!as.character(ref) %in% lev) stop("`ref` is not a level of `condition`.", call. = FALSE)
    lev <- c(as.character(ref), setdiff(lev, as.character(ref)))
  }
  check()
  ctx$levels <- lev
  ctx$image_group <- match(as.character(cv), lev) - 1L
  .cell_check_groups(ctx, condition)
}

.cell_check_groups <- function(ctx, condition) {
  if (isTRUE(ctx$continuous) && any(tapply(ctx$x, ctx$image_unit, function(z) length(unique(z))) > 1L))
    stop("each subject must have a single value of '", condition, "'. ", .cell_repeated_samples(), call. = FALSE)
  if (!isTRUE(ctx$continuous) && !is.null(ctx$image_group) && any(tapply(ctx$image_group, ctx$image_unit, function(z) length(unique(z))) > 1L))
    stop("each subject must belong to a single '", condition, "' level. ", .cell_repeated_samples(), call. = FALSE)
  ctx
}

## What to do about a subject whose samples have different conditions (paired or longitudinal samples).
.cell_repeated_samples <- function()
  paste0("spicy() compares subjects and has no test within a subject: keep the images of one condition for each subject ",
         "(for example one time point). Do not give the samples as subjects instead: samples of one subject are not ",
         "independent.")

## The per-image table (`imageInfo`): one row per image of the analysis, in its order. Image IDs are the `imageID`
## column, or else the row names. Every image needs a row, and every row an image.
.image_info_table <- function(info, image_labels, imageID) {
  if (!is.data.frame(info))
    stop("`imageInfo` must be a data.frame with one row per image (or the name of a table of the store).", call. = FALSE)
  ids <- if (imageID %in% names(info)) as.character(info[[imageID]]) else rownames(info)
  if (anyDuplicated(ids)) stop("`imageInfo` has more than one row for an image.", call. = FALSE)
  unknown <- setdiff(ids, image_labels)
  if (length(unknown)) stop("images in `imageInfo` not found among the cells: ", paste(utils::head(unknown, 5), collapse = ", "),
                            call. = FALSE)
  m <- match(image_labels, ids)
  if (anyNA(m)) stop("images missing from `imageInfo`: ", paste(utils::head(image_labels[is.na(m)], 5), collapse = ", "),
                     call. = FALSE)
  info[m, , drop = FALSE]
}

## Image-level columns from the per-image table `info` (rows in the analysis' order): `cols` are added to ctx$pheno,
## and the condition (a survival outcome: its time and event) and the subject set when they come from it.
.cell_image_info <- function(ctx, info, cols, condition = NULL, subject = NULL, ref = NULL, survival = FALSE) {
  for (nm in cols) ctx$pheno[[nm]] <- info[[nm]]
  if (!is.null(subject) && subject %in% cols) ctx <- .cell_check_groups(.cell_units(ctx, ctx$pheno[[subject]]), condition)
  if (!is.null(condition) && condition %in% cols) {
    if (survival) {
      sv <- ctx$pheno[[condition]]; ctx$pheno[[condition]] <- NULL
      ctx$pheno$.time <- sv[, 1]; ctx$pheno$.event <- sv[, 2]
    } else ctx <- .cell_condition(ctx, ctx$pheno[[condition]], condition, ref)
  }
  ctx
}

## ---- inputs -----------------------------------------------------------------------------------

## Image-level layout shared by every analysis of a data set: integer codes for images (C-locale order of their IDs),
## types and units (patients), the per-image condition, and the cells per image and type. The cells stay in `cells`, in
## input order, with no sorted copy: one pass in the core gives the cells and the first row of every (image, type), and
## the neighbour sums are taken image by image from the columns themselves (.cell_stream()). The whole-data C++ dataset
## (ctx$data, used by Kontextual and the label-clustering factor) is built only with `dataset = TRUE`. Cell types are
## in order of first appearance; by_image = TRUE: with the cells sorted stably by the levels of the image factor, as
## .format_data() sorts them (spicy() passes its cells unsorted), else in row order.
.cell_context <- function(cells, condition, subject, image_id, cell_type, spatial_coords, ref = NULL,
                          survival = FALSE, by_image = FALSE, dataset = FALSE) {
  x_col <- spatial_coords[1]; y_col <- spatial_coords[2]
  needed <- c(condition, image_id, cell_type, x_col, y_col, subject)
  missing_cols <- setdiff(needed, names(cells))
  if (length(missing_cols)) stop("columns not found in `cells`: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  # images and types as factors (their integer codes are all the core reads); a character column is converted once
  as_factor <- function(v) if (is.factor(v)) v else factor(as.character(v))
  fi <- as_factor(cells[[image_id]]); ft <- as_factor(cells[[cell_type]])
  li <- levels(fi); lt <- levels(ft)
  lay <- cell_block_scan(fi, 1L, length(li), ft, 1L, length(lt))   # (image level, type level + NA): cells and first row
  image_labels <- sort(li[rowSums(lay$counts) > 0], method = "radix")   # C-locale order, as the Python twin
  n_images <- length(image_labels)
  image_map <- match(li, image_labels) - 1L; image_map[is.na(image_map)] <- -1L   # image of each image level
  first_level <- apply(lay$first, 1, function(z) if (all(is.na(z))) NA_integer_ else min(z, na.rm = TRUE))
  first <- first_level[match(image_labels, li)]                              # first row of each image in `cells`

  # units: patients if `subject` maps several images to one patient, else images. A subject constant within images
  # takes the same values in the images' first rows as in all the cells.
  ctx <- list(pheno = cells[first, , drop = FALSE], image_labels = image_labels, n_images = n_images, first = first)
  ctx <- .cell_units(ctx, if (!is.null(subject)) cells[[subject]][first],
                     if (!is.null(subject)) { sv <- cells[[subject]]
                       length(unique(as.character(if (cell_constant_within(sv, fi, first_level)) sv[first] else sv))) })
  if (!is.null(condition) && !survival) {
    cv <- cells[[condition]]
    # constant within images (as the same values): the levels present are those of the images' first rows
    constant <- cell_constant_within(cv, fi, first_level)
    ctx <- .cell_condition(ctx, cv[first], condition, ref, lev = .cell_levels(if (constant) cv[first] else cv),
                           check = function() if (!constant && any(tapply(as.character(cv), image_map[as.integer(fi)],
                             function(z) length(unique(z))) > 1L))
                             stop("'", condition, "' must be constant within each image.", call. = FALSE))
  }
  # types present (the last column of the layout is a missing type), by first appearance
  tcol <- which(colSums(lay$counts) > 0)
  key <- if (by_image) apply(lay$first[, tcol, drop = FALSE], 2, function(z) { i <- which(!is.na(z))[1]; c(i, z[i]) })
         else rbind(apply(lay$first[, tcol, drop = FALSE], 2, min, na.rm = TRUE))
  tcol <- tcol[do.call(order, as.data.frame(t(key)))]
  ctx$type_labels <- c(lt, NA_character_)[tcol]
  type_map <- rep(-1L, length(lt) + 1L); type_map[tcol] <- seq_along(tcol) - 1L   # type of each type level (+ NA)
  # cells per image and type, as table(image code, type code) over the cells gave them
  tb <- table(factor(integer(0), levels = seq_len(n_images) - 1L), factor(integer(0), levels = seq_along(tcol) - 1L))
  tb[] <- lay$counts[match(image_labels, li), tcol, drop = FALSE]
  ctx$counts <- unclass(tb)
  ctx$cells <- list(x = cells[[x_col]], y = cells[[y_col]], image = fi, image_map = image_map, type = ft,
                    type_map = type_map)   # the columns themselves, not copies
  if (dataset) {
    ord <- order(image_map[as.integer(fi)], method = "radix")   # cells sorted (stably) by image
    ctx$ord <- ord   # the dataset's rows, as rows of `cells`
    tc <- as.integer(ft)[ord]; tc[is.na(tc)] <- length(lt) + 1L
    ctx$data <- dataset_create(as.numeric(cells[[x_col]][ord]), as.numeric(cells[[y_col]][ord]), type_map[tc],
                               as.integer(c(0L, cumsum(rowSums(ctx$counts)))), length(ctx$type_labels))
  }
  # cells per image and type as table(imageID, cellType) over the cells would give (factor levels, all levels), from
  # the counts already made, so the full columns need not be tabulated again
  lv <- function(x, f) if (is.factor(x)) levels(x) else sort(levels(f))   # levels(f): the unique values
  li <- lv(cells[[image_id]], fi); lt <- lv(cells[[cell_type]], ft)
  nc <- ctx$counts[match(li, image_labels), match(lt, ctx$type_labels), drop = FALSE]; nc[is.na(nc)] <- 0L
  ctx$n_cells <- structure(array(as.integer(nc), dim = dim(nc), dimnames = stats::setNames(list(li, lt), c("", ""))), class = "table")
  ctx
}

## The neighbour totals of every radius (or k), image by image from the cells' own columns (cell_stream_totals): one
## element per radius, list(any, self_expected, self_var) or list(totals, sq, self_var), as the whole-data dataset
## gives them (self_var: the exact self-pair variances, types x images).
## How the allocation self-pair variance's shared-neighbour term is computed (spicy()'s selfVariance and
## selfVarianceCells, kept in ctx$self_var): the core's method code and number of sampled cells. Radius graph only;
## kNN and the count effect are always exact.
.self_var_opts <- function(ctx) {
  s <- if (is.null(ctx$self_var)) list(method = "sampled", cells = 50L) else ctx$self_var
  list(method = match(s$method, c("exact", "geometric", "sampled", "geometricSampled")) - 1L, cells = as.integer(s$cells))
}

.cell_stream <- function(ctx, radii = NULL, k = NULL, allocation = TRUE, n_threads = 1L) {
  if (!is.null(ctx$store)) return(.store_stream(ctx, radii = radii, k = k, allocation = allocation, n_threads = n_threads))
  z <- ctx$cells
  cell_stream_totals(z$x, z$y, z$image, z$image_map, ctx$n_images, z$type, z$type_map, length(ctx$type_labels),
                     as.numeric(if (is.null(radii)) numeric(0) else radii), if (is.null(k)) 0L else as.integer(k),
                     allocation, as.integer(n_threads), .self_var_opts(ctx)$method, .self_var_opts(ctx)$cells)
}

## Neighbour sums and the label-clustering factor at one radius (or k). effect "fraction": for every cell, whether
## it has any cell of each type among its neighbours; "count": how many. Without the label-clustering factor (as
## spicy()) the sums are taken image by image (.cell_stream()); the factor needs the whole-data dataset (ctx$data, from
## .cell_context(dataset = TRUE)).
.cell_graph <- function(ctx, pairs, r = NULL, k = NULL, label_clustering = TRUE, window = "convex", n_threads = 1L,
                        effect = "fraction") {
  knn <- !is.null(k)
  if (identical(effect, "allocation")) effect <- "fraction"   # the earlier name, as spicy() accepts it
  allocation <- effect == "fraction"
  if (!label_clustering) {
    x <- .cell_stream(ctx, radii = r, k = k, allocation = allocation, n_threads = n_threads)[[1]]
    g <- if (allocation) list(knn = knn, effect = effect, any = x$any, self_expected = x$self_expected)
         else list(knn = knn, effect = effect, totals = x$totals, sq = x$sq)
    g$self_var <- x$self_var
    g$psi <- matrix(numeric(0), 0, 0)
    return(g)
  }
  if (is.null(ctx$data)) stop("the label-clustering factor needs .cell_context(dataset = TRUE).", call. = FALSE)
  n_types <- length(ctx$type_labels)
  if (knn) {
    dataset_build_knn(ctx$data, as.integer(k), as.integer(n_threads))
    scale <- stats::median(sqrt(k / (pi * rowSums(ctx$counts) / dataset_image_areas(ctx$data, window))))
    dataset_build_radius_index(ctx$data, scale)
    h <- 2 * scale
  } else {
    dataset_build_radius_index(ctx$data, r)
    h <- 2 * r
  }
  g <- if (allocation) list(knn = knn, effect = effect, any = dataset_pair_neighbour_any_totals(ctx$data, knn, n_types),
                            self_expected = dataset_self_any_expected(ctx$data, knn, n_types))
       else list(knn = knn, effect = effect, totals = dataset_pair_neighbour_totals(ctx$data, knn, n_types),
                 sq = dataset_pair_neighbour_out_sq_totals(ctx$data, knn, n_types))
  g$self_var <- dataset_self_variances(ctx$data, knn, allocation, n_types, .self_var_opts(ctx)$method, .self_var_opts(ctx)$cells)
  # psi of a `to` type is the median over every counted type (not only the requested pairs), so a pair's result does
  # not depend on which other pairs were asked for
  tos <- unique(vapply(pairs, `[`, "", 2L))
  all_pairs <- expand.grid(from = ctx$type_labels, to = tos, stringsAsFactors = FALSE)
  codes <- rbind(match(all_pairs$from, ctx$type_labels), match(all_pairs$to, ctx$type_labels)) - 1L
  g$psi <- stats_label_clustering(ctx$data, codes[1, ], codes[2, ], ctx$counts, knn, h, allocation)
  g
}

## Several radii from one neighbour search (radius graph, no label-clustering inflation), image by image: one graph
## per radius, each identical to .cell_graph(ctx, pairs, r = radii[i], label_clustering = FALSE, effect = effect).
.cell_graphs_radii <- function(ctx, radii, effect = "fraction") {
  if (identical(effect, "allocation")) effect <- "fraction"   # the earlier name, as spicy() accepts it
  allocation <- effect == "fraction"
  m <- .cell_stream(ctx, radii = radii, allocation = allocation)
  lapply(m, function(x) {
    g <- if (allocation) list(knn = FALSE, effect = effect, any = x$any, self_expected = x$self_expected)
         else list(knn = FALSE, effect = effect, totals = x$totals, sq = x$sq)
    g$self_var <- x$self_var
    g$psi <- matrix(numeric(0), 0, 0)
    g
  })
}

## One pair's image rows, with the unit and group of each row.
.cell_rows <- function(ctx, g, f, t) {
  fc <- match(f, ctx$type_labels) - 1L; tc <- match(t, ctx$type_labels) - 1L
  # images with a missing condition give no row: they play no part in the side, tau2_image or the test
  rows <- if (g$effect %in% c("fraction", "allocation")) stats_allocation_image_rows(g$any, g$self_expected, ctx$counts, fc, tc, g$psi, g$self_var,
                                                                    ctx$image_group)
          else stats_excess_image_rows(g$totals, g$sq, ctx$counts, fc, tc, g$knn, g$psi, g$self_var, ctx$image_group)
  rows$unit <- ctx$image_unit[rows$img + 1L]
  if (!is.null(ctx$image_group)) rows$group <- ctx$image_group[rows$img + 1L]
  # allocation: the pair's side, chosen in the core from the images (attraction scales by 1 - q, avoidance by q)
  side <- if (g$effect %in% c("fraction", "allocation")) { if (sum(rows$O - rows$E) < 0) "avoid" else "attract" }
  if (isTRUE(g$image_heterogeneity)) rows <- .cell_image_effect(ctx, rows)
  attr(rows, "side") <- side
  rows
}

## The image random effect of a pair's rows (spicy()'s .cell_rows() and cellWeights, and kontextualEngine()'s
## .kontextual_rows()): each row becomes its effect (O - E) / n with variance v / n^2 + tau2_image (Paule-Mandel within
## patients), keeping the unit, the condition and the attributes "tau2_image" and the rows' sampling variance s2 (for
## an adjusted design's B2). With more than two conditions the raw rows go along (attr "raw") for the follow-up
## comparisons, which estimate their own between-image variance.
.cell_image_effect <- function(ctx, rows) {
  if (!nrow(rows)) return(rows)
  h <- stats_image_heterogeneity_rows(rows, rows$unit)
  h$unit <- rows$unit; h$group <- rows$group
  if (length(ctx$levels) > 2L && !isTRUE(ctx$continuous)) attr(h, "raw") <- rows
  h
}

## spicy() with soft cell type membership (cellWeights): for each `from` label, one neighbour pass gives the
## weighted random-labelling sums of every `to` label (Dataset::weighted_excess_sums); each pair's image rows then go
## through the side, the image random effect and the test as .cell_pair_test() takes them for cell types. With 0/1
## weights the results are those of the cell types. The null shuffles the `to` weights over the candidates (the cells
## whose `from` weight is below 1). A label with itself, and a pair where some `to` cells have `from` weight 1 (a group
## and one of its subtypes), are instead tested under random labelling of all the image's cells, each cell keeping its
## pair of weights: allocation with 0/1 weights by Dataset::overlap_moments (a self-pair of a cell type then gives the
## cell-type self-pair), every other case by Dataset::overlap_soft_rows.
.cell_weighted <- function(ctx, memb, pairs, r, effect, variance, adjust, Z_extra, survival = FALSE, sv = NULL) {
  if (identical(effect, "allocation")) effect <- "fraction"   # the earlier name, as spicy() accepts it
  allocation <- effect == "fraction"
  dataset_build_radius_index(ctx$data, r)
  csr <- .membership_rows(memb, ctx$ord)
  K <- length(memb$labels)
  ov <- .membership_overlap(memb, pairs)
  key <- function(p) paste(match(p[1], memb$labels), match(p[2], memb$labels))
  pairs <- Filter(function(p) p[1] != p[2] || ov$relabel[[key(p)]], pairs)
  if (!length(pairs)) stop("with `cellWeights`, `from` and `to` must give at least one pair that can be tested.",
                           call. = FALSE)
  from <- vapply(pairs, `[`, "", 1L); to <- vapply(pairs, `[`, "", 2L)
  relabel <- vapply(pairs, function(p) ov$relabel[[key(p)]], TRUE)
  # 0/1 weights with the allocation effect: the moments from the counts alone
  counts <- relabel & allocation & ov$binary[match(from, memb$labels)] & ov$binary[match(to, memb$labels)]
  mom <- if (any(counts)) .overlap_moments(ctx, memb, ov, from[counts], to[counts])
  fits <- vector("list", length(pairs))
  wctx <- .weighted_context(ctx, memb)
  weights_of <- function(j) { w <- numeric(memb$nCells); sel <- memb$j == j; w[memb$i[sel]] <- memb$x[sel]; w[ctx$ord] }
  for (f in unique(from)) {
    jf <- match(f, memb$labels)
    a <- weights_of(jf)
    sums <- dataset_weighted_excess_sums(ctx$data, a, csr$ptr, csr$lab, csr$w, K, allocation)
    all_sums <- if (any(counts & from == f)) dataset_weighted_score_sums(ctx$data, a, csr$ptr, csr$lab, csr$w, K, allocation)
    # the other relabelled pairs of this `from` label in one pass over each image's graph
    soft <- which(from == f & relabel & !counts)
    S <- if (length(soft)) dataset_overlap_soft_rows(ctx$data, a, vapply(match(to[soft], memb$labels), weights_of,
                                                                           numeric(memb$nCells)), allocation,
                                                     exact = identical(ctx$self_var$method, "exact"))
    for (k in which(from == f)) {
      t <- to[k]
      rows <- if (counts[k]) {
        q <- sum(counts[seq_len(k)])
        .overlap_rows(all_sums[match(t, memb$labels), ], mom$E[q, ], mom$V[q, ], mom$nT[q, ], ctx$image_group, TRUE)
      } else if (relabel[k]) {
        s <- S[, seq(match(k, soft), by = length(soft), length.out = ctx$n_images), drop = FALSE]
        .overlap_rows(s[1, ], s[2, ], s[3, ], s[4, ], ctx$image_group, allocation)
      } else stats_weighted_image_rows(sums, K, match(t, memb$labels) - 1L, allocation, ctx$image_group)
      rows$unit <- ctx$image_unit[rows$img + 1L]
      if (!is.null(ctx$image_group)) rows$group <- ctx$image_group[rows$img + 1L]
      side <- if (allocation) { if (sum(rows$O - rows$E) < 0) "avoid" else "attract" }
      rows <- .cell_image_effect(ctx, rows)
      attr(rows, "side") <- side
      fits[[k]] <- if (survival) .cell_survival_test(wctx, rows, f, t, sv, adjust, Z_extra)
                   else .cell_rows_test(wctx, rows, f, t, TRUE, variance, adjust, Z_extra)
    }
  }
  tab <- if (survival) .cell_survival_table(fits, adjust, !is.null(Z_extra))
         else .cell_table(fits, ctx, adjust || !is.null(Z_extra))
  list(table = tab, fits = fits)
}

## Labels with 0/1 weights only (binary), the cells of each label, and for each requested pair whether it is tested
## under random labelling of all the cells (relabel): a label with cells paired with itself, or a pair where some `to`
## cells have `from` weight 1 (they are not candidates of the shuffle of the `to` weights).
.membership_overlap <- function(memb, pairs) {
  K <- length(memb$labels)
  binary <- rep(TRUE, K); binary[unique(memb$j[memb$x != 1])] <- FALSE
  cells_of <- split(memb$i, factor(memb$j, levels = seq_len(K)))
  full_of <- split(memb$i[memb$x == 1], factor(memb$j[memb$x == 1], levels = seq_len(K)))
  jf <- match(vapply(pairs, `[`, "", 1L), memb$labels); jt <- match(vapply(pairs, `[`, "", 2L), memb$labels)
  relabel <- list()
  for (a in unique(jf)) {
    mark <- logical(memb$nCells); mark[full_of[[a]]] <- TRUE
    for (b in unique(jt[jf == a]))
      relabel[[paste(a, b)]] <- if (a == b) length(cells_of[[a]]) > 0 else any(mark[cells_of[[b]]])
  }
  list(binary = binary, cells_of = cells_of, relabel = relabel)
}

## Random-labelling moments (Dataset::overlap_moments) of the labels that share cells, pairs x images; self-pairs with
## spicy()'s selfVariance.
.overlap_moments <- function(ctx, memb, ov, from, to) {
  jf <- match(from, memb$labels); jt <- match(to, memb$labels)
  img <- ctx$cells$image_map[as.integer(ctx$cells$image)] + 1L
  P <- length(jf)
  nF <- nT <- nFT <- matrix(0, P, ctx$n_images)
  for (q in seq_len(P)) {
    cf <- ov$cells_of[[jf[q]]]; ct <- ov$cells_of[[jt[q]]]
    mark <- logical(memb$nCells); mark[cf] <- TRUE
    nF[q, ] <- tabulate(img[cf], ctx$n_images); nT[q, ] <- tabulate(img[ct], ctx$n_images)
    nFT[q, ] <- tabulate(img[ct[mark[ct]]], ctx$n_images)
  }
  sv <- .self_var_opts(ctx)
  m <- dataset_overlap_moments(ctx$data, nF, nT, nFT, jf == jt, sv$method, sv$cells)
  m$nT <- nT
  m
}

## The image rows of a pair tested under random labelling of all the cells (as stats_weighted_image_rows): O over all
## the image's cells, its mean E and variance v, n the summed `to` weight; with allocation, the side and room guard as
## allocation_image_rows.
.overlap_rows <- function(O, E, v, nB, image_group, allocation) {
  keep <- nB > 0 & v > 0
  if (!is.null(image_group)) keep <- keep & !is.na(image_group) & image_group >= 0
  d <- data.frame(img = which(keep) - 1L, O = O[keep], E = E[keep], n = nB[keep], v = v[keep])
  if (!allocation) return(d)
  avoid <- sum(d$O - d$E) < 0
  d$n <- if (avoid) d$E else d$n - d$E
  d <- d[d$n >= 1, , drop = FALSE]
  rownames(d) <- NULL
  d
}

## Add the allocation side and the between-image variance of a fit to its table row(s).
.cell_add_side <- function(row, o) {
  s <- attr(o$rows, "side")
  if (!is.null(s)) row$side <- s
  # the image variance of the main test: B2's in an adjusted design with an image-level column, else the rows'
  h <- if (!is.null(o$tau2_image)) o$tau2_image else attr(o$rows, "tau2_image")
  if (!is.null(h)) row$tau2_image <- h
  row
}

## ---- the test: adjusted for abundance and covariates by default ---------------------------

## The log share of the counted type in each image row (the abundance covariate); for Kontextual, the share of the
## `to` type within the parent, given per image by the rows (.kontextual_rows()).
.cell_share <- function(ctx, rows, f) {
  i <- rows$img + 1L
  if (!is.null(attr(rows, "share"))) return(attr(rows, "share")[i])
  total <- if (is.null(ctx$cells_per_image)) rowSums(ctx$counts) else ctx$cells_per_image
  log(pmax(ctx$counts[cbind(i, match(f, ctx$type_labels))], 0.5) / total[i])
}

## The context of the tests with soft membership: counts are each label's summed weight per image (for the abundance
## share), over the image's number of cells (labels may overlap).
.weighted_context <- function(ctx, memb) {
  img <- ctx$cells$image_map[as.integer(ctx$cells$image)][memb$i] + 1L
  counts <- matrix(0, ctx$n_images, length(memb$labels))
  s <- rowsum(memb$x, (img - 1L) * length(memb$labels) + memb$j)
  key <- as.integer(rownames(s)) - 1L
  counts[cbind(key %/% length(memb$labels) + 1L, key %% length(memb$labels) + 1L)] <- s[, 1]
  ctx$cells_per_image <- rowSums(ctx$counts)
  ctx$counts <- counts
  ctx$type_labels <- memb$labels
  ctx
}

## The design of the main test: one indicator per condition, then the centred log share of the counted
## type (adjust) and the centred covariates. Images with a missing condition or covariate are left out, as the
## unadjusted test leaves out images with a missing condition. NULL when there is nothing to adjust for (no
## covariates, and the share is constant or not asked for).
.cell_design <- function(ctx, rows, f, adjust, Z_extra) {
  keep <- if (is.null(rows$group)) rep(TRUE, nrow(rows)) else !is.na(rows$group)
  X <- NULL
  if (adjust) { s <- .cell_share(ctx, rows, f); if (stats::var(s[keep]) > 0) X <- cbind(abundance = s) }
  if (!is.null(Z_extra)) { ze <- Z_extra[rows$img + 1L, , drop = FALSE]; keep <- keep & stats::complete.cases(ze); X <- cbind(X, ze) }
  if (is.null(X)) return(NULL)
  rows <- rows[keep, , drop = FALSE]; X <- sweep(X[keep, , drop = FALSE], 2, colMeans(X[keep, , drop = FALSE]))
  list(rows = rows, Z = cbind(.cell_condition_block(ctx, rows), X), extra = colnames(X),
       adjusted_for = paste(c(if (adjust && "abundance" %in% colnames(X)) "abundance", if (!is.null(Z_extra)) "covariates"),
                            collapse = "+"))
}

## The condition's columns of a design: one indicator per level, or for a continuous condition the intercept and the
## condition centred over these rows (the intercept is then the excess at the condition's mean).
.cell_condition_block <- function(ctx, rows) {
  if (isTRUE(ctx$continuous)) { x <- ctx$x[rows$img + 1L]; return(cbind(1, x - mean(x))) }
  outer(rows$group, seq_along(ctx$levels) - 1L, `==`) * 1
}

## The variance components of the adjusted design (the core's adjusted_design; DECISIONS 4 Nov 2026 17:10 and 6 Nov
## 14:37). When every added column is constant within patients, tau2 is re-estimated under the design (exact
## Paule-Mandel; tau2 = -1). When one varies between a patient's images: the image variance is re-estimated within
## patients after the image-level columns (B2, from the rows' s2), each such column gets a second column, its average
## over the patient's images (its own coefficient is then the within-patient slope), and tau2 is Paule-Mandel on the
## patient summaries. G: the condition's columns (first in d$Z). Adds to d q_added (its columns before any mean
## column), tau2 and, for rows with the image random effect, omega2; the rows and Z become those of the fit.
.cell_adjusted <- function(d, G, frailty) {
  d$q_added <- ncol(d$Z)
  a <- stats_adjusted_design(d$rows, d$rows$unit, d$Z, as.integer(G), frailty)
  if (!a$image_level) { d$tau2 <- if (frailty) -1 else 0; return(d) }
  if (!is.null(d$rows$s2)) d$omega2 <- a$omega2   # (rows without the image random effect have none)
  rows <- a$rows; rows$unit <- d$rows$unit; rows$group <- d$rows$group
  d$rows <- rows; d$Z <- a$Z; d$tau2 <- a$tau2
  d
}

## Contrasts of the adjusted design: the level differences, then one row per added column (its effect). With
## d (.cell_adjusted), zero columns for the patient-mean columns.
.cell_contrasts <- function(G, q, d = NULL) {
  C <- matrix(0, G - 1L + q - G, q)
  for (l in 2:G) { C[l - 1L, 1] <- -1; C[l - 1L, l] <- 1 }
  if (q > G) for (j in seq_len(q - G)) C[G - 1L + j, G + j] <- 1
  .cell_pad(C, d)
}

## Zero columns for the patient-mean columns of an adjusted design d (none when there are none).
.cell_pad <- function(C, d = NULL) {
  if (is.null(d) || ncol(d$Z) == ncol(C)) return(C)
  cbind(C, matrix(0, nrow(C), ncol(d$Z) - ncol(C)))
}

.cell_pair_test <- function(ctx, g, f, t, frailty, variance, adjust, Z_extra = NULL)
  .cell_rows_test(ctx, .cell_rows(ctx, g, f, t), f, t, frailty, variance, adjust, Z_extra)

## The test of one pair on given image rows (spicy's excess, or the Kontextual excess).
.cell_rows_test <- function(ctx, rows, f, t, frailty, variance, adjust, Z_extra = NULL) {
  if (isTRUE(ctx$continuous)) return(.cell_pair_test_continuous(ctx, rows, f, t, frailty, variance, adjust, Z_extra))
  if (length(ctx$levels) > 2L) return(.cell_pair_test_levels(ctx, rows, f, t, frailty, variance, adjust, Z_extra))
  m <- length(ctx$unit_labels)
  rules <- .cell_rules(rows)
  r <- stats_excess_test(rows, rows$unit, rows$group, m, frailty, variance, rules$pooled_dispersion)
  out <- list(from = f, to = t, ok = r$ok, reason = r$reason, rows = rows, test = r, unadjusted = r, adjusted_for = "none")
  if (!r$ok) return(out)
  # not tested (as the core's pair_tests): allocation, a condition with no informative patient (every image at -1 or
  # +1, the bounds of the fraction; its CR2 variance is exactly 0); then a condition whose effective patients fall
  # below min(3, m_g / 2), m_g its patients with rows (its mean rests on a few of them)
  skip <- if (r$se > 0 && .cell_no_information(rows, 2L)) "no_information"
          else if (rules$min_effective_units && r$se > 0 && .cell_few_effective(r$n_eff, r$n_units, rules)) "few_effective_units"
          else if (r$se > 0 && .cell_too_few_df(r$df, rules)) "too_few_df"
  if (!is.null(skip)) { out$test$p <- NaN; out$unadjusted$p <- NaN }
  out$not_tested <- if (!is.null(skip)) skip else if (!(r$se > 0)) "no_variation"
  d <- .cell_design(ctx, rows, f, adjust, Z_extra)
  if (is.null(d)) return(out)
  if (!is.null(skip)) { out$adjusted_for <- paste0("none (", skip, ")"); return(out) }
  # no variation (the unadjusted test is 0 / 0): an adjusted design would only fit rounding noise; not tested
  if (!(r$se > 0)) {
    out$test$p <- NaN; out$adjusted_for <- "none (no_variation)"
    return(out)
  }
  d <- .cell_adjusted(d, 2L, frailty)
  a <- stats_design_tests(d$rows, d$rows$unit, m, d$Z, .cell_contrasts(2L, d$q_added, d), d$tau2,
                          variance == "hartung_knapp", if (rules$pooled_dispersion) 2L else 0L)
  # a design that is not of full rank (e.g. a covariate confounded with the condition): the unadjusted test
  if (!a[[1]]$ok) { out$adjusted_for <- paste0("none (", a[[1]]$reason, ")"); return(out) }
  x <- a[[1]]
  if (.cell_too_few_df(x$df, rules)) {   # the adjusted design's df are too few: not tested
    out$test$p <- NaN; out$unadjusted$p <- NaN; out$not_tested <- "too_few_df"; out$adjusted_for <- "none (too_few_df)"
    return(out)
  }
  out$test <- list(coef_ref = x$theta[1], coef_comp = x$theta[2], difference = x$estimate, se = x$se, df = x$df,
                   p = x$p, tau2 = x$tau2, influence = x$influence)
  out$effects <- stats::setNames(a[-1], d$extra)
  out$adjusted_for <- d$adjusted_for
  out$tau2_image <- d$omega2
  out
}

## The rules of the condition test for these rows' effect (the core's test_rules: allocation, image rows with a side, or
## the count effect and Kontextual): the pooled dispersion, and the minimum effective number of patients per condition.
.cell_rules <- function(rows) stats_test_rules(!is.null(attr(rows, "side")))

## TRUE when a condition's effective patients n_eff fall below min(3, m_g / 2), m_g its patients with rows (the core's
## few_effective_units).
.cell_few_effective <- function(n_eff, m, rules) any(n_eff < pmin(rules$min_n_eff, as.numeric(m) / 2))

## TRUE when a test's Satterthwaite df are below the core's minimum (kMinDf, 1) or not finite: the test is not done
## ("too_few_df").
.cell_too_few_df <- function(df, rules) any(!is.finite(df) | df < rules$min_df)

## Allocation (image rows with a side): TRUE when a condition (of G) has no informative patient, one with at least one
## image whose effect (O - E) / n is not exactly -1 or +1, the bounds of the fraction.
.cell_no_information <- function(rows, G) {
  if (is.null(attr(rows, "side")) || is.null(rows$group)) return(FALSE)
  any(stats_informative_units(rows, rows$unit, rows$group, as.integer(G)) == 0L)
}

## More than two conditions: one design with an indicator per level, each level tested against the
## reference (the first level), with the same adjustments as for two conditions.
.cell_pair_test_levels <- function(ctx, rows, f, t, frailty, variance, adjust, Z_extra) {
  G <- length(ctx$levels); m <- length(ctx$unit_labels); hk <- variance == "hartung_knapp"
  rules <- .cell_rules(rows); ng <- if (rules$pooled_dispersion) G else 0L
  per_level <- tapply(rows$unit, factor(rows$group, levels = seq_len(G) - 1L), function(u) length(unique(u)))
  out <- list(from = f, to = t, ok = FALSE, rows = rows, levels = ctx$levels, adjusted_for = "none")
  if (any(is.na(per_level) | per_level < 2L)) { out$reason <- "one_patient_per_group"; return(out) }
  rg <- rows[!is.na(rows$group), , drop = FALSE]   # images with a missing condition are left out
  Zg <- outer(rg$group, seq_len(G) - 1L, `==`) * 1
  u <- stats_design_tests(rg, rg$unit, m, Zg, .cell_contrasts(G, G), if (frailty) -1 else 0, hk, ng)
  # not of full rank, or no variation (the condition means fit the response exactly; the design test checks it, so no
  # adjusted design is fitted then either)
  if (!u[[1]]$ok) { out$reason <- if (u[[1]]$reason == "no_variation") "no_variation" else "design_not_full_rank"; return(out) }
  if (.cell_no_information(rows, G)) { out$reason <- "no_information"; return(out) }
  if (.cell_too_few_df(vapply(u, `[[`, 0, "df"), rules)) { out$reason <- "too_few_df"; return(out) }
  if (rules$min_effective_units &&
      .cell_few_effective(stats_effective_units(rg, rg$unit, rg$group, G, u[[1]]$tau2), per_level, rules)) {
    out$reason <- "few_effective_units"; return(out)
  }
  names(u) <- ctx$levels[-1]
  out$ok <- TRUE; out$levels_test <- out$unadjusted_levels <- u
  # the follow-up comparison of levels a and b (0-based), run only for pairs the overall test calls (.cell_follow_ups)
  out$compare <- function(a, b) .cell_level_comparison(ctx, rows, f, t, a, b, frailty, variance, adjust, Z_extra)
  out$test <- list(coef_ref = u[[1]]$theta[1], tau2 = u[[1]]$tau2)
  # the overall test: every level equal to the reference, jointly (HTZ)
  out$overall <- out$unadjusted_overall <- stats_design_joint_test(rg, rg$unit, Zg, .cell_contrasts(G, G), u[[1]]$tau2, hk)
  d <- .cell_design(ctx, rows, f, adjust, Z_extra)
  if (is.null(d)) return(out)
  d <- .cell_adjusted(d, G, frailty)
  a <- stats_design_tests(d$rows, d$rows$unit, m, d$Z, .cell_contrasts(G, d$q_added, d), d$tau2, hk, ng)
  if (!a[[1]]$ok) { out$adjusted_for <- paste0("none (", a[[1]]$reason, ")"); return(out) }
  if (.cell_too_few_df(vapply(a[seq_len(G - 1L)], `[[`, 0, "df"), rules)) { out$ok <- FALSE; out$reason <- "too_few_df"; return(out) }
  out$overall <- stats_design_joint_test(d$rows, d$rows$unit, d$Z,
                                         .cell_contrasts(G, d$q_added, d)[seq_len(G - 1L), , drop = FALSE], a[[1]]$tau2, hk)
  out$levels_test <- stats::setNames(a[seq_len(G - 1L)], ctx$levels[-1])
  out$effects <- stats::setNames(a[-seq_len(G - 1L)], d$extra)
  out$test <- list(coef_ref = a[[1]]$theta[1], tau2 = a[[1]]$tau2)
  out$adjusted_for <- d$adjusted_for
  out$tau2_image <- d$omega2
  out
}

## The follow-up comparison of levels a and b (0-based) of a pair: the two-condition test (.cell_rows_test, with its
## rules and adjustments) on the patients of those two levels only, as if the data held only them. The between-image
## variance is estimated again on those patients (from the raw rows, when the rows carry the image random effect); the
## pair's side stays the one chosen from every image, as for the overall test. Level a is the reference.
.cell_level_comparison <- function(ctx, rows, f, t, a, b, frailty, variance, adjust, Z_extra) {
  lev_unit <- ctx$image_group[match(seq_along(ctx$unit_labels) - 1L, ctx$image_unit)]   # each patient's level
  sel <- which(lev_unit %in% c(a, b)) - 1L
  src <- if (is.null(attr(rows, "raw"))) rows else attr(rows, "raw")
  s <- src[!is.na(src$group) & src$group %in% c(a, b), , drop = FALSE]
  s$unit <- match(s$unit, sel) - 1L; s$group <- as.integer(s$group == b)
  if (!is.null(attr(rows, "raw")) && nrow(s)) {
    h <- stats_image_heterogeneity_rows(s, s$unit)
    h$unit <- s$unit; h$group <- s$group
    s <- h
  }
  attr(s, "side") <- attr(rows, "side")
  attr(s, "share") <- attr(rows, "share")   # Kontextual's abundance share, per image (NULL for spicy())
  sub <- ctx; sub$levels <- ctx$levels[c(a, b) + 1L]; sub$unit_labels <- ctx$unit_labels[sel + 1L]
  .cell_rows_test(sub, s, f, t, frailty, variance, adjust, Z_extra)
}

## The gated follow-ups of more than two conditions (DECISIONS 4 Nov 2026, problem C). For each pair called by BH on
## the overall test at level `alpha` (R of the m pairs with an overall test), all G(G - 1) / 2 comparisons of two
## levels, each the two-condition test of those levels (.cell_level_comparison), tested whenever its two levels pass
## the rules. Bonferroni within the pair at the Benjamini-Bogomolov level alpha R / m: a comparison is significant
## when p <= alpha R / (m K), K the comparisons tested in its pair. tab: the levels table with overall_p_adj, one block
## of rows per fit. One row per called pair and comparison (none: zero rows).
.cell_follow_ups <- function(fits, tab, ctx, adjusted, alpha) {
  first <- which(tab$level == tab$level[1])
  m <- sum(!is.na(tab$overall_p_value[first]))
  called <- which(!is.na(tab$overall_p_adj[first]) & tab$overall_p_adj[first] <= alpha)
  R <- length(called)
  cmb <- utils::combn(length(ctx$levels), 2L) - 1L
  rows <- lapply(called, function(i) {
    o <- fits[[i]]
    cmp <- lapply(seq_len(ncol(cmb)), function(j) o$compare(cmb[1, j], cmb[2, j]))
    tested <- vapply(cmp, function(x) isTRUE(x$ok) && is.na(x$not_tested %||% NA_character_) && is.finite(x$test$p), TRUE)
    K <- sum(tested)
    .cell_rbind_fill(lapply(seq_len(ncol(cmb)), function(j) {
      x <- cmp[[j]]; z <- if (tested[j]) x$test else list()
      row <- data.frame(from = o$from, to = o$to, level_ref = ctx$levels[cmb[1, j] + 1L],
                        level_comp = ctx$levels[cmb[2, j] + 1L], excess_ref = z$coef_ref %||% NA_real_,
                        excess_comp = z$coef_comp %||% NA_real_, excess_difference = z$difference %||% NA_real_,
                        se = z$se %||% NA_real_, df = z$df %||% NA_real_, p_value = z$p %||% NA_real_,
                        p_threshold = if (tested[j]) alpha * R / (m * K) else NA_real_, stringsAsFactors = FALSE)
      row$significant <- if (tested[j]) row$p_value <= row$p_threshold else NA
      if (!is.null(o$parent)) row$parent <- o$parent
      row$overall_p_value <- tab$overall_p_value[first[i]]; row$overall_p_adj <- tab$overall_p_adj[first[i]]
      row$n_comparisons <- K
      row$tau2 <- z$tau2 %||% NA_real_
      row <- .cell_add_side(row, x)
      row$not_tested <- if (tested[j]) NA_character_
                        else if (!isTRUE(x$ok)) (if (length(x$reason) && nzchar(x$reason)) x$reason else "not_tested")
                        else if (!is.null(x$not_tested)) x$not_tested else "not_tested"
      if (adjusted) {
        row$adjusted_for <- x$adjusted_for
        u <- if (tested[j]) x$unadjusted else list()
        row$unadjusted_difference <- u$difference %||% NA_real_; row$unadjusted_p_value <- u$p %||% NA_real_
      }
      row }))
  })
  fu <- .cell_rbind_fill(rows)
  if (is.null(fu)) {   # no pair called: the columns, no rows
    fu <- data.frame(from = character(0), to = character(0), level_ref = character(0), level_comp = character(0),
                     excess_ref = numeric(0), excess_comp = numeric(0), excess_difference = numeric(0), se = numeric(0),
                     df = numeric(0), p_value = numeric(0), p_threshold = numeric(0), significant = logical(0),
                     overall_p_value = numeric(0), overall_p_adj = numeric(0), n_comparisons = integer(0),
                     tau2 = numeric(0), not_tested = character(0), stringsAsFactors = FALSE)
    return(fu)
  }
  num <- vapply(fu, is.double, TRUE); fu[num] <- lapply(fu[num], function(z) { z[is.nan(z)] <- NA_real_; z })
  lead <- intersect(c("from", "to", "parent", "level_ref", "level_comp", "side"), names(fu))
  fu <- fu[, c(lead, setdiff(names(fu), lead)), drop = FALSE]
  rownames(fu) <- paste(.cell_labels(fu), fu$level_comp, fu$level_ref, sep = "__")
  fu
}

## A continuous condition: the slope of the excess on the condition, in the design of the intercept and the centred
## condition (CR2, Satterthwaite df, tau2 by Paule-Mandel under that design), with the same adjustments and rules as
## for groups (the rules with every patient in one group).
.cell_pair_test_continuous <- function(ctx, rows, f, t, frailty, variance, adjust, Z_extra) {
  m <- length(ctx$unit_labels); hk <- variance == "hartung_knapp"; rules <- .cell_rules(rows)
  out <- list(from = f, to = t, ok = FALSE, rows = rows, adjusted_for = "none")
  rg <- rows[!is.na(rows$group), , drop = FALSE]   # images with a missing condition are left out
  if (!nrow(rg)) { out$reason <- "too_few_units"; return(out) }
  u <- stats_design_tests(rg, rg$unit, m, .cell_condition_block(ctx, rg), rbind(c(0, 1)), if (frailty) -1 else 0, hk, 0L)[[1]]
  if (!u$ok) { out$reason <- u$reason; return(out) }
  if (.cell_no_information(rows, 1L)) { out$reason <- "no_information"; return(out) }
  if (.cell_too_few_df(u$df, rules)) { out$reason <- "too_few_df"; return(out) }
  if (rules$min_effective_units &&
      .cell_few_effective(stats_effective_units(rg, rg$unit, rg$group, 1L, u$tau2), length(unique(rg$unit)), rules)) {
    out$reason <- "few_effective_units"; return(out)
  }
  slope <- function(x) list(intercept = x$theta[1], slope = x$estimate, se = x$se, df = x$df, p = x$p, tau2 = x$tau2,
                           influence = x$influence)
  out$ok <- TRUE; out$test <- out$unadjusted <- slope(u)
  d <- .cell_design(ctx, rows, f, adjust, Z_extra)
  if (is.null(d)) return(out)
  d <- .cell_adjusted(d, 2L, frailty)
  a <- stats_design_tests(d$rows, d$rows$unit, m, d$Z, .cell_pad(diag(d$q_added)[-1, , drop = FALSE], d), d$tau2,
                          hk, 0L)
  if (!a[[1]]$ok) { out$adjusted_for <- paste0("none (", a[[1]]$reason, ")"); return(out) }
  if (.cell_too_few_df(a[[1]]$df, rules)) { out$ok <- FALSE; out$reason <- "too_few_df"; return(out) }
  out$test <- slope(a[[1]])
  out$effects <- stats::setNames(a[-1], d$extra)
  out$adjusted_for <- d$adjusted_for
  out$tau2_image <- d$omega2
  out
}

## ---- assembling the results -----------------------------------------------------------------

## The effect of each added column (abundance first, then the covariates), and the unadjusted test.
.cell_effect_names <- function(fits) unique(unlist(lapply(fits, function(o) names(o$effects))))

.cell_add_effects <- function(row, o, enames) {
  for (nm in enames) {
    e <- o$effects[[nm]]; ok <- !is.null(e) && isTRUE(e$ok)
    row[[paste0(nm, "_effect")]] <- if (ok) e$estimate else NA_real_
    row[[paste0(nm, "_p_value")]] <- if (ok) e$p else NA_real_
  }
  row
}

## rbind() of one-row data.frames whose columns may differ (a pair with no image rows has no tau2_image or side):
## the union of the columns, NA where a row lacks one, in order of first appearance.
.cell_rbind_fill <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  cols <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(r) { for (cn in setdiff(cols, names(r))) r[[cn]] <- NA; r[cols] }))
}

.cell_table <- function(fits, ctx, adjusted) {
  if (isTRUE(ctx$continuous)) return(.cell_table_continuous(fits, ctx, adjusted))
  if (length(ctx$levels) > 2L) return(.cell_table_levels(fits, ctx, adjusted))
  ok <- vapply(fits, `[[`, logical(1), "ok")
  enames <- .cell_effect_names(fits[ok])
  # every requested pair, tested or not (not_tested: why not; NA when it was)
  tab <- .cell_rbind_fill(lapply(fits, function(o) {
    x <- if (isTRUE(o$ok)) o$test else list(coef_ref = NA_real_, coef_comp = NA_real_, difference = NA_real_,
                                             se = NA_real_, df = NA_real_, p = NA_real_, tau2 = NA_real_)
    row <- data.frame(from = o$from, to = o$to, excess_ref = x$coef_ref, excess_comp = x$coef_comp,
                      excess_difference = x$difference, se = x$se, df = x$df, p_value = x$p, tau2 = x$tau2,
                      stringsAsFactors = FALSE)
    if (!is.null(o$parent)) row$parent <- o$parent
    row <- .cell_add_side(row, o)
    if (!isTRUE(o$ok) && !is.null(row$side)) row$side <- NA_character_
    row$not_tested <- if (!isTRUE(o$ok)) (if (length(o$reason) && nzchar(o$reason)) o$reason else "not_tested")
                      else if (!is.null(o$not_tested)) o$not_tested else NA_character_
    if (adjusted) {
      row$adjusted_for <- o$adjusted_for
      row <- .cell_add_effects(row, o, enames)
      u <- if (isTRUE(o$ok)) o$unadjusted else list(difference = NA_real_, se = NA_real_, df = NA_real_, p = NA_real_)
      row$unadjusted_difference <- u$difference; row$unadjusted_se <- u$se; row$unadjusted_df <- u$df
      row$unadjusted_p_value <- u$p
    }
    row
  }))
  if (is.null(tab)) return(NULL)
  tab$p_adj <- stats::p.adjust(tab$p_value, "BH")
  if (adjusted) tab$unadjusted_p_adj <- stats::p.adjust(tab$unadjusted_p_value, "BH")
  rownames(tab) <- .cell_labels(tab)
  .cell_order_columns(tab)
}

## More than two conditions: one row per pair and level (contrast with the reference level).
.cell_table_levels <- function(fits, ctx, adjusted) {
  ok <- vapply(fits, `[[`, TRUE, "ok")
  enames <- .cell_effect_names(fits[ok])
  # every requested pair and level, tested or not (not_tested: why not; NA when it was)
  na_test <- list(theta = NA_real_, estimate = NA_real_, se = NA_real_, df = NA_real_, p = NA_real_, tau2 = NA_real_)
  tab <- .cell_rbind_fill(lapply(fits, function(o) {
    lv <- if (isTRUE(o$ok)) names(o$levels_test) else ctx$levels[-1]
    .cell_rbind_fill(lapply(lv, function(l) { d <- if (isTRUE(o$ok)) o$levels_test[[l]] else na_test
      row <- data.frame(from = o$from, to = o$to, level = l, excess_ref = d$theta[1],
                        excess_difference = d$estimate, se = d$se, df = d$df, p_value = d$p, tau2 = d$tau2,
                        stringsAsFactors = FALSE)
      if (!is.null(o$parent)) row$parent <- o$parent
      row <- .cell_add_side(row, o)
      if (!isTRUE(o$ok) && !is.null(row$side)) row$side <- NA_character_
      row$not_tested <- if (isTRUE(o$ok)) NA_character_ else if (length(o$reason)) o$reason else "not_tested"
      ov <- .cell_overall(o$overall)
      row$overall_F <- ov$statistic; row$overall_df1 <- ov$df1; row$overall_df2 <- ov$df2; row$overall_p_value <- ov$p
      if (adjusted) {
        row$adjusted_for <- o$adjusted_for
        row <- .cell_add_effects(row, o, enames)
        u <- if (isTRUE(o$ok)) o$unadjusted_levels[[l]] else na_test
        row$unadjusted_difference <- u$estimate; row$unadjusted_se <- u$se; row$unadjusted_df <- u$df
        row$unadjusted_p_value <- u$p
        row$unadjusted_overall_p_value <- .cell_overall(o$unadjusted_overall)$p
      }
      row })) }))
  if (is.null(tab)) return(NULL)
  for (l in unique(tab$level)) { k <- tab$level == l
    tab$p_adj[k] <- stats::p.adjust(tab$p_value[k], "BH")
    if (adjusted) tab$unadjusted_p_adj[k] <- stats::p.adjust(tab$unadjusted_p_value[k], "BH") }
  # the overall test, once per pair (BH over the pairs)
  first <- tab$level == tab$level[1]
  adj_overall <- function(p) stats::p.adjust(p[first], "BH")[match(.cell_labels(tab), .cell_labels(tab)[first])]
  tab$overall_p_adj <- adj_overall(tab$overall_p_value)
  if (adjusted) tab$unadjusted_overall_p_adj <- adj_overall(tab$unadjusted_overall_p_value)
  fu <- .cell_follow_ups(fits, tab, ctx, adjusted, if (is.null(ctx$alpha)) 0.05 else ctx$alpha)
  rownames(tab) <- paste(.cell_labels(tab), tab$level, sep = "__")
  tab <- .cell_order_columns(tab)
  attr(tab, "follow_ups") <- fu
  tab
}

## The overall test of a fit (NA when it was not tested).
.cell_overall <- function(x) if (!is.null(x) && isTRUE(x$ok)) x else list(statistic = NA_real_, df1 = NA_real_, df2 = NA_real_, p = NA_real_)

## A continuous condition: one row per pair, the excess at the condition's mean and its slope on the condition.
.cell_table_continuous <- function(fits, ctx, adjusted) {
  ok <- vapply(fits, `[[`, TRUE, "ok")
  enames <- .cell_effect_names(fits[ok])
  na_test <- list(intercept = NA_real_, slope = NA_real_, se = NA_real_, df = NA_real_, p = NA_real_, tau2 = NA_real_)
  tab <- .cell_rbind_fill(lapply(fits, function(o) {
    x <- if (isTRUE(o$ok)) o$test else na_test
    row <- data.frame(from = o$from, to = o$to, excess_mean = x$intercept, excess_slope = x$slope, se = x$se, df = x$df,
                      p_value = x$p, tau2 = x$tau2, stringsAsFactors = FALSE)
    if (!is.null(o$parent)) row$parent <- o$parent
    row <- .cell_add_side(row, o)
    if (!isTRUE(o$ok) && !is.null(row$side)) row$side <- NA_character_
    row$not_tested <- if (isTRUE(o$ok)) NA_character_ else if (length(o$reason) && nzchar(o$reason)) o$reason else "not_tested"
    if (adjusted) {
      row$adjusted_for <- o$adjusted_for
      row <- .cell_add_effects(row, o, enames)
      u <- if (isTRUE(o$ok)) o$unadjusted else na_test
      row$unadjusted_slope <- u$slope; row$unadjusted_se <- u$se; row$unadjusted_df <- u$df
      row$unadjusted_p_value <- u$p
    }
    row
  }))
  if (is.null(tab)) return(NULL)
  tab$p_adj <- stats::p.adjust(tab$p_value, "BH")
  if (adjusted) tab$unadjusted_p_adj <- stats::p.adjust(tab$unadjusted_p_value, "BH")
  rownames(tab) <- .cell_labels(tab)
  .cell_order_columns(tab)
}

## The main test first, then what it was adjusted for and the effects, then the unadjusted test.
.cell_order_columns <- function(tab) {
  first <- intersect(c("from", "to", "parent", "level", "r", "side", "excess_ref", "excess_comp", "excess_difference",
                       "excess_mean", "excess_slope", "se", "df", "p_value", "p_adj", "overall_F", "overall_df1",
                       "overall_df2", "overall_p_value", "overall_p_adj", "p_value_best_radius", "maxT_converged", "tau2", "tau2_image", "not_tested",
                       "adjusted_for"), names(tab))
  un <- grep("^unadjusted_", names(tab), value = TRUE)
  tab[, c(first, setdiff(names(tab), c(first, un)), un), drop = FALSE]
}

## Pair labels: from__to, or from__to__parent for Kontextual triples (a table or a fit).
.cell_labels <- function(x) if (!is.null(x$parent)) paste(x$from, x$to, x$parent, sep = "__") else paste(x$from, x$to, sep = "__")

## Per-image excess (O - E) / n of every pair (allocation: the extra fraction of `to` cells next to `from`; count: the
## extra `from` cells per `to` cell), for plots and bind(): images x pairs.
.cell_image_excess <- function(fits, ctx) {
  out <- lapply(fits, function(o) {
    v <- rep(NA_real_, ctx$n_images)
    if (length(o$rows$O)) v[o$rows$img + 1L] <- (o$rows$O - o$rows$E) / o$rows$n
    v })
  names(out) <- vapply(fits, .cell_labels, "")
  out
}

## Two conditions: the information of each condition in every pair's test (the sum of its patients' weights in the
## frailty model; an image's weight in .cell_image_weight() is its share of it): pairs x conditions, NA where the pair
## was not tested.
.cell_condition_information <- function(fits, ctx) {
  m <- t(vapply(fits, function(o) {
    v <- o$unadjusted$group_weight
    if (length(v) == 2L) v else c(NA_real_, NA_real_) }, numeric(2)))
  dimnames(m) <- list(vapply(fits, .cell_labels, ""), ctx$levels)
  m
}

## Each patient's CR2 contribution to every test of the table (its rows, in order: one per pair, and with more than two
## conditions one per pair and level): tests x patients (unit order). The test is the difference of the conditions, the
## difference of a level from the reference, the slope of a continuous condition, or the score coefficient (the
## coefficient of M) of a survival outcome; adjusted, when the table's test is. Its squares sum to the test's squared
## CR2 standard error; 0 for a patient with no row in the test; NA where the pair was not tested.
.cell_unit_influence <- function(fits, ctx) {
  m <- length(ctx$unit_labels)
  row <- function(x, ok) if (isTRUE(ok) && length(x$influence) == m) x$influence else rep(NA_real_, m)
  levels <- if (length(ctx$levels) > 2L && !isTRUE(ctx$continuous)) ctx$levels[-1]
  out <- do.call(rbind, lapply(fits, function(o) {
    if (!is.null(o$surv)) row(o$surv, o$ok)
    else if (!is.null(levels)) do.call(rbind, lapply(levels, function(l) row(o$levels_test[[l]], o$ok)))
    else row(o$test, length(o$test$p) == 1L && is.finite(o$test$p)) }))
  labels <- vapply(fits, .cell_labels, "")
  if (!is.null(levels)) labels <- paste(rep(labels, each = length(levels)), levels, sep = "__")
  dimnames(out) <- list(labels, as.character(ctx$unit_labels))
  out
}

## Per-image weight of every pair: the image's share of its condition's information in the frailty model
## (sums to 1 within each condition); NA where the pair was not tested.
.cell_image_weight <- function(fits, ctx) {
  out <- lapply(fits, function(o) {
    v <- rep(NA_real_, ctx$n_images)
    w <- o$unadjusted$image_weight
    if (!is.null(w) && length(w)) v[o$rows$img + 1L] <- w
    v })
  names(out) <- vapply(fits, .cell_labels, "")
  out
}
