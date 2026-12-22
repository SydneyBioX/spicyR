
## ---- optional dependencies ---------------------------------------------------------------------

## Stop with an informative error unless the suggested package `pkg` is installed.
.need <- function(pkg, why = NULL) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        stop("Package '", pkg, "' is needed", if (!is.null(why)) paste0(" ", why) else "",
             ". Install it with BiocManager::install(\"", pkg, "\").", call. = FALSE)
    }
    invisible(TRUE)
}

## methods::is() for an S4 input class from a suggested package. The package that defines the object's
## class is loaded first (if installed), so that is() can see the class hierarchy.
.is_class <- function(x, what) {
    if (isS4(x)) {
        pkg <- attr(class(x), "package")
        if (!is.null(pkg) && !isNamespaceLoaded(pkg)) requireNamespace(pkg, quietly = TRUE)
    }
    methods::is(x, what)
}

## colData() of a SummarizedExperiment (or subclass) as a data.frame, as data.frame(colData(x)) gives it.
.col_data <- function(x) {
    .need("SummarizedExperiment", "to use SummarizedExperiment-based inputs")
    data.frame(SummarizedExperiment::colData(x))
}

## ---- parallel helpers --------------------------------------------------------------------------

## Number of workers from `cores` (a number) or a BiocParallel param object (`cores` or `BPPARAM`).
.n_workers <- function(cores = 1, BPPARAM = NULL) {
    x <- if (!is.null(BPPARAM)) BPPARAM else cores
    if (is.null(x)) return(1L)
    if (is.numeric(x)) return(max(1L, as.integer(x[1])))
    if (.is_class(x, "BiocParallelParam")) {
        return(max(1L, as.integer(BiocParallel::bpnworkers(x))))
    }
    stop("`cores` must be a number (or a BiocParallel param object).", call. = FALSE)
}

## A BiocParallel param for `cores` workers: forked workers (MulticoreParam), or socket workers (SnowParam) on
## Windows. A param object is returned unchanged.
.bpparam <- function(cores = 1L) {
    if (.is_class(cores, "BiocParallelParam")) return(cores)
    cores <- .n_workers(cores)
    if (cores <= 1L) return(BiocParallel::SerialParam())
    if (.Platform$OS.type == "windows") BiocParallel::SnowParam(cores) else BiocParallel::MulticoreParam(cores)
}

## The task function and elements of the current .par_lapply() call, found by forked workers in their copy of
## this environment.
.parallel_env <- new.env(parent = emptyenv())
.run_task <- function(i) .parallel_env$task(.parallel_env$X[[i]])

## task(x) in a worker with one BLAS and OpenMP thread, for workers this session did not start itself.
.one_thread_task <- function(x, task) {
    if (isTRUE(RhpcBLASctl::blas_get_num_procs() > 1L)) RhpcBLASctl::blas_set_num_threads(1L)
    if (isTRUE(RhpcBLASctl::omp_get_max_threads() > 1L)) RhpcBLASctl::omp_set_num_threads(1L)
    task(x)
}

## lapply(X, FUN, ...) over the workers of `cores` (a number or a BiocParallel param).
## - Forked workers start once, after the task exists, so they share the session's data without being sent it,
##   and only task numbers and results pass between processes. Forking a new process for every chunk
##   instead copies much of the session into each one.
## - BLAS runs one thread in each worker during the call. OpenBLAS otherwise starts one thread per core in every
##   worker (128 on a 128-core server), which slows the workers down many times. The setting is changed in this
##   session before the workers start, because changing it inside a worker first restarts every thread.
## - Tasks are handed out in about eight chunks per worker, so that quick and slow tasks balance out.
.par_lapply <- function(X, FUN, ..., cores = 1L) {
    BPPARAM <- .bpparam(cores)
    workers <- BiocParallel::bpnworkers(BPPARAM)
    if (workers <= 1L || length(X) <= 1L) return(lapply(X, FUN, ...))
    task <- FUN
    if (...length()) {
        # The task's environment holds only FUN and the extra arguments, not X, so that socket workers aren't
        # sent all of X with every chunk.
        taskEnv <- list2env(list(FUN = FUN, args = list(...)), parent = asNamespace("spicyR"))
        task <- function(x) do.call(FUN, c(list(x), args))
        environment(task) <- taskEnv
    }

    # Only when BLAS has several threads: restoring them after forking restarts every thread, and the new
    # threads spin for a moment, so a single-threaded BLAS is left alone.
    blasThreads <- RhpcBLASctl::blas_get_num_procs()
    if (isTRUE(blasThreads > 1L)) {
        RhpcBLASctl::blas_set_num_threads(1L)
        on.exit(RhpcBLASctl::blas_set_num_threads(blasThreads), add = TRUE)
    }
    # OpenMP likewise: forked workers can hang if this session has used several OpenMP threads.
    ompThreads <- RhpcBLASctl::omp_get_max_threads()
    if (isTRUE(ompThreads > 1L)) {
        RhpcBLASctl::omp_set_num_threads(1L)
        on.exit(RhpcBLASctl::omp_set_num_threads(ompThreads), add = TRUE)
    }
    # About eight chunks per worker, unless the param sets its own number of tasks.
    tasks <- BiocParallel::bptasks(BPPARAM)
    if (tasks == 0L && !BiocParallel::bpisup(BPPARAM)) {
        BiocParallel::bptasks(BPPARAM) <- min(length(X), 8L * workers)
        on.exit(BiocParallel::bptasks(BPPARAM) <- tasks, add = TRUE, after = FALSE)
    }
    if (BiocParallel::bpisup(BPPARAM) || !methods::is(BPPARAM, "MulticoreParam")) {
        # Workers that are already running, or are new R sessions, are sent the task with each chunk. New
        # socket workers start with one BLAS and OpenMP thread; workers that were already running set
        # one thread themselves before their first task.
        threadVars <- Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"), unset = NA)
        Sys.setenv(OPENBLAS_NUM_THREADS = 1L, OMP_NUM_THREADS = 1L)
        on.exit(.restore_env(threadVars), add = TRUE)
        return(BiocParallel::bplapply(X, .one_thread_task, task = task, BPPARAM = BPPARAM))
    }

    assign("task", task, envir = .parallel_env)
    assign("X", X, envir = .parallel_env)
    on.exit(rm(list = c("task", "X"), envir = .parallel_env), add = TRUE)
    BiocParallel::bpstart(BPPARAM)
    on.exit(BiocParallel::bpstop(BPPARAM), add = TRUE, after = FALSE)
    out <- BiocParallel::bplapply(seq_along(X), .run_task, BPPARAM = BPPARAM)
    names(out) <- names(X)
    out
}

## mapply(FUN, ..., MoreArgs = MoreArgs, SIMPLIFY = FALSE) over the workers of `cores`.
.par_mapply <- function(FUN, ..., MoreArgs = NULL, SIMPLIFY = FALSE, cores = 1L) {
    args <- list(...)
    if (length(args) == 0L) return(list())
    n <- max(lengths(args))
    if (any(lengths(args) == 0L) && n > 0L) {
        stop("zero-length inputs cannot be mixed with those of non-zero length", call. = FALSE)
    }
    out <- .par_lapply(seq_len(n), function(i) {
        do.call(FUN, c(lapply(args, function(a) a[[(i - 1L) %% length(a) + 1L]]), MoreArgs))
    }, cores = cores)
    names(out) <- if (!is.null(names(args[[1]]))) names(args[[1]]) else if (is.character(args[[1]])) args[[1]]
    if (isTRUE(SIMPLIFY)) simplify2array(out) else out
}

## Put environment variables back as they were (NA: unset).
.restore_env <- function(values) {
    for (name in names(values)) {
        if (is.na(values[[name]])) Sys.unsetenv(name) else do.call(Sys.setenv, as.list(values[name]))
    }
}

## ---- small data helpers ------------------------------------------------------------------------

## Split "a__b__c" labels into columns `into` (missing pieces are NA, extra pieces dropped), as
## tidyr::separate(sep = "__") does.
.split_labels <- function(x, into, sep = "__") {
    parts <- strsplit(as.character(x), sep, fixed = TRUE)
    out <- lapply(seq_along(into), function(i) {
        vapply(parts, function(p) if (length(p) >= i) p[i] else NA_character_, "")
    })
    names(out) <- into
    as.data.frame(out, stringsAsFactors = FALSE)
}

## Row-bind data.frames whose columns may differ (missing columns filled with NA), as dplyr::bind_rows().
.bind_rows <- function(x) {
    x <- Filter(Negate(is.null), x)
    if (!length(x)) return(data.frame())
    x <- lapply(x, function(d) as.data.frame(as.list(d), check.names = FALSE, stringsAsFactors = FALSE))
    cols <- unique(unlist(lapply(x, names)))
    x <- lapply(x, function(d) {
        for (cl in setdiff(cols, names(d))) d[[cl]] <- NA
        d[cols]
    })
    out <- do.call(rbind, x)
    rownames(out) <- NULL
    out
}

## ---- deprecation -------------------------------------------------------------------------------

## A warning that `what` is deprecated in favour of `with`, as lifecycle::deprecate_warn() gave it.
.deprecate_warn <- function(when, what, with = NULL) {
    warning("`", what, "` was deprecated in spicyR ", when, ".",
            if (!is.null(with)) paste0(" Please use `", with, "` instead.") else "",
            call. = FALSE)
}

## .format_data() writes the coordinates, image and cell type to the columns x, y, imageID and cellType, over any
## column of that name. A condition, subject or covariate (names) must not be one of them: its values would be replaced.
.check_reserved_names <- function(names, imageID, cellType) {
    taken <- c("x", "y", if (imageID != "imageID") "imageID", if (cellType != "cellType") "cellType")
    clash <- intersect(names, taken)
    if (length(clash))
        stop("spicy() uses the column name", if (length(clash) > 1) "s", " ", paste0("`", clash, "`", collapse = ", "),
             " for the cells' coordinates, image or cell type: rename your condition, subject or covariate column.",
             call. = FALSE)
}

## The centred design columns of the covariates, one row per image; NA where a covariate is missing. Unused factor levels are
## dropped: their columns of zeros would make the design of every pair rank deficient.
.covariate_columns <- function(covariates, pheno) {
    d <- droplevels(as.data.frame(pheno)[covariates])
    one <- vapply(d, function(v) length(unique(v[!is.na(v)])) < 2L, NA)
    if (any(one))
        stop("covariates with a single value in the data cannot be adjusted for: ", paste(covariates[one], collapse = ", "),
             ".", call. = FALSE)
    f <- stats::reformulate(paste0("`", covariates, "`"))
    Z <- stats::model.matrix(f, stats::model.frame(f, d, na.action = stats::na.pass))[, -1, drop = FALSE]
    sweep(Z, 2, colMeans(Z, na.rm = TRUE))
}

#' A format SummarizedExperiment and data.frame objects into a canonical form.
#'
#' @importFrom methods is
#' @importFrom S4Vectors as.data.frame
#' @noRd
.format_data <- function(
    cells, imageIDCol, cellTypeCol, spatialCoordCols, verbose = FALSE, ids = TRUE, sort = TRUE) {
    if (is.data.frame(cells)) {
        # pass
    } else if (.is_class(cells, "SpatialExperiment")) {
        .need("SpatialExperiment", "to use a SpatialExperiment")
        cd <- .col_data(cells)
        sc <- data.frame(SpatialExperiment::spatialCoords(cells))
        # a SpatialExperiment's own coordinates are used unless spatialCoords names colData columns
        if (!all(spatialCoordCols %in% c(colnames(cd), colnames(sc)))) spatialCoordCols <- colnames(sc)[1:2]
        cd <- cd[, setdiff(colnames(cd), c("x", "y", colnames(sc))), drop = FALSE]
        cells <- cbind(cd, sc)
    } else if (.is_class(cells, "SummarizedExperiment")) {
        cells <- .col_data(cells)
    } else {
        temp <- tryCatch(as.data.frame(cells), error = function(e) NULL)
        if (is.null(temp)) {
            stop("`cells` is an unsupported class: ", paste(class(cells), collapse = "/"), ". ",
                 "data.frame (or coercible), SingleCellExperiment and SpatialExperiment are currently supported.",
                 call. = FALSE)
        }
        cells <- temp
    }

    cols <- c(
        imageIDCol = imageIDCol,
        cellTypeCol = cellTypeCol,
        spatialCoordCols_x = spatialCoordCols[1],
        spatialCoordCols_y = spatialCoordCols[2]
    )
    for (i in seq_along(cols)) {
        if (!cols[[i]] %in% colnames(cells)) {
            stop("Specified `", names(cols)[i], "` (", cols[[i]], ") is not in `cells`. ",
                 "names(cells): ", paste(names(cells), collapse = ", "), call. = FALSE)
        }
    }

    needed <- data.frame(
        imageID = cells[[imageIDCol]],
        cellType = cells[[cellTypeCol]],
        x = cells[[spatialCoordCols[1]]],
        y = cells[[spatialCoordCols[2]]],
        stringsAsFactors = FALSE
    )
    keep <- setdiff(colnames(cells), c("imageID", "cellType", "x", "y"))
    cells <- cbind(as.data.frame(cells)[, keep, drop = FALSE], needed)

    # imageID and cellType as factors, levels in order of first appearance (in one pass for plain ASCII strings)
    first_appearance <- function(x) {
        f <- if (is.character(x) && is.null(attributes(x))) first_appearance_factor(x)
        if (is.null(f)) factor(x, levels = unique(x)) else f
    }
    if (!is.factor(cells$imageID)) {
        cells$imageID <- first_appearance(cells$imageID)
    }
    if (!is.factor(cells$cellType)) {
        cells$cellType <- first_appearance(cells$cellType)
    }

    # Order the cells by imageID. This is important for when the data is split downstream. sort = FALSE (spicy()'s
    # cell method, which reads the cells image by image itself): input order, without a sorted copy of every column.
    if (sort) cells <- cells[order(cells$imageID), , drop = FALSE]

    # ids = FALSE (spicy()'s cell method, which uses neither): no cellID / imageCellID. Each is a unique string per cell,
    # which at 100 million cells costs several GB and most of the time spent here.
    if (!ids) return(cells)

    # create cellID if it does not exist
    if (is.null(cells$cellID)) {
        if (verbose) message("No column called cellID. Creating one.")
        cells$cellID <- paste0("cell", "_", seq_len(nrow(cells)))
    }

    # create imageCellID (row number within image) if it does not exist
    if (is.null(cells$imageCellID)) {
        if (verbose) message("No column called imageCellID. Creating one.")
        within <- stats::ave(seq_len(nrow(cells)), cells$imageID, FUN = seq_along)
        cells$imageCellID <- paste0(cells$imageID, "_", within)
        rownames(cells) <- NULL
    }

    cells
}

getCellSummary <- function(
    data,
    imageID = NULL,
    bind = TRUE) {
    if (!is.null(imageID)) data <- data[which(data$imageID == imageID), , drop = FALSE]
    data <- as.data.frame(data)[, c("imageID", "cellID", "imageCellID", "x", "y", "cellType"), drop = FALSE]
    data <- S4Vectors::DataFrame(data)
    if (bind) data else S4Vectors::split(data, data$imageID)
}


getImageID <- function(x, imageID = NULL) {
    if (!is.null(imageID)) x <- x[which(x$imageID == imageID), , drop = FALSE]
    x$imageID
}

getCellType <- function(x, imageID = NULL) {
    if (!is.null(imageID)) x <- x[which(x$imageID == imageID), , drop = FALSE]
    x$cellType
}

getImagePheno <- function(x,
                          imageID = NULL,
                          bind = TRUE,
                          expand = FALSE) {
    x <- x[!duplicated(x$imageID), ]
    x$imageID <- factor(x$imageID, levels = unique(x$imageID))
    x
}

#' A function to handle validity of argumemts/check for deprecated arguments
#'
#' Deprecated arguments are copied to their new names in the calling function's frame (`env`).
#' `cores`, `nCores` and `BPPARAM` may be a number or a BiocParallel param; the caller converts them
#' to a worker count with .n_workers().
#'
#' @importFrom methods is
#' @noRd
argumentChecks = function(function_name, user_vals, env = parent.frame()) {

  warned <- character()
  warn_once <- function(old_arg, new_arg) {
    if (!old_arg %in% warned) {
      .deprecate_warn("1.18.0", paste0(function_name, "(", old_arg, ")"), paste0(function_name, "(", new_arg, ")"))
      warned <<- c(warned, old_arg)
    }
  }

  # handle deprecated arguments
  handle_deprecated = function(old_arg, new_arg, user_vals) {
    if (old_arg %in% names(user_vals) && !(new_arg %in% names(user_vals))) {
      warn_once(old_arg, new_arg)
      assign(new_arg, user_vals[[old_arg]], envir = env)
    }
  }

  handle_deprecated("imageIDCol", "imageID", user_vals)
  handle_deprecated("cellTypeCol", "cellType", user_vals)
  handle_deprecated("spatialCoordCols", "spatialCoords", user_vals)
  handle_deprecated("nCores", "cores", user_vals)
  handle_deprecated("BPPARAM", "cores", user_vals)
  handle_deprecated("Rs", "r", user_vals)

  # enforce mutually exclusive arguments
  check_exclusive = function(arg_set, user_vals) {
    provided_args = intersect(arg_set, names(user_vals))
    if (length(provided_args) > 1) {
      stop(paste("Please specify only one of", paste(shQuote(arg_set), collapse = ", "), "\n"))
    }
  }

  check_exclusive(c("cellTypeCol", "cellType"), user_vals)
  check_exclusive(c("imageIDCol", "imageID"), user_vals)
  check_exclusive(c("spatialCoordCols", "spatialCoords"), user_vals)
  check_exclusive(c("cores", "nCores", "BPPARAM"), user_vals)
  check_exclusive(c("Rs", "r"), user_vals)

  is_param <- function(x) .is_class(x, "BiocParallelParam")

  # validity checks for cores/nCores/BPPARAM
  if ("nCores" %in% names(user_vals)) {
    if (!is.numeric(user_vals$nCores) && !is_param(user_vals$nCores)) {
      stop("'nCores' must be either a numeric value, or a MulticoreParam or SerialParam object.\n")
    }
  } else if ("BPPARAM" %in% names(user_vals)) {
    if (!is_param(user_vals$BPPARAM)) {
      stop("'BPPARAM' must be a MulticoreParam or SerialParam object.")
    }
  } else if ("cores" %in% names(user_vals)) {
    if (!is.numeric(user_vals$cores) && !is_param(user_vals$cores)) {
      stop("'cores'  must be either a numeric value, or a MulticoreParam or SerialParam object.\n")
    }
  }
}
