## =============================================================================
## Pointwise null calibration of the disparity level
## =============================================================================

.null_disparity_active_geometry <- function(tree, setup, active_edges, time) {
    n <- length(active_edges)
    retree <- setup$retree
    depths_tree <- setup$depths_tree
    depths_retree <- setup$depths_retree
    mrca_retree <- setup$mrca_retree

    x_depth <- numeric(n)
    for (i in seq_along(active_edges)) {
        e <- active_edges[[i]]
        if (retree$edge[e, 2] == tree$edge[e, 2]) {
            x_depth[i] <- depths_retree[retree$edge[e, 1]] +
                time - depths_tree[tree$edge[e, 1]]
        } else {
            x_depth[i] <- depths_retree[retree$edge[e, 1]] -
                time + depths_tree[tree$edge[e, 2]]
        }
    }

    active_children <- retree$edge[active_edges, 2]
    mrca_xx <- mrca_retree[
        active_children, active_children, drop = FALSE
    ]
    MXX <- matrix(depths_retree[mrca_xx], nrow = n, ncol = n)
    child_by_row <- matrix(active_children, nrow = n, ncol = n)
    depth_by_row <- matrix(x_depth, nrow = n, ncol = n)
    row_is_ancestor <- mrca_xx == child_by_row
    col_is_ancestor <- mrca_xx == t(child_by_row)
    MXX[row_is_ancestor] <- depth_by_row[row_is_ancestor]
    MXX[col_is_ancestor] <- t(depth_by_row)[col_is_ancestor]

    tip_indices <- seq_len(setup$n_tips_retree)
    mrca_xy <- mrca_retree[
        active_children, tip_indices, drop = FALSE
    ]
    MXY <- matrix(
        depths_retree[mrca_xy],
        nrow = n,
        ncol = setup$n_tips_retree
    )
    child_is_ancestor <- mrca_xy == matrix(
        active_children,
        nrow = n,
        ncol = setup$n_tips_retree
    )
    x_depth_matrix <- matrix(
        x_depth,
        nrow = n,
        ncol = setup$n_tips_retree
    )
    MXY[child_is_ancestor] <- x_depth_matrix[child_is_ancestor]

    Z <- forwardsolve(t(setup$UYY), t(MXY))
    C0 <- MXX - crossprod(Z)
    list(
        MXX = (MXX + t(MXX)) / 2,
        MXY = MXY,
        C0 = (C0 + t(C0)) / 2
    )
}


.null_disparity_prepare_target <- function(MXX, MXY, C0, UYY,
                                            tol = 1e-12) {
    m <- nrow(C0)
    contrast_map <- MXY %*% backsolve(UYY, diag(ncol(UYY)))
    contrast_map <- sweep(
        contrast_map, 2L, colMeans(contrast_map), `-`
    )

    ec <- eigen(C0, symmetric = TRUE)
    tol_C <- tol * max(1, abs(ec$values))
    keep_C <- ec$values > tol_C

    if (m <= 1L || !any(keep_C)) {
        conditional_weights <- numeric(0)
        eta_map <- matrix(0, 0L, ncol(contrast_map))
        residual_map <- contrast_map
    } else {
        L <- sweep(
            ec$vectors[, keep_C, drop = FALSE],
            2L, sqrt(ec$values[keep_C]), `*`
        )
        A <- sweep(L, 2L, colMeans(L), `-`)
        sA <- svd(A, nu = min(dim(A)), nv = 0L)
        keep_d <- sA$d >
            sqrt(tol * max(1, max(sA$d)^2))

        if (!any(keep_d)) {
            conditional_weights <- numeric(0)
            eta_map <- matrix(0, 0L, ncol(contrast_map))
            residual_map <- contrast_map
        } else {
            d <- sA$d[keep_d]
            U <- sA$u[, keep_d, drop = FALSE]
            conditional_weights <- d^2
            eta_map <- sweep(
                crossprod(U, contrast_map), 1L, d, `/`
            )
            residual_map <- contrast_map -
                U %*% crossprod(U, contrast_map)
            residual_norm <- sqrt(sum(residual_map^2))
            map_norm <- sqrt(sum(contrast_map^2))
            if (residual_norm <= 1e-9 * max(1, map_norm)) {
                residual_map <- matrix(
                    0, nrow = 0L, ncol = ncol(contrast_map)
                )
            }
        }
    }

    unconditional <- .empvar_spectral_representation(
        .empvar_decomposition(rep(0, m), MXX, tol = tol),
        sigma2 = 1
    )

    list(
        n_lineages = m,
        conditional_weights = conditional_weights,
        eta_map = eta_map,
        residual_map = residual_map,
        unconditional_weights = unconditional$weights,
        unconditional_shift = unconditional$shift
    )
}


.prepare_null_disparity <- function(object, observed, tol = 1e-12) {
    tree <- object$tree
    times <- object$settings$times
    setup <- .prepare_reml_setup(tree, object$trait, sigma2 = NULL)
    clade_setup <- .prepare_clade_membership(
        tree, object$clades, setup$depths_tree
    )
    clade_names <- names(clade_setup$clades)

    parent_depth <- setup$depths_tree[tree$edge[, 1]]
    child_depth <- setup$depths_tree[tree$edge[, 2]]
    targets <- vector("list", nrow(observed))

    rows_by_time <- split(seq_len(nrow(observed)), match(
        observed$time, times
    ))
    for (k_chr in names(rows_by_time)) {
        k <- as.integer(k_chr)
        time <- times[[k]]
        active_edges <- which(
            parent_depth < time & child_depth >= time
        )
        geometry <- .null_disparity_active_geometry(
            tree, setup, active_edges, time
        )

        for (row in rows_by_time[[k_chr]]) {
            clade_index <- match(observed$clade[[row]], clade_names)
            if (is.na(clade_index)) {
                stop(
                    "Unknown clade in observed disparity rows: ",
                    observed$clade[[row]], ".",
                    call. = FALSE
                )
            }
            if (!is.finite(observed$disparity_level[[row]])) {
                next
            }
            idx <- which(clade_setup$flags[active_edges, clade_index])
            if (length(idx) < 2L) {
                next
            }
            targets[[row]] <- .null_disparity_prepare_target(
                geometry$MXX[idx, idx, drop = FALSE],
                geometry$MXY[idx, , drop = FALSE],
                geometry$C0[idx, idx, drop = FALSE],
                setup$UYY,
                tol = tol
            )
        }
    }

    list(
        targets = targets,
        contrast_dimension = setup$n_tips_retree,
        times = times,
        clades = clade_setup$clades
    )
}


.null_disparity_parameters <- function(target, W) {
    eta <- if (nrow(target$eta_map) > 0L) {
        target$eta_map %*% W
    } else {
        matrix(0, nrow = 0L, ncol = ncol(W))
    }
    shift <- if (nrow(target$residual_map) > 0L) {
        colSums((target$residual_map %*% W)^2)
    } else {
        rep(0, ncol(W))
    }
    list(ncp = eta^2, shift = shift)
}


.null_disparity_probability <- function(target, ncp, shift) {
    .indefinite_quadratic_probability(
        conditional_weights = target$conditional_weights,
        conditional_noncentrality = ncp,
        unconditional_weights = target$unconditional_weights,
        conditional_shift = shift,
        unconditional_shift = target$unconditional_shift,
        tol = 1e-12,
        accuracy = 1e-6,
        warn = FALSE
    )
}


.null_disparity_batch <- function(indices, batch_id, prep, W) {
    started <- proc.time()[["elapsed"]]
    values <- matrix(
        NA_real_,
        nrow = length(indices),
        ncol = length(prep$targets)
    )
    methods <- c(davies = 0L, imhof = 0L, degenerate = 0L)

    answer <- tryCatch({
        for (target_index in seq_along(prep$targets)) {
            target <- prep$targets[[target_index]]
            if (is.null(target)) {
                next
            }
            for (j in seq_along(indices)) {
                ## Deliberately use one matrix-vector product per simulation.
                ## A matrix-matrix product can change its summation order with
                ## batch width and thereby alter the last floating-point bits.
                direction <- matrix(
                    W[, indices[[j]]], ncol = 1L
                )
                pars <- .null_disparity_parameters(
                    target, direction
                )
                ans <- tryCatch(
                    .null_disparity_probability(
                        target, pars$ncp[, 1L], pars$shift[[1L]]
                    ),
                    error = function(e) {
                        stop(
                            sprintf(
                                paste0(
                                    "simulation %d, target %d: %s"
                                ),
                                indices[[j]], target_index,
                                conditionMessage(e)
                            ),
                            call. = FALSE
                        )
                    }
                )
                if (!isTRUE(ans$convergence) ||
                    !is.finite(ans$probability)) {
                    stop(
                        sprintf(
                            paste0(
                                "simulation %d, target %d: ",
                                "quadratic-form probability failed (%s)"
                            ),
                            indices[[j]], target_index,
                            ans$diagnostic
                        ),
                        call. = FALSE
                    )
                }
                values[j, target_index] <- ans$probability
                methods[[ans$method]] <- methods[[ans$method]] + 1L
            }
        }
        list(ok = TRUE, values = values, methods = methods)
    }, error = function(e) {
        list(ok = FALSE, message = conditionMessage(e))
    })

    c(
        list(
            batch_id = batch_id,
            indices = indices,
            worker = Sys.getpid(),
            elapsed = proc.time()[["elapsed"]] - started
        ),
        answer
    )
}


.null_disparity_run_batches <- function(prep, W, batches, workers,
                                         progress) {
    nsim <- ncol(W)
    draws <- matrix(
        NA_real_, nrow = nsim, ncol = length(prep$targets)
    )
    method_counts <- c(davies = 0L, imhof = 0L, degenerate = 0L)
    completed <- 0L

    receive <- function(results) {
        for (result in results) {
            if (!isTRUE(result$ok)) {
                stop(
                    sprintf(
                        "Null disparity batch %d failed on worker %s: %s",
                        result$batch_id, result$worker, result$message
                    ),
                    call. = FALSE
                )
            }
            draws[result$indices, ] <<- result$values
            method_counts <<- method_counts + result$methods
            completed <<- completed + length(result$indices)
            if (isTRUE(progress)) {
                message(sprintf(
                    "Null disparity: %d / %d simulations completed",
                    completed, nsim
                ))
            }
        }
    }

    if (workers == 1L) {
        for (batch_id in seq_along(batches)) {
            receive(list(.null_disparity_batch(
                batches[[batch_id]], batch_id, prep, W
            )))
        }
    } else {
        cluster <- parallel::makePSOCKcluster(workers)
        on.exit(parallel::stopCluster(cluster), add = TRUE)
        export_names <- c(
            "prep", "W", ".null_disparity_batch",
            ".null_disparity_parameters", ".null_disparity_probability",
            ".indefinite_quadratic_probability", ".clean_empvar_spectrum",
            ".quadratic_form_tail_davies", ".quadratic_form_tail_imhof"
        )
        parallel::clusterExport(
            cluster, export_names, envir = environment()
        )

        ## Dispatch a small wave at a time. parLapplyLB balances batches within
        ## each wave, while returning control often enough to report completed
        ## work before the full cluster computation has ended.
        wave_size <- max(workers, 2L * workers)
        wave_starts <- seq.int(
            1L, length(batches), by = wave_size
        )
        for (first in wave_starts) {
            ids <- seq.int(
                first, min(length(batches), first + wave_size - 1L)
            )
            tasks <- lapply(ids, function(id) {
                list(indices = batches[[id]], batch_id = id)
            })
            results <- parallel::parLapplyLB(
                cluster, tasks, function(task) {
                    .null_disparity_batch(
                        task$indices, task$batch_id, prep, W
                    )
                }
            )
            receive(results)
        }
    }

    if (completed != nsim) {
        stop(
            sprintf(
                "Internal error: completed %d simulations, expected %d.",
                completed, nsim
            ),
            call. = FALSE
        )
    }
    list(draws = draws, method_counts = method_counts)
}


.validate_null_disparity_args <- function(
    object, nsim, seed, workers, batch_size, alpha,
    keep_draws, progress, save_file
) {
    .validate_reconstruction_object(object)
    if (!requireNamespace("CompQuadForm", quietly = TRUE)) {
        stop(
            "Package 'CompQuadForm' is required for null disparity ",
            "calibration.",
            call. = FALSE
        )
    }
    scalar_integer <- function(x, name, positive = TRUE) {
        if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
            !is.finite(x) || x != as.integer(x) ||
            (positive && x <= 0)) {
            stop(name, " must be a strictly positive integer.",
                 call. = FALSE)
        }
        as.integer(x)
    }
    nsim <- scalar_integer(nsim, "nsim")
    workers <- scalar_integer(workers, "workers")
    if (!is.null(batch_size)) {
        batch_size <- scalar_integer(batch_size, "batch_size")
        if (batch_size > nsim) {
            stop("batch_size must not exceed nsim.", call. = FALSE)
        }
    }
    if (!is.null(seed)) {
        seed <- scalar_integer(seed, "seed", positive = FALSE)
    }
    if (!is.numeric(alpha) || length(alpha) != 1L ||
        !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
        stop("alpha must be a finite scalar strictly between 0 and 1.",
             call. = FALSE)
    }
    for (x in c("keep_draws", "progress")) {
        value <- get(x)
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop(x, " must be TRUE or FALSE.", call. = FALSE)
        }
    }
    if (!is.null(save_file) &&
        (!is.character(save_file) || length(save_file) != 1L ||
         is.na(save_file) || !nzchar(save_file))) {
        stop("save_file must be NULL or one non-empty path.",
             call. = FALSE)
    }
    if (!isTRUE(object$settings$disparity_level)) {
        stop(
            "object must have been computed with disparity_level = TRUE.",
            call. = FALSE
        )
    }
    variance <- object$data[
        object$data$quantity == "empirical_variance", , drop = FALSE
    ]
    required <- c("time", "clade", "disparity_level")
    missing <- setdiff(required, names(variance))
    if (nrow(variance) == 0L || length(missing) > 0L) {
        stop(
            "object does not contain the required empirical-variance ",
            "disparity rows.",
            call. = FALSE
        )
    }
    if (is.null(object$settings$times) ||
        length(object$settings$times) == 0L ||
        is.null(object$clades) || length(object$clades) == 0L) {
        stop("object does not contain the required times and clades.",
             call. = FALSE)
    }
    if (anyNA(match(variance$time, object$settings$times))) {
        stop(
            "Empirical-variance rows contain times absent from ",
            "object$settings$times.",
            call. = FALSE
        )
    }
    list(
        nsim = nsim, seed = seed, workers = workers,
        batch_size = batch_size, variance = variance
    )
}


#' Empirical pointwise null distribution of the disparity level
#'
#' Simulate Brownian tip traits on the phylogeny stored in an existing
#' reconstruction and recompute the disparity level at exactly the same times
#' and for exactly the same clades. The observed reconstruction must therefore
#' have been created with `disparity_level = TRUE`.
#'
#' Only tip contrasts are simulated; ancestral states are not required. For
#' each simulation the package reproduces its REML estimate of the Brownian
#' variance, namely the mean squared whitened contrast. Translation and scale
#' invariance allow the root value and generating Brownian variance to be set
#' to zero and one. The same simulated tip contrasts are used for every time
#' and clade within a repetition.
#'
#' Covariance matrices, conditional operators, and spectral decompositions
#' independent of simulated values are computed once. With `workers = 1L`,
#' batches are evaluated sequentially. Larger values create a PSOCK cluster;
#' fork-based parallelism is deliberately not used. Gaussian variables are
#' generated in the main R process before batching, so a fixed `seed` produces
#' identical results across worker counts, execution orders, and batch sizes.
#'
#' The returned lower and upper limits are pointwise null quantiles. Likewise,
#' `status` says only whether the observed value is below, within, or above
#' this pointwise envelope. These results do not provide simultaneous
#' calibration or a correction for comparisons across time.
#'
#' Runtime is approximately proportional to the number of simulations, times,
#' and clades because every valid combination requires an exact Davies
#' calculation, with Imhof as the existing deterministic fallback. When
#' `keep_draws = TRUE`, the retained double-precision matrix uses approximately
#' `8 * nsim * nrow(summary)` bytes, in addition to temporary storage.
#'
#' @param object An `empirical_moment_reconstruction` computed with
#'   `disparity_level = TRUE`.
#' @param nsim Strictly positive number of Brownian null simulations.
#' @param seed `NULL`, or one integer used to initialize tip-contrast
#'   simulation.
#' @param workers Strictly positive number of R processes. One selects the
#'   sequential backend; larger values select PSOCK.
#' @param batch_size `NULL` for an automatic batch size, or a strictly positive
#'   integer no larger than `nsim`.
#' @param alpha Pointwise envelope error probability in `(0, 1)`.
#' @param keep_draws Retain the `nsim` by target matrix of null disparity
#'   levels.
#' @param progress Display the number of simulations returned by completed
#'   batches.
#' @param save_file `NULL`, or a path at which to save the final object with
#'   [saveRDS()]. A parent directory is created when necessary. An existing
#'   file is overwritten with a warning.
#'
#' @return An object of class `null_disparity` containing observed rows,
#'   pointwise summaries, analysis metadata, runtime diagnostics, numerical
#'   method counts, and optionally raw null draws.
#'
#' @examples
#' tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
#' trait <- c(a = 1, b = 2, c = 3, d = 4)
#' observed <- reconstruct_empirical_variance(
#'     tree, trait, times = c(0.5, 1, 1.5),
#'     disparity_level = TRUE
#' )
#' null <- null_disparity_level(
#'     observed, nsim = 4L, seed = 123L, progress = FALSE
#' )
#' null
#'
#' \dontrun{
#' published <- null_disparity_level(
#'     observed, nsim = 20000L, seed = 20260729L,
#'     workers = 4L, keep_draws = TRUE,
#'     save_file = "null-disparity-20000.rds"
#' )
#' }
#'
#' @export
null_disparity_level <- function(
    object,
    nsim = 1000L,
    seed = NULL,
    workers = 1L,
    batch_size = NULL,
    alpha = 0.05,
    keep_draws = FALSE,
    progress = interactive(),
    save_file = NULL
) {
    call <- match.call()
    checked <- .validate_null_disparity_args(
        object, nsim, seed, workers, batch_size, alpha,
        keep_draws, progress, save_file
    )
    nsim <- checked$nsim
    seed <- checked$seed
    workers <- checked$workers
    observed <- checked$variance
    if (is.null(batch_size)) {
        batch_size <- max(
            1L, min(nsim, ceiling(nsim / max(1L, 4L * workers)))
        )
    } else {
        batch_size <- checked$batch_size
    }
    batches <- split(
        seq_len(nsim),
        ceiling(seq_len(nsim) / batch_size)
    )

    total_start <- proc.time()[["elapsed"]]
    prep_start <- proc.time()[["elapsed"]]
    prep <- .prepare_null_disparity(object, observed)
    preparation_seconds <- proc.time()[["elapsed"]] - prep_start

    simulation_start <- proc.time()[["elapsed"]]
    if (!is.null(seed)) {
        set.seed(seed)
    }
    Z <- matrix(
        stats::rnorm(prep$contrast_dimension * nsim),
        nrow = prep$contrast_dimension,
        ncol = nsim
    )
    simulation_seconds <- proc.time()[["elapsed"]] - simulation_start

    reml_start <- proc.time()[["elapsed"]]
    sigma2_reml <- colSums(Z^2) / prep$contrast_dimension
    W <- sweep(Z, 2L, sqrt(sigma2_reml), `/`)
    rm(Z)
    reml_seconds <- proc.time()[["elapsed"]] - reml_start

    evaluation_start <- proc.time()[["elapsed"]]
    evaluated <- .null_disparity_run_batches(
        prep, W, batches, workers, progress
    )
    evaluation_seconds <- proc.time()[["elapsed"]] - evaluation_start
    draws <- evaluated$draws

    observed_values <- observed$disparity_level
    valid <- is.finite(observed_values)
    lower <- upper <- null_median <- null_mean <- null_sd <-
        rep(NA_real_, length(observed_values))
    if (any(valid)) {
        valid_draws <- draws[, valid, drop = FALSE]
        lower[valid] <- apply(
            valid_draws, 2L, stats::quantile, probs = alpha / 2,
            names = FALSE, na.rm = TRUE
        )
        upper[valid] <- apply(
            valid_draws, 2L, stats::quantile,
            probs = 1 - alpha / 2,
            names = FALSE, na.rm = TRUE
        )
        null_median[valid] <- apply(
            valid_draws, 2L, stats::median, na.rm = TRUE
        )
        null_mean[valid] <- colMeans(valid_draws, na.rm = TRUE)
        null_sd[valid] <- apply(
            valid_draws, 2L, stats::sd, na.rm = TRUE
        )
    }
    p_lower <- vapply(seq_along(observed_values), function(j) {
        if (!is.finite(observed_values[[j]])) return(NA_real_)
        (1 + sum(draws[, j] <= observed_values[[j]], na.rm = TRUE)) /
            (nsim + 1)
    }, numeric(1))
    p_upper <- vapply(seq_along(observed_values), function(j) {
        if (!is.finite(observed_values[[j]])) return(NA_real_)
        (1 + sum(draws[, j] >= observed_values[[j]], na.rm = TRUE)) /
            (nsim + 1)
    }, numeric(1))
    p_two_sided <- pmin(1, 2 * pmin(p_lower, p_upper))
    status <- ifelse(
        observed_values < lower, "below",
        ifelse(observed_values > upper, "above", "within")
    )
    status[!is.finite(observed_values)] <- NA_character_

    summary_table <- data.frame(
        time = observed$time,
        clade = observed$clade,
        observed = observed_values,
        null_mean = null_mean,
        null_median = null_median,
        null_sd = null_sd,
        lower = lower,
        upper = upper,
        p_lower = p_lower,
        p_upper = p_upper,
        p_two_sided = p_two_sided,
        status = factor(
            status, levels = c("below", "within", "above")
        ),
        stringsAsFactors = FALSE
    )
    invalid <- !valid
    summary_table[invalid, 4:11] <- NA

    runtime <- list(
        preparation = preparation_seconds,
        simulation = simulation_seconds,
        reml = reml_seconds,
        evaluation = evaluation_seconds,
        total = proc.time()[["elapsed"]] - total_start,
        units = "seconds"
    )
    result <- structure(
        list(
            observed = observed,
            summary = summary_table,
            times = prep$times,
            clades = prep$clades,
            nsim = nsim,
            seed = seed,
            alpha = alpha,
            workers = workers,
            batch_size = batch_size,
            call = call,
            runtime = runtime,
            method = list(
                model = "Brownian",
                variance_estimation = "REML from whitened contrasts",
                probability = "Davies with Imhof fallback",
                backend = if (workers == 1L) "sequential" else "PSOCK",
                method_counts = evaluated$method_counts
            ),
            draws = if (isTRUE(keep_draws)) draws else NULL
        ),
        class = "null_disparity"
    )

    if (!is.null(save_file)) {
        parent <- dirname(save_file)
        if (!dir.exists(parent)) {
            dir.create(parent, recursive = TRUE, showWarnings = FALSE)
        }
        if (file.exists(save_file)) {
            warning("Overwriting existing save_file: ", save_file,
                    call. = FALSE)
        }
        saveRDS(result, save_file)
    }
    result
}


#' Print a null-disparity calibration
#'
#' @param x A `null_disparity` object.
#' @param ... Additional arguments, currently ignored.
#'
#' @return `x`, invisibly.
#' @export
print.null_disparity <- function(x, ...) {
    cat("<null_disparity>\n")
    cat("  simulations: ", x$nsim, "\n", sep = "")
    cat("  times: ", length(x$times), "\n", sep = "")
    cat("  clades: ", length(x$clades), "\n", sep = "")
    cat("  alpha: ", format(x$alpha), "\n", sep = "")
    cat("  backend: ", x$method$backend, " (", x$workers,
        " worker", if (x$workers == 1L) "" else "s", ")\n", sep = "")
    cat("  runtime: ", format(x$runtime$total, digits = 4L),
        " seconds\n", sep = "")
    cat("  raw draws: ", if (is.null(x$draws)) "not retained" else "retained",
        "\n", sep = "")
    invisible(x)
}


#' Extract the null-disparity summary table
#'
#' @param object A `null_disparity` object.
#' @param ... Additional arguments, currently ignored.
#'
#' @return The pointwise summary data frame stored in `object$summary`.
#' @export
summary.null_disparity <- function(object, ...) {
    object$summary
}
