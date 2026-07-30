#!/usr/bin/env Rscript

## Numerical feasibility benchmark for the pointwise null distribution of the
## disparity level. This script is deliberately independent of the public API.
##
## From the repository root:
##   Rscript PastMoments/inst/benchmarks/null-disparity-benchmark.R \
##     --nsim=1000 --seed=20260729

options(stringsAsFactors = FALSE)

parse_args <- function(x) {
    out <- list(
        nsim = 1000L,
        seed = 20260729L,
        n_times = 2000L,
        batch_size = 250L,
        workers = 4L,
        output_dir = "PastMoments/inst/benchmarks/results",
        validate_n = 12L,
        save_draws = TRUE
    )
    for (arg in x) {
        bits <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1L]]
        if (length(bits) != 2L || !bits[[1L]] %in% names(out)) {
            stop("Unknown argument: ", arg)
        }
        key <- bits[[1L]]
        value <- bits[[2L]]
        if (is.logical(out[[key]])) {
            out[[key]] <- tolower(value) %in% c("true", "yes", "1")
        } else if (is.integer(out[[key]])) {
            out[[key]] <- as.integer(value)
        } else {
            out[[key]] <- value
        }
    }
    out
}

elapsed <- function(expr) {
    gc()
    start <- proc.time()[["elapsed"]]
    value <- force(expr)
    list(value = value, seconds = proc.time()[["elapsed"]] - start)
}

repo_root <- normalizePath(".", mustWork = TRUE)
package_root <- file.path(repo_root, "PastMoments")
data_root <- file.path(repo_root, "mammal")
if (!file.exists(file.path(package_root, "DESCRIPTION")) ||
    !file.exists(file.path(data_root, "mammal.phy"))) {
    stop("Run this script from the repository root.")
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(args$output_dir, recursive = TRUE, showWarnings = FALSE)

## Load the development sources without installing or changing the namespace.
for (f in c(
    "utils.R", "brownian.R", "quadratic-forms.R", "brownian-reference.R",
    "reconstruction-engine.R", "reconstruction-object.R", "reconstruct.R"
)) {
    sys.source(file.path(package_root, "R", f), envir = .GlobalEnv)
}

load_mammals <- function() {
    tree0 <- ape::read.tree(file.path(data_root, "mammal.phy"))
    traits0 <- utils::read.csv(file.path(data_root, "mammal_mass.csv"))
    prepared <- prepare_tree_trait(
        tree0, traits0, trait_col = "mean", taxa_col = "Taxon"
    )
    depths <- .compute_node_depths(prepared$tree)
    tip_depths <- depths[seq_along(prepared$tree$tip.label)]
    extant <- which(tip_depths > max(depths) - 1e-4)
    tree <- make_tips_contemporaneous(
        prepared$tree, prepared$tree$tip.label[extant]
    )
    list(tree = tree, trait = prepared$trait, n_extant = length(extant))
}

## Geometry corresponding to .compute_active_conditional(), with MXY retained.
active_geometry <- function(tree, setup, active_edges, time) {
    n <- length(active_edges)
    retree <- setup$retree
    dt <- setup$depths_tree
    dr <- setup$depths_retree
    mr <- setup$mrca_retree
    x_depth <- numeric(n)
    for (i in seq_along(active_edges)) {
        e <- active_edges[[i]]
        if (retree$edge[e, 2] == tree$edge[e, 2]) {
            x_depth[i] <- dr[retree$edge[e, 1]] +
                time - dt[tree$edge[e, 1]]
        } else {
            x_depth[i] <- dr[retree$edge[e, 1]] -
                time + dt[tree$edge[e, 2]]
        }
    }
    children <- retree$edge[active_edges, 2]
    mxx_id <- mr[children, children, drop = FALSE]
    MXX <- matrix(dr[mxx_id], n, n)
    by_row <- matrix(children, n, n)
    xd <- matrix(x_depth, n, n)
    rows <- mxx_id == by_row
    cols <- mxx_id == t(by_row)
    MXX[rows] <- xd[rows]
    MXX[cols] <- t(xd)[cols]

    tips <- seq_len(setup$n_tips_retree)
    mxy_id <- mr[children, tips, drop = FALSE]
    MXY <- matrix(dr[mxy_id], n, setup$n_tips_retree)
    ancestor <- mxy_id == matrix(children, n, setup$n_tips_retree)
    xdm <- matrix(x_depth, n, setup$n_tips_retree)
    MXY[ancestor] <- xdm[ancestor]
    Z <- forwardsolve(t(setup$UYY), t(MXY))
    C0 <- (MXX - crossprod(Z))
    C0 <- (C0 + t(C0)) / 2
    list(MXX = (MXX + t(MXX)) / 2, MXY = MXY, C0 = C0)
}

## Data-independent part of .empvar_decomposition(), plus the linear maps
## from whitened REML contrasts to eta and to any deterministic residual.
prepare_target <- function(geometry, UYY, tol = 1e-12) {
    m <- nrow(geometry$C0)
    G <- geometry$MXY %*% backsolve(UYY, diag(ncol(UYY)))
    G <- sweep(G, 2L, colMeans(G), "-")
    ec <- eigen(geometry$C0, symmetric = TRUE)
    tol_C <- tol * max(1, max(abs(ec$values)))
    keep_C <- ec$values > tol_C
    if (m <= 1L || !any(keep_C)) {
        lambda <- numeric(0)
        eta_map <- matrix(0, 0L, ncol(G))
        residual_map <- G
    } else {
        L <- sweep(
            ec$vectors[, keep_C, drop = FALSE], 2L,
            sqrt(ec$values[keep_C]), "*"
        )
        A <- sweep(L, 2L, colMeans(L), "-")
        sA <- svd(A, nu = min(dim(A)), nv = 0L)
        keep_d <- sA$d > sqrt(tol * max(1, max(sA$d)^2))
        if (!any(keep_d)) {
            lambda <- numeric(0)
            eta_map <- matrix(0, 0L, ncol(G))
            residual_map <- G
        } else {
            d <- sA$d[keep_d]
            U <- sA$u[, keep_d, drop = FALSE]
            lambda <- d^2
            eta_map <- sweep(crossprod(U, G), 1L, d, "/")
            residual_map <- G - U %*% crossprod(U, G)
            if (sqrt(sum(residual_map^2)) <=
                1e-9 * max(1, sqrt(sum(G^2)))) {
                residual_map <- matrix(0, 0L, ncol(G))
            }
        }
    }
    udec <- .empvar_decomposition(
        rep(0, m), geometry$MXX, tol = tol
    )
    uspec <- .empvar_spectral_representation(udec, sigma2 = 1)
    list(
        n_lineages = m,
        conditional_weights = lambda,
        eta_map = eta_map,
        residual_map = residual_map,
        unconditional_weights = uspec$weights,
        unconditional_shift = uspec$shift
    )
}

prepare_benchmark <- function(tree, trait, n_times, tol = 1e-12) {
    setup <- .prepare_reml_setup(tree, trait, sigma2 = NULL)
    times <- .prepare_times(setup$total_depth, NULL, n_times)
    pd <- setup$depths_tree[tree$edge[, 1]]
    cd <- setup$depths_tree[tree$edge[, 2]]
    targets <- vector("list", length(times))
    for (k in seq_along(times)) {
        edges <- which(pd < times[[k]] & cd >= times[[k]])
        geom <- active_geometry(tree, setup, edges, times[[k]])
        targets[[k]] <- prepare_target(geom, setup$UYY, tol)
    }
    list(
        times = times,
        targets = targets,
        UYY = setup$UYY,
        MYY = setup$MYY,
        contrast_dimension = setup$n_tips_retree,
        total_depth = setup$total_depth
    )
}

simulate_whitened <- function(nsim, dimension, seed) {
    set.seed(seed)
    matrix(stats::rnorm(dimension * nsim), dimension, nsim)
}

normalize_reml <- function(Z) {
    sigma2 <- colSums(Z^2) / nrow(Z)
    list(
        direction = sweep(Z, 2L, sqrt(sigma2), "/"),
        sigma2 = sigma2
    )
}

conditional_parameters <- function(target, W) {
    eta <- if (nrow(target$eta_map)) {
        target$eta_map %*% W
    } else {
        matrix(0, 0L, ncol(W))
    }
    shift <- if (nrow(target$residual_map)) {
        colSums((target$residual_map %*% W)^2)
    } else {
        rep(0, ncol(W))
    }
    list(ncp = eta^2, shift = shift)
}

probability_one <- function(target, ncp, shift) {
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

evaluate_batch <- function(prep, W) {
    out <- matrix(NA_real_, nrow = ncol(W), ncol = length(prep$targets))
    method_counts <- c(davies = 0L, imhof = 0L, degenerate = 0L)
    for (k in seq_along(prep$targets)) {
        target <- prep$targets[[k]]
        pars <- conditional_parameters(target, W)
        for (b in seq_len(ncol(W))) {
            ans <- probability_one(target, pars$ncp[, b], pars$shift[[b]])
            out[b, k] <- ans$probability
            method_counts[[ans$method]] <- method_counts[[ans$method]] + 1L
        }
    }
    list(disparity = out, method_counts = method_counts)
}

evaluate_all <- function(prep, W, batch_size, workers = 1L) {
    ans <- matrix(NA_real_, nrow = ncol(W), ncol = length(prep$targets))
    counts <- c(davies = 0L, imhof = 0L, degenerate = 0L)
    starts <- seq.int(1L, ncol(W), by = batch_size)
    run_one <- function(first) {
        last <- min(ncol(W), first + batch_size - 1L)
        started <- proc.time()[["elapsed"]]
        got <- evaluate_batch(prep, W[, first:last, drop = FALSE])
        list(
            first = first, last = last, result = got,
            pid = Sys.getpid(),
            elapsed = proc.time()[["elapsed"]] - started
        )
    }
    batches <- if (workers > 1L) {
        cluster <- parallel::makeCluster(workers)
        on.exit(parallel::stopCluster(cluster), add = TRUE)
        parallel::clusterExport(
            cluster,
            c(
                "prep", "W", "batch_size", "evaluate_batch",
                "conditional_parameters", "probability_one",
                ".indefinite_quadratic_probability",
                ".clean_empvar_spectrum", ".quadratic_form_tail_davies",
                ".quadratic_form_tail_imhof"
            ),
            envir = environment()
        )
        parallel::parLapply(cluster, starts, function(first) {
            last <- min(ncol(W), first + batch_size - 1L)
            started <- proc.time()[["elapsed"]]
            got <- evaluate_batch(prep, W[, first:last, drop = FALSE])
            list(
                first = first, last = last, result = got,
                pid = Sys.getpid(),
                elapsed = proc.time()[["elapsed"]] - started
            )
        })
    } else {
        lapply(starts, run_one)
    }
    completed <- 0L
    batch_diagnostics <- vector("list", length(batches))
    for (i in seq_along(batches)) {
        batch <- batches[[i]]
        ans[batch$first:batch$last, ] <- batch$result$disparity
        counts <- counts + batch$result$method_counts
        completed <- completed + batch$last - batch$first + 1L
        batch_diagnostics[[i]] <- data.frame(
            first = batch$first, last = batch$last,
            n_simulations = batch$last - batch$first + 1L,
            pid = batch$pid, elapsed_seconds = batch$elapsed
        )
        message(sprintf(
            "progress: %d / %d simulations completed (last batch %d--%d)",
            completed, ncol(W), batch$first, batch$last
        ))
    }
    stopifnot(completed == ncol(W))
    list(
        disparity = ans, method_counts = counts,
        completed = completed,
        batch_diagnostics = do.call(rbind, batch_diagnostics)
    )
}

## Validate scale/translation invariance and the whitened-contrast shortcut
## against the public implementation on a small time subset.
validate_shortcuts <- function(dat, prep, Z, n_validate) {
    idx_time <- unique(round(seq(1, length(prep$times), length.out = 8L)))
    n_validate <- min(n_validate, ncol(Z))
    errors <- matrix(NA_real_, n_validate, length(idx_time))
    scale_errors <- matrix(NA_real_, n_validate, length(idx_time))
    for (b in seq_len(n_validate)) {
        x <- as.vector(t(prep$UYY) %*% Z[, b])
        y <- c(x, 0)
        names(y) <- dat$tree$tip.label
        reference <- reconstruct_empirical_variance(
            dat$tree, y, times = prep$times[idx_time], sigma2 = NULL,
            probs = NULL, disparity_level = TRUE
        )$data$disparity_level
        W <- normalize_reml(matrix(Z[, b], ncol = 1L))$direction
        optimized <- vapply(prep$targets[idx_time], function(target) {
            pars <- conditional_parameters(target, W)
            probability_one(target, pars$ncp[, 1L], pars$shift[[1L]])$probability
        }, numeric(1))
        shifted_scaled <- reconstruct_empirical_variance(
            dat$tree, 7.25 + 3.5 * y, times = prep$times[idx_time],
            sigma2 = NULL, probs = NULL, disparity_level = TRUE
        )$data$disparity_level
        errors[b, ] <- abs(reference - optimized)
        scale_errors[b, ] <- abs(reference - shifted_scaled)
    }
    data.frame(
        comparison = c("public_vs_whitened", "translation_and_scale"),
        median_abs_error = c(stats::median(errors), stats::median(scale_errors)),
        max_abs_error = c(max(errors), max(scale_errors))
    )
}

dat <- load_mammals()

prep_timing <- elapsed(
    prepare_benchmark(dat$tree, dat$trait, args$n_times)
)
prep <- prep_timing$value

sim_timing <- elapsed(
    simulate_whitened(args$nsim, prep$contrast_dimension, args$seed)
)
Z <- sim_timing$value
reml_timing <- elapsed(normalize_reml(Z))
normalized <- reml_timing$value
W <- normalized$direction

validation <- validate_shortcuts(dat, prep, Z, args$validate_n)
if (max(validation$max_abs_error) > 2e-5) {
    stop("Shortcut validation failed; maximum error = ",
         max(validation$max_abs_error))
}

## Time the data-dependent conditional parameters separately. The exact
## probability phase below recomputes them, so this diagnostic is not added to
## the end-to-end total.
conditional_timing <- elapsed({
    checksum <- 0
    starts <- seq.int(1L, ncol(W), by = args$batch_size)
    for (first in starts) {
        last <- min(ncol(W), first + args$batch_size - 1L)
        WB <- W[, first:last, drop = FALSE]
        for (target in prep$targets) {
            pars <- conditional_parameters(target, WB)
            checksum <- checksum + sum(pars$ncp) + sum(pars$shift)
        }
    }
    checksum
})

kernel_timing <- elapsed(evaluate_all(
    prep, W, args$batch_size, workers = args$workers
))
kernel <- kernel_timing$value
probability_seconds <- max(
    0, kernel_timing$seconds - conditional_timing$seconds
)
total_seconds <- prep_timing$seconds + sim_timing$seconds +
    reml_timing$seconds + kernel_timing$seconds

timings <- data.frame(
    component = c(
        "preparation", "tip_contrast_simulation", "REML",
        "conditional_parameters", "superiority_probabilities",
        "simulation_kernel", "total_including_preparation"
    ),
    seconds = c(
        prep_timing$seconds, sim_timing$seconds, reml_timing$seconds,
        conditional_timing$seconds, probability_seconds,
        kernel_timing$seconds, total_seconds
    )
)

quantile_probs <- c(0.025, 0.05, 0.5, 0.95, 0.975)
quantiles <- do.call(rbind, lapply(
    quantile_probs,
    function(p) data.frame(
        time = prep$times,
        clade = "all",
        probability = p,
        estimate = apply(
            kernel$disparity, 2L, stats::quantile,
            probs = p, names = FALSE, na.rm = TRUE
        )
    )
))

machine <- data.frame(
    field = c(
        "date", "R", "platform", "OS", "BLAS", "n_tips", "n_extant",
        "n_clades", "n_times", "contrast_dimension", "seed", "nsim", "workers"
    ),
    value = c(
        as.character(Sys.time()), R.version.string, R.version$platform,
        paste(Sys.info()[c("sysname", "release", "machine")], collapse = " "),
        extSoftVersion()[["BLAS"]], length(dat$tree$tip.label), dat$n_extant,
        1L, length(prep$times), prep$contrast_dimension, args$seed, args$nsim,
        args$workers
    )
)

tag <- sprintf("mammals_n%d_seed%d", args$nsim, args$seed)
utils::write.csv(
    timings, file.path(args$output_dir, paste0(tag, "_timings.csv")),
    row.names = FALSE
)
utils::write.csv(
    validation, file.path(args$output_dir, paste0(tag, "_validation.csv")),
    row.names = FALSE
)
utils::write.csv(
    quantiles, file.path(args$output_dir, paste0(tag, "_quantiles.csv")),
    row.names = FALSE
)
utils::write.csv(
    machine, file.path(args$output_dir, paste0(tag, "_machine.csv")),
    row.names = FALSE
)
utils::write.csv(
    data.frame(method = names(kernel$method_counts),
               count = unname(kernel$method_counts)),
    file.path(args$output_dir, paste0(tag, "_methods.csv")),
    row.names = FALSE
)
utils::write.csv(
    kernel$batch_diagnostics,
    file.path(args$output_dir, paste0(tag, "_batches.csv")),
    row.names = FALSE
)
if (isTRUE(args$save_draws)) {
    saveRDS(
        list(
            disparity = kernel$disparity,
            times = prep$times,
            seed = args$seed,
            sigma2_reml = normalized$sigma2
        ),
        file.path(args$output_dir, paste0(tag, "_draws.rds")),
        compress = FALSE
    )
}

print(machine)
print(timings)
print(validation)
print(kernel$method_counts)
cat("Total simulations completed:", kernel$completed, "\n")
print(kernel$batch_diagnostics)
