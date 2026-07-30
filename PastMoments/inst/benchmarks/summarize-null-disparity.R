#!/usr/bin/env Rscript

## Summarize nested Monte-Carlo samples produced by
## null-disparity-benchmark.R. Run from the repository root after the main
## 20,000-draw run and (optionally) an independent 5,000-draw run.

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[[1L]] else
    "PastMoments/inst/benchmarks/results"
main_file <- file.path(
    results_dir, "mammals_n20000_seed20260729_draws.rds"
)
extra_file <- file.path(
    results_dir, "mammals_n5000_seed20260730_draws.rds"
)
if (!file.exists(main_file)) stop("Missing ", main_file)

main <- readRDS(main_file)
probs <- c(0.025, 0.05, 0.5, 0.95, 0.975)
sample_sizes <- c(5000L, 10000L, 20000L)

curve <- function(x, n) {
    vapply(probs, function(p) {
        apply(
            x[seq_len(n), , drop = FALSE], 2L, stats::quantile,
            probs = p, names = FALSE, na.rm = TRUE
        )
    }, numeric(ncol(x)))
}
curves <- setNames(lapply(sample_sizes, function(n) {
    curve(main$disparity, n)
}), as.character(sample_sizes))

nested_quantiles <- do.call(rbind, lapply(names(curves), function(n) {
    q <- curves[[n]]
    do.call(rbind, lapply(seq_along(probs), function(j) {
        data.frame(
            nsim = as.integer(n), time = main$times,
            clade = "all", probability = probs[[j]], estimate = q[, j]
        )
    }))
}))
utils::write.csv(
    nested_quantiles, file.path(results_dir, "nested_quantile_curves.csv"),
    row.names = FALSE
)

pairs <- list(c(5000L, 10000L), c(10000L, 20000L))
convergence <- do.call(rbind, lapply(pairs, function(pair) {
    a <- curves[[as.character(pair[[1L]])]]
    b <- curves[[as.character(pair[[2L]])]]
    do.call(rbind, lapply(seq_along(probs), function(j) {
        delta <- abs(a[, j] - b[, j])
        imax <- which.max(delta)
        data.frame(
            nsim_1 = pair[[1L]], nsim_2 = pair[[2L]],
            quantile = probs[[j]],
            median_abs_diff = stats::median(delta),
            max_abs_diff = delta[[imax]],
            time_at_max = main$times[[imax]]
        )
    }))
}))
utils::write.csv(
    convergence, file.path(results_dir, "nested_convergence.csv"),
    row.names = FALSE
)

overall <- do.call(rbind, lapply(pairs, function(pair) {
    delta <- abs(
        curves[[as.character(pair[[1L]])]] -
        curves[[as.character(pair[[2L]])]]
    )
    pos <- arrayInd(which.max(delta), dim(delta))
    data.frame(
        nsim_1 = pair[[1L]], nsim_2 = pair[[2L]],
        median_abs_diff = stats::median(delta),
        max_abs_diff = max(delta),
        quantile_at_max = probs[[pos[[2L]]]],
        time_at_max = main$times[[pos[[1L]]]]
    )
}))
utils::write.csv(
    overall, file.path(results_dir, "nested_convergence_overall.csv"),
    row.names = FALSE
)

## Four independent 5,000-draw blocks from the main iid stream; add the first
## 5,000 draws from an independently seeded run when available.
blocks <- lapply(0:3, function(k) {
    main$disparity[(5000L * k + 1L):(5000L * (k + 1L)), , drop = FALSE]
})
rep_labels <- paste0("seed20260729_block", 1:4)
if (file.exists(extra_file)) {
    extra <- readRDS(extra_file)
    blocks[[5L]] <- extra$disparity[seq_len(5000L), , drop = FALSE]
    rep_labels[[5L]] <- "seed20260730"
}
rep_curves <- lapply(blocks, function(x) curve(x, 5000L))
rep_array <- simplify2array(rep_curves)

repeatability <- do.call(rbind, lapply(seq_along(probs), function(j) {
    values <- rep_array[, j, , drop = FALSE]
    dim(values) <- c(length(main$times), length(blocks))
    point_sd <- apply(values, 1L, stats::sd)
    point_range <- apply(values, 1L, function(z) diff(range(z)))
    i_sd <- which.max(point_sd)
    i_range <- which.max(point_range)
    data.frame(
        nsim = 5000L, quantile = probs[[j]],
        n_replications = length(blocks),
        median_sd = stats::median(point_sd),
        max_sd = point_sd[[i_sd]],
        time_at_max_sd = main$times[[i_sd]],
        median_range = stats::median(point_range),
        max_range = point_range[[i_range]],
        time_at_max_range = main$times[[i_range]]
    )
}))
utils::write.csv(
    repeatability, file.path(results_dir, "repeatability_5000.csv"),
    row.names = FALSE
)

rep_long <- do.call(rbind, lapply(seq_along(rep_curves), function(r) {
    do.call(rbind, lapply(seq_along(probs), function(j) {
        data.frame(
            replication = rep_labels[[r]], nsim = 5000L,
            time = main$times, quantile = probs[[j]],
            estimate = rep_curves[[r]][, j]
        )
    }))
}))
utils::write.csv(
    rep_long, file.path(results_dir, "repeatability_5000_curves.csv"),
    row.names = FALSE
)

png_file <- file.path(results_dir, "nested_95pct_quantile_curves.png")
grDevices::png(png_file, width = 1800, height = 900, res = 160)
oldpar <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2, 1))
cols <- c("#0072B2", "#D55E00", "#009E73")
for (jj in c(1L, 5L)) {
    graphics::matplot(
        main$times,
        do.call(cbind, lapply(curves, function(z) z[, jj])),
        type = "l", lty = 1L, lwd = c(1.2, 1.4, 1.8), col = cols,
        xlab = "Time from root", ylab = "Null disparity-level quantile",
        main = paste0("q = ", probs[[jj]])
    )
    graphics::legend(
        "topright", legend = names(curves), col = cols, lty = 1L,
        lwd = c(1.2, 1.4, 1.8), title = "nsim", bty = "n"
    )
}
graphics::par(oldpar)
grDevices::dev.off()

print(overall)
print(convergence)
print(repeatability)
