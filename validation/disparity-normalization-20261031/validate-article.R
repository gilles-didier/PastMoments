# Run from the repository root with Rscript --vanilla.
# Reads the article inputs; writes only to this validation directory.
output <- 'validation/disparity-normalization-20261031'
data_root <- '/home/gilles/Dropbox/EmpiricalMomentsReconstruction/data'
engine <- new.env(parent = globalenv())
for (file in list.files('PastMoments/R', full.names = TRUE, pattern = '[.]R$')) {
    sys.source(file, envir = engine)
}
old <- new.env(parent = engine)
sys.source(file.path(output, 'baseline-brownian-reference.R'), envir = old)
fixed_probability <- engine$.indefinite_quadratic_probability
old_probability <- old$.indefinite_quadratic_probability

# Extract only the two clade definitions, without executing the installations,
# setwd(), expensive quantiles, or figure writes in scriptFigures.R.
definitions <- new.env(parent = globalenv())
for (expr in parse('scriptFigures.R')) {
    if (is.call(expr) && is.symbol(expr[[1L]]) &&
        as.character(expr[[1L]]) %in% c('<-', '=') &&
        is.symbol(expr[[2L]]) &&
        as.character(expr[[2L]]) %in% c('clades', 'clades_coarse')) {
        eval(expr, envir = definitions)
    }
}
whale_data <- new.env()
utils::data('whales', package = 'geiger', envir = whale_data)
w <- engine$prepare_tree_trait(whale_data$whales$phy, whale_data$whales$dat[, 2])
w$tree <- engine$make_tips_contemporaneous(w$tree, w$tree$tip.label)
m <- engine$prepare_tree_trait(
    ape::read.tree(file.path(data_root, 'mammal/mammal.phy')),
    read.csv(file.path(data_root, 'mammal/mammal_mass.csv')),
    trait_col = 'mean', taxa_col = 'Taxon'
)
depths <- engine$compute_node_depths(m$tree)
m$tree <- engine$make_tips_contemporaneous(
    m$tree, m$tree$tip.label[which(
        depths[seq_along(m$tree$tip.label)] > max(depths) - 0.0001
    )]
)
cases <- list(
    cetacea_all = c(w, list(clades = NULL, mean_probs = c(.25, .75))),
    cetacea_clades = c(w, list(clades = definitions$clades_coarse,
                              mean_probs = c(.25, .5, .75))),
    mammals_all = c(m, list(clades = NULL, mean_probs = c(.25, .75)))
)
saveRDS(cases, file.path(output, 'article-inputs.rds'))
writeLines(capture.output(sessionInfo()), file.path(output, 'session-info.txt'))
write.csv(tools::md5sum(c(
    'scriptFigures.R', file.path(data_root, 'mammal/mammal.phy'),
    file.path(data_root, 'mammal/mammal_mass.csv'),
    'PastMoments/R/brownian-reference.R',
    file.path(output, 'baseline-brownian-reference.R')
)), file.path(output, 'input-checksums.csv'))

warnings_seen <- character()
quiet_evaluate <- function(fun, args) {
    withCallingHandlers(do.call(fun, args), warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart('muffleWarning')
    })
}
rescale_args <- function(args, scale) {
    for (nm in c('conditional_weights', 'unconditional_weights',
                 'conditional_shift', 'unconditional_shift')) {
        if (!is.null(args[[nm]])) args[[nm]] <- args[[nm]] * scale
    }
    args
}
summaries <- list()
mc_tables <- list()
for (name in names(cases)) {
    case <- cases[[name]]
    cat('Starting', name, 'with', length(case$tree$tip.label), 'tips\n')
    flush.console()
    comparisons <- list()
    spectra <- list()
    engine$.indefinite_quadratic_probability <- function(...) {
        args <- list(...)
        before <- quiet_evaluate(old_probability, args)
        after <- quiet_evaluate(fixed_probability, args)
        small <- quiet_evaluate(fixed_probability, rescale_args(args, 1e-14))
        large <- quiet_evaluate(fixed_probability, rescale_args(args, 1e14))
        i <- length(comparisons) + 1L
        comparisons[[i]] <<- data.frame(
            before = before$probability, after = after$probability,
            small_units = small$probability, large_units = large$probability,
            before_method = before$method, after_method = after$method,
            before_converged = before$convergence,
            after_converged = after$convergence
        )
        spectra[[i]] <<- args
        if (i %% 500L == 0L) {
            cat(name, i, 'comparisons completed\n'); flush.console()
        }
        after
    }
    # Same default 2000-point time grid, pruning, clades and REML as the article.
    # Optional quantiles do not enter disparity; verify them separately below.
    result <- engine$reconstruct_empirical_moments(
        case$tree, case$trait, clades = case$clades,
        quantities = c('mean', 'variance', 'disparity_level'),
        mean_probs = case$mean_probs, variance_probs = NULL
    )
    saveRDS(result, file.path(output, paste0(name, '-reconstruction.rds')))
    rows <- result$data[result$data$quantity == 'empirical_variance' &
                        result$data$n_lineages >= 2L, ]
    rows <- rows[order(rows$time, match(rows$clade, names(result$clades))), ]
    comparison <- do.call(rbind, comparisons)
    stopifnot(nrow(rows) == nrow(comparison))
    comparison <- cbind(rows[c('time', 'clade', 'n_lineages')], comparison)
    stopifnot(isTRUE(all.equal(comparison$after, rows$disparity_level)))
    comparison$change <- comparison$after - comparison$before
    comparison$scale_error <- pmax(
        abs(comparison$small_units - comparison$after),
        abs(comparison$large_units - comparison$after)
    )
    write.csv(comparison, file.path(output, paste0(name, '-comparison.csv')),
              row.names = FALSE)
    saveRDS(spectra, file.path(output, paste0(name, '-spectra.rds')))

    # Independent simulation of the two quadratic-form distributions, including
    # the largest before/after discrepancy and evenly spaced valid comparisons.
    selected <- unique(c(
        round(seq(1, nrow(comparison), length.out = 7)),
        which.max(abs(comparison$change)), which.max(comparison$scale_error)
    ))
    set.seed(73031 + match(name, names(cases)))
    draws <- 200000L
    simulate_form <- function(weights, ncp, shift) {
        z <- rep(shift, draws)
        for (j in seq_along(weights)) {
            z <- z + weights[j] * stats::rchisq(draws, 1, ncp = ncp[j])
        }
        z
    }
    mc <- lapply(selected, function(i) {
        args <- spectra[[i]]
        conditional <- simulate_form(args$conditional_weights,
            args$conditional_noncentrality, args$conditional_shift)
        unconditional <- simulate_form(args$unconditional_weights,
            rep(0, length(args$unconditional_weights)), args$unconditional_shift)
        p <- mean(conditional > unconditional)
        se <- sqrt(p * (1-p)/draws)
        data.frame(dataset = name, comparison[i, c('time','clade','n_lineages')],
            exact = comparison$after[i], monte_carlo = p, standard_error = se,
            difference = comparison$after[i] - p,
            pass = abs(comparison$after[i]-p) <= 6*se + 2e-5)
    })
    mc <- do.call(rbind, mc)
    mc_tables[[name]] <- mc
    write.csv(mc, file.path(output, paste0(name, '-monte-carlo.csv')),
              row.names = FALSE)

    # Compare all other quantities, including article quantiles, on six points
    # spanning the exact original grid. Only the probability function differs.
    sample_times <- result$settings$times[round(seq(1, 2000, length.out = 6))]
    full_args <- list(tree = case$tree, trait = case$trait, clades = case$clades,
        times = sample_times, mean_probs = case$mean_probs,
        variance_probs = c(.25,.5,.75))
    engine$.indefinite_quadratic_probability <- fixed_probability
    after_full <- do.call(engine$reconstruct_empirical_moments, full_args)
    engine$.indefinite_quadratic_probability <- old_probability
    before_full <- do.call(engine$reconstruct_empirical_moments, full_args)
    unchanged <- identical(
        before_full$data[setdiff(names(before_full$data), 'disparity_level')],
        after_full$data[setdiff(names(after_full$data), 'disparity_level')]
    )
    summaries[[name]] <- data.frame(
        dataset = name, tips = length(case$tree$tip.label),
        sigma2_REML = result$model$sigma2, times = length(result$settings$times),
        comparisons = nrow(comparison),
        nonfinite_before = sum(!is.finite(comparison$before)),
        nonfinite_after = sum(!is.finite(comparison$after)),
        max_absolute_change = max(abs(comparison$change), na.rm=TRUE),
        max_scale_error = max(comparison$scale_error, na.rm=TRUE),
        monte_carlo_points = nrow(mc), monte_carlo_pass = all(mc$pass),
        other_quantities_identical = unchanged
    )
    print(summaries[[name]])
    write.csv(do.call(rbind, summaries), file.path(output, 'summary.csv'),
              row.names = FALSE)
    writeLines(unique(warnings_seen), file.path(output, 'warnings.txt'))
    stopifnot(all(is.finite(comparison$after)),
              all(is.finite(comparison$scale_error)),
              max(comparison$scale_error) < 2e-5, all(mc$pass), unchanged)
}
cat('All article validation checks passed.\n')
