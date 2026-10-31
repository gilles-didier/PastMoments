# Run from the repository root. Recompute every article quantity on all 2000
# time points with the original article archive and the corrected source.
output <- 'validation/remaining-fixes-20261031'
baseline_archive <- paste0('validation/disparity-normalization-20261031/',
                           'PastMoments_0.1-before-normalization.tar.gz')
baseline_dir <- tempfile('PastMoments-article-baseline-')
dir.create(baseline_dir)
utils::untar(baseline_archive, exdir = baseline_dir)
load_engine <- function(path, label) {
    e <- new.env(parent = globalenv())
    for (file in list.files(path, pattern = '[.]R$', full.names = TRUE)) {
        sys.source(file, envir = e)
    }
    summarize <- e$.summarize_empirical_variance
    count <- 0L
    e$.summarize_empirical_variance <- function(...) {
        count <<- count + 1L
        if (count %% 500L == 0L) {
            cat(label, count, 'variance summaries completed\n'); flush.console()
        }
        summarize(...)
    }
    e
}
old <- load_engine(file.path(baseline_dir, 'PastMoments/R'), 'article')
current <- load_engine('PastMoments/R', 'corrected')
cases <- readRDS('validation/disparity-normalization-20261031/article-inputs.rds')
summary <- list()
warnings_seen <- character()
for (name in names(cases)) {
    case <- cases[[name]]
    args <- list(tree = case$tree, trait = case$trait, clades = case$clades,
        mean_probs = case$mean_probs, variance_probs = c(.25,.5,.75))
    cat('Starting', name, '\n'); flush.console()
    for (version in c('old', 'current')) {
        file <- file.path(output, paste0(name, '-', version, '.rds'))
        result <- withCallingHandlers(
            do.call(get(version)$reconstruct_empirical_moments, args),
            warning = function(w) {
                warnings_seen <<- c(warnings_seen, paste(name, version,
                                                        conditionMessage(w)))
                invokeRestart('muffleWarning')
            }
        )
        saveRDS(result, file)
        assign(paste0(version, '_result'), result)
    }
    a <- old_result$data
    b <- current_result$data
    stopifnot(identical(a[c('time','clade','n_lineages','quantity')],
                        b[c('time','clade','n_lineages','quantity')]))
    for (quantity in unique(a$quantity)) {
        rows <- a$quantity == quantity
        for (column in setdiff(names(a), c('time','clade','n_lineages','quantity'))) {
            x <- a[[column]][rows]; y <- b[[column]][rows]
            finite <- is.finite(x) & is.finite(y)
            delta <- if (any(finite)) max(abs(x[finite]-y[finite])) else 0
            same_missing <- identical(is.na(x), is.na(y))
            relative <- if (any(finite)) {
                max(abs(x[finite]-y[finite]) / pmax(1, abs(x[finite])))
            } else 0
            summary[[length(summary)+1L]] <- data.frame(
                dataset = name, quantity = quantity, column = column,
                finite_values = sum(finite), same_missing = same_missing,
                max_absolute_difference = delta,
                max_scaled_difference = relative
            )
            stopifnot(same_missing, identical(is.finite(x), is.finite(y)))
            stopifnot(relative < if (column == 'disparity_level') 2e-5 else 1e-7)
        }
    }
    write.csv(do.call(rbind,summary), file.path(output,'article-comparison.csv'),
              row.names = FALSE)
    writeLines(unique(warnings_seen), file.path(output,'warnings.txt'))
    cat('Completed', name, '\n'); flush.console()
}
writeLines(capture.output(sessionInfo()), file.path(output,'session-info.txt'))
print(do.call(rbind, summary))
