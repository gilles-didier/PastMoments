# Run after validate-article.R, from the repository root.
output <- 'validation/disparity-normalization-20261031'
pkgload::load_all('PastMoments', quiet = TRUE)
cases <- readRDS(file.path(output, 'article-inputs.rds'))
results <- list()
for (name in names(cases)) {
    case <- cases[[name]]
    maximum <- max(compute_node_depths(case$tree))
    times <- seq(maximum / 2000, maximum, length.out = 2000)[
        round(seq(1, 2000, length.out = 6))
    ]
    reference <- reconstruct_empirical_moments(
        case$tree, case$trait, clades = case$clades, times = times,
        quantities = 'disparity_level'
    )
    for (scale in c(1e-7, 1e7)) {
        rescaled <- reconstruct_empirical_moments(
            case$tree, case$trait * scale, clades = case$clades, times = times,
            quantities = 'disparity_level'
        )
        same_missing <- identical(is.na(reference$data$disparity_level),
                                  is.na(rescaled$data$disparity_level))
        error <- max(abs(reference$data$disparity_level -
                         rescaled$data$disparity_level), na.rm = TRUE)
        sigma_error <- abs(rescaled$model$sigma2 / scale^2 /
                           reference$model$sigma2 - 1)
        results[[length(results) + 1L]] <- data.frame(
            dataset = name, trait_scale = scale, same_missing = same_missing,
            max_probability_error = error, relative_REML_error = sigma_error
        )
        stopifnot(same_missing, error < 2e-5, sigma_error < 1e-10)
    }
}
results <- do.call(rbind, results)
write.csv(results, file.path(output, 'public-unit-invariance.csv'), row.names=FALSE)
print(results)
