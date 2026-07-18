

## =============================================================================
## Public interface
## =============================================================================

#' Reconstruct the conditional distribution of the empirical mean
#'
#' The empirical mean is Gaussian conditionally on the observed tip values.
#' Its expectation, variance and requested quantiles are therefore returned at
#' negligible additional cost once the lineage-level conditional distribution
#' has been computed.
#'
#' @param tree A rooted phylogenetic tree of class "phylo" with branch lengths.
#' @param trait Numeric tip values, preferably named by tree$tip.label.
#' @param clades NULL for all lineages, a character vector for one focal set, or
#'   a named list of character vectors for several focal sets.
#' @param times Positive times measured from the original root. If NULL, a
#'   regular grid of n_times values is used.
#' @param n_times Number of default grid points when times is NULL.
#' @param sigma2 Brownian variance parameter. If NULL, it is estimated by REML.
#' @param probs Probabilities of the Gaussian quantiles to return.
#' @param verbose Display a progress bar.
#' @param check_psd Check conditional covariance matrices numerically.
#' @param psd_tol Relative tolerance used by the PSD diagnostic.
#'
#' @return A data.frame with one row per time and clade. The common columns are
#'   time, clade, n_lineages, quantity, expectation and variance. Quantile
#'   columns are named from their probabilities, for example q25, q50 and q75.
#' @rdname reconstruct_empirical_brownian
#' @export
reconstruct_empirical_mean <- function(
    tree,
    trait,
    clades = NULL,
    times = NULL,
    n_times = 2000L,
    sigma2 = NULL,
    probs = c(0.25, 0.50, 0.75),
    verbose = FALSE,
    check_psd = FALSE,
    psd_tol = 1e-10
) {
    engine <- .reconstruct_empirical(
        tree = tree,
        trait = trait,
        clades = clades,
        times = times,
        n_times = n_times,
        sigma2 = sigma2,
        compute_mean = TRUE,
        compute_variance = FALSE,
        mean_probs = probs,
        variance_probs = NULL,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol
    )

    .add_reconstruction_attributes(engine$mean, engine)
}


#' Reconstruct the conditional distribution of the empirical variance
#'
#' The expectation and variance of the empirical variance are analytic and are
#' always returned. Quantiles are computed only when probs is not NULL, because
#' they require numerical inversion of a Gaussian quadratic-form distribution.
#'
#' @param tree A rooted phylogenetic tree of class "phylo" with branch lengths.
#' @param trait Numeric tip values, preferably named by tree$tip.label.
#' @param clades NULL for all lineages, a character vector for one focal set, or
#'   a named list of character vectors for several focal sets.
#' @param times Positive times measured from the original root. If NULL, a
#'   regular grid of n_times values is used.
#' @param n_times Number of default grid points when times is NULL.
#' @param sigma2 Brownian variance parameter. If NULL, it is estimated by REML.
#' @param probs Quantile probabilities, or NULL to skip the expensive quantiles.
#' @param quantile_method Numerical method used for the quadratic-form quantiles:
#'   "qapprox", "davies" or "liu".
#' @param verbose Display a progress bar.
#' @param check_psd Check conditional covariance matrices numerically.
#' @param psd_tol Relative tolerance used by the PSD diagnostic.
#' @param eigen_tol Relative eigenvalue tolerance in the quadratic decomposition.
#'
#' @return A data.frame with the same common columns as
#'   reconstruct_empirical_mean(). Quantile columns are present only when probs
#'   is supplied.
#' @rdname reconstruct_empirical_brownian
#' @export
reconstruct_empirical_variance <- function(
    tree,
    trait,
    clades = NULL,
    times = NULL,
    n_times = 2000L,
    sigma2 = NULL,
    probs = NULL,
    quantile_method = c("qapprox", "davies", "liu"),
    verbose = FALSE,
    check_psd = FALSE,
    psd_tol = 1e-10,
    eigen_tol = 1e-12
) {
    engine <- .reconstruct_empirical(
        tree = tree,
        trait = trait,
        clades = clades,
        times = times,
        n_times = n_times,
        sigma2 = sigma2,
        compute_mean = FALSE,
        compute_variance = TRUE,
        mean_probs = NULL,
        variance_probs = probs,
        quantile_method = quantile_method,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol,
        eigen_tol = eigen_tol
    )

    .add_reconstruction_attributes(engine$variance, engine)
}


#' Reconstruct both empirical moments in one pass
#'
#' This convenience function computes the empirical mean and empirical variance
#' during the same traversal of the time grid. It is therefore more efficient
#' than calling the two public functions separately.
#'
#' @param mean_probs Quantile probabilities for the empirical mean.
#' @param variance_probs Quantile probabilities for the empirical variance, or
#'   NULL to retain the fast analytic calculation only.
#'
#' @return A single data.frame. The quantity column identifies empirical_mean
#'   and empirical_variance. If the two quantities use different probability
#'   sets, unavailable quantiles are filled with NA.
#' @rdname reconstruct_empirical_brownian
#' @export
reconstruct_empirical_moments <- function(
    tree,
    trait,
    clades = NULL,
    times = NULL,
    n_times = 2000L,
    sigma2 = NULL,
    mean_probs = c(0.25, 0.50, 0.75),
    variance_probs = NULL,
    quantile_method = c("qapprox", "davies", "liu"),
    verbose = FALSE,
    check_psd = FALSE,
    psd_tol = 1e-10,
    eigen_tol = 1e-12
) {
    engine <- .reconstruct_empirical(
        tree = tree,
        trait = trait,
        clades = clades,
        times = times,
        n_times = n_times,
        sigma2 = sigma2,
        compute_mean = TRUE,
        compute_variance = TRUE,
        mean_probs = mean_probs,
        variance_probs = variance_probs,
        quantile_method = quantile_method,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol,
        eigen_tol = eigen_tol
    )

    out <- .bind_reconstruction_tables(engine$mean, engine$variance)
    .add_reconstruction_attributes(out, engine)
}


## =============================================================================
## Ornstein--Uhlenbeck public interface
## =============================================================================

#' Reconstruct the conditional distribution of the OU empirical mean
#'
#' The OU model uses a flat prior on the unknown stationary mean. Equivalently,
#' this corresponds to a flat prior on the root value and a Gaussian prior on
#' the optimum around the root with stationary variance. If alpha is NULL, it
#' is estimated by maximizing the profile restricted likelihood. If sigma2 is
#' NULL, the stationary variance is profiled analytically and converted to the
#' OU diffusion variance sigma2 = 2 * alpha * tau2.
#'
#' @param tree A rooted phylogenetic tree of class "phylo" with branch lengths.
#' @param trait Numeric tip values, preferably named by tree$tip.label.
#' @param alpha Strictly positive OU attraction parameter, or NULL to estimate it.
#' @param clades NULL for all lineages, a character vector for one focal set, or
#'   a named list of character vectors for several focal sets.
#' @param times Positive times measured from the original root. If NULL, a
#'   regular grid of n_times values is used.
#' @param n_times Number of default grid points when times is NULL.
#' @param sigma2 Strictly positive OU diffusion variance parameter, or NULL to
#'   estimate it by restricted maximum likelihood.
#' @param alpha_bounds Two positive values delimiting the search interval for
#'   alpha when alpha is NULL. The default corresponds to alpha times the tree
#'   depth ranging from 1e-4 to 100.
#' @param alpha_grid_size Number of logarithmically spaced alpha values used to
#'   locate the global profile-likelihood maximum before local refinement.
#' @param probs Probabilities of the Gaussian quantiles to return.
#' @param verbose Display a progress bar during reconstruction.
#' @param check_psd Check conditional covariance matrices numerically.
#' @param psd_tol Relative tolerance used by the PSD diagnostic.
#'
#' @return A data.frame with one row per time and clade. Parameter estimates and
#'   the alpha profile are stored as attributes.
#' @rdname reconstruct_empirical_ou
#' @export
reconstruct_empirical_mean_ou <- function(
    tree,
    trait,
    alpha = NULL,
    clades = NULL,
    times = NULL,
    n_times = 2000L,
    sigma2 = NULL,
    alpha_bounds = NULL,
    alpha_grid_size = 80L,
    probs = c(0.25, 0.50, 0.75),
    verbose = FALSE,
    check_psd = FALSE,
    psd_tol = 1e-10
) {
    engine <- .reconstruct_empirical_ou(
        tree = tree,
        trait = trait,
        alpha = alpha,
        clades = clades,
        times = times,
        n_times = n_times,
        sigma2 = sigma2,
        alpha_bounds = alpha_bounds,
        alpha_grid_size = alpha_grid_size,
        compute_mean = TRUE,
        compute_variance = FALSE,
        mean_probs = probs,
        variance_probs = NULL,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol
    )

    .add_reconstruction_attributes(engine$mean, engine)
}


#' Reconstruct the conditional distribution of the OU empirical variance
#'
#' The expectation and variance of the empirical variance are analytic.
#' Quantiles are optional and use the same Gaussian quadratic-form routines as
#' reconstruct_empirical_variance().
#'
#' @param probs Quantile probabilities, or NULL to skip their computation.
#' @param quantile_method Numerical method used for quadratic-form quantiles:
#'   "qapprox", "davies" or "liu".
#' @param eigen_tol Relative eigenvalue tolerance in the quadratic decomposition.
#'
#' @return A data.frame in the same format as
#'   reconstruct_empirical_variance().
#' @rdname reconstruct_empirical_ou
#' @export
reconstruct_empirical_variance_ou <- function(
    tree,
    trait,
    alpha = NULL,
    clades = NULL,
    times = NULL,
    n_times = 2000L,
    sigma2 = NULL,
    alpha_bounds = NULL,
    alpha_grid_size = 80L,
    probs = NULL,
    quantile_method = c("qapprox", "davies", "liu"),
    verbose = FALSE,
    check_psd = FALSE,
    psd_tol = 1e-10,
    eigen_tol = 1e-12
) {
    engine <- .reconstruct_empirical_ou(
        tree = tree,
        trait = trait,
        alpha = alpha,
        clades = clades,
        times = times,
        n_times = n_times,
        sigma2 = sigma2,
        alpha_bounds = alpha_bounds,
        alpha_grid_size = alpha_grid_size,
        compute_mean = FALSE,
        compute_variance = TRUE,
        mean_probs = NULL,
        variance_probs = probs,
        quantile_method = quantile_method,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol,
        eigen_tol = eigen_tol
    )

    .add_reconstruction_attributes(engine$variance, engine)
}


#' Reconstruct both OU empirical moments in one pass
#'
#' Alpha and the diffusion variance are estimated by default before the two
#' empirical moments are reconstructed during the same traversal of the tree.
#'
#' @param mean_probs Quantile probabilities for the empirical mean.
#' @param variance_probs Quantile probabilities for the empirical variance, or
#'   NULL to retain the analytic moments only.
#'
#' @return A single data.frame containing the empirical mean and empirical
#'   variance reconstructions.
#' @rdname reconstruct_empirical_ou
#' @export
reconstruct_empirical_moments_ou <- function(
    tree,
    trait,
    alpha = NULL,
    clades = NULL,
    times = NULL,
    n_times = 2000L,
    sigma2 = NULL,
    alpha_bounds = NULL,
    alpha_grid_size = 80L,
    mean_probs = c(0.25, 0.50, 0.75),
    variance_probs = NULL,
    quantile_method = c("qapprox", "davies", "liu"),
    verbose = FALSE,
    check_psd = FALSE,
    psd_tol = 1e-10,
    eigen_tol = 1e-12
) {
    engine <- .reconstruct_empirical_ou(
        tree = tree,
        trait = trait,
        alpha = alpha,
        clades = clades,
        times = times,
        n_times = n_times,
        sigma2 = sigma2,
        alpha_bounds = alpha_bounds,
        alpha_grid_size = alpha_grid_size,
        compute_mean = TRUE,
        compute_variance = TRUE,
        mean_probs = mean_probs,
        variance_probs = variance_probs,
        quantile_method = quantile_method,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol,
        eigen_tol = eigen_tol
    )

    out <- .bind_reconstruction_tables(engine$mean, engine$variance)
    .add_reconstruction_attributes(out, engine)
}


## =============================================================================
## Minimal print method
## =============================================================================

#' Print an empirical-moment reconstruction
#'
#' @param x An object of class `empirical_moment_reconstruction`.
#' @param ... Additional arguments passed to [print.data.frame()].
#' @param n Maximum number of rows to print.
#' @return `x`, invisibly.
#' @rdname empirical_moment_reconstruction
#' @export
print.empirical_moment_reconstruction <- function(x, ..., n = 10L) {
    model <- attr(x, "model")
    sigma2 <- attr(x, "sigma2")
    quantities <- unique(x$quantity)
    clades <- unique(x$clade)

    cat("Empirical-moment reconstruction\n")
    if (!is.null(model)) {
        cat("  model:", model, "\n")
    }
    cat("  quantities:", paste(quantities, collapse = ", "), "\n")
    cat("  clades:", paste(clades, collapse = ", "), "\n")

    if (identical(model, "Ornstein--Uhlenbeck")) {
        alpha_status <- if (isTRUE(attr(x, "alpha_estimated"))) "estimated" else "fixed"
        sigma_status <- if (isTRUE(attr(x, "sigma2_estimated"))) "estimated" else "fixed"
        cat("  alpha (", alpha_status, "): ",
            format(attr(x, "alpha"), digits = 6), "\n", sep = "")
        cat("  stationary mean estimate:",
            format(attr(x, "theta_estimate"), digits = 6), "\n")
        cat("  root posterior mean:",
            format(attr(x, "root_estimate"), digits = 6), "\n")
        cat("  stationary variance tau2:",
            format(attr(x, "tau2"), digits = 6), "\n")
        cat("  sigma2 (", sigma_status, "): ",
            format(sigma2, digits = 6), "\n", sep = "")
        boundary <- attr(x, "alpha_boundary")
        if (!is.null(boundary) && boundary %in% c("lower", "upper")) {
            cat("  alpha profile maximum at:", boundary, "search bound\n")
        }
    } else {
        cat("  sigma2:", format(sigma2, digits = 6), "\n")
    }

    cat("  rows:", nrow(x), "\n\n")

    shown <- x[seq_len(min(nrow(x), as.integer(n))), , drop = FALSE]
    class(shown) <- "data.frame"
    print(shown, row.names = FALSE, ...)

    if (nrow(x) > nrow(shown)) {
        cat("...", nrow(x) - nrow(shown), "additional rows\n")
    }

    invisible(x)
}
