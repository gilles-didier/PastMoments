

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
#' @return An `empirical_moment_reconstruction` object. Its `data` component has
#'   one row per time and clade, with common columns `time`, `clade`,
#'   `n_lineages`, `quantity`, `expectation`, and `variance`. Quantile columns
#'   are named from their probabilities, for example `q25`, `q50`, and `q75`.
#'   The object also retains the tree, aligned trait, normalized clades, model,
#'   and reconstruction settings.
#' @rdname reconstruct_empirical_moments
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

    .new_reconstruction(engine$mean, engine)
}

#' Reconstruct the conditional distribution of the empirical variance
#'
#' The expectation and variance of the empirical variance are analytic and are
#' always returned. The expected empirical standard deviation is computed as a
#' fractional moment of the same positive Gaussian quadratic form. Internally,
#' `Q = (n - 1) V` is represented as
#' `c + sum(lambda[j] * (Z[j] + b[j])^2)`. If `L` is its Laplace transform,
#' the implementation uses
#' `E[sqrt(Q)] = integral(t^(-1/2) * {-L'(t)}, 0, Inf) / sqrt(pi)` and
#' deterministic one-dimensional adaptive integration. Quantiles are computed
#' only when probs is not NULL, because they require numerical inversion of a
#' Gaussian quadratic-form distribution.
#'
#' If `V` is the empirical variance, `expected_sd` is `E[sqrt(V) | data]`,
#' whereas `sqrt_expected_variance` is `sqrt(E[V | data])`. Concavity of the
#' square-root function gives
#' `expected_sd <= sqrt_expected_variance` by Jensen's inequality. Their
#' difference is the Jensen effect; the latter quantity must not be called the
#' expected standard deviation.
#'
#' @references Cressie, N. and Borkent, M. (1986). The moment generating
#'   function has its moments. *Journal of Statistical Planning and Inference*,
#'   13, 337--344. Proposition 5.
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
#' @param brownian_comparison Logical. If `TRUE`, compute at each valid time the
#'   probability that an independent conditional empirical variance exceeds an
#'   independent draw from the unconditional Brownian variance distribution at
#'   the same active lineages. This descriptive probability is not a p-value.
#'
#' @return An `empirical_moment_reconstruction` object whose `data` component
#'   has the same common columns as `reconstruct_empirical_mean()`, plus
#'   `expected_variance`,
#'   `sqrt_expected_variance`, `expected_sd`, `jensen_ratio`, and `jensen_gap`.
#'   The ratio is defined as 1 when the empirical variance is identically zero.
#'   Quantile columns are present only when probs is supplied.
#' @rdname reconstruct_empirical_moments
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
    eigen_tol = 1e-12,
    brownian_comparison = FALSE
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
        brownian_comparison = brownian_comparison,
        mean_probs = NULL,
        variance_probs = probs,
        quantile_method = quantile_method,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol,
        eigen_tol = eigen_tol
    )

    .new_reconstruction(engine$variance, engine)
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
#' @return An `empirical_moment_reconstruction` object whose `data` component
#'   contains both quantities. The `quantity` column identifies
#'   `empirical_mean` and `empirical_variance`. If the two quantities use
#'   different probability sets, unavailable quantiles are filled with `NA`.
#' @rdname reconstruct_empirical_moments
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
    eigen_tol = 1e-12,
    brownian_comparison = FALSE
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
        brownian_comparison = brownian_comparison,
        mean_probs = mean_probs,
        variance_probs = variance_probs,
        quantile_method = quantile_method,
        verbose = verbose,
        check_psd = check_psd,
        psd_tol = psd_tol,
        eigen_tol = eigen_tol
    )

    out <- .bind_reconstruction_tables(engine$mean, engine$variance)
    .new_reconstruction(out, engine)
}
