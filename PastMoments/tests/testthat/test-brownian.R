test_that("Brownian reconstruction recovers empirical moments at the tips", {
    tree <- example_tree()
    trait <- example_trait()

    result <- reconstruct_empirical_moments(
        tree,
        trait,
        times = 2,
        sigma2 = 1,
        mean_probs = NULL,
        variance_probs = NULL
    )

    expect_s3_class(result, "empirical_moment_reconstruction")

    mean_row <- result[result$quantity == "empirical_mean", ]
    variance_row <- result[result$quantity == "empirical_variance", ]

    expect_equal(mean_row$n_lineages, 4L)
    expect_equal(mean_row$expectation, mean(trait), tolerance = 1e-8)
    expect_equal(mean_row$variance, 0, tolerance = 1e-8)
    expect_equal(variance_row$expectation, stats::var(trait), tolerance = 1e-8)
    expect_equal(variance_row$variance, 0, tolerance = 1e-8)
    expect_equal(variance_row$expected_variance, stats::var(trait),
                 tolerance = 1e-8)
    expect_equal(variance_row$sqrt_expected_variance, sqrt(stats::var(trait)),
                 tolerance = 1e-8)
    expect_equal(variance_row$expected_sd, sqrt(stats::var(trait)),
                 tolerance = 1e-8)
    expect_equal(variance_row$jensen_ratio, 1, tolerance = 1e-8)
    expect_equal(variance_row$jensen_gap, 0, tolerance = 1e-8)
})


test_that("combined Brownian interface agrees with separate interfaces", {
    tree <- example_tree()
    trait <- example_trait()
    times <- c(0.5, 1.5, 2)

    both <- reconstruct_empirical_moments(
        tree, trait, times = times, sigma2 = 1,
        mean_probs = NULL, variance_probs = NULL
    )
    mean_only <- reconstruct_empirical_mean(
        tree, trait, times = times, sigma2 = 1, probs = NULL
    )
    variance_only <- reconstruct_empirical_variance(
        tree, trait, times = times, sigma2 = 1, probs = NULL
    )

    expect_equal(
        both[both$quantity == "empirical_mean", names(mean_only)],
        mean_only,
        ignore_attr = TRUE
    )
    expect_equal(
        both[both$quantity == "empirical_variance", names(variance_only)],
        variance_only,
        ignore_attr = TRUE
    )
})


test_that("negligible negative covariance residuals are treated as zero", {
    mu <- c(-1, 1)
    tiny_negative <- -1e-14 * diag(2)

    expect_warning(
        moments <- PastMoments:::.empvar_moments(mu, tiny_negative, sigma2 = 1),
        NA
    )
    expect_equal(unname(moments["variance"]), 0)
    expect_warning(
        PastMoments:::.empvar_decomposition(
            mu, diag(c(-2e-12, 1)), tol = 1e-12
        ),
        NA
    )

    expect_warning(
        PastMoments:::.empvar_moments(mu, -0.01 * diag(2), sigma2 = 1),
        "Invalid Var"
    )
    expect_warning(
        PastMoments:::.empvar_decomposition(mu, diag(c(-0.01, 1))),
        "negative eigenvalue"
    )
})
