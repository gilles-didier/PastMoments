test_that("OU reconstruction recovers empirical moments at the tips", {
    tree <- example_tree()
    trait <- example_trait()

    result <- reconstruct_empirical_moments_ou(
        tree,
        trait,
        alpha = 0.5,
        sigma2 = 1,
        times = 2,
        mean_probs = NULL,
        variance_probs = NULL
    )

    expect_s3_class(result, "empirical_moment_reconstruction")
    expect_equal(attr(result, "alpha"), 0.5)

    mean_row <- result[result$quantity == "empirical_mean", ]
    variance_row <- result[result$quantity == "empirical_variance", ]

    expect_equal(mean_row$expectation, mean(trait), tolerance = 1e-7)
    expect_equal(mean_row$variance, 0, tolerance = 1e-7)
    expect_equal(variance_row$expectation, stats::var(trait), tolerance = 1e-7)
    expect_equal(variance_row$variance, 0, tolerance = 1e-7)
})
