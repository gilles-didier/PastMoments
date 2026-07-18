test_that("basic plotting methods run", {
    tree <- example_tree()
    trait <- example_trait()
    result <- reconstruct_empirical_moments(
        tree,
        trait,
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1,
        mean_probs = c(0.25, 0.5, 0.75),
        variance_probs = NULL
    )

    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    expect_invisible(plot_empirical_mean(result))
    expect_invisible(plot_empirical_variance(result, interval = "none"))
    expect_invisible(plot_empirical_moments(result, variance_interval = "none"))
})


test_that("clade colours are named consistently", {
    cols <- make_clade_colors(c("A", "B"))
    expect_named(cols, c("A", "B"))
    expect_length(cols, 2L)
})
