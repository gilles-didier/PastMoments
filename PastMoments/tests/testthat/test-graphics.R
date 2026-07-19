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


test_that("common halo options apply to both moment panels", {
    tree <- example_tree()
    result <- reconstruct_empirical_moments(
        tree,
        example_trait(),
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1,
        variance_probs = NULL
    )

    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    info <- plot_empirical_moments(
        result,
        variance_interval = "none",
        halo_style = "hatched",
        halo_alpha = 0.25
    )
    expect_equal(info$halo_style, c(mean = "hatched", variance = "hatched"))
    expect_equal(info$halo_alpha, c(mean = 0.25, variance = 0.25))

    overridden <- plot_empirical_moments(
        result,
        variance_interval = "none",
        halo_style = "hatched",
        variance_halo_style = "solid",
        halo_alpha = 0.25,
        mean_halo_alpha = 0.4
    )
    expect_equal(overridden$halo_style,
                 c(mean = "hatched", variance = "solid"))
    expect_equal(overridden$halo_alpha, c(mean = 0.4, variance = 0.25))

    with_tree <- plot_empirical_moments_with_tree(
        result,
        tree,
        example_trait(),
        variance_interval = "none",
        halo_style = "hatched",
        halo_alpha = 0.25
    )
    expect_equal(with_tree$halo_style,
                 c(mean = "hatched", variance = "hatched"))
    expect_equal(with_tree$halo_alpha, c(mean = 0.25, variance = 0.25))
})
