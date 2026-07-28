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

    expect_invisible(plot(result, panels = "mean"))
    expect_invisible(plot(
        result, panels = "variance", variance_envelope_style = "none"
    ))
    expect_invisible(plot(
        result, panels = c("mean", "variance"),
        variance_envelope_style = "none"
    ))
})


test_that("clade colours are named consistently", {
    cols <- make_clade_colors(c("A", "B"))
    expect_named(cols, c("A", "B"))
    expect_length(cols, 2L)
})


test_that("time-before-present axis uses round displayed values", {
    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)
    graphics::plot.new()
    graphics::plot.window(xlim = c(0.13, 9.47), ylim = c(0, 1))

    present_time <- 9.73
    axis_info <- PastMoments:::.draw_time_axis(
        c(0.13, 9.47),
        time_orientation = "before_present",
        present_time = present_time
    )
    displayed_ticks <- as.numeric(axis_info$labels)

    expect_equal(axis_info$at + displayed_ticks, rep(present_time, length(displayed_ticks)))
    expect_true(all(displayed_ticks == round(displayed_ticks)))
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

    info <- plot(
        result,
        variance_envelope_style = "none",
        common_style = list(halo_style = "hatched", halo_alpha = 0.25)
    )
    expect_equal(info$halo_style, c(mean = "hatched", variance = "hatched"))
    expect_equal(info$halo_alpha, c(mean = 0.25, variance = 0.25))

    overridden <- plot(
        result,
        variance_envelope_style = "none",
        common_style = list(halo_style = "hatched", halo_alpha = 0.25),
        mean_style = list(halo_alpha = 0.4),
        variance_style = list(halo_style = "solid")
    )
    expect_equal(overridden$halo_style,
                 c(mean = "hatched", variance = "solid"))
    expect_equal(overridden$halo_alpha, c(mean = 0.4, variance = 0.25))

    with_tree <- plot(
        result,
        variance_envelope_style = "none",
        common_style = list(halo_style = "hatched", halo_alpha = 0.25)
    )
    expect_equal(with_tree$halo_style,
                 c(mean = "hatched", variance = "hatched"))
    expect_equal(with_tree$halo_alpha, c(mean = 0.25, variance = 0.25))
    expect_equal(with_tree$layout_heights, c(1.2, 1.1, 1.1))
    expect_equal(with_tree$trait_axis_label, "Trait value")
    expect_equal(with_tree$colors, c(all = "black"))
    expect_false(with_tree$clade_legend_pos)

    without_tree <- plot(result, panels = "mean")
    expect_equal(without_tree$colors, c(all = "black"))
})


test_that("trait axis label is validated", {
    tree <- example_tree()
    result <- reconstruct_empirical_moments(
        tree,
        example_trait(),
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1,
        variance_probs = NULL
    )

    expect_error(
        plot(
            result,
            tree_style = list(trait_axis_label = c("a", "b"))
        ),
        "trait_axis_label"
    )
})

test_that("axis typography enlarges spacing and works in every layout", {
    normal <- PastMoments:::.axis_text_layout(1.35, 1)
    large <- PastMoments:::.axis_text_layout(2.5, 2)
    expect_gte(normal$mgp[2L], 1)
    expect_gt(large$mgp[1L], normal$mgp[1L])
    expect_gt(large$mgp[2L], normal$mgp[2L])
    expect_gt(large$margin, normal$margin)

    result <- reconstruct_empirical_moments(
        example_tree(),
        example_trait(),
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1,
        variance_probs = NULL
    )
    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename, width = 9, height = 9)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    large_text <- list(cex.lab = 2.5, cex.axis = 2, cex.legend = 1.8)
    expect_invisible(plot(
        result, panels = "mean", common_style = large_text
    ))
    expect_invisible(plot(
        result, panels = c("mean", "variance"),
        variance_envelope_style = "none", common_style = large_text
    ))
    expect_invisible(plot(
        result, variance_envelope_style = "none",
        common_style = large_text,
        tree_style = list(trait_axis_label = "Measured trait")
    ))
})

test_that("comparison is an explicit optional panel", {
    result <- reconstruct_empirical_moments(
        example_tree(), example_trait(),
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1, variance_probs = NULL,
        brownian_comparison = TRUE
    )
    without_reference <- reconstruct_empirical_variance(
        example_tree(), example_trait(), times = c(0.5, 1.5),
        sigma2 = 1, brownian_comparison = FALSE
    )
    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename, width = 9, height = 11)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    default <- plot(result, variance_envelope_style = "none")
    expect_null(default$comparison)
    expect_equal(default$layout_heights, c(1.2, 1.1, 1.1))

    tree_panels <- plot(
        result, panels = c("tree", "mean", "variance", "comparison"),
        variance_envelope_style = "none"
    )
    expect_equal(tree_panels$layout_heights, c(1.2, 1.1, 1.1, 1.1))
    expect_equal(tree_panels$comparison$ylim, c(-0.05, 1.05))

    variance_panels <- plot(
        result, panels = c("variance", "comparison"),
        variance_envelope_style = "none"
    )
    expect_equal(variance_panels$comparison$ylim, c(-0.05, 1.05))

    moment_panels <- plot(
        result, panels = c("mean", "variance", "comparison"),
        variance_envelope_style = "none"
    )
    expect_equal(moment_panels$comparison$ylim, c(-0.05, 1.05))

    expect_error(
        plot(without_reference, panels = "comparison"),
        "brownian_comparison = TRUE"
    )
    comparison <- plot(result, panels = "comparison")
    expect_equal(comparison$ylim, c(-0.05, 1.05))
    expect_equal(comparison$colors, c(all = "black"))

    mean_comparison <- plot(result, panels = c("mean", "comparison"))
    expect_equal(mean_comparison$comparison$ylim, c(-0.05, 1.05))
})

test_that("the first non-tree panel carries the clade legend", {
    result <- reconstruct_empirical_moments(
        example_tree(), example_trait(),
        times = seq(1, 2, length.out = 8),
        clades = list(left = c("a", "b"), right = c("c", "d")),
        sigma2 = 1,
        variance_probs = NULL,
        brownian_comparison = TRUE
    )
    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename, width = 9, height = 11)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    variance_first <- plot(
        result,
        panels = c("tree", "variance"),
        variance_envelope_style = "none"
    )
    expect_identical(variance_first$variance$legend_pos, "topright")

    comparison_first <- plot(
        result,
        panels = c("tree", "comparison")
    )
    expect_identical(comparison_first$comparison$legend_pos, "topright")

    mean_first <- plot(
        result,
        panels = c("tree", "mean", "variance", "comparison"),
        variance_envelope_style = "none"
    )
    expect_identical(mean_first$mean$legend_pos, "topright")
    expect_false(mean_first$variance$legend_pos)
    expect_false(mean_first$comparison$legend_pos)
})


test_that("empirical-spread plotting choices are explicit and compatible", {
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

    historical <- plot(
        result, panels = "mean",
        mean_envelope = "sqrt_expected_variance", mean_envelope_style = "none",
        legend_pos = FALSE
    )
    expect_identical(historical$envelope, "sqrt_expected_variance")
    expect_equal(
        historical$data$envelope,
        historical$data$sqrt_expected_variance
    )

    expected <- plot(
        result,
        panels = "mean",
        mean_envelope = "expected_sd",
        mean_envelope_style = "none",
        legend_pos = FALSE
    )
    expect_equal(expected$data$envelope, expected$data$expected_sd)
    expect_true(all(
        expected$data$envelope <=
            expected$data$sqrt_expected_variance + 1e-10,
        na.rm = TRUE
    ))

    suppressed <- plot(
        result,
        panels = "mean",
        mean_envelope = "none",
        mean_envelope_style = "ribbon",
        legend_pos = FALSE
    )
    expect_identical(suppressed$interval, "none")
    expect_equal(suppressed$data$lower, suppressed$data$mean_expectation)
    expect_equal(suppressed$data$upper, suppressed$data$mean_expectation)

    with_tree <- plot(
        result,
        mean_envelope = "expected_sd",
        mean_envelope_style = "none",
        variance_envelope_style = "none"
    )
    expect_identical(with_tree$mean$envelope, "expected_sd")
})


test_that("central curves and envelopes are selected independently", {
    result <- reconstruct_empirical_moments(
        example_tree(), example_trait(),
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1,
        variance_probs = c(0.25, 0.5, 0.75)
    )

    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    mean_envelope_only <- plot(
        result, panels = "mean", mean_display = "none",
        mean_envelope = "conditional_quantiles"
    )
    expect_false(mean_envelope_only$show_expectation)
    expect_identical(mean_envelope_only$interval, "ribbon")

    variance_median_only <- plot(
        result, panels = "variance", variance_display = "median",
        variance_envelope_style = "none"
    )
    expect_false(variance_median_only$show_expectation)
    expect_true(variance_median_only$show_median)

    variance_envelope_only <- plot(
        result, panels = "variance", variance_display = "none",
        variance_envelope_style = "ribbon"
    )
    expect_false(variance_envelope_only$show_expectation)
    expect_false(variance_envelope_only$show_median)
    expect_identical(variance_envelope_only$interval, "ribbon")
})


test_that("panel selection and the reduced public API are enforced", {
    tree <- example_tree()
    result <- reconstruct_empirical_moments(
        tree, example_trait(), times = seq(0.25, 2, length.out = 8),
        sigma2 = 1, variance_probs = NULL
    )
    exports <- getNamespaceExports("PastMoments")
    expect_false(any(c(
        "plot_empirical_mean", "plot_empirical_variance",
        "plot_empirical_moments", "plot_empirical_moments_with_tree",
        "plot_empirical_mean_with_empirical_sd"
    ) %in% exports))

    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    tree_only <- plot(result, panels = "tree")
    expect_identical(tree_only$panels, "tree")
    expect_identical(tree_only$tree_fraction, 1)

    selected <- plot(
        result,
        panels = c("tree", "variance"), variance_envelope_style = "none"
    )
    expect_identical(selected$panels, c("tree", "variance"))
    expect_null(selected$mean)
    expect_true(is.list(selected$variance))

    modified <- result
    modified$trait <- modified$trait[-1L]
    expect_error(plot(modified, panels = "tree"), "missing values")
    expect_error(
        plot(result, tree = tree),
        "stored in x"
    )
    expect_error(
        plot(result, mean_style = list(unknown = 1)),
        "Unknown mean_style"
    )
})


test_that("geological scale validates its plotting context", {
    result <- reconstruct_empirical_moments(
        example_tree(), example_trait(),
        times = seq(0.25, 2, length.out = 8),
        sigma2 = 1, variance_probs = NULL
    )

    filename <- tempfile(fileext = ".pdf")
    grDevices::pdf(filename)
    on.exit({
        grDevices::dev.off()
        unlink(filename)
    }, add = TRUE)

    expect_error(
        plot(result, geological_scale = NA),
        "must be TRUE or FALSE"
    )
    expect_error(
        plot(result, geological_background_alpha = 2),
        "must be a finite scalar in \\[0, 1\\]"
    )
    expect_error(
        plot(result, geological_scale = TRUE),
        "requires time_orientation"
    )

    if (!requireNamespace("palaeoverse", quietly = TRUE)) {
        expect_warning(
            plot(
                result, time_orientation = "before_present",
                geological_scale = TRUE
            ),
            "package 'palaeoverse' is not installed"
        )
    } else {
        info <- plot(
            result, time_orientation = "before_present",
            geological_scale = TRUE
        )
        expect_true(info$geological_scale)
        expect_equal(info$geological_background_alpha, 0.12)

        moment_info <- plot(
            result, panels = c("mean", "variance"),
            time_orientation = "before_present", geological_scale = TRUE
        )
        expect_true(moment_info$geological_scale)

        comparison_result <- reconstruct_empirical_moments(
            example_tree(), example_trait(),
            times = seq(0.25, 2, length.out = 8),
            sigma2 = 1, variance_probs = NULL,
            brownian_comparison = TRUE
        )
        comparison_info <- plot(
            comparison_result, panels = "comparison",
            time_orientation = "before_present", geological_scale = TRUE
        )
        expect_true(comparison_info$geological_scale)
    }
})
