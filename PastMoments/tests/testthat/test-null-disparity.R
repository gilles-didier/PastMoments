null_disparity_example <- function(clades = NULL) {
    tree <- ape::read.tree(
        text = "((a:1,b:1):1,(c:1,d:1):1);"
    )
    trait <- c(a = 1, b = 2, c = 3, d = 4)
    reconstruct_empirical_variance(
        tree, trait,
        clades = clades,
        times = c(1.1, 1.5),
        disparity_level = TRUE
    )
}


test_that("null disparity returns the documented structure and bounds", {
    skip_if_not_installed("CompQuadForm")
    object <- null_disparity_example(list(
        left = c("a", "b"),
        right = c("c", "d")
    ))
    answer <- null_disparity_level(
        object, nsim = 8L, seed = 101L,
        keep_draws = TRUE, progress = FALSE
    )

    expect_s3_class(answer, "null_disparity")
    expect_identical(answer$nsim, 8L)
    expect_identical(dim(answer$draws), c(8L, 4L))
    expect_identical(answer$times, c(1.1, 1.5))
    expect_identical(names(answer$clades), c("left", "right"))
    expect_identical(
        answer$summary$clade,
        c("left", "left", "right", "right")
    )
    expect_identical(
        answer$summary$time,
        c(1.1, 1.5, 1.1, 1.5)
    )
    expect_true(all(answer$summary$lower <=
                    answer$summary$null_median))
    expect_true(all(answer$summary$null_median <=
                    answer$summary$upper))
    expect_true(all(answer$draws >= 0 & answer$draws <= 1))
    expect_true(all(answer$summary$observed >= 0 &
                    answer$summary$observed <= 1))
    minimum_p <- 1 / (answer$nsim + 1)
    p_columns <- c("p_lower", "p_upper", "p_two_sided")
    expect_true(all(answer$summary[p_columns] >= minimum_p))
    expect_true(all(answer$summary[p_columns] <= 1))

    expected_status <- ifelse(
        answer$summary$observed < answer$summary$lower, "below",
        ifelse(
            answer$summary$observed > answer$summary$upper,
            "above", "within"
        )
    )
    expect_identical(as.character(answer$summary$status), expected_status)
    expect_identical(summary(answer), answer$summary)
    expect_invisible(print(answer))
})


test_that("tip simulations are reproducible across PSOCK configurations", {
    skip_if_not_installed("CompQuadForm")
    object <- null_disparity_example()
    sequential <- null_disparity_level(
        object, nsim = 6L, seed = 2026L, workers = 1L,
        batch_size = 2L, keep_draws = TRUE, progress = FALSE
    )
    psock2 <- null_disparity_level(
        object, nsim = 6L, seed = 2026L, workers = 2L,
        batch_size = 1L, keep_draws = TRUE, progress = FALSE
    )
    psock4 <- null_disparity_level(
        object, nsim = 6L, seed = 2026L, workers = 4L,
        batch_size = 3L, keep_draws = TRUE, progress = FALSE
    )

    expect_identical(sequential$draws, psock2$draws)
    expect_identical(sequential$draws, psock4$draws)
    expect_identical(sequential$summary, psock2$summary)
    expect_identical(sequential$summary, psock4$summary)
    expect_identical(nrow(psock2$draws), 6L)
    expect_identical(nrow(psock4$draws), 6L)
})


test_that("seed, batch size, and retained-draw behavior are stable", {
    skip_if_not_installed("CompQuadForm")
    object <- null_disparity_example()
    first <- null_disparity_level(
        object, nsim = 7L, seed = 17L, batch_size = 1L,
        keep_draws = TRUE, progress = FALSE
    )
    second <- null_disparity_level(
        object, nsim = 7L, seed = 17L, batch_size = 4L,
        keep_draws = TRUE, progress = FALSE
    )
    dropped <- null_disparity_level(
        object, nsim = 7L, seed = 17L, batch_size = 3L,
        keep_draws = FALSE, progress = FALSE
    )

    expect_identical(first$draws, second$draws)
    expect_identical(first$summary, second$summary)
    expect_null(dropped$draws)
    expect_identical(first$summary, dropped$summary)
})


test_that("translation and scale invariance matches the current calculation", {
    skip_if_not_installed("CompQuadForm")
    tree <- example_tree()
    trait <- example_trait()
    shifted <- 9 + 4.5 * trait
    a <- reconstruct_empirical_variance(
        tree, trait, times = c(0.5, 1, 1.5),
        disparity_level = TRUE
    )
    b <- reconstruct_empirical_variance(
        tree, shifted, times = c(0.5, 1, 1.5),
        disparity_level = TRUE
    )
    expect_equal(
        a$data$disparity_level,
        b$data$disparity_level,
        tolerance = 2e-12
    )
})


test_that("null disparity validates its inputs", {
    skip_if_not_installed("CompQuadForm")
    object <- null_disparity_example()
    expect_error(null_disparity_level(object, nsim = 0), "nsim")
    expect_error(null_disparity_level(object, nsim = 1.5), "nsim")
    expect_error(null_disparity_level(object, workers = 0), "workers")
    expect_error(
        null_disparity_level(object, nsim = 3, batch_size = 4),
        "batch_size"
    )
    expect_error(null_disparity_level(object, alpha = 0), "alpha")
    expect_error(null_disparity_level(object, alpha = 1), "alpha")

    without <- reconstruct_empirical_variance(
        example_tree(), example_trait(),
        times = c(1, 1.5), disparity_level = FALSE
    )
    expect_error(
        null_disparity_level(without, nsim = 2),
        "disparity_level = TRUE"
    )
})


test_that("explicit save files round trip and warn before overwriting", {
    skip_if_not_installed("CompQuadForm")
    object <- null_disparity_example()
    path <- tempfile("null-disparity-", fileext = ".rds")
    answer <- null_disparity_level(
        object, nsim = 3L, seed = 11L, progress = FALSE,
        save_file = path
    )
    expect_true(file.exists(path))
    expect_identical(readRDS(path), answer)
    expect_warning(
        null_disparity_level(
            object, nsim = 3L, seed = 11L, progress = FALSE,
            save_file = path
        ),
        "Overwriting"
    )
})


test_that("PSOCK errors are reported and the cluster is closed", {
    skip_if_not_installed("CompQuadForm")
    before <- showConnections(all = TRUE)
    invalid_target <- list(
        conditional_weights = NA_real_,
        eta_map = matrix(0, nrow = 1L, ncol = 1L),
        residual_map = matrix(0, nrow = 0L, ncol = 1L),
        unconditional_weights = 1,
        unconditional_shift = 0
    )
    prep <- list(targets = list(invalid_target))
    W <- matrix(1, nrow = 1L, ncol = 2L)
    expect_error(
        .null_disparity_run_batches(
            prep, W, batches = list(1L, 2L),
            workers = 2L, progress = FALSE
        ),
        "batch .*worker.*weights and noncentralities"
    )
    after <- showConnections(all = TRUE)
    expect_identical(rownames(after), rownames(before))
})


test_that("package implementation contains no fork backend", {
    package_r <- list.files(
        testthat::test_path("..", "..", "R"),
        pattern = "\\.[Rr]$", full.names = TRUE
    )
    code <- unlist(lapply(package_r, readLines, warn = FALSE))
    expect_false(any(grepl(
        "mclapply|mcparallel|makeForkCluster", code
    )))
})
