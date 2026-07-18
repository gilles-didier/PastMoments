## =============================================================================
## Ornstein--Uhlenbeck setup and conditional Gaussian distribution
## =============================================================================

.tip_distance_matrix_ou <- function(tree, depths_tree, get_mrca) {
    n_tips <- length(tree$tip.label)
    tip_depths <- depths_tree[seq_len(n_tips)]
    D <- matrix(0, n_tips, n_tips)

    if (n_tips > 1L) {
        for (i in seq_len(n_tips - 1L)) {
            for (j in (i + 1L):n_tips) {
                shared_depth <- depths_tree[get_mrca(i, j)]
                distance <- tip_depths[i] + tip_depths[j] - 2 * shared_depth
                D[i, j] <- D[j, i] <- max(0, distance)
            }
        }
    }

    D
}


.reml_at_alpha_ou <- function(alpha, DYY, y, sigma2 = NULL,
                              keep_matrices = FALSE) {
    invalid <- function(message) {
        list(
            valid = FALSE,
            alpha = alpha,
            logLik = -Inf,
            message = message
        )
    }

    if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0) {
        return(invalid("alpha is not strictly positive and finite"))
    }

    n <- length(y)
    RYY <- exp(-alpha * DYY)
    diag(RYY) <- 1
    RYY <- (RYY + t(RYY)) / 2

    UYY <- tryCatch(
        chol(RYY),
        error = function(e) NULL
    )
    if (is.null(UYY)) {
        return(invalid("the OU tip correlation matrix is not positive definite"))
    }

    one <- rep(1, n)
    alpha_one <- .chol_solve(UYY, one)
    alpha_y <- .chol_solve(UYY, y)
    q <- as.numeric(crossprod(one, alpha_one))

    if (!is.finite(q) || q <= 0) {
        return(invalid("the OU mean-information quantity is not positive"))
    }

    theta_hat <- as.numeric(crossprod(one, alpha_y)) / q
    residual <- as.numeric(y - theta_hat)
    alpha_residual <- alpha_y - theta_hat * alpha_one
    rss <- as.numeric(crossprod(residual, alpha_residual))
    rss_tol <- 1e-12 * max(1, sum(residual^2))

    if (is.finite(rss) && rss < 0 && rss > -rss_tol) {
        rss <- 0
    }
    if (!is.finite(rss) || rss <= 0) {
        return(invalid("the OU restricted residual sum of squares is not positive"))
    }

    logdet_R <- 2 * sum(log(diag(UYY)))

    if (is.null(sigma2)) {
        tau2 <- rss / (n - 1L)
        diffusion_sigma2 <- 2 * alpha * tau2
        logLik <- -0.5 * (
            (n - 1L) * (log(2 * pi * tau2) + 1) +
                logdet_R + log(q)
        )
    } else {
        tau2 <- sigma2 / (2 * alpha)
        diffusion_sigma2 <- sigma2
        if (!is.finite(tau2) || tau2 <= 0) {
            return(invalid("the stationary variance implied by sigma2 is not positive"))
        }
        logLik <- -0.5 * (
            (n - 1L) * log(2 * pi * tau2) +
                logdet_R + log(q) + rss / tau2
        )
    }

    ans <- list(
        valid = TRUE,
        alpha = alpha,
        logLik = logLik,
        theta_hat = theta_hat,
        tau2 = tau2,
        sigma2 = diffusion_sigma2,
        rss = rss,
        q = q,
        logdet_R = logdet_R
    )

    if (isTRUE(keep_matrices)) {
        ans$RYY <- RYY
        ans$UYY <- UYY
        ans$alpha_one <- alpha_one
        ans$alpha_y <- alpha_y
        ans$alpha_residual <- alpha_residual
    }

    ans
}


.fit_parameters_ou <- function(DYY, y, total_depth, alpha = NULL,
                               sigma2 = NULL, alpha_bounds = NULL,
                               alpha_grid_size = 80L) {
    alpha_was_null <- is.null(alpha)
    sigma2_was_null <- is.null(sigma2)

    if (!is.null(sigma2)) {
        sigma2 <- as.numeric(sigma2)
        if (length(sigma2) != 1L || !is.finite(sigma2) || sigma2 <= 0) {
            stop("sigma2 must be a strictly positive finite scalar.")
        }
    }

    if (!is.numeric(alpha_grid_size) || length(alpha_grid_size) != 1L ||
        !is.finite(alpha_grid_size) || alpha_grid_size < 10 ||
        alpha_grid_size != as.integer(alpha_grid_size)) {
        stop("alpha_grid_size must be an integer greater than or equal to 10.")
    }
    alpha_grid_size <- as.integer(alpha_grid_size)

    fit_one <- function(a, keep_matrices = FALSE) {
        .reml_at_alpha_ou(
            alpha = a,
            DYY = DYY,
            y = y,
            sigma2 = sigma2,
            keep_matrices = keep_matrices
        )
    }

    profile_row <- function(fit) {
        data.frame(
            alpha = fit$alpha,
            logLik = fit$logLik,
            theta = if (isTRUE(fit$valid)) fit$theta_hat else NA_real_,
            tau2 = if (isTRUE(fit$valid)) fit$tau2 else NA_real_,
            sigma2 = if (isTRUE(fit$valid)) fit$sigma2 else NA_real_,
            valid = isTRUE(fit$valid),
            stringsAsFactors = FALSE
        )
    }

    if (!is.null(alpha)) {
        alpha <- as.numeric(alpha)
        if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0) {
            stop("alpha must be a strictly positive finite scalar or NULL.")
        }

        final_fit <- fit_one(alpha, keep_matrices = TRUE)
        if (!isTRUE(final_fit$valid)) {
            stop("Could not evaluate the OU model at the supplied alpha: ",
                 final_fit$message, ".", call. = FALSE)
        }

        profile <- profile_row(final_fit)
        profile$is_optimum <- TRUE
        return(list(
            fit = final_fit,
            profile = profile,
            alpha_bounds = c(alpha, alpha),
            alpha_boundary = "fixed",
            alpha_estimated = FALSE,
            sigma2_estimated = sigma2_was_null
        ))
    }

    if (is.null(alpha_bounds)) {
        alpha_bounds <- c(1e-4 / total_depth, 100 / total_depth)
    } else {
        alpha_bounds <- as.numeric(alpha_bounds)
    }
    if (length(alpha_bounds) != 2L || any(!is.finite(alpha_bounds)) ||
        any(alpha_bounds <= 0) || alpha_bounds[1] >= alpha_bounds[2]) {
        stop("alpha_bounds must contain two strictly positive increasing values.")
    }

    log_grid <- seq(
        log(alpha_bounds[1]),
        log(alpha_bounds[2]),
        length.out = alpha_grid_size
    )
    alpha_grid <- exp(log_grid)
    grid_fits <- lapply(alpha_grid, fit_one)
    grid_logLik <- vapply(grid_fits, function(z) z$logLik, numeric(1))

    if (!any(is.finite(grid_logLik))) {
        stop(
            "The OU profile likelihood could not be evaluated within alpha_bounds.",
            call. = FALSE
        )
    }

    best_index <- which.max(grid_logLik)
    candidate_fits <- list(grid_fits[[best_index]])

    if (best_index > 1L && best_index < length(alpha_grid)) {
        objective <- function(log_alpha) {
            value <- fit_one(exp(log_alpha))$logLik
            if (is.finite(value)) value else -(.Machine$double.xmax / 100)
        }
        refined <- stats::optimize(
            objective,
            interval = c(log_grid[best_index - 1L], log_grid[best_index + 1L]),
            maximum = TRUE
        )
        refined_fit <- fit_one(exp(refined$maximum))
        if (isTRUE(refined_fit$valid)) {
            candidate_fits[[length(candidate_fits) + 1L]] <- refined_fit
        }
    }

    candidate_logLik <- vapply(candidate_fits, function(z) z$logLik, numeric(1))
    selected <- candidate_fits[[which.max(candidate_logLik)]]
    final_fit <- fit_one(selected$alpha, keep_matrices = TRUE)

    boundary_tol <- 1e-6
    if (final_fit$alpha <= alpha_bounds[1] * (1 + boundary_tol)) {
        alpha_boundary <- "lower"
        warning(
            "The OU profile likelihood is maximized at the lower alpha bound; ",
            "the data may favor the Brownian boundary. Consider inspecting or ",
            "extending alpha_bounds.",
            call. = FALSE
        )
    } else if (final_fit$alpha >= alpha_bounds[2] * (1 - boundary_tol)) {
        alpha_boundary <- "upper"
        warning(
            "The OU profile likelihood is maximized at the upper alpha bound. ",
            "Consider extending alpha_bounds.",
            call. = FALSE
        )
    } else {
        alpha_boundary <- "none"
    }

    profile <- do.call(rbind, lapply(grid_fits, profile_row))
    if (all(abs(log(profile$alpha / final_fit$alpha)) > 1e-10)) {
        profile <- rbind(profile, profile_row(final_fit))
    }
    profile <- profile[order(profile$alpha), , drop = FALSE]
    profile$is_optimum <- abs(log(profile$alpha / final_fit$alpha)) <= 1e-8
    rownames(profile) <- NULL

    list(
        fit = final_fit,
        profile = profile,
        alpha_bounds = alpha_bounds,
        alpha_boundary = alpha_boundary,
        alpha_estimated = alpha_was_null,
        sigma2_estimated = sigma2_was_null
    )
}


.prepare_setup_ou <- function(tree, trait, alpha = NULL, sigma2 = NULL,
                              alpha_bounds = NULL, alpha_grid_size = 80L) {
    .validate_tree(tree)
    trait <- .align_trait_to_tree(tree, trait)

    n_tips <- length(tree$tip.label)
    depths_tree <- .compute_node_depths(tree)
    tip_depths <- depths_tree[seq_len(n_tips)]
    get_mrca <- .get_mrca_function(tree)
    total_depth <- max(depths_tree)
    DYY <- .tip_distance_matrix_ou(tree, depths_tree, get_mrca)

    parameter_fit <- .fit_parameters_ou(
        DYY = DYY,
        y = as.numeric(trait),
        total_depth = total_depth,
        alpha = alpha,
        sigma2 = sigma2,
        alpha_bounds = alpha_bounds,
        alpha_grid_size = alpha_grid_size
    )
    fit <- parameter_fit$fit

    root_to_tips <- exp(-fit$alpha * tip_depths)
    root_mean <- fit$theta_hat +
        as.numeric(crossprod(root_to_tips, fit$alpha_residual))
    alpha_root <- .chol_solve(fit$UYY, root_to_tips)
    root_L <- 1 - as.numeric(crossprod(root_to_tips, fit$alpha_one))
    root_covariance0 <- 1 -
        as.numeric(crossprod(root_to_tips, alpha_root)) +
        root_L^2 / fit$q
    if (is.finite(root_covariance0) && root_covariance0 < 0 &&
        root_covariance0 > -1e-10) {
        root_covariance0 <- 0
    }

    list(
        model = "Ornstein--Uhlenbeck",
        trait = trait,
        alpha = fit$alpha,
        theta_estimate = fit$theta_hat,
        tau2 = fit$tau2,
        sigma2 = fit$sigma2,
        root_estimate = root_mean,
        root_variance = fit$tau2 * root_covariance0,
        alpha_estimated = parameter_fit$alpha_estimated,
        sigma2_estimated = parameter_fit$sigma2_estimated,
        alpha_profile = parameter_fit$profile,
        alpha_bounds = parameter_fit$alpha_bounds,
        alpha_boundary = parameter_fit$alpha_boundary,
        depths_tree = depths_tree,
        tip_depths = tip_depths,
        n_tips = n_tips,
        total_depth = total_depth,
        get_mrca = get_mrca,
        DYY = DYY,
        RYY = fit$RYY,
        UYY = fit$UYY,
        alpha_one = fit$alpha_one,
        alpha_residual = fit$alpha_residual,
        q = fit$q
    )
}


.compute_active_conditional_ou <- function(tree, setup, active_edges, time,
                                           check_psd = FALSE,
                                           psd_tol = 1e-10) {
    n <- length(active_edges)
    if (n == 0L) {
        return(list(
            mean = numeric(0),
            covariance0 = matrix(0, 0, 0),
            active_edges = integer(0)
        ))
    }

    alpha <- setup$alpha
    depths_tree <- setup$depths_tree
    get_mrca <- setup$get_mrca

    RXX <- diag(1, n)
    if (n > 1L) {
        for (i in seq_len(n - 1L)) {
            child_i <- tree$edge[active_edges[i], 2]

            for (j in (i + 1L):n) {
                child_j <- tree$edge[active_edges[j], 2]
                shared_depth <- min(
                    time,
                    depths_tree[get_mrca(child_i, child_j)]
                )
                distance <- 2 * (time - shared_depth)
                RXX[i, j] <- RXX[j, i] <- exp(-alpha * max(0, distance))
            }
        }
    }

    RXY <- matrix(0, n, setup$n_tips)
    for (i in seq_along(active_edges)) {
        child_i <- tree$edge[active_edges[i], 2]

        for (j in seq_len(setup$n_tips)) {
            shared_depth <- min(
                time,
                depths_tree[get_mrca(child_i, j)]
            )
            distance <- time + setup$tip_depths[j] - 2 * shared_depth
            RXY[i, j] <- exp(-alpha * max(0, distance))
        }
    }

    mean_vec <- setup$theta_estimate +
        as.vector(RXY %*% setup$alpha_residual)
    L <- rep(1, n) - as.vector(RXY %*% setup$alpha_one)

    # Conditional correlation-scale covariance after integrating the unknown
    # stationary mean under its improper flat prior.
    Z <- forwardsolve(t(setup$UYY), t(RXY))
    C0 <- RXX - crossprod(Z) + tcrossprod(L) / setup$q
    C0 <- (C0 + t(C0)) / 2

    if (isTRUE(check_psd)) {
        .check_psd(
            C0,
            sprintf("OU conditional covariance at time %g", time),
            psd_tol
        )
    }

    list(
        mean = mean_vec,
        covariance0 = C0,
        active_edges = active_edges
    )
}
