

# Simulations and data analyses for the  manuscript : 
# Empirical likelihood confidence regions for ordered bivariate means
#



project_dir <- file.path(
  path.expand("~"),
  "Downloads",
  "Ordered_Bivariate_EL_Revision"
)

output_dir <- file.path(project_dir, "revision_results")
data_dir <- file.path(project_dir, "data")

run_simulations <- TRUE
run_real_data <- TRUE
quick_run <- TRUE

q_chi1_95 <- qchisq(0.95, df = 1)
q_chi2_95 <- qchisq(0.95, df = 2)
q_bar_01_95 <- qchisq(0.90, df = 1)

bar12_cdf <- function(x) {
  0.5 * pchisq(x, df = 1) + 0.5 * pchisq(x, df = 2)
}

q_bar_12_95 <- uniroot(
  function(x) bar12_cdf(x) - 0.95,
  interval = c(0, 20),
  tol = 1e-12
)$root

el_value <- function(value, status, iterations = 0L) {
  list(value = as.numeric(value), status = status, iterations = as.integer(iterations))
}

el_univariate <- function(x, mean0, tol = 1e-12) {
  # Return -2 log empirical likelihood ratio for a scalar mean.
  y <- as.numeric(x) - as.numeric(mean0)
  if (any(!is.finite(y))) return(el_value(NaN, "nonfinite"))
  if (all(abs(y) <= tol)) return(el_value(0, "ok"))
  if (min(y) > 0 || max(y) < 0) return(el_value(Inf, "outside_hull"))
  if (abs(mean(y)) <= tol) return(el_value(0, "ok"))
  
  positive <- y[y > 0]
  negative <- y[y < 0]
  if (length(positive) == 0L || length(negative) == 0L) {
    return(el_value(Inf, "outside_hull"))
  }
  
  lower <- max(-1 / positive)
  upper <- min(-1 / negative)
  eps <- 1e-12 * max(1, abs(lower), abs(upper))
  score <- function(lambda) sum(y / (1 + lambda * y))
  
  fit <- tryCatch(
    uniroot(score, interval = c(lower + eps, upper - eps), tol = tol,
            maxiter = 200L)$root,
    error = function(e) NA_real_
  )
  if (!is.finite(fit)) return(el_value(NaN, "solver_failure"))
  
  den <- 1 + fit * y
  if (any(den <= 0)) return(el_value(NaN, "solver_failure"))
  el_value(max(0, 2 * sum(log(den))), "ok")
}

el_univariate_weights <- function(x, mean0, tol = 1e-12) {
  # Return maximizing weights and multiplier for a feasible scalar mean.
  y <- as.numeric(x) - as.numeric(mean0)
  if (min(y) > 0 || max(y) < 0) {
    stop("mean0 lies outside the scalar convex hull", call. = FALSE)
  }
  if (abs(mean(y)) <= tol) {
    return(list(weights = rep(1 / length(y), length(y)), lambda = 0))
  }
  
  positive <- y[y > 0]
  negative <- y[y < 0]
  if (length(positive) == 0L || length(negative) == 0L) {
    stop("mean0 is on the scalar convex-hull boundary", call. = FALSE)
  }
  lower <- max(-1 / positive)
  upper <- min(-1 / negative)
  eps <- 1e-12 * max(1, abs(lower), abs(upper))
  score <- function(lambda) sum(y / (1 + lambda * y))
  lambda <- uniroot(
    score,
    interval = c(lower + eps, upper - eps),
    tol = tol,
    maxiter = 200L
  )$root
  weights <- 1 / (length(y) * (1 + lambda * y))
  list(weights = weights, lambda = lambda)
}

point_in_hull_2d <- function(x, point, tol = 1e-10) {
  x <- as.matrix(x)
  point <- as.numeric(point)
  if (ncol(x) != 2L || length(point) != 2L || nrow(x) < 3L) return(FALSE)
  if (qr(sweep(x, 2, colMeans(x), FUN = "-"))$rank < 2L) return(FALSE)
  
  hull_index <- chull(x[, 1], x[, 2])
  polygon <- x[hull_index, , drop = FALSE]
  polygon_next <- polygon[c(2:nrow(polygon), 1L), , drop = FALSE]
  edge <- polygon_next - polygon
  rel <- matrix(point, nrow = nrow(polygon), ncol = 2L, byrow = TRUE) - polygon
  signed_distance <- (edge[, 1] * rel[, 2] - edge[, 2] * rel[, 1]) /
    sqrt(rowSums(edge^2))
  all(signed_distance >= -tol) || all(signed_distance <= tol)
}

el_bivariate <- function(x, mean0, tol = 1e-10, max_iter = 100L) {
  # Return -2 log empirical likelihood ratio for a bivariate mean.
  x <- as.matrix(x)
  mean0 <- as.numeric(mean0)
  if (length(dim(x)) != 2L || ncol(x) != 2L || length(mean0) != 2L) {
    stop("x must be n-by-2 and mean0 must have length 2", call. = FALSE)
  }
  storage.mode(x) <- "double"
  if (any(!is.finite(x))) return(el_value(NaN, "nonfinite"))
  if (!point_in_hull_2d(x, mean0)) return(el_value(Inf, "outside_hull"))
  
  y <- sweep(x, 2, mean0, FUN = "-")
  score0 <- colSums(y)
  if (sqrt(sum(score0^2)) <= tol) return(el_value(0, "ok"))
  
  second <- crossprod(y) / nrow(x)
  lambda <- tryCatch(
    as.numeric(solve(second, colMeans(y))),
    error = function(e) c(0, 0)
  )
  den <- as.numeric(1 + y %*% lambda)
  if (any(den <= 0)) lambda <- c(0, 0)
  
  for (iteration in seq_len(max_iter)) {
    den <- as.numeric(1 + y %*% lambda)
    if (any(den <= 0)) return(el_value(NaN, "solver_failure", iteration))
    score <- colSums(y / den)
    if (max(abs(score)) <= tol * max(1, nrow(x))) {
      return(el_value(max(0, 2 * sum(log(den))), "ok", iteration))
    }
    
    jacobian <- -crossprod(y, y / (den^2))
    step <- tryCatch(
      as.numeric(solve(jacobian, score)),
      error = function(e) rep(NA_real_, 2L)
    )
    if (any(!is.finite(step))) {
      return(el_value(NaN, "solver_failure", iteration))
    }
    
    step_scale <- 1
    old_norm <- sqrt(sum(score^2))
    accepted <- FALSE
    while (step_scale >= 2^-30) {
      trial <- lambda - step_scale * step
      trial_den <- as.numeric(1 + y %*% trial)
      if (all(trial_den > 0)) {
        trial_score <- colSums(y / trial_den)
        if (sqrt(sum(trial_score^2)) < old_norm) {
          lambda <- trial
          accepted <- TRUE
          break
        }
      }
      step_scale <- step_scale * 0.5
    }
    if (!accepted) break
  }
  
  # fallback for a point very close to the sample convex-hull boundary.
  objective <- function(trial) {
    trial_den <- as.numeric(1 + y %*% trial)
    if (any(trial_den <= 0)) return(1e100)
    -sum(log(trial_den))
  }
  gradient <- function(trial) {
    trial_den <- as.numeric(1 + y %*% trial)
    -colSums(y / trial_den)
  }
  
  fallback <- tryCatch(
    constrOptim(
      theta = c(0, 0),
      f = objective,
      grad = gradient,
      ui = y,
      ci = rep(-1 + 1e-12, nrow(y)),
      control = list(reltol = 1e-12, maxit = 1000L)
    ),
    error = function(e) NULL
  )
  if (!is.null(fallback) && fallback$convergence == 0L) {
    den <- as.numeric(1 + y %*% fallback$par)
    score <- colSums(y / den)
    if (all(den > 0) && max(abs(score)) <= 1e-6 * max(1, nrow(x))) {
      iterations <- if (!is.null(fallback$counts[[1]])) fallback$counts[[1]] else max_iter
      return(el_value(max(0, 2 * sum(log(den))), "ok_fallback", iterations))
    }
  }
  el_value(NaN, "solver_failure", max_iter)
}

constrained_joint_statistic <- function(x, mean0) {
  # EL ratio for fixed mean0 relative to the ordered cone mu1 <= mu2.
  numerator <- el_bivariate(x, mean0)
  if (!(numerator$status %in% c("ok", "ok_fallback"))) return(numerator)
  z <- x[, 2] - x[, 1]
  if (mean(z) >= 0) return(numerator)
  denominator <- el_univariate(z, 0)
  if (denominator$status != "ok") {
    return(el_value(NaN, paste0("denominator_", denominator$status)))
  }
  el_value(max(0, numerator$value - denominator$value), "ok")
}

composite_order_statistic <- function(z) {
  # EL ratio for H0:E(Z)=0 versus H1:E(Z)>=0.
  if (mean(z) <= 0) return(el_value(0, "ok"))
  el_univariate(z, 0)
}

rmvnorm2 <- function(n, rho) {
  sigma <- matrix(c(1, rho, rho, 1), nrow = 2L)
  standard_normal <- matrix(rnorm(2L * n), nrow = n, ncol = 2L)
  standard_normal %*% chol(sigma)
}

generate_sample <- function(model, n, mu, rho, sigma_l = 0.6) {
  z <- rmvnorm2(n, rho)
  if (model == "normal") return(sweep(z, 2, mu, FUN = "+"))
  if (model == "t5") {
    w <- rchisq(n, df = 5)
    scaled <- sqrt(3 / 5) * z / sqrt(w / 5)
    return(sweep(scaled, 2, mu, FUN = "+"))
  }
  if (model == "lognormal") {
    centered <- exp(sigma_l * z) - exp(sigma_l^2 / 2)
    scale <- sqrt(exp(2 * sigma_l^2) - exp(sigma_l^2))
    return(sweep(centered / scale, 2, mu, FUN = "+"))
  }
  stop(sprintf("unknown model: %s", model), call. = FALSE)
}

difference_sd <- function(model, rho, sigma_l = 0.6) {
  # Population standard deviation of X2-X1 for the simulation design.
  if (model %in% c("normal", "t5")) {
    corr <- rho
  } else if (model == "lognormal") {
    corr <- (exp(sigma_l^2 * rho) - 1) / (exp(sigma_l^2) - 1)
  } else {
    stop(model, call. = FALSE)
  }
  sqrt(2 * (1 - corr))
}

summarize_binary <- function(values) {
  estimate <- mean(values)
  list(estimate = estimate, mcse = sqrt(estimate * (1 - estimate) / length(values)))
}

increment_status <- function(statuses, status) {
  current <- statuses[[status]]
  statuses[[status]] <- if (is.null(current)) 1L else current + 1L
  statuses
}

status_count <- function(statuses, status) {
  value <- statuses[[status]]
  if (is.null(value)) 0L else as.integer(value)
}

run_setting <- function(seed, model, n, mu, rho, reps, mode) {
  set.seed(seed)
  rejects_chi2 <- logical(0)
  rejects_bar <- logical(0)
  rejects_composite <- logical(0)
  boundary_opt <- logical(0)
  statuses <- list()
  finite_stats <- numeric(0)
  
  for (replicate_index in seq_len(reps)) {
    x <- generate_sample(model, n, mu, rho)
    if (mode %in% c("joint", "power", "local")) {
      tested <- if (mode %in% c("joint", "local")) mu else c(0, 0)
      result <- constrained_joint_statistic(x, tested)
      statuses <- increment_status(statuses, result$status)
      statistic <- result$value
      if (result$status %in% c("ok", "ok_fallback") || is.infinite(statistic)) {
        rejects_chi2 <- c(rejects_chi2, statistic > q_chi2_95)
        rejects_bar <- c(rejects_bar, statistic > q_bar_12_95)
        if (is.finite(statistic)) finite_stats <- c(finite_stats, statistic)
      }
      boundary_opt <- c(boundary_opt, mean(x[, 2] - x[, 1]) < 0)
    } else if (mode == "composite") {
      result <- composite_order_statistic(x[, 2] - x[, 1])
      statuses <- increment_status(statuses, result$status)
      statistic <- result$value
      if (result$status %in% c("ok", "ok_fallback") || is.infinite(statistic)) {
        rejects_composite <- c(rejects_composite, statistic > q_bar_01_95)
        if (is.finite(statistic)) finite_stats <- c(finite_stats, statistic)
      }
    } else {
      stop(mode, call. = FALSE)
    }
  }
  
  valid <- sum(vapply(
    c("ok", "ok_fallback", "outside_hull"),
    function(s) status_count(statuses, s),
    integer(1)
  ))
  output <- list(
    model = model,
    n = as.integer(n),
    rho = rho,
    mu1 = as.numeric(mu[1]),
    mu2 = as.numeric(mu[2]),
    mode = mode,
    reps = as.integer(reps),
    valid = valid,
    failures = reps - valid,
    outside_hull = status_count(statuses, "outside_hull")
  )
  if (length(rejects_chi2) > 0L) {
    summary_chi2 <- summarize_binary(rejects_chi2)
    summary_bar <- summarize_binary(rejects_bar)
    output$reject_chi2 <- summary_chi2$estimate
    output$mcse_chi2 <- summary_chi2$mcse
    output$reject_bar12 <- summary_bar$estimate
    output$mcse_bar12 <- summary_bar$mcse
    output$boundary_optimization_rate <- mean(boundary_opt)
  }
  if (length(rejects_composite) > 0L) {
    summary_composite <- summarize_binary(rejects_composite)
    output$reject_bar01 <- summary_composite$estimate
    output$mcse_bar01 <- summary_composite$mcse
  }
  if (length(finite_stats) > 0L) {
    output$q95_empirical_finite <- as.numeric(quantile(finite_stats, 0.95, names = FALSE))
  }
  output
}

bind_rows_fill <- function(rows) {
  all_names <- unique(unlist(lapply(rows, names), use.names = FALSE))
  normalized <- lapply(rows, function(row) {
    missing_names <- setdiff(all_names, names(row))
    row[missing_names] <- rep(list(NA), length(missing_names))
    as.data.frame(row[all_names], stringsAsFactors = FALSE, check.names = FALSE)
  })
  result <- do.call(rbind, normalized)
  rownames(result) <- NULL
  result
}

with_graphics_devices <- function(pdf_path, png_path, width, height, plot_function) {
  pdf(pdf_path, width = width, height = height, onefile = FALSE)
  tryCatch(plot_function(), finally = dev.off())
  png(png_path, width = width, height = height, units = "in", res = 300)
  tryCatch(plot_function(), finally = dev.off())
}

draw_error_bars <- function(x, y, se, multiplier = 1.96, cap = 0.04) {
  lower <- y - multiplier * se
  upper <- y + multiplier * se
  segments(x, lower, x, upper)
  segments(x - cap, lower, x + cap, lower)
  segments(x - cap, upper, x + cap, upper)
}

simulation_suite <- function(output_dir, quick = FALSE) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  models <- c("normal", "t5", "lognormal")
  rhos <- c(-0.5, 0.3, 0.8)
  sample_sizes <- c(30L, 60L, 100L)
  reps_main <- if (quick) 400L else 5000L
  reps_power <- if (quick) 300L else 3000L
  rows <- list()
  
  set.seed(20260729)
  main_seeds <- sample.int(.Machine$integer.max, 1000L, replace = FALSE)
  main_seed_index <- 0L
  next_seed <- function() {
    main_seed_index <<- main_seed_index + 1L
    main_seeds[main_seed_index]
  }
  set.seed(20260730)
  composite_seeds <- sample.int(.Machine$integer.max, 1000L, replace = FALSE)
  composite_seed_index <- 0L
  next_composite_seed <- function() {
    composite_seed_index <<- composite_seed_index + 1L
    composite_seeds[composite_seed_index]
  }
  
  append_row <- function(row) rows[[length(rows) + 1L]] <<- row
  
  for (model in models) {
    for (rho in rhos) {
      for (n in sample_sizes) {
        append_row(run_setting(next_seed(), model, n, c(0, 1), rho, reps_main, "joint"))
        append_row(run_setting(next_seed(), model, n, c(0, 0), rho, reps_main, "joint"))
        append_row(run_setting(next_seed(), model, n, c(0, 0), rho, reps_main, "composite"))
      }
    }
  }
  
  local_cs <- c(0, 0.5, 1, 2, 4)
  for (model in models) {
    for (n in sample_sizes) {
      for (local_c in local_cs) {
        standardized_delta <- local_c * difference_sd(model, 0.3) / sqrt(n)
        row <- run_setting(
          next_seed(), model, n, c(0, standardized_delta), 0.3, reps_main, "local"
        )
        row$local_c <- local_c
        append_row(row)
      }
    }
  }
  
  deltas <- c(0, 0.1, 0.2, 0.4, 0.6, 0.8, 1)
  power_rows <- list()
  for (model in models) {
    for (n in sample_sizes) {
      for (delta in deltas) {
        row <- run_setting(
          next_seed(), model, n, c(0, delta), 0.3, reps_power, "power"
        )
        row$delta <- delta
        append_row(row)
        power_rows[[length(power_rows) + 1L]] <- row
      }
    }
  }
  
  composite_power_rows <- list()
  local_etas <- c(0, 0.5, 1, 2, 3, 4)
  for (model in models) {
    for (n in sample_sizes) {
      for (local_eta in local_etas) {
        delta <- local_eta * difference_sd(model, 0.3) / sqrt(n)
        row <- run_setting(
          next_composite_seed(), model, n, c(0, delta), 0.3,
          reps_power, "composite"
        )
        row$mode <- "composite_power"
        row$local_eta <- local_eta
        row$delta <- delta
        append_row(row)
        composite_power_rows[[length(composite_power_rows) + 1L]] <- row
      }
    }
  }
  
  results <- bind_rows_fill(rows)
  write.csv(results, file.path(output_dir, "simulation_results.csv"), row.names = FALSE)
  power <- bind_rows_fill(power_rows)
  model_label <- function(model) {
    if (model == "t5") expression(t[5]) else if (model == "normal") "Normal" else "Log-normal"
  }
  model_title_with_n <- function(model, n) {
    if (model == "t5") bquote(t[5] * ", n=" * .(n)) else paste0(model_label(model), ", n=", n)
  }
  
  plot_fixed_power <- function() {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    par(mfrow = c(3, 3), mar = c(3.5, 3.8, 2.2, 0.8), oma = c(0, 0, 0, 0))
    for (row_index in seq_along(models)) {
      model <- models[row_index]
      for (col_index in seq_along(sample_sizes)) {
        n <- sample_sizes[col_index]
        subset <- power[power$model == model & power$n == n, ]
        subset <- subset[order(subset$delta), ]
        plot(subset$delta, subset$reject_bar12, type = "n", pch = 16,
             ylim = c(0, 1), xlim = range(deltas), xlab = if (row_index == 3) expression(delta) else "",
             ylab = if (col_index == 1) "Rejection probability" else "",
             main = model_title_with_n(model, n))
        grid(col = "grey90")
        lines(subset$delta, subset$reject_bar12, type = "o", pch = 16)
        lines(subset$delta, subset$reject_chi2, type = "o", pch = 15, lty = 2)
        abline(h = 0.05, col = "grey65", lwd = 0.8)
        if (row_index == 1 && col_index == 1) {
          legend("bottomright", legend = c(expression(bar(chi)^2[1*","*2]), expression(chi^2[2])),
                 pch = c(16, 15), lty = c(1, 2), bty = "n", cex = 0.8)
        }
      }
    }
  }
  with_graphics_devices(
    file.path(output_dir, "power_fixed_point.pdf"),
    file.path(output_dir, "power_fixed_point.png"),
    10.8, 8.4, plot_fixed_power
  )
  
  local <- results[results$mode == "local", ]
  local$pointwise_coverage <- ifelse(
    local$local_c == 0, 1 - local$reject_bar12, 1 - local$reject_chi2
  )
  local$pointwise_mcse <- ifelse(
    local$local_c == 0, local$mcse_bar12, local$mcse_chi2
  )
  plot_local_coverage <- function() {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    par(mfrow = c(1, 3), mar = c(4, 4, 2.2, 0.7))
    pch_values <- c(16, 17, 15)
    lty_values <- c(1, 2, 3)
    for (model_index in seq_along(models)) {
      model <- models[model_index]
      plot(NA, xlim = range(local_cs), ylim = c(0.80, 1),
           xlab = expression("Standardized distance " * eta),
           ylab = if (model_index == 1) "Pointwise coverage" else "",
           main = model_label(model))
      grid(col = "grey90")
      abline(h = 0.95, lty = 3)
      for (n_index in seq_along(sample_sizes)) {
        n <- sample_sizes[n_index]
        subset <- local[local$model == model & local$n == n, ]
        subset <- subset[order(subset$local_c), ]
        lines(subset$local_c, subset$pointwise_coverage, type = "o",
              pch = pch_values[n_index], lty = lty_values[n_index])
        draw_error_bars(subset$local_c, subset$pointwise_coverage,
                        subset$pointwise_mcse)
      }
      if (model_index == 1) {
        legend("bottomleft", legend = paste0("n=", sample_sizes),
               pch = pch_values, lty = lty_values, bty = "n", cex = 0.8)
      }
    }
  }
  with_graphics_devices(
    file.path(output_dir, "local_boundary_coverage.pdf"),
    file.path(output_dir, "local_boundary_coverage.png"),
    10.8, 3.4, plot_local_coverage
  )
  
  composite_power <- bind_rows_fill(composite_power_rows)
  eta_grid <- seq(0, 4, length.out = 201L)
  asymptotic_power <- 1 - pnorm(qnorm(0.95) - eta_grid)
  plot_composite_power <- function() {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    par(mfrow = c(1, 3), mar = c(4, 4, 2.2, 0.7))
    pch_values <- c(16, 17, 15)
    lty_values <- c(1, 2, 3)
    for (model_index in seq_along(models)) {
      model <- models[model_index]
      plot(NA, xlim = range(local_etas), ylim = c(0, 1),
           xlab = expression("Standardized alternative " * eta),
           ylab = if (model_index == 1) "Rejection probability" else "",
           main = model_label(model))
      grid(col = "grey90")
      for (n_index in seq_along(sample_sizes)) {
        n <- sample_sizes[n_index]
        subset <- composite_power[
          composite_power$model == model & composite_power$n == n,
        ]
        subset <- subset[order(subset$local_eta), ]
        lines(subset$local_eta, subset$reject_bar01, type = "o",
              pch = pch_values[n_index], lty = lty_values[n_index])
        draw_error_bars(subset$local_eta, subset$reject_bar01, subset$mcse_bar01)
      }
      lines(eta_grid, asymptotic_power, lty = 2, lwd = 1.3)
      if (model_index == 1) {
        legend("bottomright", legend = c(paste0("n=", sample_sizes), "Asymptotic"),
               pch = c(pch_values, NA), lty = c(lty_values, 2), bty = "n", cex = 0.8)
      }
    }
  }
  with_graphics_devices(
    file.path(output_dir, "composite_local_power.pdf"),
    file.path(output_dir, "composite_local_power.png"),
    10.8, 3.4, plot_composite_power
  )
  
  metadata <- list(
    seed_main = 20260729L,
    seed_composite_local_power = 20260730L,
    critical_values = list(
      chi1_95 = q_chi1_95,
      chi2_95 = q_chi2_95,
      bar01_95 = q_bar_01_95,
      bar12_95 = q_bar_12_95
    ),
    reps_main = reps_main,
    reps_power = reps_power,
    models = models,
    rhos = rhos,
    sample_sizes = sample_sizes
  )
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package 'jsonlite' is required to write simulation_metadata.json.",
         call. = FALSE)
  }
  jsonlite::write_json(
    metadata,
    path = file.path(output_dir, "simulation_metadata.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
  invisible(results)
}

constrained_scalar_ci <- function(z, alpha = 0.05) {
  # Constrained one-sided test plus truncated ordinary two-sided EL interval.
  z <- as.numeric(z)
  zbar <- mean(z)
  ordinary_null <- el_univariate(z, 0)
  null <- composite_order_statistic(z)
  
  if (null$status != "ok") {
    p_value <- if (is.infinite(null$value)) 0 else NaN
  } else if (null$value <= 1e-12) {
    p_value <- 1
  } else {
    p_value <- 0.5 * pchisq(null$value, df = 1, lower.tail = FALSE)
  }
  
  if (ordinary_null$status == "ok") {
    signed_root <- sign(zbar) * sqrt(ordinary_null$value)
    signed_root_p <- 1 - pnorm(signed_root)
  } else {
    signed_root <- if (zbar >= 0) Inf else -Inf
    signed_root_p <- if (zbar > 0) 0 else 1
  }
  
  cutoff <- qchisq(1 - alpha, df = 1)
  sample_min <- min(z)
  sample_max <- max(z)
  equation <- function(delta) el_univariate(z, delta)$value - cutoff
  lower_unrestricted <- sample_min
  upper_unrestricted <- sample_max
  
  if (zbar > sample_min) {
    lo_left <- sample_min + 1e-10 * max(1, abs(sample_min))
    lower_unrestricted <- tryCatch(
      uniroot(equation, interval = c(lo_left, zbar), tol = 1e-12)$root,
      error = function(e) sample_min
    )
  }
  if (zbar < sample_max) {
    hi_right <- sample_max - 1e-10 * max(1, abs(sample_max))
    upper_unrestricted <- tryCatch(
      uniroot(equation, interval = c(zbar, hi_right), tol = 1e-12)$root,
      error = function(e) sample_max
    )
  }
  
  list(
    n = length(z),
    mean = zbar,
    sd = sd(z),
    one_sided_statistic = null$value,
    one_sided_p = p_value,
    ordinary_el_at_zero = ordinary_null$value,
    signed_root = signed_root,
    signed_root_p = signed_root_p,
    truncated_el_lower = max(0, lower_unrestricted),
    truncated_el_upper = max(0, upper_unrestricted),
    truncated_set_empty = upper_unrestricted < 0
  )
}

analyze_csv_data <- function(output_dir, data_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  rows <- list()
  
  spanish_pre <- c(
    30, 28, 31, 26, 20, 30, 34, 15, 28, 20,
    30, 29, 31, 29, 34, 20, 26, 25, 31, 29
  )
  spanish_post <- c(
    29, 30, 32, 30, 16, 25, 31, 18, 33, 25,
    32, 28, 34, 32, 32, 27, 28, 29, 32, 32
  )
  result <- constrained_scalar_ci(spanish_post - spanish_pre)
  result$dataset <- "El Barmi (1996) Spanish scores"
  result$group <- "All participants"
  result$mean_x1 <- mean(spanish_pre)
  result$mean_x2 <- mean(spanish_post)
  result$constrained_mu1 <- result$mean_x1
  result$constrained_mu2 <- result$mean_x2
  rows[[length(rows) + 1L]] <- result
  
  anorexia_path <- file.path(data_dir, "anorexia.csv")
  if (!file.exists(anorexia_path)) {
    stop(sprintf("Required file not found: %s", anorexia_path), call. = FALSE)
  }
  anorexia <- read.csv(
    anorexia_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required_anorexia <- c("Treat", "Postwt", "Prewt")
  if (!all(required_anorexia %in% names(anorexia))) {
    stop("anorexia.csv must contain Treat, Postwt, and Prewt", call. = FALSE)
  }
  for (treatment in unique(anorexia$Treat)) {
    frame <- anorexia[anorexia$Treat == treatment, , drop = FALSE]
    differences <- frame$Postwt - frame$Prewt
    result <- constrained_scalar_ci(differences)
    result$dataset <- "Anorexia"
    result$group <- as.character(treatment)
    result$mean_x1 <- mean(frame$Prewt)
    result$mean_x2 <- mean(frame$Postwt)
    if (mean(differences) < 0) {
      weights <- el_univariate_weights(differences, 0)$weights
      result$constrained_mu1 <- sum(weights * frame$Prewt)
      result$constrained_mu2 <- sum(weights * frame$Postwt)
    } else {
      result$constrained_mu1 <- result$mean_x1
      result$constrained_mu2 <- result$mean_x2
    }
    rows[[length(rows) + 1L]] <- result
  }
  
  calcium_path <- file.path(data_dir, "CalciumBP.csv")
  if (!file.exists(calcium_path)) {
    stop(sprintf("Required file not found: %s", calcium_path), call. = FALSE)
  }
  calcium <- read.csv(
    calcium_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required_calcium <- c("Treatment", "Decrease")
  if (!all(required_calcium %in% names(calcium))) {
    stop("CalciumBP.csv must contain Treatment and Decrease", call. = FALSE)
  }
  for (treatment in unique(calcium$Treatment)) {
    frame <- calcium[calcium$Treatment == treatment, , drop = FALSE]
    result <- constrained_scalar_ci(frame$Decrease)
    result$dataset <- "CalciumBP"
    result$group <- as.character(treatment)
    result$mean_x1 <- NaN
    result$mean_x2 <- NaN
    rows[[length(rows) + 1L]] <- result
  }
  
  ghana_path <- file.path(data_dir, "bp_ghana.csv")
  if (file.exists(ghana_path)) {
    # Keep the original non-syntactic column name "12Months". Without
    # check.names = FALSE, read.csv() changes it to "X12Months".
    ghana <- read.csv(
      ghana_path,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    if ("X12Months" %in% names(ghana) && !"12Months" %in% names(ghana)) {
      names(ghana)[names(ghana) == "X12Months"] <- "12Months"
    }
    if (!all(c("Baseline", "12Months") %in% names(ghana))) {
      stop("bp_ghana.csv must contain Baseline and 12Months", call. = FALSE)
    }
    complete <- ghana[complete.cases(ghana[, c("Baseline", "12Months")]), ]
    result <- constrained_scalar_ci(complete$Baseline - complete[["12Months"]])
    result$dataset <- "bp_ghana"
    result$group <- "Complete baseline/12-month SBP pairs"
    result$mean_x1 <- mean(complete[["12Months"]])
    result$mean_x2 <- mean(complete$Baseline)
    rows[[length(rows) + 1L]] <- result
  }
  
  output <- bind_rows_fill(rows)
  write.csv(output, file.path(output_dir, "real_data_results.csv"), row.names = FALSE)
  invisible(output)
}










# Run the configured analyses 

run_rstudio_workflow <- function() {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  if (run_simulations) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      install.packages("jsonlite", repos = "https://cloud.r-project.org")
    }
    message("Running simulations...")
    simulation_results <<- simulation_suite(
      output_dir = output_dir,
      quick = quick_run
    )
  }
  
  if (run_real_data) {
    required_files <- c("anorexia.csv", "CalciumBP.csv")
    missing_files <- required_files[
      !file.exists(file.path(data_dir, required_files))
    ]
    if (length(missing_files) > 0L) {
      stop(
        paste(
          "Missing required data files:",
          paste(missing_files, collapse = ", "),
          "in",
          data_dir
        ),
        call. = FALSE
      )
    }
    message("Running real-data analyses...")
    real_data_results <<- analyze_csv_data(
      output_dir = output_dir,
      data_dir = data_dir
    )
    print(real_data_results)
  }
  
  message("Analysis completed. Results saved in: ", output_dir)
  invisible(TRUE)
}



