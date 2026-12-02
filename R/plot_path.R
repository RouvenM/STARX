# Internal helper to prepare 1D or 2D-slice path fits and axis metadata
.prepare_path_slice <- function(fit, Y = NULL, VARpen = NULL, log_lambda = TRUE,
                                vary = c("lambda1", "lambda2"), fixed_lambda = NULL, ...) {
  if (is.null(Y)) {
    Y <- fit$Y
    if (is.null(Y)) {
      stop("Data matrix Y was not found in 'fit' object. Please provide Y explicitly.")
    }
  }
  
  if (is.null(VARpen)) {
    VARpen <- fit$VARpen
    if (is.null(VARpen)) {
      stop("VAR penalty was not found in 'fit' object. Please provide 'VARpen' explicitly.")
    }
  }
  
  lambda_grid <- fit$lambdas
  if (is.null(lambda_grid)) {
    stop("No lambda grid found in the provided fit object.")
  }
  
  p <- fit$p
  k <- fit$k
  is_2d <- is.matrix(lambda_grid) && ncol(lambda_grid) == 2
  
  if (!is_2d) {
    if (!is.null(fixed_lambda)) {
      warning("fixed_lambda is only used for 2D penalty grids and will be ignored.")
    }
    
    x_grid <- as.numeric(lambda_grid)
    fit_slice <- sparseVAR(
      Y = Y,
      p = p,
      VARpen = VARpen,
      VARlseq = x_grid,
      selection = "none",
      ...
    )
    
    opt_val <- if (!is.null(fit$lambda_opt) && length(fit$lambda_opt) == 1 && !is.na(fit$lambda_opt)) {
      as.numeric(fit$lambda_opt)
    } else {
      NULL
    }
    se_opt_val <- if (!is.null(fit$lambda_SEopt) && length(fit$lambda_SEopt) == 1 && !is.na(fit$lambda_SEopt)) {
      as.numeric(fit$lambda_SEopt)
    } else {
      NULL
    }
    
    use_log <- isTRUE(log_lambda) && all(x_grid > 0)
    if (isTRUE(log_lambda) && !use_log) {
      warning("Non-positive lambda values in grid; using linear scale instead of log scale.")
    }
    
    x_vals <- if (use_log) log(x_grid) else x_grid
    x_label <- if (use_log) expression(log(lambda)) else expression(lambda)
    if (use_log) {
      if (!is.null(opt_val)) opt_val <- if (opt_val > 0) log(opt_val) else NULL
      if (!is.null(se_opt_val)) se_opt_val <- if (se_opt_val > 0) log(se_opt_val) else NULL
    }
    
    phi_arr <- fit_slice$Phihat
    if (length(dim(phi_arr)) == 2) {
      phi_arr <- array(phi_arr, dim = c(k, k * p, 1))
    }
    
    return(list(
      phi_arr = phi_arr,
      x_vals = x_vals,
      x_label = x_label,
      opt_val = opt_val,
      se_opt_val = se_opt_val,
      subtitle = NULL,
      p = p,
      k = k
    ))
  }
  
  # 2D penalty grid: extract 1D slice along vary with the other parameter held fixed
  l1_u <- sort(unique(as.numeric(lambda_grid[, 1])))
  l2_u <- sort(unique(as.numeric(lambda_grid[, 2])))
  
  if (length(l1_u) == 1 && length(l2_u) > 1) {
    vary <- "lambda2"
  } else if (length(l2_u) == 1 && length(l1_u) > 1) {
    vary <- "lambda1"
  } else {
    vary <- match.arg(vary)
  }
  
  vary_idx <- if (vary == "lambda1") 1L else 2L
  fixed_idx <- 3L - vary_idx
  x_grid <- if (vary_idx == 1L) l1_u else l2_u
  fixed_u <- if (fixed_idx == 1L) l1_u else l2_u
  
  has_se <- !is.null(fit$lambda_SEopt) && length(fit$lambda_SEopt) == 2 && !any(is.na(fit$lambda_SEopt))
  has_opt <- !is.null(fit$lambda_opt) && length(fit$lambda_opt) == 2 && !any(is.na(fit$lambda_opt))
  
  fixed_source <- NULL
  if (is.null(fixed_lambda)) {
    if (has_se) {
      fixed_val <- as.numeric(fit$lambda_SEopt[fixed_idx])
      fixed_source <- "1-SE"
    } else if (has_opt) {
      fixed_val <- as.numeric(fit$lambda_opt[fixed_idx])
      fixed_source <- "opt"
    } else {
      fixed_val <- fixed_u[ceiling(length(fixed_u) / 2)]
      fixed_source <- "grid median"
    }
  } else if (is.character(fixed_lambda) && length(fixed_lambda) == 1) {
    mode <- match.arg(fixed_lambda, c("se", "opt"))
    if (mode == "se") {
      if (!has_se) stop("fixed_lambda = 'se' requires a CV fit with lambda_SEopt.")
      fixed_val <- as.numeric(fit$lambda_SEopt[fixed_idx])
      fixed_source <- "1-SE"
    } else {
      if (!has_opt) stop("fixed_lambda = 'opt' requires a CV fit with lambda_opt.")
      fixed_val <- as.numeric(fit$lambda_opt[fixed_idx])
      fixed_source <- "opt"
    }
  } else if (is.numeric(fixed_lambda) && length(fixed_lambda) == 1 &&
             !is.na(fixed_lambda) && fixed_lambda >= 0) {
    fixed_val <- as.numeric(fixed_lambda)
  } else {
    stop("fixed_lambda must be NULL, 'se', 'opt', or a single non-negative numeric value.")
  }
  
  if (vary_idx == 1L) {
    fit_slice <- sparseVAR(
      Y = Y,
      p = p,
      VARpen = VARpen,
      VARlseq = x_grid,
      VARlseq2 = fixed_val,
      selection = "none",
      ...
    )
  } else {
    fit_slice <- sparseVAR(
      Y = Y,
      p = p,
      VARpen = VARpen,
      VARlseq = fixed_val,
      VARlseq2 = x_grid,
      selection = "none",
      ...
    )
  }
  
  # Only draw opt / 1-SE reference lines if they lie on the displayed slice
  tol_match <- 1e-8 * max(1, abs(fixed_val))
  opt_val <- if (has_opt && abs(as.numeric(fit$lambda_opt[fixed_idx]) - fixed_val) <= tol_match) {
    as.numeric(fit$lambda_opt[vary_idx])
  } else {
    NULL
  }
  se_opt_val <- if (has_se && abs(as.numeric(fit$lambda_SEopt[fixed_idx]) - fixed_val) <= tol_match) {
    as.numeric(fit$lambda_SEopt[vary_idx])
  } else {
    NULL
  }
  
  use_log <- isTRUE(log_lambda) && all(x_grid > 0)
  if (isTRUE(log_lambda) && !use_log) {
    warning("Non-positive lambda values in slice; using linear scale instead of log scale.")
  }
  
  is_hlagfused <- identical(VARpen, "HLagFused")
  if (vary_idx == 1L) {
    x_label <- if (use_log) {
      if (is_hlagfused) expression(log(lambda[1]) ~ "(HLag)") else expression(log(lambda[1]))
    } else {
      if (is_hlagfused) expression(lambda[1] ~ "(HLag)") else expression(lambda[1])
    }
    fixed_name <- if (is_hlagfused) "lambda2 (LagFused)" else "lambda2"
  } else {
    x_label <- if (use_log) {
      if (is_hlagfused) expression(log(lambda[2]) ~ "(LagFused)") else expression(log(lambda[2]))
    } else {
      if (is_hlagfused) expression(lambda[2] ~ "(LagFused)") else expression(lambda[2])
    }
    fixed_name <- if (is_hlagfused) "lambda1 (HLag)" else "lambda1"
  }
  
  subtitle <- if (!is.null(fixed_source)) {
    sprintf("Fixed %s = %s (%s)", fixed_name, signif(fixed_val, 4), fixed_source)
  } else {
    sprintf("Fixed %s = %s", fixed_name, signif(fixed_val, 4))
  }
  
  x_vals <- if (use_log) log(x_grid) else x_grid
  if (use_log) {
    if (!is.null(opt_val)) opt_val <- if (opt_val > 0) log(opt_val) else NULL
    if (!is.null(se_opt_val)) se_opt_val <- if (se_opt_val > 0) log(se_opt_val) else NULL
  }
  
  phi_arr <- fit_slice$Phihat
  if (length(dim(phi_arr)) == 2) {
    phi_arr <- array(phi_arr, dim = c(k, k * p, 1))
  }
  
  list(
    phi_arr = phi_arr,
    x_vals = x_vals,
    x_label = x_label,
    opt_val = opt_val,
    se_opt_val = se_opt_val,
    subtitle = subtitle,
    p = p,
    k = k
  )
}


#' Plot Frobenius Norm Paths of Lag Matrices Across Lambda
#'
#' Re-fits the sparse VAR model over the saved lambda grid (or a 1D slice for 2D penalties
#' such as \code{"HLagFused"}) and plots the Frobenius norm of each lag matrix \eqn{\Phi^{(\ell)}}
#' as a function of \eqn{\lambda}.
#'
#' @param fit A fitted object returned by \code{\link{sparseVAR}} (or \code{cv.sparseVAR})
#'   with class \code{"bigtime.VAR"}.
#' @param Y Optional numeric matrix of time series data. If \code{NULL}, uses \code{fit$Y}.
#' @param VARpen Optional character string specifying the VAR penalty. If \code{NULL},
#'   uses \code{fit$VARpen}.
#' @param log_lambda Logical; if \code{TRUE}, the x-axis displays \eqn{\log(\lambda)}. Defaults to \code{TRUE}.
#' @param vary For 2D penalty grids, which parameter to vary along the x-axis: \code{"lambda1"} (default) or \code{"lambda2"}.
#' @param fixed_lambda For 2D penalty grids, value at which to hold the other parameter fixed:
#'   \code{NULL} (defaults to 1-SE CV value if available, else grid median), \code{"se"}, \code{"opt"}, or a numeric scalar.
#' @param ... Additional arguments passed down to \code{\link{sparseVAR}}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object showing the Frobenius norm paths across the lambda grid.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_vline labs theme_minimal
plot_frobenius_path <- function(fit, Y = NULL, VARpen = NULL, log_lambda = TRUE,
                                vary = c("lambda1", "lambda2"), fixed_lambda = NULL, ...) {
  
  prep <- .prepare_path_slice(
    fit = fit, Y = Y, VARpen = VARpen, log_lambda = log_lambda,
    vary = vary, fixed_lambda = fixed_lambda, ...
  )
  
  p <- prep$p
  k <- prep$k
  ngrid <- length(prep$x_vals)
  
  norm_list <- lapply(seq_len(ngrid), function(idx) {
    phi_mat <- matrix(prep$phi_arr[, , idx], nrow = k, ncol = k * p)
    lag_norms <- numeric(p)
    for (lag in seq_len(p)) {
      col_indices <- ((lag - 1) * k + 1):(lag * k)
      phi_lag <- phi_mat[, col_indices, drop = FALSE]
      lag_norms[lag] <- norm(phi_lag, type = "F")
    }
    
    data.frame(
      x_val = prep$x_vals[idx],
      lag = factor(paste0("Lag ", seq_len(p)), levels = paste0("Lag ", seq_len(p))),
      frobenius_norm = lag_norms
    )
  })
  
  plot_data <- do.call(rbind, norm_list)
  
  p_obj <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x_val, y = frobenius_norm, color = lag)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::labs(
      x = prep$x_label,
      y = expression(paste("||", Phi^{(l)}, "||"[F])),
      color = "Lag Matrix",
      title = "Frobenius Norm Paths across Penalty Grid",
      subtitle = prep$subtitle
    ) +
    ggplot2::theme_minimal()
  
  # Add vertical reference lines for optimal (dashed) and 1-SE (dotted) lambda
  if (!is.null(prep$opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = prep$opt_val, linetype = "dashed", color = "black", linewidth = 1.1)
  }
  if (!is.null(prep$se_opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = prep$se_opt_val, linetype = "dotted", color = "black", linewidth = 1.1)
  }
  
  return(p_obj)
}


#' Plot Row-wise Frobenius Norm Paths of Lag Matrices Across Lambda
#'
#' Re-fits the sparse VAR model over the saved lambda grid (or a 1D slice for 2D penalties
#' such as \code{"HLagFused"}) and plots the row-wise Frobenius (L2) norms for each row of
#' each lag matrix \eqn{\Phi^{(\ell)}} as a function of \eqn{\lambda}.
#'
#' @param fit A fitted object returned by \code{\link{sparseVAR}} (or \code{cv.sparseVAR})
#'   with class \code{"bigtime.VAR"}.
#' @param Y Optional numeric matrix of time series data. If \code{NULL}, uses \code{fit$Y}.
#' @param VARpen Optional character string specifying the VAR penalty. If \code{NULL},
#'   uses \code{fit$VARpen}.
#' @param log_lambda Logical; if \code{TRUE}, the x-axis displays \eqn{\log(\lambda)}. Defaults to \code{TRUE}.
#' @param vary For 2D penalty grids, which parameter to vary along the x-axis: \code{"lambda1"} (default) or \code{"lambda2"}.
#' @param fixed_lambda For 2D penalty grids, value at which to hold the other parameter fixed:
#'   \code{NULL} (defaults to 1-SE CV value if available, else grid median), \code{"se"}, \code{"opt"}, or a numeric scalar.
#' @param ... Additional arguments passed down to \code{\link{sparseVAR}}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object showing row-wise norm paths across the lambda grid, faceted by target variable.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_vline labs theme_minimal facet_wrap
plot_row_frobenius_path <- function(fit, Y = NULL, VARpen = NULL, log_lambda = TRUE,
                                    vary = c("lambda1", "lambda2"), fixed_lambda = NULL, ...) {
  
  prep <- .prepare_path_slice(
    fit = fit, Y = Y, VARpen = VARpen, log_lambda = log_lambda,
    vary = vary, fixed_lambda = fixed_lambda, ...
  )
  
  p <- prep$p
  k <- prep$k
  ngrid <- length(prep$x_vals)
  series_names <- if (!is.null(fit$series_names)) fit$series_names else paste0("Row ", seq_len(k))
  
  norm_list <- lapply(seq_len(ngrid), function(idx) {
    phi_mat <- matrix(prep$phi_arr[, , idx], nrow = k, ncol = k * p)
    grid_rows <- vector("list", p)
    for (lag in seq_len(p)) {
      col_indices <- ((lag - 1) * k + 1):(lag * k)
      phi_lag <- phi_mat[, col_indices, drop = FALSE]
      row_norms <- sqrt(rowSums(phi_lag^2))
      
      grid_rows[[lag]] <- data.frame(
        x_val = prep$x_vals[idx],
        lag = factor(paste0("Lag ", lag), levels = paste0("Lag ", seq_len(p))),
        row_variable = factor(series_names, levels = series_names),
        row_norm = row_norms
      )
    }
    
    do.call(rbind, grid_rows)
  })
  
  plot_data <- do.call(rbind, norm_list)
  
  p_obj <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x_val, y = row_norm, color = lag)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::facet_wrap(~ row_variable) +
    ggplot2::labs(
      x = prep$x_label,
      y = expression(paste("||", Phi[i, "."], "||"[2]^{(l)})),
      color = "Lag",
      title = "Row-wise Frobenius Norm Paths across Penalty Grid",
      subtitle = prep$subtitle
    ) +
    ggplot2::theme_minimal()
  
  # Add vertical reference lines for optimal (dashed) and 1-SE (dotted) lambda
  if (!is.null(prep$opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = prep$opt_val, linetype = "dashed", color = "black", linewidth = 1.1)
  }
  if (!is.null(prep$se_opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = prep$se_opt_val, linetype = "dotted", color = "black", linewidth = 1.1)
  }
  
  return(p_obj)
}


#' Plot Individual Coefficient Paths Across Lambda
#'
#' Re-fits the sparse VAR model over the saved lambda grid (or a 1D slice for 2D penalties
#' such as \code{"HLagFused"}) and plots the raw coefficient values \eqn{\phi_{ij}^{(\ell)}}
#' for each variable pair as a function of \eqn{\lambda}.
#'
#' @param fit A fitted object returned by \code{\link{sparseVAR}} (or \code{cv.sparseVAR})
#'   with class \code{"bigtime.VAR"}.
#' @param Y Optional numeric matrix of time series data. If \code{NULL}, uses \code{fit$Y}.
#' @param VARpen Optional character string specifying the VAR penalty. If \code{NULL},
#'   uses \code{fit$VARpen}.
#' @param log_lambda Logical; if \code{TRUE}, the x-axis displays \eqn{\log(\lambda)}. Defaults to \code{TRUE}.
#' @param vary For 2D penalty grids, which parameter to vary along the x-axis: \code{"lambda1"} (default) or \code{"lambda2"}.
#' @param fixed_lambda For 2D penalty grids, value at which to hold the other parameter fixed:
#'   \code{NULL} (defaults to 1-SE CV value if available, else grid median), \code{"se"}, \code{"opt"}, or a numeric scalar.
#' @param ... Additional arguments passed down to \code{\link{sparseVAR}}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object showing individual coefficient paths faceted by variable pair.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_hline geom_vline labs theme_minimal facet_wrap
plot_coefficient_path <- function(fit, Y = NULL, VARpen = NULL, log_lambda = TRUE,
                                  vary = c("lambda1", "lambda2"), fixed_lambda = NULL, ...) {
  
  prep <- .prepare_path_slice(
    fit = fit, Y = Y, VARpen = VARpen, log_lambda = log_lambda,
    vary = vary, fixed_lambda = fixed_lambda, ...
  )
  
  p <- prep$p
  k <- prep$k
  ngrid <- length(prep$x_vals)
  series_names <- if (!is.null(fit$series_names)) fit$series_names else paste0("Y", seq_len(k))
  
  coef_list <- lapply(seq_len(ngrid), function(idx) {
    phi_mat <- matrix(prep$phi_arr[, , idx], nrow = k, ncol = k * p)
    grid_coefs <- vector("list", p * k * k)
    pos <- 1L
    for (lag in seq_len(p)) {
      col_indices <- ((lag - 1) * k + 1):(lag * k)
      phi_lag <- phi_mat[, col_indices, drop = FALSE]
      for (i in seq_len(k)) {
        for (j in seq_len(k)) {
          pair_label <- paste0(series_names[j], " -> ", series_names[i])
          grid_coefs[[pos]] <- data.frame(
            x_val = prep$x_vals[idx],
            lag = factor(paste0("Lag ", lag), levels = paste0("Lag ", seq_len(p))),
            pair = factor(pair_label),
            value = phi_lag[i, j]
          )
          pos <- pos + 1L
        }
      }
    }
    
    do.call(rbind, grid_coefs)
  })
  
  plot_data <- do.call(rbind, coef_list)
  
  p_obj <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x_val, y = value, color = lag)) +
    ggplot2::geom_hline(yintercept = 0, color = "gray60", linetype = "solid", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~ pair) +
    ggplot2::labs(
      x = prep$x_label,
      y = expression(hat(phi)[ij]^{(l)}),
      color = "Lag",
      title = "Coefficient Paths across Penalty Grid",
      subtitle = prep$subtitle
    ) +
    ggplot2::theme_minimal()
  
  # Add vertical reference lines for optimal (dashed) and 1-SE (dotted) lambda
  if (!is.null(prep$opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = prep$opt_val, linetype = "dashed", color = "black", linewidth = 1.1)
  }
  if (!is.null(prep$se_opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = prep$se_opt_val, linetype = "dotted", color = "black", linewidth = 1.1)
  }
  
  return(p_obj)
}