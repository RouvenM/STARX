#' Plot the Cross Validation Error Curve for a Sparse VAR or VARX
#' @param fit Fitted VAR, VARMA or VARX model.
#' returned by \code{\link{sparseVAR}}, \code{\link{sparseVARMA}} or \code{\link{sparseVARX}}.
#' @param ... Not currently used
#' @export
plot_cv <- function(fit, ...) {
  if ("bigtime.VAR" %in% class(fit)) {
    if (fit$selection != "cv") stop("No cross-validation was used in model estimation. Set selection='cv' in sparseVAR")
    
    ### ORIGINAL START
    # # This copied mostly from ggb package
    # m <- fit$MSFEcv
    # se <- apply(fit$MSFE_all, 2, sd) / sqrt(nrow(fit$MSFE_all))
    # yrang = range(c(m - se, m + se), na.rm = TRUE)
    # par(xpd = FALSE)
    # graphics::plot(fit$lambdas, m, xlab = "lambda",
    #                ylab = "Cross-validation Error",
    #                pch = 19, col = 2, ylim = yrang, log = "x", ...)
    # error_bars(fit$lambdas, m - se, m + se, width = 0.01,
    #            col = "darkgrey")
    # # graphics::abline(v = c(fit$lambda_opt, fit$lambda_SEopt), lty = 3)
    # graphics::abline(v = c(fit$lambda_opt), lty = 'dashed', lwd = 2)
    # graphics::abline(v = c(fit$lambda_SEopt), lty = 'dotted', lwd = 2, col = 2)
    # graphics::legend("top", xpd = TRUE,
    #                  inset = c(0.05, -0.25),
    #                  legend = c("Opt. lambda", "one-SE lambda"),
    #                  col = c(1, 2), lty = c(3, 3), bty = "n", horiz = TRUE, lwd = c(2, 2))
    ### ORIGINAL END
    
    ### IMB START
    m <- unname(fit$MSFEcv)
    se <- apply(fit$MSFE_all, 2, stats::sd) / sqrt(nrow(fit$MSFE_all))
    is_2d <- is.matrix(fit$lambdas) && ncol(fit$lambdas) == 2
    
    if (is_2d) {
      l1 <- as.numeric(fit$lambdas[, 1])
      l2 <- as.numeric(fit$lambdas[, 2])
      u1 <- sort(unique(l1))
      u2 <- sort(unique(l2))
      
      if (length(u1) > 1 && length(u2) > 1) {
        log_x <- all(u1 > 0)
        log_y <- all(u2 > 0)
        x_vals <- if (log_x) log(u1) else u1
        y_vals <- if (log_y) log(u2) else u2
        
        z_mat <- matrix(NA_real_, nrow = length(u1), ncol = length(u2))
        z_mat[cbind(match(l1, u1), match(l2, u2))] <- m
        
        xlab_txt <- if (log_x) "log(lambda1)" else "lambda1"
        ylab_txt <- if (log_y) "log(lambda2)" else "lambda2"
        if (identical(fit$VARpen, "HLagFused")) {
          xlab_txt <- paste(xlab_txt, "(HLag)")
          ylab_txt <- paste(ylab_txt, "(LagFused)")
        }
        
        graphics::par(xpd = FALSE)
        graphics::image(x = x_vals, y = y_vals, z = z_mat,
                        xlab = xlab_txt, ylab = ylab_txt,
                        col = grDevices::heat.colors(40, rev = TRUE), ...)
        
        opt_x <- if (log_x) log(fit$lambda_opt[1]) else fit$lambda_opt[1]
        opt_y <- if (log_y) log(fit$lambda_opt[2]) else fit$lambda_opt[2]
        se_x <- if (log_x) log(fit$lambda_SEopt[1]) else fit$lambda_SEopt[1]
        se_y <- if (log_y) log(fit$lambda_SEopt[2]) else fit$lambda_SEopt[2]
        
        graphics::points(opt_x, opt_y, pch = 1, cex = 1.5, lwd = 2, col = 1)
        graphics::points(se_x, se_y, pch = 4, cex = 1.2, lwd = 2, col = 1)
        graphics::legend("top", xpd = TRUE,
                         inset = c(0.05, -0.22),
                         legend = c("Opt. lambda", "one-SE lambda"),
                         pch = c(1, 4), col = c(1, 1), pt.lwd = 2,
                         bty = "n", horiz = TRUE)
      } else {
        # Degenerate 2D grid (one parameter fixed): fall back to 1D curve
        vary_idx <- if (length(u1) > 1) 1L else 2L
        x_vary <- as.numeric(fit$lambdas[, vary_idx])
        opt_v <- as.numeric(fit$lambda_opt[vary_idx])
        se_v <- as.numeric(fit$lambda_SEopt[vary_idx])
        log_arg <- if (all(x_vary > 0)) "x" else ""
        xlab_txt <- if (vary_idx == 1L) "lambda1" else "lambda2"
        if (identical(fit$VARpen, "HLagFused")) {
          xlab_txt <- paste(xlab_txt, if (vary_idx == 1L) "(HLag)" else "(LagFused)")
        }
        
        yrang <- range(c(m - se, m + se), na.rm = TRUE)
        graphics::par(xpd = FALSE)
        graphics::plot(x_vary, m, xlab = xlab_txt,
                       ylab = "Cross-validation Error",
                       pch = 19, col = 2, ylim = yrang, log = log_arg, ...)
        error_bars(x_vary, m - se, m + se, width = 0.01, col = "darkgrey")
        graphics::abline(v = opt_v, lty = "dashed", lwd = 2)
        graphics::abline(v = se_v, lty = "dotted", lwd = 2, col = 2)
        graphics::legend("top", xpd = TRUE,
                         inset = c(0.05, -0.25),
                         legend = c("Opt. lambda", "one-SE lambda"),
                         col = c(1, 2), lty = c(2, 3), bty = "n", horiz = TRUE, lwd = c(2, 2))
      }
    } else {
      # This copied mostly from ggb package
      yrang <- range(c(m - se, m + se), na.rm = TRUE)
      graphics::par(xpd = FALSE)
      graphics::plot(fit$lambdas, m, xlab = "lambda",
                     ylab = "Cross-validation Error",
                     pch = 19, col = 2, ylim = yrang, log = "x", ...)
      error_bars(fit$lambdas, m - se, m + se, width = 0.01,
                 col = "darkgrey")
      graphics::abline(v = c(fit$lambda_opt), lty = 'dashed', lwd = 2)
      graphics::abline(v = c(fit$lambda_SEopt), lty = 'dotted', lwd = 2, col = 2)
      graphics::legend("top", xpd = TRUE,
                       inset = c(0.05, -0.25),
                       legend = c("Opt. lambda", "one-SE lambda"),
                       col = c(1, 2), lty = c(3, 3), bty = "n", horiz = TRUE, lwd = c(2, 2))
    }
    ### IMB END
  }
  else if ("bigtime.VARX" %in% class(fit)) {
    if (fit$selection != "cv") stop("No cross-validation was used in model estimation. Set selection='cv' in sparseVAR")
    image_cv(fit)
  } else if ("bigtime.VARMA" %in% class(fit)) {
    if (fit$VARMAselection != "cv") stop("No cross-validation was used during model building.")
    fit_tmp <- fit
    fit_tmp$lambdaB <- fit$PhaseII_lambdaTheta
    fit_tmp$lambdaPhi <- fit$PhaseII_lambdaPhi
    fit_tmp$MSFEcv <- fit$PhaseII_MSFEcv
    fit_tmp$lambdaPhi_SEopt <- fit$PhaseII_lambdaPhi_SEopt
    fit_tmp$lambdaB_SEopt <- fit$PhaseII_lambdaTheta_SEopt
    image_cv(fit_tmp, xlab = "lambda_Theta")
  }
  
  else stop("Unsupported type.")
  invisible()
}

error_bars <- function (x, upper, lower, width = 0.02, ...) {
  # this function came from hierNet package
  xlim <- range(x)
  barw <- diff(xlim) * width
  graphics::segments(x, upper, x, lower, ...)
  graphics::segments(x - barw, upper, x + barw, upper, ...)
  graphics::segments(x - barw, lower, x + barw, lower, ...)
  range(upper, lower)
}

image_cv <- function(fit, xlab = "lambda_B", ylab = "lambda_Phi") {
  o <- order(unique(fit$lambdaB))
  graphics::image(x = unique(fit$lambdaB)[o],
                  y = unique(fit$lambdaPhi),
                  z = matrix(fit$MSFEcv, nrow = length(o))[o, ],
                  xlab = xlab,
                  ylab=ylab,
                  col = heat.colors(40, rev = TRUE))
  points(fit$lambdaB_SEopt, fit$lambdaPhi_SEopt, pch = 19)
}

### IMB START
# Compute seamless tile boundaries from sorted unique axis coordinates
.cv_tile_bounds <- function(vals) {
  u <- sort(unique(vals))
  n <- length(u)
  if (n == 1) {
    return(list(vals = u, lower = u - 0.5, upper = u + 0.5))
  }
  mids <- (u[-n] + u[-1]) / 2
  lower <- c(u[1] - (mids[1] - u[1]), mids)
  upper <- c(mids, u[n] + (u[n] - mids[n - 1]))
  list(vals = u, lower = lower, upper = upper)
}

#' Plot Cross-Validation Error Curve or 2D Heatmap via ggplot2
#'
#' Plots the cross-validation error (MSFE) across a 1D lambda grid (line plot with standard error bars
#' and vertical reference lines) or a 2D \eqn{(\lambda_1, \lambda_2)} grid (heatmap with markers for
#' optimal, 1-SE, and within-1-SE grid points).
#'
#' @param fit A fitted object returned by \code{\link{sparseVAR}} (or \code{cv.sparseVAR})
#'   with class \code{"bigtime.VAR"}.
#' @param log_lambda Logical; if \code{TRUE}, displays \eqn{\log(\lambda)} on positive grid axes. Defaults to \code{TRUE}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A \code{\link[ggplot2]{ggplot}} object showing the CV error curve or 2D MSFE heatmap.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_pointrange geom_vline geom_rect geom_point
#'   scale_fill_viridis_c scale_shape_manual labs theme_minimal
plot_cv_gg2 <- function(fit, log_lambda = TRUE, ...) {
  
  if (!inherits(fit, "bigtime.VAR")) {
    stop("Currently only objects of class 'bigtime.VAR' are supported by plot_cv_gg2.")
  }
  
  if (is.null(fit$selection) || fit$selection != "cv") {
    stop("No cross-validation was used in model estimation. Set selection = 'cv' in sparseVAR.")
  }
  
  lambda_grid <- fit$lambdas
  if (is.null(lambda_grid)) {
    stop("No lambda grid found in the provided fit object.")
  }
  
  # Compute mean CV error (MSFE) and standard error across validation points
  m <- unname(fit$MSFEcv)
  se <- apply(fit$MSFE_all, 2, stats::sd) / sqrt(nrow(fit$MSFE_all))
  is_2d <- is.matrix(lambda_grid) && ncol(lambda_grid) == 2
  
  if (is_2d) {
    l1 <- as.numeric(lambda_grid[, 1])
    l2 <- as.numeric(lambda_grid[, 2])
    u1 <- sort(unique(l1))
    u2 <- sort(unique(l2))
    is_hlagfused <- identical(fit$VARpen, "HLagFused")
    
    # Degenerate 2D grid (one parameter held fixed): draw 1D CV curve along varying axis
    if (length(u1) == 1 || length(u2) == 1) {
      vary_idx <- if (length(u1) > 1) 1L else 2L
      fixed_idx <- 3L - vary_idx
      vary_vals <- as.numeric(lambda_grid[, vary_idx])
      fixed_val <- as.numeric(lambda_grid[1, fixed_idx])
      
      use_log <- isTRUE(log_lambda) && all(vary_vals > 0)
      if (isTRUE(log_lambda) && !use_log) {
        warning("Non-positive lambda values in grid; using linear scale instead of log scale.")
      }
      
      plot_data <- data.frame(
        x_val = if (use_log) log(vary_vals) else vary_vals,
        msfe = m,
        lower = m - se,
        upper = m + se
      )
      
      opt_val <- if (!is.null(fit$lambda_opt) && length(fit$lambda_opt) == 2 && !is.na(fit$lambda_opt[vary_idx])) {
        v <- as.numeric(fit$lambda_opt[vary_idx])
        if (use_log) log(v) else v
      } else {
        NULL
      }
      se_opt_val <- if (!is.null(fit$lambda_SEopt) && length(fit$lambda_SEopt) == 2 && !is.na(fit$lambda_SEopt[vary_idx])) {
        v <- as.numeric(fit$lambda_SEopt[vary_idx])
        if (use_log) log(v) else v
      } else {
        NULL
      }
      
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
      
      p_obj <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x_val, y = msfe)) +
        ggplot2::geom_line(color = "grey65", linewidth = 0.7) +
        ggplot2::geom_pointrange(
          ggplot2::aes(ymin = lower, ymax = upper),
          color = "grey55",
          fill = "grey55",
          size = 0.45,
          shape = 21
        ) +
        ggplot2::labs(
          x = x_label,
          y = "Cross-Validation Error (MSFE)",
          title = "Cross-Validation Error across Penalty Grid",
          subtitle = sprintf("Fixed %s = %s", fixed_name, signif(fixed_val, 4))
        ) +
        ggplot2::theme_minimal()
      
      if (!is.null(opt_val)) {
        p_obj <- p_obj + ggplot2::geom_vline(xintercept = opt_val, linetype = "dashed", color = "black", linewidth = 1.1)
      }
      if (!is.null(se_opt_val)) {
        p_obj <- p_obj + ggplot2::geom_vline(xintercept = se_opt_val, linetype = "dotted", color = "black", linewidth = 1.1)
      }
      return(p_obj)
    }
    
    # Full 2D grid heatmap
    log_x <- isTRUE(log_lambda) && all(u1 > 0)
    log_y <- isTRUE(log_lambda) && all(u2 > 0)
    if (isTRUE(log_lambda) && (!log_x || !log_y)) {
      warning("Non-positive lambda values in 2D grid; using linear scale on affected axis.")
    }
    
    x_val <- if (log_x) log(l1) else l1
    y_val <- if (log_y) log(l2) else l2
    
    xb <- .cv_tile_bounds(x_val)
    yb <- .cv_tile_bounds(y_val)
    ix <- match(x_val, xb$vals)
    iy <- match(y_val, yb$vals)
    
    opt_idx <- which.min(m)
    within_1se <- m <= min(m, na.rm = TRUE) + se[opt_idx]
    
    plot_data <- data.frame(
      x_val = x_val,
      y_val = y_val,
      xmin = xb$lower[ix],
      xmax = xb$upper[ix],
      ymin = yb$lower[iy],
      ymax = yb$upper[iy],
      msfe = m,
      se = se,
      within_1se = within_1se
    )
    
    x_label <- if (log_x) {
      if (is_hlagfused) expression(log(lambda[1]) ~ "(HLag)") else expression(log(lambda[1]))
    } else {
      if (is_hlagfused) expression(lambda[1] ~ "(HLag)") else expression(lambda[1])
    }
    y_label <- if (log_y) {
      if (is_hlagfused) expression(log(lambda[2]) ~ "(LagFused)") else expression(log(lambda[2]))
    } else {
      if (is_hlagfused) expression(lambda[2] ~ "(LagFused)") else expression(lambda[2])
    }
    
    p_obj <- ggplot2::ggplot(plot_data) +
      ggplot2::geom_rect(
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = msfe),
        color = "white",
        linewidth = 0.25
      ) +
      ggplot2::scale_fill_viridis_c(direction = -1, name = "MSFE") +
      ggplot2::labs(
        x = x_label,
        y = y_label,
        title = "Cross-Validation Error across 2D Penalty Grid"
      ) +
      ggplot2::theme_minimal()
    
    df_1se <- plot_data[plot_data$within_1se & !is.na(plot_data$within_1se), , drop = FALSE]
    if (nrow(df_1se) > 0) {
      p_obj <- p_obj + ggplot2::geom_point(
        data = df_1se,
        ggplot2::aes(x = x_val, y = y_val, shape = "Within 1 SE"),
        color = "black",
        size = 1.4
      )
    }
    
    if (!is.null(fit$lambda_opt) && length(fit$lambda_opt) == 2 && !any(is.na(fit$lambda_opt))) {
      df_opt <- data.frame(
        x_val = if (log_x) log(as.numeric(fit$lambda_opt[1])) else as.numeric(fit$lambda_opt[1]),
        y_val = if (log_y) log(as.numeric(fit$lambda_opt[2])) else as.numeric(fit$lambda_opt[2])
      )
      p_obj <- p_obj + ggplot2::geom_point(
        data = df_opt,
        ggplot2::aes(x = x_val, y = y_val, shape = "Opt. (min MSFE)"),
        color = "black",
        size = 4.0,
        stroke = 1.1
      )
    }
    
    if (!is.null(fit$lambda_SEopt) && length(fit$lambda_SEopt) == 2 && !any(is.na(fit$lambda_SEopt))) {
      df_se <- data.frame(
        x_val = if (log_x) log(as.numeric(fit$lambda_SEopt[1])) else as.numeric(fit$lambda_SEopt[1]),
        y_val = if (log_y) log(as.numeric(fit$lambda_SEopt[2])) else as.numeric(fit$lambda_SEopt[2])
      )
      p_obj <- p_obj + ggplot2::geom_point(
        data = df_se,
        ggplot2::aes(x = x_val, y = y_val, shape = "1-SE"),
        color = "black",
        size = 2.8,
        stroke = 1.1
      )
    }
    
    p_obj <- p_obj + ggplot2::scale_shape_manual(
      name = NULL,
      breaks = c("Opt. (min MSFE)", "1-SE", "Within 1 SE"),
      values = c("Opt. (min MSFE)" = 1, "1-SE" = 4, "Within 1 SE" = 20)
    )
    
    return(p_obj)
  }
  
  # 1D lambda grid curve
  plot_data <- data.frame(
    lambda = lambda_grid,
    msfe = m,
    lower = m - se,
    upper = m + se
  )
  
  # Extract CV-selected lambdas if available
  opt_val <- if (!is.null(fit$lambda_opt) && length(fit$lambda_opt) == 1 && !is.na(fit$lambda_opt)) {
    fit$lambda_opt
  } else {
    NULL
  }
  se_opt_val <- if (!is.null(fit$lambda_SEopt) && length(fit$lambda_SEopt) == 1 && !is.na(fit$lambda_SEopt)) {
    fit$lambda_SEopt
  } else {
    NULL
  }
  
  if (log_lambda) {
    plot_data$x_val <- log(plot_data$lambda)
    x_label <- expression(log(lambda))
    if (!is.null(opt_val)) opt_val <- log(opt_val)
    if (!is.null(se_opt_val)) se_opt_val <- log(se_opt_val)
  } else {
    plot_data$x_val <- plot_data$lambda
    x_label <- expression(lambda)
  }
  
  p_obj <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x_val, y = msfe)) +
    ggplot2::geom_line(color = "grey65", linewidth = 0.7) +
    ggplot2::geom_pointrange(
      ggplot2::aes(ymin = lower, ymax = upper),
      color = "grey55",
      fill = "grey55",
      size = 0.45,
      shape = 21
    ) +
    ggplot2::labs(
      x = x_label,
      y = "Cross-Validation Error (MSFE)",
      title = "Cross-Validation Error across Penalty Grid"
    ) +
    ggplot2::theme_minimal()
  
  # Add vertical reference lines for optimal (dashed) and 1-SE (dotted) lambda
  if (!is.null(opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = opt_val, linetype = "dashed", color = "black", linewidth = 1.1)
  }
  if (!is.null(se_opt_val)) {
    p_obj <- p_obj + ggplot2::geom_vline(xintercept = se_opt_val, linetype = "dotted", color = "black", linewidth = 1.1)
  }
  
  return(p_obj)
}
### IMB END