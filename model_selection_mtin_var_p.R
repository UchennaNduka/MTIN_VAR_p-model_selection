# Log-likelihood function for VAR(p) with tail-inflated normal innovations
log_likelihood <- function(Y, p, Psi, Omega, theta) {
  n <- nrow(Y)
  d <- ncol(Y)
  inv_Omega <- solve(Omega)
  log_det_Omega <- log(det(Omega))
  quad_forms <- numeric(n - p)
  gamma_diffs <- numeric(n - p)
  
  for (t in (p + 1):n) {
    # Construct x_{t-1} = [1, y_{t-1}, ..., y_{t-p}]
    lag_indices <- (t - 1):(t - p)
    x_prev <- c(1, as.vector(t(Y[lag_indices, ])))  # Flatten row-wise
    x_prev <- matrix(x_prev, ncol = 1)
    
    # Compute residual
    y_t <- matrix(Y[t, ], ncol = 1)
    residual <- y_t - Psi %*% x_prev
    
    # Quadratic form
    quad_form <- as.numeric(t(residual) %*% inv_Omega %*% residual)
    quad_forms[t - p] <- quad_form
    
    # Gamma terms
    s <- d / 2 + 1
    x1 <- (1 - theta) * quad_form / 2
    x2 <- quad_form / 2
    gamma_term1 <- gamma(s) * pgamma(x1, shape = s, lower.tail = FALSE)
    gamma_term2 <- gamma(s) * pgamma(x2, shape = s, lower.tail = FALSE)
    gamma_diff <- gamma_term1 - gamma_term2
    
    gamma_diffs[t - p] <- max(gamma_diff, 1e-300)  # Avoid log(0)
  }
  
  # Log-likelihood components
  term1 <- -n/2 * log_det_Omega - log(theta)
  term2 <- -(d/2 + 1) * sum(log(quad_forms))
  term3 <- sum(log(gamma_diffs))
  
  term1 + term2 + term3
}

# MTIN-VAR(p) Estimation Function with ECME Algorithm using matrix expressions
mtin.varp <- function(Data, p, h = NULL, max.iter = 500, theta_init = 0.5, 
                      tol = 1e-6, param_tol = 1e-4, 
                      true_Psi = NULL, true_Omega = NULL, true_theta = NULL,
                      verbose = FALSE) {
  library(mvtnorm)  
  library(pracma)
  library(rootSolve)
  
  # Start timing
  start_time <- proc.time()[1]
  
  N <- nrow(Data)
  K <- ncol(Data)
  n <- N
  d <- K
  
  # Extract data
  Y <- Data
  T_val <- n - p
  
  # Initialize with better starting values using OLS
  if (verbose) cat("Initializing with OLS estimates...\n")
  
  # Create X matrix for OLS
  X_init <- matrix(1, nrow = T_val, ncol = 1)
  for (i in 1:p) {
    X_init <- cbind(X_init, Y[(p-i+1):(n-i), ])
  }
  Y_init <- Y[(p+1):n, ]
  
  # OLS estimation
  B.t <- t(solve(t(X_init) %*% X_init + diag(1e-6, ncol(X_init))) %*% t(X_init) %*% Y_init)
  
  # Initial Omega from OLS residuals
  residuals_init <- Y_init - X_init %*% t(B.t)
  C.t <- cov(residuals_init) + diag(1e-4, K)  # Add regularization
  
  # Initialize theta
  theta <- theta_init
  
  iter <- 0
  converged <- FALSE
  lltrace <- numeric(max.iter)
  param_diff_trace <- matrix(0, max.iter, 3)
  colnames(param_diff_trace) <- c("Psi_diff", "Omega_diff", "theta_diff")
  
  if (verbose) cat("Starting ECME iterations...\n")
  
  # Store previous parameters for convergence checking
  B_prev <- B.t
  C_prev <- C.t
  theta_prev <- theta
  
  while (iter < max.iter && !converged) {
    iter <- iter + 1
    
    # ============================================
    # E-step: Calculate weights w_t
    # ============================================
    w <- numeric(T_val)
    
    for (t in (p+1):n) {
      # Create x_{t-1} = [1, y_{t-1}, ..., y_{t-p}]
      x_prev <- matrix(1, ncol = 1)
      for (i in 1:p) {
        x_prev <- rbind(x_prev, matrix(Y[t-i, ], ncol = 1))
      }
      
      # Compute residual
      y_t <- matrix(Y[t, ], ncol = 1)
      residual <- y_t - B.t %*% x_prev
      
      # Quadratic form
      quad_form <- as.numeric(t(residual) %*% solve(C.t) %*% residual)
      
      # Handle numerical issues
      if (is.na(quad_form) || is.infinite(quad_form) || quad_form < 1e-300) {
        quad_form <- 1e-300
      }
      
      # Compute weight using equation from MTIN distribution
      s1 <- d/2 + 2
      s2 <- d/2 + 1
      x1 <- (1 - theta) * quad_form / 2
      x2 <- quad_form / 2
      
      # Cap extreme values
      x1 <- min(max(x1, 1e-300), 1e300)
      x2 <- min(max(x2, 1e-300), 1e300)
      
      # Compute gamma terms safely
      gamma_num <- tryCatch({
        gamma(s1) * (pgamma(x1, s1, lower=FALSE) - pgamma(x2, s1, lower=FALSE))
      }, error = function(e) {
        1e-300
      })
      
      gamma_den <- tryCatch({
        gamma(s2) * (pgamma(x1, s2, lower=FALSE) - pgamma(x2, s2, lower=FALSE))
      }, error = function(e) {
        1e-300
      })
      
      # Avoid division by zero
      if (gamma_den < 1e-300) {
        w[t-p] <- 1e-10
      } else {
        w_val <- 2/quad_form * gamma_num / gamma_den
        w[t-p] <- min(max(w_val, 1e-10), 1e10)
      }
    }
    
    # Normalize weights to avoid extreme values
    w <- w / mean(w) * 0.5  # Scale weights to have mean 0.5
    
    # ============================================
    # CM-step 1: Update Ψ and Ω using matrix expressions
    # ============================================
    
    # Create lagged data matrices
    X <- matrix(1, nrow = T_val, ncol = 1)  # Intercept column
    for (i in 1:p) {
      lag_data <- Y[(p-i+1):(n-i), ]  # y_{t-i}
      X <- cbind(X, lag_data)
    }
    
    # Current response matrix
    Y_curr <- Y[(p+1):n, ]
    
    # Calculate weighted sums
    R_T <- sum(w)
    
    # R_i^{wy} = sum(w_t * y_{t-i}) for i = 0,...,p
    R_wy <- matrix(0, nrow = K, ncol = p+1)
    for (i in 0:p) {
      if (i == 0) {
        y_lagged <- Y_curr
      } else {
        y_lagged <- Y[(p-i+1):(n-i), ]
      }
      for (t in 1:T_val) {
        R_wy[, i+1] <- R_wy[, i+1] + w[t] * y_lagged[t, ]
      }
    }
    
    # R_{i,j}^{wyy} = sum(w_t * y_{t-i} * y_{t-j}^T)
    R_wyy <- array(0, dim = c(K, K, p+1, p+1))
    for (i in 0:p) {
      for (j in 0:p) {
        if (i == 0) {
          y_i <- Y_curr
        } else {
          y_i <- Y[(p-i+1):(n-i), ]
        }
        
        if (j == 0) {
          y_j <- Y_curr
        } else {
          y_j <- Y[(p-j+1):(n-j), ]
        }
        
        for (t in 1:T_val) {
          R_wyy[,, i+1, j+1] <- R_wyy[,, i+1, j+1] + w[t] * 
            (y_i[t, ] %*% t(y_j[t, ]))
        }
      }
    }
    
    # ============================================
    # Construct H_0 and H_1 matrices
    # ============================================
    
    # H_0 matrix
    H_0 <- matrix(0, nrow = K, ncol = 1 + K*p)
    H_0[, 1] <- R_wy[, 1]  # First column
    
    for (j in 1:p) {
      col_start <- 1 + (j-1)*K + 1
      col_end <- 1 + j*K
      H_0[, col_start:col_end] <- R_wyy[,, 1, j+1]
    }
    
    # H_1 matrix
    H_1 <- matrix(0, nrow = 1 + K*p, ncol = 1 + K*p)
    H_1[1, 1] <- R_T
    
    for (j in 1:p) {
      col_start <- 1 + (j-1)*K + 1
      col_end <- 1 + j*K
      H_1[1, col_start:col_end] <- t(R_wy[, j+1])
      H_1[col_start:col_end, 1] <- R_wy[, j+1]
    }
    
    for (i in 1:p) {
      for (j in 1:p) {
        row_start <- 1 + (i-1)*K + 1
        row_end <- 1 + i*K
        col_start <- 1 + (j-1)*K + 1
        col_end <- 1 + j*K
        H_1[row_start:row_end, col_start:col_end] <- R_wyy[,, i+1, j+1]
      }
    }
    
    # ============================================
    # Update Ψ
    # ============================================
    # Add regularization to H_1
    H_1_reg <- H_1 + diag(1e-6, nrow(H_1))
    
    # Solve for new Psi
    tryCatch({
      B.t1 <- H_0 %*% solve(H_1_reg)
    }, error = function(e) {
      # If still singular, use more regularization
      H_1_reg <- H_1 + diag(1e-4, nrow(H_1))
      B.t1 <<- H_0 %*% solve(H_1_reg)
    })
    
    # ============================================
    # Update Ω
    # ============================================
    R_00_wyy <- R_wyy[,, 1, 1]
    
    term1 <- R_00_wyy
    term2 <- H_0 %*% t(B.t1)
    term3 <- B.t1 %*% t(H_0)
    term4 <- B.t1 %*% H_1 %*% t(B.t1)
    
    C.t1 <- (1/T_val) * (term1 - term2 - term3 + term4)
    C.t1 <- 0.5 * (C.t1 + t(C.t1))  # Ensure symmetry
    
    # Ensure positive definiteness
    min_eigen <- min(eigen(C.t1)$values)
    if (min_eigen < 1e-4) {
      C.t1 <- C.t1 + diag(1e-4, K)
    }
    
    # ============================================
    # CM-step 2: Update theta using grid search (more robust)
    # ============================================
    
    # Grid search for theta
    theta_grid <- seq(0.1, 0.99, by = 0.005)
    theta_obj <- numeric(length(theta_grid))
    
    for (idx in 1:length(theta_grid)) {
      theta_candidate <- theta_grid[idx]
      
      sum_term <- 0
      for (t in 1:T_val) {
        # Create x_{t-1}
        x_prev <- matrix(1, ncol = 1)
        for (i in 1:p) {
          x_prev <- rbind(x_prev, matrix(Y[(p+t-i), ], ncol = 1))
        }
        
        y_t <- matrix(Y[p+t, ], ncol = 1)
        residual <- y_t - B.t1 %*% x_prev
        quad_form <- as.numeric(t(residual) %*% solve(C.t1) %*% residual)
        
        if (is.na(quad_form) || is.infinite(quad_form) || quad_form < 1e-300) {
          quad_form <- 1e-300
        }
        
        x1 <- (1 - theta_candidate) * quad_form / 2
        x2 <- quad_form / 2
        
        x1 <- min(max(x1, 1e-300), 1e300)
        x2 <- min(max(x2, 1e-300), 1e300)
        
        s <- d/2 + 1
        gamma_term <- tryCatch({
          gamma(s) * (pgamma(x1, s, lower=FALSE) - pgamma(x2, s, lower=FALSE))
        }, error = function(e) {
          1e-300
        })
        
        gamma_num <- max(gamma_term, 1e-300)
        term <- (quad_form/2)^(d/2 + 1) / gamma_num
        term <- min(term, 1e300)
        
        sum_term <- sum_term + term
        sum_term <- min(sum_term, 1e300)
      }
      
      theta_obj[idx] <- abs(-T_val/theta_candidate + (1 - theta_candidate)^(d/2) * sum_term)
    }
    
    # Select theta that minimizes the absolute value of the equation
    theta_new <- theta_grid[which.min(theta_obj)]
    
    # Optional: refine with uniroot if grid gives a good starting point
    if (min(theta_obj) < 1e-4) {
      tryCatch({
        theta_new <- uniroot(function(th) {
          -T_val/th + (1 - th)^(d/2) * sum_term
        }, interval = c(max(0.01, theta_new - 0.1), min(0.99, theta_new + 0.1)))$root
      }, error = function(e) {})
    }
    
    # ============================================
    # Calculate parameter differences
    # ============================================
    B_diff <- max(abs(B.t1 - B.t))
    C_diff <- max(abs(C.t1 - C.t))
    theta_diff <- abs(theta_new - theta)
    
    param_diff_trace[iter, ] <- c(B_diff, C_diff, theta_diff)
    
    # ============================================
    # Apply learning rate for more stable updates
    # ============================================
    learning_rate <- 0.7  # Smoothing factor
    B.t <- learning_rate * B.t1 + (1 - learning_rate) * B.t
    C.t <- learning_rate * C.t1 + (1 - learning_rate) * C.t
    theta <- learning_rate * theta_new + (1 - learning_rate) * theta
    
    # Store log-likelihood
    current_ll <- tryCatch({
      log_likelihood(Y, p, B.t, C.t, theta)
    }, error = function(e) {
      -Inf
    })
    lltrace[iter] <- current_ll
    
    # Check convergence based on parameter changes
    if (iter > 5) {
      # Check if parameters have stabilized
      param_stable <- (B_diff < param_tol && C_diff < param_tol && theta_diff < param_tol)
      
      # Check if log-likelihood has stabilized
      ll_stable <- FALSE
      if (is.finite(lltrace[iter]) && is.finite(lltrace[iter-1])) {
        ll_diff <- abs(lltrace[iter] - lltrace[iter-1])
        ll_stable <- ll_diff < tol
      }
      
      # Also check if we've been stuck for many iterations
      if (iter > 20) {
        recent_ll <- lltrace[(iter-10):iter]
        if (length(unique(round(recent_ll, 4))) == 1) {
          # Log-likelihood hasn't changed in 10 iterations
          if (verbose) cat("  Log-likelihood stabilized, stopping...\n")
          converged <- TRUE
        }
      }
      
      if (param_stable && ll_stable) {
        converged <- TRUE
      }
    }
    
    if (verbose && iter %% 5 == 0) {
      cat(sprintf("Iter %d: ll=%.4f, theta=%.4f, dPsi=%.6f, dOmega=%.6f, dTheta=%.6f\n", 
                  iter, lltrace[iter], theta, B_diff, C_diff, theta_diff))
    }
  }
  
  # End timing
  end_time <- proc.time()[1]
  runtime <- end_time - start_time
  
  # Calculate number of parameters
  n_params <- K * (K * p + 1) + K * (K + 1)/2 + 1
  
  # Return results
  results <- list(
    Psi = B.t,
    Omega = C.t,
    theta = theta,
    loglik = lltrace[iter],
    loglik_trace = lltrace[1:iter],
    param_diff_trace = param_diff_trace[1:iter, ],
    n_params = n_params,
    p = p,
    iterations = iter,
    runtime = runtime,
    converged = converged
  )
  
  if (verbose) {
    cat(sprintf("\nFinal: iter=%d, converged=%s, ll=%.4f, theta=%.4f\n", 
                iter, converged, lltrace[iter], theta))
  }
  
  return(results)
}

# Model selection function for MTIN-VAR based on information criteria
mtin.varp.model_selection <- function(Data, max.p, h = NULL, max.iter = 300,
                                      theta_init = 0.5, tol = 1e-6, 
                                      param_tol = 1e-4, verbose = FALSE,
                                      min.p = 1) {
  
  # Initialize results storage
  results <- data.frame(
    p = min.p:max.p,
    loglik = NA,
    n_params = NA,
    AIC = NA,
    BIC = NA,
    HQC = NA,
    converged = NA,
    iterations = NA,
    runtime = NA,
    final_theta = NA
  )
  
  n <- nrow(Data)
  K <- ncol(Data)
  
  cat("Starting MTIN-VAR model selection for p =", min.p, "to", max.p, "\n")
  cat("============================================\n")
  
  # Fit models for each order
  for (p_idx in 1:length(min.p:max.p)) {
    p <- results$p[p_idx]
    cat(sprintf("\nFitting VAR(%d) model...\n", p))
    
    # Skip if p is too large relative to sample size
    min_obs_needed <- p * K + K + 10
    if (n <= min_obs_needed) {
      cat(sprintf("  Skipping VAR(%d): insufficient observations (n=%d, need >%d)\n", 
                  p, n, min_obs_needed))
      next
    }
    
    fit <- tryCatch({
      mtin.varp(Data, p, h, max.iter, theta_init, tol, param_tol,
                verbose = verbose)
    }, error = function(e) {
      cat(sprintf("  Error fitting VAR(%d): %s\n", p, e$message))
      return(NULL)
    })
    
    if (!is.null(fit)) {
      # Store results
      results$loglik[p_idx] <- fit$loglik
      results$n_params[p_idx] <- fit$n_params
      results$converged[p_idx] <- fit$converged
      results$iterations[p_idx] <- fit$iterations
      results$runtime[p_idx] <- fit$runtime
      results$final_theta[p_idx] <- fit$theta
      
      # Calculate information criteria (only if converged)
      if (fit$converged) {
        results$AIC[p_idx] <- -2 * fit$loglik + 2 * fit$n_params
        results$BIC[p_idx] <- -2 * fit$loglik + fit$n_params * log(n)
        results$HQC[p_idx] <- -2 * fit$loglik + 2 * fit$n_params * log(log(n))
        
        cat(sprintf("  Log-likelihood: %.4f\n", fit$loglik))
        cat(sprintf("  AIC: %.4f\n", results$AIC[p_idx]))
        cat(sprintf("  BIC: %.4f\n", results$BIC[p_idx]))
        cat(sprintf("  HQC: %.4f\n", results$HQC[p_idx]))
      } else {
        cat(sprintf("  DID NOT CONVERGE after %d iterations\n", fit$iterations))
        cat(sprintf("  Final log-likelihood: %.4f\n", fit$loglik))
      }
      cat(sprintf("  Final theta: %.4f\n", fit$theta))
      cat(sprintf("  Iterations: %d\n", fit$iterations))
      cat(sprintf("  Runtime: %.2f seconds\n", fit$runtime))
    }
  }
  
  # Find optimal orders (only converged models)
  valid_results <- results[!is.na(results$loglik) & results$converged, ]
  
  if (nrow(valid_results) > 0) {
    optimal <- data.frame(
      criterion = c("AIC", "BIC", "HQC"),
      optimal_p = c(
        valid_results$p[which.min(valid_results$AIC)],
        valid_results$p[which.min(valid_results$BIC)],
        valid_results$p[which.min(valid_results$HQC)]
      ),
      min_value = c(
        min(valid_results$AIC, na.rm = TRUE),
        min(valid_results$BIC, na.rm = TRUE),
        min(valid_results$HQC, na.rm = TRUE)
      )
    )
    
    cat("\n============================================\n")
    cat("Optimal Model Orders (based on converged models):\n")
    cat("============================================\n")
    print(optimal)
    
    # Create summary table of all converged models
    cat("\nConverged Models Summary:\n")
    cat("============================================\n")
    print(valid_results[, c("p", "loglik", "AIC", "BIC", "HQC", "final_theta", "iterations")])
    
    return(list(
      all_results = results,
      valid_results = valid_results,
      optimal_orders = optimal
    ))
    
  } else {
    cat("\nNo models converged successfully.\n")
    cat("Showing results for all attempted models:\n")
    print(results)
    return(list(
      all_results = results,
      valid_results = NULL,
      optimal_orders = NULL
    ))
  }
}

# Example usage:
#your_data <- read.csv('money&credit.csv', header=T)
#your_data <- as.matrix(your_data)
#results <- mtin.varp.model_selection(Data = head(your_data,700), max.p = 12, verbose = TRUE, min.p = 1)
 
# # Access results
# results$optimal_orders  # Shows optimal p for each criterion
# results$valid_results   # Summary of converged models