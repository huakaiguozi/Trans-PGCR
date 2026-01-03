# This function is used solely to generate the covariance matrix of X
generate_X_covariance_matrix <- function(p_X) {
  A <- matrix(rnorm(p_X * p_X), nrow = p_X)
  Sigma_X_latent <- cov2cor(t(A) %*% A)
  return(Sigma_X_latent)
}

generate_source_data_3 <- function(n_samples, p_X, n_effective,
                                   beta_magnitude, diff_nums, diff_magnitude,
                                   is_first = 1, beta_fix,
                                   max_times = 100000,
                                   link_func_Y = 'exp',
                                   link_func_X = c('exp', 'cube', 'tanh')
                                   , beta_scale = TRUE
                                   , group_sizes = NULL
) {
  
  p_total <- p_X + 1
  
  if (is_first == 1) {
    beta_target <- c(rep(beta_magnitude, ceiling(n_effective/2)),
                     rep(-beta_magnitude, (n_effective -ceiling(n_effective/2))),
                     rep(0, p_X - n_effective))
    
    index_diff <- sample(1:p_X, diff_nums)
    beta_target[index_diff] <- beta_target[index_diff] - diff_magnitude
    
    Sigma_XX <- generate_X_covariance_matrix(p_X)
    signal_var <- t(beta_target) %*% Sigma_XX %*% beta_target
    if (signal_var >= 1 & beta_scale) {
      warning("The target β is too large relative to Σ_XX and will be automatically scaled down proportionally to satisfy the constraint.")
      scale_down_factor <- sqrt(0.999 / as.numeric(signal_var))
      beta_final <- beta_target * scale_down_factor
    } else if(signal_var >= 1 & (!beta_scale)){
      indicator_X_valid <- FALSE
      gen_times <- 1
      while (gen_times <= max_times && (!indicator_X_valid)) {
        Sigma_XX <- generate_X_covariance_matrix(p_X)
        signal_var <- t(beta_target) %*% Sigma_XX %*% beta_target
        indicator_X_valid <- (signal_var < 1)
        gen_times <- gen_times + 1
      }
      beta_final <- beta_target
    }else{
      beta_final <- beta_target
    }
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
    
  } else {
    
    beta_final <- beta_fix
    Sigma_XX <- generate_X_covariance_matrix(p_X)
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
    # signal_var
    if (signal_var >= 1 & beta_scale) {
      indicator_X_valid <- FALSE
      gen_times <- 1
      while (gen_times <= max_times && (!indicator_X_valid)) {
        Sigma_XX <- generate_X_covariance_matrix(p_X)
        signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
        indicator_X_valid <- (signal_var < 1)
        gen_times <- gen_times + 1
      }
      if(!indicator_X_valid){
        stop("The target \beta in the subsequent `sources` datasets is too large relative to \Sigma_{XX}, making it impossible to generate data that satisfies the required constraints.")
      }
    } else if(signal_var >= 1 & (!beta_scale)){
      indicator_X_valid <- FALSE
      gen_times <- 1
      while (gen_times <= max_times && (!indicator_X_valid)) {
        Sigma_XX <- generate_X_covariance_matrix(p_X)
        signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
        indicator_X_valid <- (signal_var < 1)
        gen_times <- gen_times + 1
      }
    }
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
  }
  
  if (signal_var >= 1) {
    return(list(beta_true = beta_final, indicator_error = 1))
  }
  
  Sigma_XY_final <- Sigma_XX %*% beta_final
  top_row <- c(1, t(Sigma_XY_final))
  bottom_part <- cbind(Sigma_XY_final, Sigma_XX)
  Sigma_final <- (rbind(top_row, bottom_part) + t(rbind(top_row, bottom_part))) / 2
  
  Z_star <- MASS::mvrnorm(n_samples, mu = rep(0, p_total), Sigma = Sigma_final)
  Y_star <- Z_star[, 1, drop = FALSE]
  X_star <- Z_star[, -1]

  apply_link <- function(vec, link) {
    switch(link,
           'linear'   = vec,
           'exp'      = exp(vec),
           'cube'     = vec^3,
           'five'     = 2*vec^5+1,
           'Phi_five' = (pnorm(vec))^5,
           'tanh'     = tanh(vec),
           'sigmoid'  = 1 / (1 + exp(-vec)),
           'softplus' = log1p(exp(vec)),
           '-exp'     = -exp(vec),
           'Phi'      = scale(pnorm(vec))[,, drop = FALSE],
           stop(paste("Unknown link function:", link))
    )
  }
  
  Y <- apply_link(Y_star, link_func_Y)

  X <- matrix(NA, nrow = n_samples, ncol = p_X)
  n_groups <- length(link_func_X)
  
  if(is.null(group_sizes)){
    group_size <- ceiling(p_X / n_groups)
    for (g in 1:n_groups) {
      start_idx <- (g - 1) * group_size + 1
      end_idx <- min(g * group_size, p_X)
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  }else{
    for (g in 1:n_groups) {
      start_idx <- sum(group_sizes[1:g-1]) + 1
      end_idx <- min(sum(group_sizes[1:g]), p_X)
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  }

  final_signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
  final_snr <- as.numeric(final_signal_var) / (1 - as.numeric(final_signal_var))
  
  cat(sprintf("Generation completed: (p=%d, n_eff=%d), link_Y=%s, link_X=%s, Theoretical  SNR=%.4f\n",
              p_X, n_effective, link_func_Y, paste(link_func_X, collapse = ","), final_snr))
  
  return(list(X = X, Y = Y, beta_true = beta_final, SNR = final_snr, indicator_error = 0))
}

generate_target_data_3 <- function(n_samples, p_X, n_effective, beta_fix,
                                   max_times = 10000,
                                   link_func_Y = 'exp',
                                   link_func_X = c('exp', 'cube', 'tanh')
                                   , group_sizes = NULL
) {
  
  p_total <- p_X + 1
  
  beta_final <- beta_fix
  beta_final[(n_effective + 1):length(beta_final)] <- 0
  
  ite_times <- 1
  while (ite_times <= max_times) {
    Sigma_XX <- generate_X_covariance_matrix(p_X)
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
    if (signal_var < 1) break
    ite_times <- ite_times + 1
  }
  
  indicator_error <- 0
  if (signal_var >= 1) {
    indicator_error <- 1
    return(list(beta_true = beta_final, indicator_error = indicator_error))
  }
  
  Sigma_XY_final <- Sigma_XX %*% beta_final
  top_row <- c(1, t(Sigma_XY_final))
  bottom_part <- cbind(Sigma_XY_final, Sigma_XX)
  Sigma_final <- (rbind(top_row, bottom_part) + t(rbind(top_row, bottom_part))) / 2
  
  Z_star <- MASS::mvrnorm(n_samples, mu = rep(0, p_total), Sigma = Sigma_final)
  Y_star <- Z_star[, 1, drop = FALSE]
  X_star <- Z_star[, -1]
  
  apply_link <- function(vec, link) {
    switch(link,
           'linear'   = vec,
           'exp'      = exp(vec),
           'cube'     = vec^3,
           'five'     = 2*vec^5+1,
           'Phi_five' = (pnorm(vec))^5,
           'tanh'     = tanh(vec),
           'sigmoid'  = 1 / (1 + exp(-vec)),
           'softplus' = log1p(exp(vec)),
           '-exp'     = -exp(vec),
           'Phi'      = scale(pnorm(vec))[,, drop = FALSE],
           stop(paste("Unknown link function:", link))
    )
  }

  Y <- apply_link(Y_star, link_func_Y)

  X <- matrix(NA, nrow = n_samples, ncol = p_X)
  n_groups <- length(link_func_X)
  if(is.null(group_sizes)){
    group_size <- ceiling(p_X / n_groups)
    for (g in 1:n_groups) {
      start_idx <- (g - 1) * group_size + 1
      end_idx <- min(g * group_size, p_X)
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  }else{
    for (g in 1:n_groups) {
      start_idx <- sum(group_sizes[1:g-1]) + 1
      end_idx <- min(sum(group_sizes[1:g]), p_X)
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  }

  final_signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
  final_snr <- as.numeric(final_signal_var) / (1 - as.numeric(final_signal_var))
  
  cat(sprintf("Target data generation completed: (p=%d, n_eff=%d), link_Y=%s, link_X=%s, Theoretical  SNR=%.4f\n",
              p_X, n_effective, link_func_Y, paste(link_func_X, collapse = ","), final_snr))
  
  return(list(X = X, Y = Y, beta_true = beta_final, SNR = final_snr, indicator_error = indicator_error))
}


generate_source_datas <- function(n_samples, p_X, n_effective, beta_magnitude, diff_nums, diff_magnitude
                                  , K_datasets
                                  , link_func_Y = 'exp'
                                  , link_func_X = c('exp', 'cube', 'tanh')
                                  , beta_scale = TRUE
                                  , group_sizes = NULL
){
  
  dts_source <- list()
  for (i in seq_len(K_datasets)) {
    
    if(i>1){
      beta_scale <- FALSE
      beta_magnitude <- as.numeric(names(which.max(table(abs(dts_source[[1]]$beta_true[1:n_effective]))))) 
      diff_magnitude <- as.numeric(names(which.min(table(abs(dts_source[[1]]$beta_true[(n_effective+1):p_X]))))) 
    }
    
    if(length(dts_source) < 1){
      beta_fix <- NULL
    }else{
      
      if(beta_scale){
        beta_magnitude_scaled <- as.numeric(names(which.max(table(abs(dts_source[[1]]$beta_true[1:n_effective]))))) 
        beta_fix <- c(rep(beta_magnitude_scaled, ceiling(n_effective/2)),
                      rep(-beta_magnitude_scaled, (n_effective -ceiling(n_effective/2))),
                      rep(0, p_X - n_effective))
        
        
        diff_magnitude_scaled <- as.numeric(names(which.min(table(abs(dts_source[[1]]$beta_true[(n_effective+1):p_X]))))) 
        index_diff <- sample(1:p_X, diff_nums)
        beta_fix[index_diff] <- beta_fix[index_diff] - diff_magnitude_scaled
        
      }else{
        beta_fix <- c(rep(beta_magnitude, ceiling(n_effective/2)),
                      rep(-beta_magnitude, (n_effective -ceiling(n_effective/2))),
                      rep(0, p_X - n_effective))
        
        index_diff <- sample(1:p_X, diff_nums)
        beta_fix[index_diff] <- beta_fix[index_diff] - diff_magnitude
        
      }
      
    }
    dt_source <- generate_source_data_3(n_samples, p_X, n_effective, beta_magnitude, diff_nums, diff_magnitude
                                        , is_first = i, beta_fix = beta_fix
                                        , link_func_Y = link_func_Y
                                        , link_func_X = link_func_X
                                        , beta_scale = beta_scale
                                        , group_sizes = group_sizes
    )
    dts_source[[i]] <- dt_source
    
  }
  return(dts_source)
}

generate_source_data_3_diff <- function(n_samples, p_X, n_effective,
                                        beta_magnitude, diff_nums, diff_magnitude,
                                        is_first = 1, beta_fix,
                                        max_times = 100000,
                                        link_func_Y = 'exp',
                                        link_func_X = c('exp', 'cube', 'tanh')
                                        , beta_scale = TRUE
                                        , group_sizes = NULL
                                        , scale_star = 1   
) {
  
  p_total <- p_X + 1

  if (is_first == 1) {
    beta_target <- c(rep(beta_magnitude, ceiling(n_effective/2)),
                     rep(-beta_magnitude, (n_effective -ceiling(n_effective/2))),
                     rep(0, p_X - n_effective))
    
    index_diff <- sample(1:p_X, diff_nums)
    beta_target[index_diff] <- beta_target[index_diff] - diff_magnitude
    
    Sigma_XX <- generate_X_covariance_matrix(p_X)
    signal_var <- t(beta_target) %*% Sigma_XX %*% beta_target
    if (signal_var >= 1 & beta_scale) {
      warning("The target \beta is too large relative to \Sigma_{XX} and will be automatically scaled down proportionally to satisfy the constraint.")
      scale_down_factor <- sqrt(0.999 / as.numeric(signal_var))
      beta_final <- beta_target * scale_down_factor
    } else if(signal_var >= 1 & (!beta_scale)){
      indicator_X_valid <- FALSE
      gen_times <- 1
      while (gen_times <= max_times && (!indicator_X_valid)) {
        Sigma_XX <- generate_X_covariance_matrix(p_X)
        signal_var <- t(beta_target) %*% Sigma_XX %*% beta_target
        indicator_X_valid <- (signal_var < 1)
        gen_times <- gen_times + 1
      }
      beta_final <- beta_target
    }else{
      beta_final <- beta_target
    }
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
    
  } else {
    
    beta_final <- beta_fix
    Sigma_XX <- generate_X_covariance_matrix(p_X)
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
    # signal_var
    if (signal_var >= 1 & beta_scale) {
      indicator_X_valid <- FALSE
      gen_times <- 1
      while (gen_times <= max_times && (!indicator_X_valid)) {
        Sigma_XX <- generate_X_covariance_matrix(p_X)
        signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
        indicator_X_valid <- (signal_var < 1)
        gen_times <- gen_times + 1
      }
      if(!indicator_X_valid){
        stop("The target \beta in the subsequent `sources` datasets is too large relative to \Sigma_{XX}, making it impossible to generate data that satisfies the required constraints.")
      }
    } else if(signal_var >= 1 & (!beta_scale)){
      indicator_X_valid <- FALSE
      gen_times <- 1
      while (gen_times <= max_times && (!indicator_X_valid)) {
        Sigma_XX <- generate_X_covariance_matrix(p_X)
        signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
        indicator_X_valid <- (signal_var < 1)
        gen_times <- gen_times + 1
      }
    }
    signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
  }
  
  if (signal_var >= 1) {
    return(list(beta_true = beta_final, indicator_error = 1))
  }

  Sigma_XY_final <- Sigma_XX %*% beta_final
  top_row <- c(1, t(Sigma_XY_final))
  bottom_part <- cbind(Sigma_XY_final, Sigma_XX)
  Sigma_final <- (rbind(top_row, bottom_part) + t(rbind(top_row, bottom_part))) / 2
  
  Z_star <- MASS::mvrnorm(n_samples, mu = rep(0, p_total), Sigma = Sigma_final)
  Y_star <- Z_star[, 1, drop = FALSE]
  X_star <- Z_star[, -1]
  
  Y_star <- Y_star * scale_star
  X_star <- X_star * scale_star

  apply_link <- function(vec, link) {
    switch(link,
           'linear'   = vec,
           'exp'      = exp(vec),
           'cube'     = vec^3,
           'five'     = 2*vec^5+1,
           'Phi_five' = (pnorm(vec))^5,
           'tanh'     = tanh(vec),
           'sigmoid'  = 1 / (1 + exp(-vec)),
           'softplus' = log1p(exp(vec)),
           '-exp'     = -exp(vec),
           'Phi'      = scale(pnorm(vec))[,, drop = FALSE],
           stop(paste("Unknown link function:", link))
    )
  }

  Y <- apply_link(Y_star, link_func_Y)
  
  X <- matrix(NA, nrow = n_samples, ncol = p_X)
  n_groups <- length(link_func_X)
  
  if(is.null(group_sizes)){
    group_size <- ceiling(p_X / n_groups)
    for (g in 1:n_groups) {
      start_idx <- (g - 1) * group_size + 1
      end_idx <- min(g * group_size, p_X)
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  }else{
    for (g in 1:n_groups) {
      start_idx <- sum(group_sizes[1:g-1]) + 1
      end_idx <- min(sum(group_sizes[1:g]), p_X)
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  }
  
  final_signal_var <- t(beta_final) %*% Sigma_XX %*% beta_final
  final_snr <- as.numeric(final_signal_var) / (1 - as.numeric(final_signal_var))
  
  cat(sprintf("Generation completed: (p=%d, n_eff=%d), link_Y=%s, link_X=%s, Theoretical SNR=%.4f\n",
              p_X, n_effective, link_func_Y, paste(link_func_X, collapse = ","), final_snr))
  
  return(list(X = X, Y = Y, beta_true = beta_final, SNR = final_snr, indicator_error = 0))
}

generate_source_datas_diff <- function(n_samples, p_X, n_effective, beta_magnitude, diff_nums, diff_magnitude
                                       , K_datasets
                                       , link_func_Y = 'exp'
                                       , link_func_X = c('exp', 'cube', 'tanh')
                                       , beta_scale = TRUE
                                       , group_sizes = NULL
){
  
  scale_star_vec <- seq(from = 0.6, to = 1.2, length.out = K_datasets)
  
  dts_source <- list()
  for (i in seq_len(K_datasets)) {

    if(i>1){
      beta_scale <- FALSE
      beta_magnitude <- as.numeric(names(which.max(table(abs(dts_source[[1]]$beta_true[1:n_effective]))))) 
      diff_magnitude <- as.numeric(names(which.min(table(abs(dts_source[[1]]$beta_true[(n_effective+1):p_X]))))) 
    }
    
    if(length(dts_source) < 1){
      beta_fix <- NULL
    }else{
      
      if(beta_scale){
        beta_magnitude_scaled <- as.numeric(names(which.max(table(abs(dts_source[[1]]$beta_true[1:n_effective]))))) 
        beta_fix <- c(rep(beta_magnitude_scaled, ceiling(n_effective/2)),
                      rep(-beta_magnitude_scaled, (n_effective -ceiling(n_effective/2))),
                      rep(0, p_X - n_effective))
        
        
        diff_magnitude_scaled <- as.numeric(names(which.min(table(abs(dts_source[[1]]$beta_true[(n_effective+1):p_X]))))) 
        index_diff <- sample(1:p_X, diff_nums)
        beta_fix[index_diff] <- beta_fix[index_diff] - diff_magnitude_scaled
        
      }else{
        beta_fix <- c(rep(beta_magnitude, ceiling(n_effective/2)),
                      rep(-beta_magnitude, (n_effective -ceiling(n_effective/2))),
                      rep(0, p_X - n_effective))
        
        index_diff <- sample(1:p_X, diff_nums)
        beta_fix[index_diff] <- beta_fix[index_diff] - diff_magnitude
        
      }
      
    }
    
    scale_star <- scale_star_vec[i]
    
    dt_source <- generate_source_data_3_diff(n_samples, p_X, n_effective, beta_magnitude, diff_nums, diff_magnitude
                                             , is_first = i, beta_fix = beta_fix
                                             , link_func_Y = link_func_Y
                                             , link_func_X = link_func_X
                                             , beta_scale = beta_scale
                                             , group_sizes = group_sizes
                                             , scale_star = scale_star
    )
    dts_source[[i]] <- dt_source
    
  }
  return(dts_source)
}

generate_source_data_weak <- function(n_samples, p_X, n_effective,
                                      beta_magnitude = 0.05, 
                                      link_func_Y = 'exp',
                                      link_func_X = c('exp', 'cube', 'tanh'),
                                      group_sizes = NULL) {
  
  p_total <- p_X + 1

  beta_final <- rep(0, p_X)

  active_indices <- sample(1:p_X, n_effective)
  
  random_signs <- sample(c(-1, 1), n_effective, replace = TRUE)
  beta_final[active_indices] <- beta_magnitude * random_signs
  
  Sigma_XX <- generate_X_covariance_matrix(p_X)

  signal_var <- as.numeric(t(beta_final) %*% Sigma_XX %*% beta_final)
  
  if (signal_var >= 0.999) {
    warning(sprintf("The specified beta_magnitude (%.3f) results in an excessively large signal variance (%.3f); scaling is being applied...", beta_magnitude, signal_var))
    scale_factor <- sqrt(0.99 / signal_var)
    beta_final <- beta_final * scale_factor
  }
  
  Sigma_XY <- Sigma_XX %*% beta_final
  
  top_row <- c(1, as.vector(Sigma_XY))
  bottom_part <- cbind(Sigma_XY, Sigma_XX)
  Sigma_final <- rbind(top_row, bottom_part)

  Sigma_final <- (Sigma_final + t(Sigma_final)) / 2

  if (!requireNamespace("MASS", quietly = TRUE)) stop("MASS package is required.")
  Z_star <- MASS::mvrnorm(n_samples, mu = rep(0, p_total), Sigma = Sigma_final)
  
  Y_star <- Z_star[, 1, drop = FALSE]
  X_star <- Z_star[, -1, drop = FALSE]
  
  apply_link <- function(vec, link) {
    switch(link,
           'linear'   = vec,
           'exp'      = exp(vec),
           'cube'     = vec^3,
           'five'     = 2*vec^5+1,
           'Phi_five' = (pnorm(vec))^5,
           'tanh'     = tanh(vec),
           'sigmoid'  = 1 / (1 + exp(-vec)),
           'softplus' = log1p(exp(vec)),
           '-exp'     = -exp(vec),
           'Phi'      = scale(pnorm(vec))[,, drop = FALSE],
           stop(paste("Unknown link function:", link))
    )
  }
  
  Y <- apply_link(Y_star, link_func_Y)
  X <- matrix(NA, nrow = n_samples, ncol = p_X)
  
  n_groups <- length(link_func_X)
  if(is.null(group_sizes)){
    group_size <- ceiling(p_X / n_groups)
    for (g in 1:n_groups) {
      start_idx <- (g - 1) * group_size + 1
      end_idx <- min(g * group_size, p_X)
      if (start_idx > end_idx) next
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
    }
  } else {
    if (sum(group_sizes) != p_X) stop("The sum of group_sizes must equal p_X.")
    current_idx <- 1
    for (g in 1:n_groups) {
      if (group_sizes[g] == 0) next
      start_idx <- current_idx
      end_idx <- current_idx + group_sizes[g] - 1
      X[, start_idx:end_idx] <- apply_link(X_star[, start_idx:end_idx], link_func_X[g])
      current_idx <- end_idx + 1
    }
  }

  final_snr <- signal_var / (1 - signal_var)
  
  cat(sprintf("Generating weak-signal data:(p=%d, n_eff=%d, beta_mag=%.3f), Implicit SNR=%.5f\n",
              p_X, n_effective, beta_magnitude, final_snr))
  
  return(list(X = X, 
              Y = Y, 
              beta_true = beta_final, 
              Sigma_final = Sigma_final,
              SNR = final_snr))
}

generate_source_datas_weak <- function(n_samples, p_X, n_effective,
                                       K_datasets,
                                       beta_magnitude = 0.01, 
                                       link_func_Y = 'exp',
                                       link_func_X = c('exp', 'cube', 'tanh'),
                                       group_sizes = NULL) {
  
  dts_source <- list()
  
  for (i in seq_len(K_datasets)) {
    dt_source <- tryCatch({
      generate_source_data_weak(
        n_samples = n_samples,
        p_X = p_X,
        n_effective = n_effective,
        beta_magnitude = beta_magnitude,
        link_func_Y = link_func_Y,
        link_func_X = link_func_X,
        group_sizes = group_sizes
      )
    }, error = function(e) {
      cat(sprintf("Error occurred while generating the %d-th dataset: %s\n", i, e$message))
      return(NULL)
    })
    
    dts_source[[i]] <- dt_source
  }
  
  dts_source <- dts_source[!sapply(dts_source, is.null)]
  return(dts_source)
}


#===============================================================================
copula_cov <- function(Y, X) {
  Z <- cbind(Y, X)

  kendall_mat <- pcaPP::cor.fk(Z) #cor(Z, method = "kendall")

  if (any(is.na(kendall_mat))) {
    kendall_mat[is.na(kendall_mat)] <- 0
    diag(kendall_mat) <- 1
  }

  Sigma_Z <- sin(pi / 2 * kendall_mat)
  
  p <- ncol(X)
  
  list(
    Sigma_Y  = Sigma_Z[1, 1],
    Sigma_X  = Sigma_Z[2:(p+1), 2:(p+1), drop = FALSE],
    Sigma_YX = Sigma_Z[1, 2:(p+1), drop = FALSE],
    Sigma_XY = Sigma_Z[2:(p+1), 1, drop = FALSE],
    Sigma_all = Sigma_Z
  )
}

run_cv_cd_rcpp <- function(X, Y, 
                           Summary_source = NULL, 
                           is_TL = FALSE, 
                           CV_parameters, 
                           delta_compute = FALSE, 
                           beta_s = NULL) {
  
  n <- nrow(X); p <- ncol(X)
  K_folds <- CV_parameters$K_folds
  
  lambda_grid <- sort(CV_parameters$lambda_grid, decreasing = TRUE)
  
  folds <- sample(cut(seq(1, n), breaks = K_folds, labels = FALSE))
  cv_errors <- matrix(NA, nrow = length(lambda_grid), ncol = K_folds)
  
  cat(sprintf("--- Starting %d-fold CV (C++ engine + Objective Loss) ---", K_folds))
  
  for (k in 1:K_folds) {
    test_idx <- which(folds == k, arr.ind = TRUE)
    train_idx <- setdiff(1:n, test_idx)
    
    X_tr <- X[train_idx, ]; Y_tr <- Y[train_idx]
    X_te <- X[test_idx, ];  Y_te <- Y[test_idx]
    
    cov_k <- tryCatch({
      if(is_TL) {
        Sigmas_XX <- Summary_source[[1]]; Sigmas_YX <- Summary_source[[2]]; Deltas <- Summary_source[[3]]
        cov_tgt <- copula_cov(Y_tr, X_tr)
        S_XX <- cov_tgt$Sigma_X; S_YX <- cov_tgt$Sigma_YX
        if (length(Deltas) > 0) {
          for(i in 1:length(Deltas)) {
            S_XX <- S_XX + Sigmas_XX[[i]]
            S_YX <- S_YX + Sigmas_YX[[i]] + t(Deltas[[i]]) %*% Sigmas_XX[[i]]
          }
        }
        list(Sigma_X = S_XX, Sigma_XY = t(S_YX))
      } else if (delta_compute) {
        cov_tgt <- copula_cov(Y_tr, X_tr)
        list(Sigma_X = cov_tgt$Sigma_X, Sigma_XY = cov_tgt$Sigma_XY - (cov_tgt$Sigma_X %*% beta_s))
      } else {
        cov_tgt <- copula_cov(Y_tr, X_tr)
        list(Sigma_X = cov_tgt$Sigma_X, Sigma_XY = cov_tgt$Sigma_XY)
      }
    }, error = function(e) NULL)

    if (is.null(cov_k)) { cv_errors[, k] <- NA; next }
    
    cov_test_raw <- tryCatch(copula_cov(Y_te, X_te), error = function(e) NULL)

    if (is.null(cov_test_raw)) { cv_errors[, k] <- NA; next }
    
    Sigma_XX_test <- cov_test_raw$Sigma_X
    Sigma_XY_test <- cov_test_raw$Sigma_XY # p x 1
    
    fit_res <- tryCatch({
      fit_lasso_cd_rcpp(
        Sigma_XX = as.matrix(nearPD(cov_k$Sigma_X)$mat),
        Sigma_XY = as.vector(cov_k$Sigma_XY),
        lambda_grid = lambda_grid,
        beta_start_warm = rep(0, p),
        max_iter_inner = CV_parameters$max_iter_inner,
        tol_inner = CV_parameters$tol_inner
      )
    }, error = function(e) NULL)
    
    if (is.null(fit_res)) { cv_errors[, k] <- NA; next }
    
    beta_path <- fit_res$beta_path_matrix # p x n_lambda
    
    if(delta_compute) {
      beta_eval <- beta_path + as.vector(beta_s)
    } else {
      beta_eval <- beta_path
    }

    term1 <- colSums(beta_eval * (Sigma_XX_test %*% beta_eval))
    term2 <- 2 * as.vector(t(Sigma_XY_test) %*% beta_eval)
    
    cv_errors[, k] <- term1 - term2
    cat(sprintf(" - Fold %d / %d completed\n", k, K_folds))
  } 

  mean_cv_errors <- rowMeans(cv_errors, na.rm = TRUE)
  
  if (all(!is.finite(mean_cv_errors))) {
    warning("All Lambda values failed during cross-validation.")
    return(list(best_lambda=lambda_grid[1]))
  }

  se_cv_errors <- apply(cv_errors, 1, function(x) {
    valid_x <- x[is.finite(x)]
    if (length(valid_x) > 1) sd(valid_x)/sqrt(length(valid_x)) else NA
  })
  
  idx_min <- which.min(mean_cv_errors)
  
  se_factor <- if (is.null(CV_parameters$se_factor)) 1.0 else CV_parameters$se_factor

  thresh <- mean_cv_errors[idx_min] + (se_factor * se_cv_errors[idx_min])
  if (is.na(thresh)) thresh <- mean_cv_errors[idx_min]

  valid_idx <- which(mean_cv_errors <= thresh & is.finite(mean_cv_errors))
  
  if(length(valid_idx) == 0) {
    best_lam <- lambda_grid[idx_min]
  } else {
    best_lam <- lambda_grid[valid_idx[which.max(lambda_grid[valid_idx])]]
  }
  
  cat(sprintf(" > Best Lambda (%.1f-SE): %.6f\n", se_factor, best_lam))
  
  return(list(
    cv_errors_df = data.frame(lambda = lambda_grid, mse = mean_cv_errors, se = se_cv_errors),
    best_lambda_min = lambda_grid[idx_min],
    best_lambda_se = best_lam,
    best_lambda = best_lam
  ))
}

twostep_cv_cd_rcpp <- function(X, Y, 
                               Summary_source = NULL, 
                               is_TL = FALSE, 
                               CV_parameters, 
                               delta_compute = FALSE, 
                               beta_s = NULL) {
  
  p <- ncol(X); n <- nrow(X)

  if (is.null(CV_parameters$lambda_grid)) {
    
    cov_list_full <- {
      if(is_TL) {

        Sigmas_XX <- Summary_source[[1]] 
        Sigmas_YX <- Summary_source[[2]] 
        Deltas <- Summary_source[[3]]    
        
        cov_tgt <- copula_cov(Y, X)
        S_XX_sum <- cov_tgt$Sigma_X
        S_YX_sum <- cov_tgt$Sigma_YX 
        
        if (length(Deltas) > 0) {
          for(i in 1:length(Deltas)) {
            S_XX_sum <- S_XX_sum + Sigmas_XX[[i]]
            term_delta <- t(Deltas[[i]]) %*% Sigmas_XX[[i]]
            S_YX_sum <- S_YX_sum + Sigmas_YX[[i]] + term_delta
          }
        }
        list(Sigma_X = S_XX_sum, Sigma_XY = t(S_YX_sum))
        
      } else if (delta_compute) {
        cov_tgt <- copula_cov(Y, X)
        y_prime <- cov_tgt$Sigma_XY - (cov_tgt$Sigma_X %*% beta_s)
        list(Sigma_X = cov_tgt$Sigma_X, Sigma_XY = y_prime)
      } else {
        cov_tgt <- copula_cov(Y, X)
        list(Sigma_X = cov_tgt$Sigma_X, Sigma_XY = cov_tgt$Sigma_XY)
      }
    }
    
    y_vec <- as.vector(cov_list_full$Sigma_XY)
    lambda_max <- max(abs(y_vec))
    
    n_lam <- if (is.null(CV_parameters$n_lambda)) 100 else CV_parameters$n_lambda
    lam_ratio <- if (is.null(CV_parameters$lambda_min_ratio)) (if(n<p) 0.01 else 0.0001) else CV_parameters$lambda_min_ratio
    
    lambda_min <- lambda_max * lam_ratio
    CV_parameters$lambda_grid <- 10^seq(log10(lambda_max), log10(lambda_min), length.out = n_lam)
  }
  
  if (is.null(CV_parameters$max_iter_inner)) CV_parameters$max_iter_inner <- 1000
  if (is.null(CV_parameters$tol_inner)) CV_parameters$tol_inner <- 1e-6
  
  final_results <- run_cv_cd_rcpp(X, Y, 
                                  Summary_source = Summary_source, 
                                  is_TL = is_TL, 
                                  CV_parameters = CV_parameters, 
                                  delta_compute = delta_compute, 
                                  beta_s = beta_s)
  return(final_results)
}

model_copula_final_cd <- function(X, Y, lambda, 
                                  Summary_source = NULL, 
                                  is_TL = FALSE,
                                  delta_compute = FALSE, 
                                  beta_s = NULL,
                                  CV_parameters = NULL) { 
  
  n <- nrow(X); p <- ncol(X)
  
  cov_list_final <- tryCatch({
    if(is_TL) {
      Sigmas_XX_source_3 <- Summary_source[[1]]
      Sigmas_YX_source_3 <- Summary_source[[2]]
      deltas_source_3 <- Summary_source[[3]]
      K_sources_tl <- length(deltas_source_3)
      cov_list_target <- copula_cov(Y, X)
      Sigma_XX_sum_3 <- cov_list_target$Sigma_X
      Sigma_YX_sum_3 <- cov_list_target$Sigma_YX
      if (K_sources_tl > 0) {
        for(i_3 in 1:K_sources_tl){
          Sigma_XX_sum_3 <- Sigma_XX_sum_3 + Sigmas_XX_source_3[[i_3]]
          Sigma_YX_sum_3 <- Sigma_YX_sum_3 + Sigmas_YX_source_3[[i_3]] + t(deltas_source_3[[i_3]]) %*% Sigmas_XX_source_3[[i_3]]
        }
      }
      list(Sigma_X = Sigma_XX_sum_3, Sigma_XY = t(Sigma_YX_sum_3))
    } else if (delta_compute) {
      cov_list_target <- copula_cov(Y, X)
      y_prime <- cov_list_target$Sigma_XY - (cov_list_target$Sigma_X %*% beta_s)
      list(Sigma_X = cov_list_target$Sigma_X, Sigma_XY = y_prime)
    } else {
      cov_list_target <- copula_cov(Y, X)
      list(Sigma_X = cov_list_target$Sigma_X, Sigma_XY = cov_list_target$Sigma_XY)
    }
  }, error = function(e) { return(NULL) })
  
  if (is.null(cov_list_final)) {
    return(list(beta = NULL, X_train = X, Y_train = as.vector(Y), status = "FAIL_FINAL_COV"))
  }
  
  max_iter <- if (is.null(CV_parameters$max_iter_inner)) 1000 else CV_parameters$max_iter_inner
  tol <- if (is.null(CV_parameters$tol_inner)) 1e-6 else CV_parameters$tol_inner

  fit_result <- fit_lasso_cd_rcpp(
    Sigma_XX = as.matrix(nearPD(cov_list_final$Sigma_X)$mat),
    Sigma_XY = as.vector(cov_list_final$Sigma_XY),
    lambda_grid = c(lambda), 
    beta_start_warm = rep(0, p),
    max_iter_inner = max_iter,
    tol_inner = tol
  )
  
  beta_hat <- as.vector(fit_result$beta_path_matrix) 

  if(delta_compute){
    beta_final <- beta_hat + beta_s
  } else {
    beta_final <- beta_hat
  }
  
  return(list(
    beta = beta_final,
    beta_delta_only = beta_hat, 
    X_train = X,
    Y_train = as.vector(Y),
    status = "SUCCESS" 
  ))
}

prepare_source_stats <- function(datas_source, CV_parameters) {
  
  K <- length(datas_source)
  cat(sprintf("--- [Precomputation] Processing %d source datasets ---", K))
  
  prepared_list <- list()
  
  for (s in 1:K) {
    Xs <- datas_source[[s]]$X
    Ys <- datas_source[[s]]$Y
    
    cov_s <- copula_cov(Ys, Xs)

    cv_s <- twostep_cv_cd_rcpp(Xs, Ys, CV_parameters = CV_parameters)
    mod_s <- model_copula_final_cd(Xs, Ys, lambda = cv_s$best_lambda, CV_parameters = CV_parameters)
    
    beta_s <- mod_s$beta
    if(is.null(beta_s)) beta_s <- rep(0, ncol(Xs))
    
    prepared_list[[s]] <- list(
      Sigma_X = cov_s$Sigma_X,
      Sigma_XY = cov_s$Sigma_XY,
      beta_s = beta_s
    )
    
    cat(sprintf("> Source %d processed.", s))
  }
  
  return(prepared_list)
}

# Algorithm 1
run_algorithm1_copula_tl <- function(X_target, Y_target, 
                                     datas_source = NULL, 
                                     CV_parameters,
                                     prepared_sources = NULL,
                                     subset_indices = NULL) {
  
  if (is.null(subset_indices)) {
    if (!is.null(prepared_sources)) {
      subset_indices <- 1:length(prepared_sources)
    } else if (!is.null(datas_source)) {
      subset_indices <- 1:length(datas_source)
    } else {
      subset_indices <- integer(0)
    }
  }
  
  K_active <- length(subset_indices)
  
  if (K_active == 0) {
    cv_res <- twostep_cv_cd_rcpp(X_target, Y_target, CV_parameters = CV_parameters)
    model_final <- model_copula_final_cd(X_target, Y_target, lambda = cv_res$best_lambda, CV_parameters = CV_parameters)
    return(model_final)
  }
  
  S_xx_s <- list(); S_yx_s <- list(); deltas_s <- list()

  if (!is.null(prepared_sources)) {
    selected_sources <- prepared_sources[subset_indices]
    
    for (i in 1:K_active) {
      src <- selected_sources[[i]]
      
      S_xx_s[[i]] <- src$Sigma_X
      S_yx_s[[i]] <- t(src$Sigma_XY) 
      
      beta_k <- src$beta_s
      
      cv_d <- twostep_cv_cd_rcpp(X_target, Y_target, CV_parameters = CV_parameters, delta_compute = TRUE, beta_s = beta_k)
      mod_d <- model_copula_final_cd(X_target, Y_target, lambda = cv_d$best_lambda, delta_compute = TRUE, beta_s = beta_k, CV_parameters = CV_parameters)
      
      deltas_s[[i]] <- mod_d$beta_delta_only
    }
    
  } else {
    sources_to_use <- datas_source[subset_indices]
    
    for (i in 1:K_active) {
      data_s <- sources_to_use[[i]]
      Xs <- data_s$X; Ys <- data_s$Y
      
      cov_s <- copula_cov(Ys, Xs)
      
      S_xx_s[[i]] <- cov_s$Sigma_X
      S_yx_s[[i]] <- cov_s$Sigma_YX 
      
      cv_s <- twostep_cv_cd_rcpp(Xs, Ys, CV_parameters = CV_parameters)
      mod_s <- model_copula_final_cd(Xs, Ys, lambda = cv_s$best_lambda, CV_parameters = CV_parameters)
      beta_k <- mod_s$beta

      cv_d <- twostep_cv_cd_rcpp(X_target, Y_target, CV_parameters = CV_parameters, delta_compute = TRUE, beta_s = beta_k)
      mod_d <- model_copula_final_cd(X_target, Y_target, lambda = cv_d$best_lambda, delta_compute = TRUE, beta_s = beta_k, CV_parameters = CV_parameters)
      
      deltas_s[[i]] <- mod_d$beta_delta_only
    }
  }

  summary_source <- list(
    Sigma_XX_source_list = S_xx_s,
    Sigma_YX_source_list = S_yx_s,
    deltas_source_list = deltas_s
  )
  
  cv_tl <- twostep_cv_cd_rcpp(X_target, Y_target, Summary_source = summary_source, is_TL = TRUE, CV_parameters = CV_parameters)
  model_final_tl <- model_copula_final_cd(X_target, Y_target, lambda = cv_tl$best_lambda, Summary_source = summary_source, is_TL = TRUE, CV_parameters = CV_parameters)
  
  return(model_final_tl)
}

# Algorithm 2: Non-cross-validation version
select_sources_copula_tl <- function(X_target, Y_target, 
                                     prepared_sources,
                                     CV_parameters, 
                                     train_ratio = 2/3, 
                                     alpha_t_star = 0.5) {
  
  K_sources <- length(prepared_sources)
  if(K_sources == 0) return(integer(0))
  
  p <- ncol(X_target)
  n_total <- nrow(X_target)

  idx_tr <- sample(1:n_total, floor(train_ratio * n_total))
  X_tr <- X_target[idx_tr, ]; Y_tr <- Y_target[idx_tr]
  X_va <- X_target[-idx_tr, ]; Y_va <- Y_target[-idx_tr]

  cov_tr <- copula_cov(Y_tr, X_tr)
  cov_va <- copula_cov(Y_va, X_va)

  n_star <- length(Y_tr)
  t_star <- max(1, min(floor(n_star^alpha_t_star), p))
  
  R_k <- numeric(K_sources)
  for (s in 1:K_sources) {

    Sigma_XY_s <- prepared_sources[[s]]$Sigma_XY 
    
    Diff <- Sigma_XY_s - cov_tr$Sigma_XY
    top_idx <- order(abs(Diff), decreasing = TRUE)[1:t_star]
    R_k[s] <- sum(Diff[top_idx]^2)
  }
  
  ord <- order(R_k)
  candidate_sets <- c(list(integer(0)), lapply(1:K_sources, function(i) ord[1:i]))

  deltas_tr_cache <- list()
  
  for(s in 1:K_sources) {
    beta_s <- prepared_sources[[s]]$beta_s
    
    cv_d <- twostep_cv_cd_rcpp(X_tr, Y_tr, CV_parameters=CV_parameters, delta_compute=TRUE, beta_s=beta_s)
    mod_d <- model_copula_final_cd(X_tr, Y_tr, cv_d$best_lambda, delta_compute=TRUE, beta_s=beta_s, CV_parameters=CV_parameters)
    
    deltas_tr_cache[[s]] <- mod_d$beta_delta_only
  }
  
  validation_losses <- numeric(length(candidate_sets))
  
  for (l in 1:length(candidate_sets)) {
    idx_set <- candidate_sets[[l]]
    
    if (length(idx_set) > 0) {
      curr_S_xx <- list()
      curr_S_yx <- list()
      curr_deltas <- list()
      
      for(k in 1:length(idx_set)) {
        real_idx <- idx_set[k]
        curr_S_xx[[k]] <- prepared_sources[[real_idx]]$Sigma_X
        curr_S_yx[[k]] <- t(prepared_sources[[real_idx]]$Sigma_XY)
        curr_deltas[[k]] <- deltas_tr_cache[[real_idx]] 
      }
      
      summary_tmp <- list(
        Sigma_XX_source_list = curr_S_xx,
        Sigma_YX_source_list = curr_S_yx,
        deltas_source_list = curr_deltas
      )
      
      cv_tl <- twostep_cv_cd_rcpp(X_tr, Y_tr, Summary_source = summary_tmp, is_TL = TRUE, CV_parameters = CV_parameters)
      mod_tl <- model_copula_final_cd(X_tr, Y_tr, lambda = cv_tl$best_lambda, Summary_source = summary_tmp, is_TL = TRUE, CV_parameters = CV_parameters)
      beta_curr <- mod_tl$beta
      
    } else {
      cv_base <- twostep_cv_cd_rcpp(X_tr, Y_tr, CV_parameters = CV_parameters)
      mod_base <- model_copula_final_cd(X_tr, Y_tr, lambda = cv_base$best_lambda, CV_parameters = CV_parameters)
      beta_curr <- mod_base$beta
    }

    loss <- as.numeric(t(beta_curr) %*% cov_va$Sigma_X %*% beta_curr) - 2 * as.numeric(t(cov_va$Sigma_XY) %*% beta_curr)
    validation_losses[l] <- loss
  }
  
  best_idx <- which.min(validation_losses)
  return(candidate_sets[[best_idx]])
}

# Algorithm 2: Cross-validation version
select_sources_copula_tl_cv <- function(X_target, Y_target, 
                                        prepared_sources, 
                                        CV_parameters, 
                                        n_folds = 3, 
                                        alpha_t_star = 0.5) {
  
  K_sources <- length(prepared_sources)
  if(K_sources == 0) return(integer(0))
  
  p <- ncol(X_target)
  n_total <- nrow(X_target)
  
  cov_full <- copula_cov(Y_target, X_target)
  
  n_star <- n_total
  t_star <- max(1, min(floor(n_star^alpha_t_star), p))
  
  R_k <- numeric(K_sources)
  for (s in 1:K_sources) {
    Sigma_XY_s <- prepared_sources[[s]]$Sigma_XY 
    
    Diff <- Sigma_XY_s - cov_full$Sigma_XY
    top_idx <- order(abs(Diff), decreasing = TRUE)[1:t_star]
    R_k[s] <- sum(Diff[top_idx]^2)
  }
  ord <- order(R_k)

  candidate_sets <- c(list(integer(0)), lapply(1:K_sources, function(i) ord[1:i]))
  
  folds <- sample(cut(seq(1, n_total), breaks = n_folds, labels = FALSE))
  
  total_validation_losses <- numeric(length(candidate_sets))

  for (k in 1:n_folds) {
    val_idx <- which(folds == k)
    tr_idx <- setdiff(1:n_total, val_idx)
    
    X_tr <- X_target[tr_idx, ]; Y_tr <- Y_target[tr_idx]
    X_va <- X_target[val_idx, ]; Y_va <- Y_target[val_idx]
    
    cov_va <- copula_cov(Y_va, X_va)

    deltas_tr_cache <- list()
    
    for(s in 1:K_sources) {
      beta_s <- prepared_sources[[s]]$beta_s
      
      # 计算 Delta
      cv_d <- twostep_cv_cd_rcpp(X_tr, Y_tr, CV_parameters=CV_parameters, delta_compute=TRUE, beta_s=beta_s)
      mod_d <- model_copula_final_cd(X_tr, Y_tr, cv_d$best_lambda, delta_compute=TRUE, beta_s=beta_s, CV_parameters=CV_parameters)
      
      deltas_tr_cache[[s]] <- mod_d$beta_delta_only
    }
    
    for (l in 1:length(candidate_sets)) {
      idx_set <- candidate_sets[[l]]
      
      beta_curr <- NULL
      
      if (length(idx_set) > 0) {
        curr_S_xx <- list()
        curr_S_yx <- list()
        curr_deltas <- list()
        
        for(j in 1:length(idx_set)) {
          real_idx <- idx_set[j]
          curr_S_xx[[j]] <- prepared_sources[[real_idx]]$Sigma_X
          curr_S_yx[[j]] <- t(prepared_sources[[real_idx]]$Sigma_XY)
          curr_deltas[[j]] <- deltas_tr_cache[[real_idx]] 
        }
        
        summary_tmp <- list(
          Sigma_XX_source_list = curr_S_xx,
          Sigma_YX_source_list = curr_S_yx,
          deltas_source_list = curr_deltas
        )

        try({
          cv_tl <- twostep_cv_cd_rcpp(X_tr, Y_tr, Summary_source = summary_tmp, is_TL = TRUE, CV_parameters = CV_parameters)
          mod_tl <- model_copula_final_cd(X_tr, Y_tr, lambda = cv_tl$best_lambda, Summary_source = summary_tmp, is_TL = TRUE, CV_parameters = CV_parameters)
          beta_curr <- mod_tl$beta
        }, silent = TRUE)
        
      } else {
        try({
          cv_base <- twostep_cv_cd_rcpp(X_tr, Y_tr, CV_parameters = CV_parameters)
          mod_base <- model_copula_final_cd(X_tr, Y_tr, lambda = cv_base$best_lambda, CV_parameters = CV_parameters)
          beta_curr <- mod_base$beta
        }, silent = TRUE)
      }

      if (!is.null(beta_curr)) {
        # Objective Loss: beta' S_xx beta - 2 S_xy beta
        loss <- as.numeric(t(beta_curr) %*% cov_va$Sigma_X %*% beta_curr) - 2 * as.numeric(t(cov_va$Sigma_XY) %*% beta_curr)
        total_validation_losses[l] <- total_validation_losses[l] + loss
      } else {
        total_validation_losses[l] <- Inf
      }
    }
  } # End CV Loop
  
  best_idx <- which.min(total_validation_losses)
  cat(sprintf("> Best ensemble index: %d (Avg Loss: %.4f)\n", best_idx, total_validation_losses[best_idx]/n_folds))
  
  return(candidate_sets[[best_idx]])
}

predict_copula_lasso_revised <- function(model, X_new) {

  beta_coeffs <- model$beta
  
  if(is.null(beta_coeffs)){
    return(list(y_pred = NA, z_star = NULL))
  }
  
  X_train <- model$X_train
  Y_train <- model$Y_train
  n_train <- nrow(X_train)
  p <- ncol(X_train)
  
  epsilon_n2 <- 1 / (n_train^2)

  x_ecdf_funcs <- lapply(1:p, function(j) ecdf(X_train[, j]))
  
  X_new_latent <- sapply(1:p, function(j) {
    probs <- x_ecdf_funcs[[j]](X_new[, j])

    probs_clipped <- pmin(pmax(probs, epsilon_n2), 1 - epsilon_n2)

    qnorm(probs_clipped)
  })

  if (is.vector(X_new_latent)) {
    X_new_latent <- t(as.matrix(X_new_latent))
  }

  if(length(beta_coeffs) == p){
    z_star <- X_new_latent %*% beta_coeffs
  }else if(length(beta_coeffs) == (p+1)){
    z_star <- X_new_latent %*% beta_coeffs[-1] + beta_coeffs[1]
  }

  probs_latent <- pnorm(z_star)
  
  probs_final <- pmin(pmax(probs_latent, epsilon_n2), 1 - epsilon_n2)

  y_pred <- quantile(Y_train, probs = probs_final, type = 1, names = FALSE)
  
  return(list(y_pred = y_pred, z_star = z_star))
}

predict_copula_lasso_kde <- function(model, X_new, bw = "nrd0", n_grid = 20000) {
  
  beta_coeffs <- model$beta
  
  if(is.null(beta_coeffs)){
    return(list(y_pred = NA, z_star = NULL))
  }
  
  X_train <- model$X_train
  Y_train <- model$Y_train
  n_train <- nrow(X_train)
  p <- ncol(X_train)

  epsilon_n2 <- 1 / (n_train^2)
  
  x_ecdf_funcs <- lapply(1:p, function(j) ecdf(X_train[, j]))
  
  X_new_latent <- sapply(1:p, function(j) {
    probs <- x_ecdf_funcs[[j]](X_new[, j])
    probs_clipped <- pmin(pmax(probs, epsilon_n2), 1 - epsilon_n2)
    qnorm(probs_clipped)
  })
  
  if (is.vector(X_new_latent)) {
    X_new_latent <- t(as.matrix(X_new_latent))
  }

  z_star <- X_new_latent %*% beta_coeffs

  kde_Y <- density(Y_train, bw = bw, n = n_grid)
  
  cdf_grid <- cumsum(kde_Y$y) * (kde_Y$x[2] - kde_Y$x[1])

  cdf_grid_normalized <- cdf_grid / max(cdf_grid)

  quantile_smooth_func <- approxfun(cdf_grid_normalized, kde_Y$x, rule = 2)
  
  probs_latent <- pnorm(z_star)
  
  y_pred <- quantile_smooth_func(probs_latent)
  
  return(list(y_pred = y_pred, z_star = z_star))
}

evaluate_selection <- function(beta_est, beta_true) {

  est_nonzero <- beta_est != 0
  true_nonzero <- beta_true != 0
  
  # True Positive
  TP <- sum(est_nonzero & true_nonzero)
  # False Positive
  FP <- sum(est_nonzero & !true_nonzero)
  # False Negative
  FN <- sum(!est_nonzero & true_nonzero)
  # True Negative
  TN <- sum(!est_nonzero & !true_nonzero)
  
  # Precision
  precision <- TP / (TP + FP)
  # Recall / TPR
  recall <- TP / (TP + FN)
  # FPR
  FPR <- FP / (FP + TN)
  
  TPR <- recall
  # true_positives <- sum(beta_est != 0 & beta_true != 0)
  # false_positives <- sum(beta_est != 0 & beta_true == 0)
  
  
  return(list(
    TP = TP
    , FP = FP
    , TN = TN
    , FN=FN
    , Precision = precision
    , Recall =recall
    , FPR=FPR
    , TPR=TPR
  ))
}

PNLR_TL <- function(X_target, Y_target, datas_source
                    # , manual = FALSE
                    , betas_source = NULL
                    , intercept = FALSE
) {
  
  K_sources <- length(datas_source)
  
  if(is.null(betas_source)){
    betas_source <- list()
    for (j in 1:K_sources) {
      data_source <- datas_source[[j]]
      X_source <- data_source$X
      Y_source <- as.vector(data_source$Y) 
      
      cv_lasso <- cv.glmnet(X_source, Y_source, alpha = 1, family = "gaussian")
      beta_s <- as.vector(coef(cv_lasso, s = "lambda.1se"))[-1]
      
      betas_source[[j]] <- beta_s
    }
  }
  deltas <- list()
  for (j in 1:K_sources) {
    beta_s <- betas_source[[j]]

    Y_target_pseudo_residual <- as.vector(Y_target) - X_target %*% beta_s

    cv_lasso_delta <- cv.glmnet(X_target, Y_target_pseudo_residual, alpha = 1, family = "gaussian")

    delta_s <- as.vector(coef(cv_lasso_delta, s = "lambda.1se"))[-1]
    
    deltas[[j]] <- delta_s
  }
  
  X_combined <- X_target
  Y_combined <- as.vector(Y_target)
  
  for (j in 1:K_sources) {
    data_source <- datas_source[[j]]
    X_source <- data_source$X
    Y_source <- as.vector(data_source$Y)
    
    delta_s <- deltas[[j]]
    
    Y_source_adjusted <- Y_source + X_source %*% delta_s
    
    X_combined <- rbind(X_combined, X_source)
    Y_combined <- c(Y_combined, Y_source_adjusted)
  }

  cv_final_tl <- cv.glmnet(X_combined, Y_combined, alpha = 1, family = "gaussian")
  if(!intercept){
    beta_TL <- as.vector(coef(cv_final_tl, s = "lambda.1se"))[-1]
  }else{
    beta_TL <- as.vector(coef(cv_final_tl, s = "lambda.1se"))
  }
  
  return(list(
    beta_TL = beta_TL,
    deltas = deltas,
    betas_source = betas_source,
    model_TL = cv_final_tl
  ))
}

select_sources_PNLR_hybrid <- function(X_target, Y_target
                                       , X_target_origin
                                       , Y_target_origin
                                       , datas_source
                                       ,train_ratio = 2/3, alpha_t_star = 0.5) {
  
  K_sources <- length(datas_source)
  p <- ncol(X_target)
  
  n_target_total <- nrow(X_target)
  train_size <- floor(train_ratio * n_target_total)
  
  train_indices <- sample(1:n_target_total, size = train_size)
  val_indices <- setdiff(1:n_target_total, train_indices)
  
  X_target_tr <- X_target[train_indices, ]
  Y_target_tr <- as.vector(Y_target)[train_indices]
  n_tr <- nrow(X_target_tr)
  
  X_target_va <- X_target[val_indices, ]
  Y_target_va <- as.vector(Y_target)[val_indices]

  R_k <- numeric(K_sources)
  Delta_k_list <- list()

  Y_target_tr_c <- scale(Y_target_tr, center = TRUE, scale = FALSE)
  X_target_tr_c <- scale(X_target_tr, center = TRUE, scale = FALSE)
  Delta_target <- crossprod(X_target_tr_c, Y_target_tr_c) / n_tr
  
  n_star <- n_tr
  
  for (s in 1:K_sources) {
    X_s <- datas_source[[s]]$X
    Y_s <- as.vector(datas_source[[s]]$Y)
    n_s <- nrow(X_s)
    
    if (ncol(X_s) != p) {
      stop(sprintf("Dimensions of source %d (%d) do not match the target (%d).", s, ncol(X_s), p))
    }
    
    Y_s_c <- scale(Y_s, center = TRUE, scale = FALSE)
    X_s_c <- scale(X_s, center = TRUE, scale = FALSE)
    Delta_s <- crossprod(X_s_c, Y_s_c) / n_s
    
    Delta_k_list[[s]] <- Delta_s - Delta_target
    n_star <- min(n_star, n_s)
  }
  
  t_star <- floor(n_star ^ alpha_t_star)
  t_star <- max(1, min(t_star, p))

  for (s in 1:K_sources) {
    Delta_k_s <- Delta_k_list[[s]]
    T_k_indices <- order(abs(Delta_k_s), decreasing = TRUE)[1:t_star]
    R_k[s] <- sum((Delta_k_s[T_k_indices])^2)
  }

  source_order <- order(R_k)
  
  candidate_sets <- list()
  candidate_sets[[1]] <- integer(0) 
  
  for (l in 1:K_sources) {
    candidate_sets[[l + 1]] <- source_order[1:l]
  }
  L_total <- length(candidate_sets)
  
  validation_errors <- numeric(L_total)
  
  model_base <- cv.glmnet(X_target_tr, Y_target_tr, alpha = 1, family = "gaussian")
  
  for (l in 1:L_total) {
    current_set_indices <- candidate_sets[[l]]
    
    if (l == 1) {
      predictions_l <- predict(model_base, newx = X_target_va, s = "lambda.1se")
      validation_errors[l] <- mean((predictions_l - Y_target_va)^2)
      
    } else {

      beta_tl_vec <- tryCatch({
        datas_source_l <- datas_source[current_set_indices]

        tl_results <- PNLR_TL(X_target = X_target_tr,
                              Y_target = Y_target_tr,
                              datas_source = datas_source_l
                              ,intercept = TRUE
        )
        
        tl_results$beta_TL 
        
      }, error = function(e) {
        warning(sprintf("PNLR_TL training failed for candidate set %d: %s. Setting error to infinity.", l, e$message))
        return(NULL) # Returning NULL indicates failure.
      })
      
      if (is.null(beta_tl_vec) || length(beta_tl_vec) != (p + 1)) {
        validation_errors[l] <- Inf
        if (!is.null(beta_tl_vec)) {
          warning(sprintf("The coefficient vector returned by PNLR_TL for candidate set %d has incorrect dimension (%d); expected p+1 (%d).", l, length(beta_tl_vec), p+1))
        }
      } else {
        beta_final <- beta_tl_vec[-1]
        intercept_final <- beta_tl_vec[1]
        
        predictions_l <- (X_target_va %*% beta_final) + intercept_final
        validation_errors[l] <- mean((predictions_l - Y_target_va)^2)
      }
    }
    cat(sprintf("> MSE for candidate set %d: %.6f", l, validation_errors[l]))
  }
  
  best_l_index <- which.min(validation_errors)
  selected_indices <- candidate_sets[[best_l_index]]
  
  return(selected_indices)
}
