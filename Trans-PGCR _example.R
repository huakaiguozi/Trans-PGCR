# The flag `Same_marginal_transformation` controls the data-generating scenario:
# - If TRUE, all datasets share the same marginal transformation function.
# - If FALSE, each dataset uses a distinct marginal transformation function.

Same_marginal_transfomation <- TRUE  # FALSE
#===============================================================================Required R packages
library(data.table)
library(glmnet)
library(MASS)
library(ggplot2)
library(reshape2)
library(tidyverse)
library(stringr)
library(Matrix)
library(copula)
library(hqreg)
library(lbfgs)
library(pcaPP)
library(matrixStats)
library(parallel)
#===============================================================================Load Scripts
source('src/Functions.R')                     # Required R function scripts
Rcpp::sourceCpp('src/cd_copula_engine.cpp')   # C++ code script for the cross-validation procedure
#===============================================================================Data generation
n_target_train <- 100      # Target sample size
n_source_samples <- 120    # Source sample size

p_X <- 300      # Dimension of X
p_Y <- 1        # Dimension of Y
n_effective <- 12     # Dimension of main effects / non-zero effects

n_effective_non_info <- 50     # Dimension of non-zero effects in non-informative auxiliary datasets

K_sources <- 12     # Number of source datasets
K_sources_transferable <- 6     # Number of informative auxiliary datasets
K_sources_not_transferable <- K_sources - K_sources_transferable     # Number of non-informative auxiliary datasets


# Supported transformations include:
#   'linear'   : identity (no transformation)
#   'exp'      : exponential: exp(x)
#   'cube'     : cubic: x^3
#   'five'     : polynomial: 2*x^5 + 1
#   'Phi_five' : (pnorm(x))^5, where pnorm is the standard normal CDF
#   'tanh'     : hyperbolic tangent
#   'sigmoid'  : logistic function: 1 / (1 + exp(-x))
#   'softplus' : log(1 + exp(x)) (computed stably via log1p)
#   '-exp'     : negative exponential: -exp(x)
#   'Phi'      : standardized normal CDF: scale(pnorm(x)), retaining matrix structure
transform_types_X <- list(c( 'exp', 'Phi','tanh', 'linear'))

# Specifies sub-block sizes: 
#   - first 10 variables → 'exp'
#   - next 20 variables  → 'Phi'
#   - next 30 variables  → 'tanh'
#   - last 240 variables → 'linear'
group_sizes_setting <- list(c(10,20,30,240))

transform_types_Y <- list('exp')

beta_magnitude <- 0.28     # Magnitude of main effects
diff_magnitude <- 0.14     # Magnitude of differences in dimensions where informative auxiliary datasets differ


# Optional: whether to scale the effect magnitudes to meet the SNR requirement; 
# defaults to FALSE. (If the specified effect magnitudes are too large to generate 
# valid data, set this to TRUE to automatically rescale the effects under the SNR constraint.)
beta_scale <- FALSE     

# True effect beta in the target dataset
beta_fix <- c(rep(beta_magnitude, ceiling(n_effective/2)),
              rep(-beta_magnitude, (n_effective -ceiling(n_effective/2))),
              rep(0, p_X - n_effective))

# Heterogeneity magnitude h between the target dataset and informative auxiliary datasets
diff_nums <- 2

# Generate informative auxiliary datasets
if(Same_marginal_transfomation){
  # Generate the sources data using the same f.
  datas_source1 <- generate_source_datas(n_samples = n_source_samples, p_X
                                         , n_effective, beta_magnitude
                                         , diff_nums , diff_magnitude
                                         , K_datasets = K_sources_transferable
                                         , beta_scale = beta_scale
                                         , link_func_Y = transform_types_Y[[1]]
                                         , link_func_X = transform_types_X[[1]]
                                         , group_sizes = group_sizes_setting[[1]]
  )
}else{
  # Generate the sources data using different values of f.
  datas_source1 <- generate_source_datas_diff(n_samples = n_source_samples, p_X
                                              , n_effective, beta_magnitude
                                              , diff_nums , diff_magnitude
                                              , K_datasets = K_sources_transferable
                                              , beta_scale = beta_scale
                                              , link_func_Y = transform_types_Y[[1]]
                                              , link_func_X = transform_types_X[[1]]
                                              , group_sizes = group_sizes_setting[[1]]
  ) 
}

# Generate non-informative auxiliary datasets
datas_source2 <- generate_source_datas_weak(n_samples = n_source_samples, p_X
                                            , n_effective = 50
                                            , beta_magnitude = 0.01
                                            , K_datasets = K_sources_not_transferable
                                            , link_func_Y = transform_types_Y[[1]]
                                            , link_func_X = transform_types_X[[1]]
                                            , group_sizes = NULL
)

datas_source <- c(datas_source1,datas_source2)

if(beta_scale & (K_sources_transferable > 0)){  
  beta_magnitude_scaled <- as.numeric(names(which.max(table(abs(datas_source[[1]]$beta_true[1:n_effective]))))) 
  beta_fix <- c(rep(beta_magnitude_scaled, ceiling(n_effective/2)),
                rep(-beta_magnitude_scaled, (n_effective -ceiling(n_effective/2))),
                rep(0, p_X - n_effective))
}


# Generate target dataset
data_target <- generate_target_data_3(n_samples = n_target_train, p_X,
                                      n_effective,
                                      beta_fix=beta_fix
                                      , link_func_Y = transform_types_Y[[1]]
                                      , link_func_X = transform_types_X[[1]]
                                      , group_sizes = group_sizes_setting[[1]]
)
#------------------------- Target data
X_target <- data_target$X
Y_target <- data_target$Y

beta_true <- data_target$beta_true   # True beta
# ==============================================================Method/Model 3: PGCR, naive Trans-PGCR and Trans-PGCR

# Cross-validation parameter setting
CV_parameters <- list(
  K_folds = 5,     # Number of cross-validation folds
  lambda_grid = NULL,     # Lambda grid; defaults to 100 automatically generated points.
  n_lambda = NULL,    # Number of automatically generated lambda grid points; defaults to 100.
  se_factor = 1.0,     # Optimal lambda selection; defaults to the lambda with the smallest cross-validation error within 1 standard error of the minimum.
  lambda_min_ratio = NULL,    # The smallest lambda in the grid is set as a fraction of the largest lambda; defaults to 0.01 when n < p, and 0.0001 when n >= p.
  max_iter_inner = NULL,     # Maximum number of iterations; defaults to 1000.
  tol_inner = NULL     # Convergence tolerance; defaults to 1e-6.
)

#-------------------------------------------------------------------- PGCR
# Select lambda via cross-validation
results_cv <- twostep_cv_cd_rcpp(X_target,Y_target,
                                 CV_parameters = CV_parameters)
best_lambda <- results_cv$best_lambda

# Compute
model3 <- model_copula_final_cd(X_target, Y_target, lambda = best_lambda)
beta_3 <- model3$beta
#-------------------------------------------------------------------- naive Trans-PGCR
# Compute (cross-validation procedure integrated within the function)
model3_TL <- run_algorithm1_copula_tl(X_target, Y_target, 
                                      datas_source = datas_source, 
                                      CV_parameters = CV_parameters)
beta_3_TL <- model3_TL$beta
#-------------------------------------------------------------------- Trans-PGCR
# To accelerate computation, perform precomputation on all auxiliary datasets to reduce redundant calculations.
prepared_data_global <- prepare_source_stats(datas_source, CV_parameters) # Preprocess the input source data.

# Screen informative auxiliary datasets
# Optional: non-cross-validation version code
sel_idx <- select_sources_copula_tl(X_target, Y_target, # Input target data
                                    prepared_sources = prepared_data_global, # Input processed source data
                                    CV_parameters = CV_parameters, # Parameters used in the cross-validation process
                                    train_ratio = 2/3, # Training set ratio
                                    alpha_t_star = 0.5) # Hyperparameter selection: valid range is [0, 1].

# # Optional: cross-validation version code
# sel_idx <- select_sources_copula_tl_cv(X_target, Y_target, # Input target data
#                                        prepared_sources = prepared_data_global, # Input processed source data
#                                        CV_parameters = CV_parameters, # Parameters used in the cross-validation process
#                                        n_folds = 3, # Number of folds in cross-validation
#                                        alpha_t_star = 0.5) # Hyperparameter selection: valid range is [0, 1].

data_sel <- if(length(sel_idx)>0) datas_source[sel_idx] else list()

# Compute
model3_STL <- run_algorithm1_copula_tl(X_target, Y_target, data_sel, CV_parameters)
beta_3_STL <- model3_STL$beta

K_transferable <- length(sel_idx) #

# # ==============================================================================Evaluate
# betas_hat <- list(beta_3,beta_3_TL,beta_3_STL)
# 
# # MSE of beta
# beta_mse <- c()
# for(a_1 in 1:length(betas_hat)){
#   beta_a1 <- betas_hat[[a_1]]
#   mse_a1 <- sum((beta_true - beta_a1)^2)
#   beta_mse <- c(beta_mse,mse_a1)
#   print(mse_a1)
# }
# 
# # Prediction
# pred_result3 <- predict_copula_lasso_revised(model = model3, X_new=X_target)
# pred_3 <- pred_result3$y_pred
# 
# pred_result3_TL <- predict_copula_lasso_revised(model = model3_TL, X_new=X_target)
# pred_3_TL <- pred_result3_TL$y_pred
# 
# # Optional: original prediction code consistent with the paper
# pred_result3_STL <- predict_copula_lasso_revised(model = model3_STL, X_new=X_target)
# pred_3_STL <- pred_result3_STL$y_pred
# 
# # Optional: prediction code incorporating kernel density approximation during inference, which can slightly improve predictive performance.
# # pred_result3_STL <- predict_copula_lasso_kde(model = model3_STL, X_new=X_target_val)
# 
# # Evaluate variable selection performance
# selection_3 <- evaluate_selection(beta_3, beta_true)
# selection_3_TL <- evaluate_selection(beta_3_TL, beta_true)
# selection_3_STL <- evaluate_selection(beta_3_STL, beta_true)