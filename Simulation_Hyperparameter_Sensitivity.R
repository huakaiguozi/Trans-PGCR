
# The flag `Same_marginal_transformation` controls the data-generating scenario:
# - If TRUE, all datasets share the same marginal transformation function.
# - If FALSE, each dataset uses a distinct marginal transformation function.

Same_marginal_transfomation <- TRUE  # FALSE

################################################################################
time_start <- Sys.time()
ite_times <- 200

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
source('src/Functions.R')
source('src/Transfer learning.R')
Rcpp::sourceCpp('src/updatebeta.cpp') 
Rcpp::sourceCpp('src/cd_copula_engine.cpp')
#===============================================================================


# Configure Parallel Computing
n_cores <- detectCores() - 12
cl <- makeCluster(n_cores)

clusterEvalQ(cl, {
  library(matrixStats)
  library(glmnet)
  library(copula)
  library(hqreg)
  library(lbfgs)
  library(pcaPP)
  library(MASS)
  library(Matrix) 
  
  source('src/Functions.R')
  source('src/Transfer learning.R')
  Rcpp::sourceCpp('src/updatebeta.cpp')
  Rcpp::sourceCpp('src/cd_copula_engine.cpp')
})

# ==============================================================================
transform_types_X <- list(
  c('exp')
  , c('Phi')
  , c( 'exp', 'Phi','tanh', 'linear')
  , c('linear')
)

group_sizes_setting <- list(
  NULL
  , NULL
  , c(10,20,30,240)
  , NULL
)

transform_types_Y <- list(
  'exp'
  , 'Phi'
  , 'exp'
  , 'linear'
)

list_names <- c('exp', 'Phi','mixed','linear') 

diff_nums_list <- c(0.2,0.5,0.8) # In this simulation file, this is the list of values to iterate over for hyperparameter α 

clusterExport(cl, c("transform_types_X", "transform_types_Y", "group_sizes_setting","diff_nums_list","list_names"))

all_results_list <- list()


for(i_dif in 1:length(diff_nums_list)){
  
  dif_name <- paste0("diff_", diff_nums_list[i_dif])
  
  all_results_list[[dif_name]] <- list()
  
  for (i_tf in 1:length(transform_types_X)) {
    
    # Print status message
    cat(paste("\n--- Running with difference level: ", diff_nums_list[i_dif], 
              ", transform type: ", 
              paste(transform_types_X[[i_tf]], collapse = ", "),  
              "---\n"))
    
    clusterExport(cl, c('i_dif','i_tf'))
    temp_results <- parLapply(cl, 1:ite_times, function(seed) {
      
      tryCatch({
        
        set.seed(seed*188)
        
        K_sources_transferable_list <- c(0,3,6,9,12)
        results_K_sources <- list()
        for(n_K in 1:length(K_sources_transferable_list)){
          
          K_folds <- 5
          n_points <- 20
          
          CV_parameters <- list(
            K_folds = K_folds,
            n_points = n_points,
            lambda_grid = NULL,
            n_lambda = NULL,
            se_factor = 1.0,
            lambda_min_ratio = NULL,
            max_iter_inner = NULL,
            tol_inner = NULL
          )
          
          n_target_samples <- 300 
          n_target_train <- 100
          n_target_val <- n_target_samples-n_target_train
          
          p_X <- 300  
          p_Y <- 1  
          n_effective <- 12 
          
          n_effective_non_info <- 50
          
          n_source_samples <- 120
          K_sources <- 12
          K_sources_transferable <- K_sources_transferable_list[n_K]
          K_sources_not_transferable <- K_sources - K_sources_transferable
          
          beta_magnitude <- 0.28
          diff_magnitude <- 0.14 
          
          beta_scale <- FALSE 
          
          beta_fix <- c(rep(beta_magnitude, ceiling(n_effective/2)),
                        rep(-beta_magnitude, (n_effective -ceiling(n_effective/2))),
                        rep(0, p_X - n_effective))
          
          # The heterogeneity parameter h is fixed at 2.
          diff_nums <- 2
          alpha_t_star  <- diff_nums_list[i_dif]
          
          if(Same_marginal_transfomation){
            # Generate the sources data using the same f.
            datas_source1 <- generate_source_datas(n_samples = n_source_samples, p_X
                                                   , n_effective, beta_magnitude
                                                   , diff_nums , diff_magnitude
                                                   , K_datasets = K_sources_transferable
                                                   , beta_scale = beta_scale
                                                   , link_func_Y = transform_types_Y[[i_tf]]
                                                   , link_func_X = transform_types_X[[i_tf]]
                                                   , group_sizes = group_sizes_setting[[i_tf]]
            )
          }else{
            # Generate the sources data using different values of f.
            datas_source1 <- generate_source_datas_diff(n_samples = n_source_samples, p_X
                                                        , n_effective, beta_magnitude
                                                        , diff_nums , diff_magnitude
                                                        , K_datasets = K_sources_transferable
                                                        , beta_scale = beta_scale
                                                        , link_func_Y = transform_types_Y[[i_tf]]
                                                        , link_func_X = transform_types_X[[i_tf]]
                                                        , group_sizes = group_sizes_setting[[i_tf]]
            ) 
          }
          
          datas_source2 <- generate_source_datas_weak(n_samples = n_source_samples, p_X
                                                      , n_effective = 50
                                                      , beta_magnitude = 0.01
                                                      , K_datasets = K_sources_not_transferable
                                                      , link_func_Y = transform_types_Y[[i_tf]]
                                                      , link_func_X = transform_types_X[[i_tf]]
                                                      , group_sizes = NULL
          )
          
          datas_source <- c(datas_source1,datas_source2)
          
          if(beta_scale & (K_sources_transferable > 0)){  
            beta_magnitude_scaled <- as.numeric(names(which.max(table(abs(datas_source[[1]]$beta_true[1:n_effective]))))) 
            beta_fix <- c(rep(beta_magnitude_scaled, ceiling(n_effective/2)),
                          rep(-beta_magnitude_scaled, (n_effective -ceiling(n_effective/2))),
                          rep(0, p_X - n_effective))
          }
          
          data_target <- generate_target_data_3(n_samples = n_target_samples, p_X,
                                                n_effective,
                                                beta_fix=beta_fix
                                                , link_func_Y = transform_types_Y[[i_tf]]
                                                , link_func_X = transform_types_X[[i_tf]]
                                                , group_sizes = group_sizes_setting[[i_tf]]
          )
          #-------------------------------------------------
          
          X_target_all <- data_target$X
          Y_target_all <- data_target$Y
          
          X_target <- X_target_all[1:n_target_train,]
          Y_target <- Y_target_all[1:n_target_train,]
          
          X_target_val <- X_target_all[(n_target_train+1):n_target_samples,]
          Y_target_val <- Y_target_all[(n_target_train+1):n_target_samples,]
          
          beta_true <- data_target$beta_true
          
          # ============================================================== Method/Model 1: Lasso, naive Trans-Lasso and Trans-Lasso
          # Lasso
          model1 <- cv.glmnet(X_target, Y_target, alpha = 1)
          beta_1 <- as.vector(coef(model1, s = "lambda.1se"))[-1]
          
          if(K_sources == 0){
            beta_1_TL <- beta_1
            beta_1_STL <- beta_1
            model1_TL <- model1
            model1_STL <- model1
          }else{
            # naive Trans-Lasso
            results_Lasso_TL <- Lasso_TL(X_target,Y_target,datas_source = datas_source)
            beta_1_TL <- results_Lasso_TL$beta_TL
            model1_TL <-results_Lasso_TL$model_TL
            
            # Trans-Lasso
            transferable_indices <- select_sources_Lasso_hybrid(
              X_target = X_target,
              Y_target = Y_target,
              datas_source = datas_source
            )
            if (length(transferable_indices) > 0) {
              datas_source_transferable <- datas_source[transferable_indices]
              results_Lasso_STL <- Lasso_TL(X_target,Y_target,datas_source = datas_source_transferable)
            } else {
              datas_source_transferable <- list()
              results_Lasso_STL <- list(
                beta_TL = beta_1,
                model_TL = model1
              )
            }
            
            beta_1_STL <- results_Lasso_STL$beta_TL
            model1_STL <- results_Lasso_STL$model_TL
          }
          # ==============================================================Method/Model 2: PtLR, naive Trans-PtLR and Trans-PtLR
          # PtLR
          model2 <- PLR_CV(n = n_target_train, x = X_target, y = Y_target, method = 't', lambda.interval = 10^seq(-2, 1, length.out = 20))
          
          beta_2 <- model2$beta
          
          if(K_sources == 0){
            beta_2_TL <- beta_2
            beta_2_STL <- beta_2
            model2_TL <- model2
            model2_STL <- model2
          }else{
            # naive Trans-PtLR
            targetdata <- list(
              n = n_target_train,
              x = X_target,
              y = as.vector(Y_target), 
              p = ncol(X_target)
            )
            
            sourcedatas <- lapply(datas_source, function(source) {
              list(
                n = nrow(source$X),
                x = source$X,
                y = as.vector(source$Y),
                p = ncol(source$X),
                beta = source$beta_true
              )
            })
            
            if(list_names[i_tf] == 'mixed'){
              lambda.interval <- seq(0.1, 0.5, 0.05)
            }else{
              lambda.interval <- seq(0.01, 0.5, 0.05)
            }
            t.threshold <- 0.1 
            method <- 't'
            
            # naive Trans-PtLR
            model2_TL <- TL(
              targetdata = targetdata,
              sourcedatas = sourcedatas, 
              method = method,
              model.tar = model2,
              lambda.interval = lambda.interval
            )
            beta_2_TL <- model2_TL$beta
            
            # Trans-PtLR
            detection_PtLR <- source_detection(targetdata = targetdata,
                                               sourcedatas = sourcedatas,
                                               method = method,
                                               detection_kfold=2,
                                               t.threshold=t.threshold,
                                               lambda.interval=lambda.interval)
            A_PtLR <-detection_PtLR$A
            model2_STL <- TL(
              targetdata = targetdata,
              A_PtLR,
              method = method,
              model.tar = model2,
              lambda.interval = lambda.interval
            )
            beta_2_STL <- model2_STL$beta
          }
          # ==============================================================Method/Model 3: PGCR, naive Trans-PGCR and Trans-PGCR
          # PGCR
          results_cv <- twostep_cv_cd_rcpp(X_target,Y_target,
                                           CV_parameters = CV_parameters)
          
          best_lambda <- results_cv$best_lambda
          model3 <- model_copula_final_cd(X_target, Y_target, lambda = best_lambda)
          beta_3 <- model3$beta
          
          # naive Trans-PGCR
          model3_TL <- run_algorithm1_copula_tl(X_target, Y_target, 
                                                datas_source = datas_source, 
                                                CV_parameters = CV_parameters)
          beta_3_TL <- model3_TL$beta
          
          # Trans-PGCR
          prepared_data_global <- prepare_source_stats(datas_source, CV_parameters) # Preprocess the input source data.
          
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
          
          model3_STL <- run_algorithm1_copula_tl(X_target, Y_target, data_sel, CV_parameters)
          beta_3_STL <- model3_STL$beta
          
          K_transferable <- length(sel_idx)
          
          # ############################
          betas_hat <- list(beta_1,beta_1_TL,beta_1_STL
                            ,beta_2,beta_2_TL,beta_2_STL
                            ,beta_3,beta_3_TL,beta_3_STL
          )
          beta_mse <- c()
          for(a_1 in 1:length(betas_hat)){
            beta_a1 <- betas_hat[[a_1]]
            mse_a1 <- sum((beta_true - beta_a1)^2)
            beta_mse <- c(beta_mse,mse_a1)
            print(mse_a1)
          }
          
          pred_1 <- predict(model1, newx = X_target_val, s = "lambda.1se")
          pred_1_TL <- predict(model1_TL, newx = X_target_val, s='lambda.1se')
          pred_1_STL <- predict(model1_STL, newx = X_target_val, s='lambda.1se')
          
          
          pred_2 <- X_target_val %*% beta_2
          pred_2_TL <- X_target_val %*% beta_2_TL
          pred_2_STL <- X_target_val %*% beta_2_STL
          
          
          pred_result3 <- predict_copula_lasso_revised(model = model3, X_new=X_target_val)
          pred_3 <- pred_result3$y_pred
          
          pred_result3_TL <- predict_copula_lasso_revised(model = model3_TL, X_new=X_target_val)
          pred_3_TL <- pred_result3_TL$y_pred
          
          # Optional: original prediction code consistent with the paper
          pred_result3_STL <- predict_copula_lasso_revised(model = model3_STL, X_new=X_target_val)
          pred_3_STL <- pred_result3_STL$y_pred
          
          # Optional: prediction code incorporating kernel density approximation during inference, which can slightly improve predictive performance.
          # pred_result3_STL <- predict_copula_lasso_kde(model = model3_STL, X_new=X_target_val)
          
          mse_1 <- mean((pred_1 - Y_target_val)^2)
          mse_1_TL <- mean((pred_1_TL - Y_target_val)^2)
          mse_1_STL <- mean((pred_1_STL - Y_target_val)^2)
          
          mse_2 <- mean((pred_2 - Y_target_val)^2)
          mse_2_TL <- mean((pred_2_TL - Y_target_val)^2)
          mse_2_STL <- mean((pred_2_STL - Y_target_val)^2)
          
          mse_3 <- mean((pred_3 - Y_target_val)^2)
          mse_3_TL <- mean((pred_3_TL - Y_target_val)^2)
          mse_3_STL <- mean((pred_3_STL - Y_target_val)^2)
          
          beta_true <- data_target$beta_true
          
          selection_1 <- evaluate_selection(beta_1, beta_true)
          selection_1_TL <- evaluate_selection(beta_1_TL, beta_true)
          selection_1_STL <- evaluate_selection(beta_1_STL, beta_true)
          
          selection_2 <- evaluate_selection(beta_2, beta_true)
          selection_2_TL <- evaluate_selection(beta_2_TL, beta_true)
          selection_2_STL <- evaluate_selection(beta_2_STL, beta_true)
          
          selection_3 <- evaluate_selection(beta_3, beta_true)
          selection_3_TL <- evaluate_selection(beta_3_TL, beta_true)
          selection_3_STL <- evaluate_selection(beta_3_STL, beta_true)
          
          Method_names <- c("Lasso","naive Trans-Lasso", "Trans-Lasso"
                            , "PtLR","naive Trans-PtLR", "Trans-PtLR" 
                            , "PGCR" ,"naive Trans-PGCR", "Trans-PGCR"
          )
          Method_names_ordered <- factor(Method_names, levels = Method_names)
          
          return_list <- list(
            metrics = data.frame(
              Method = Method_names_ordered,
              MSE = c(mse_1,mse_1_TL,mse_1_STL
                      , mse_2, mse_2_TL,mse_2_STL
                      , mse_3,mse_3_TL,mse_3_STL
              ),
              beta_MSE = beta_mse,
              True_Positives = c(  selection_1$TP, selection_1_TL$TP, selection_1_STL$TP
                                   , selection_2$TP, selection_2_TL$TP, selection_2_STL$TP
                                   , selection_3$TP, selection_3_TL$TP, selection_3_STL$TP
              ),
              False_Positives = c(  selection_1$FP, selection_1_TL$FP, selection_1_STL$FP
                                    , selection_2$FP, selection_2_TL$FP, selection_2_STL$FP
                                    , selection_3$FP, selection_3_TL$FP, selection_3_STL$FP
              ),
              False_Negatives = c(
                selection_1$FN, selection_1_TL$FN, selection_1_STL$FN
                , selection_2$FN, selection_2_TL$FN, selection_2_STL$FN
                , selection_3$FN, selection_3_TL$FN, selection_3_STL$FN
              ),
              True_Negatives = c(
                selection_1$TN, selection_1_TL$TN, selection_1_STL$TN
                , selection_2$TN, selection_2_TL$TN, selection_2_STL$TN
                , selection_3$TN, selection_3_TL$TN, selection_3_STL$TN
              ),
              Precision = c(
                selection_1$Precision, selection_1_TL$Precision, selection_1_STL$Precision
                , selection_2$Precision, selection_2_TL$Precision, selection_2_STL$Precision
                , selection_3$Precision, selection_3_TL$Precision, selection_3_STL$Precision
              ),
              Recall = c(
                selection_1$Recall, selection_1_TL$Recall, selection_1_STL$Recall
                , selection_2$Recall, selection_2_TL$Recall, selection_2_STL$Recall
                , selection_3$Recall, selection_3_TL$Recall, selection_3_STL$Recall
              ),
              TPR = c(
                selection_1$TPR, selection_1_TL$TPR, selection_1_STL$TPR
                , selection_2$TPR, selection_2_TL$TPR, selection_2_STL$TPR
                , selection_3$TPR, selection_3_TL$TPR, selection_3_STL$TPR
              ),
              FPR = c(
                selection_1$FPR, selection_1_TL$FPR, selection_1_STL$FPR
                , selection_2$FPR, selection_2_TL$FPR, selection_2_STL$FPR
                , selection_3$FPR, selection_3_TL$FPR, selection_3_STL$FPR
              )
              
            ),
            betas = list(
              Lasso = beta_1
              ,naive_Lasso_TL = beta_1_TL
              ,Lasso_TL = beta_1_STL
              ,PtLR = beta_2
              ,naive_PtLR_TL = beta_2_TL
              ,PtLR_TL = beta_2_STL
              ,PGCR = beta_3
              ,naive_PGCR_TL = beta_3_TL
              ,PGCR_TL = beta_3_STL
            )
            , K_sources = K_transferable
          )
          
          results_K_sources[[n_K]] <- return_list
          
        }
        
        return(list(
          status = "Success",
          seed = seed,
          result = results_K_sources 
        ))
        
      }, error = function(e) {
        
        return(list(
          status = "Failed",
          seed = seed,
          error_message = e$message,
          error_call = e$call
        ))
      })
    })
    
    
    list_name <- list_names[i_tf] 
    
    all_results_list[[dif_name]][[list_name]] <- temp_results
  } 
} 

stopCluster(cl)
# ==============================================================================

time_end <- Sys.time()
time_consume <- difftime(time_end,time_start)
time_consume 
