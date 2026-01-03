// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

// 软阈值函数
inline double soft_threshold(double z, double lambda) {
    if (z > lambda) return z - lambda;
    if (z < -lambda) return z + lambda;
    return 0.0;
}

// [[Rcpp::export]]
Rcpp::List fit_lasso_cd_rcpp(const arma::mat& Sigma_XX, 
                             const arma::vec& Sigma_XY,
                             const arma::vec& lambda_grid,
                             arma::vec beta_start_warm, 
                             const int max_iter_inner,
                             const double tol_inner) {
    
    int p = Sigma_XX.n_cols;
    int n_lambda = lambda_grid.n_elem;
    arma::mat beta_path_matrix(p, n_lambda);
    arma::vec beta = beta_start_warm;
    arma::vec fit = Sigma_XX * beta;
    
    // --- 新增：预先提取对角线元素 ---
    arma::vec diag_XX = Sigma_XX.diag(); 
    
    for (int l = 0; l < n_lambda; ++l) {
        double lambda = lambda_grid(l);
        
        for (int iter = 0; iter < max_iter_inner; ++iter) {
            double max_beta_change = 0.0;
            
            for (int j = 0; j < p; ++j) {
                double beta_old = beta(j);
                double XX_jj = diag_XX(j); // 获取实际的对角线值 (TL步骤中 > 1)
                
                // 1. 正确计算残差：从 fit[j] 中减去 (XX_jj * beta_old)
                // r_j = Sigma_XY[j] - ( (Sigma_XX * beta)[j] - Sigma_XX[j,j] * beta[j] )
                double r_j = Sigma_XY(j) - (fit(j) - XX_jj * beta_old);
                
                // 2. 正确更新：结果除以 XX_jj
                double beta_new = soft_threshold(r_j, lambda) / XX_jj;
                
                if (beta_new != beta_old) {
                    double delta = beta_new - beta_old;
                    beta(j) = beta_new;
                    
                    // 更新 fit
                    fit += delta * Sigma_XX.col(j); 
                    
                    double change = std::abs(delta);
                    if (change > max_beta_change) max_beta_change = change;
                }
            }
            if (max_beta_change < tol_inner) break;
        }
        beta_path_matrix.col(l) = beta;
    }
    
    return Rcpp::List::create(
        Rcpp::Named("beta_path_matrix") = beta_path_matrix,
        Rcpp::Named("lambda_path_used") = lambda_grid
    );
}