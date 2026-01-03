library('ggpubr')
library(ggh4x)

x_label_set <-  "Number of informative auxiliary datasets"

K_sources_list <- c(0,3,6,9,12)
n_effective <- 12
p_X <- 300

titles_vec_y <- c(
  'Exponential transformation function'
  , 'Gaussian CDF transformation function'
  , 'Mixed transformation function'
  , 'Linear transformation function'
)

titles_vec_y_ordered <- factor(titles_vec_y, levels = titles_vec_y)


titles_vec_x <- c(
  'Heterogeneity level h=2'
  , 'Heterogeneity level h=6'
  , 'Heterogeneity level h=12'
)

titles_vec_x_ordered <- factor(titles_vec_x, levels = titles_vec_x)


all_summary_list <- list()
for (u in 1:length(all_results_list)) {  
  sub_results_list <- all_results_list[[u]]
  
  names_vec1 <- names(all_results_list)
  clean_names1 <- as.numeric(gsub("diff_", "", names_vec1))
  
  diff_level <- clean_names1[u]
  
  for(v in 1:length(sub_results_list)){
    
    sub_sub_results_list <- sub_results_list[[v]]
    
    names_vec2 <- names(sub_results_list)
    names_vec2_ordered <- factor(names_vec2, levels = names_vec2)
    # clean_names2 <- 
    link_func <- names_vec2_ordered[v]
    
    all_sim_data <- map_dfr(
      seq_along(sub_sub_results_list), 
      function(sim_index) {

        one_run_data <- imap_dfr(
          sub_sub_results_list[[sim_index]]$result,
          ~ .x$metrics %>% mutate(K = K_sources_list[.y])
        )
        
        one_run_data %>% mutate(Simulation_Run = sim_index)
      }
    )
    
    vec_mid <- all_sim_data$Precision
    vec_mid[is.na(vec_mid)] <- 0
    all_sim_data$Precision <- vec_mid
    
    summary_data <- all_sim_data %>%
      mutate(across(c(MSE, beta_MSE, True_Positives, False_Positives, 
                      Precision, Recall, TPR, FPR), 
                    ~replace_na(., 0))) %>%
      group_by(Method, K) %>%
      summarise(
        Mean_MSE = mean(MSE, na.rm = TRUE),
        SD_MSE = sd(MSE, na.rm = TRUE),
        Mean_beta_MSE = mean(beta_MSE, na.rm = TRUE),
        SD_beta_MSE = sd(beta_MSE, na.rm = TRUE),
        mean_TP = mean(True_Positives, na.rm = TRUE),
        SD_TP = sd(True_Positives, na.rm = TRUE),
        mean_FP = mean(False_Positives, na.rm = TRUE),
        sd_FP = sd(False_Positives, na.rm = TRUE),
        
        mean_Precision = mean(Precision, na.rm = TRUE),
        sd_Precision = sd(Precision, na.rm = TRUE),
        
        mean_Recall = mean(Recall, na.rm = TRUE),
        sd_Recall = sd(Recall, na.rm = TRUE),
        
        mean_TPR = mean(TPR, na.rm = TRUE),
        sd_TPR = sd(TPR, na.rm = TRUE),
        
        mean_FPR = mean(FPR, na.rm = TRUE),
        sd_FPR = sd(FPR, na.rm = TRUE),

        .groups = 'drop' 
      )
    
    summary_data$diff <- diff_level
    summary_data$func <- link_func
    
    all_summary_list[[(u-1)*length(sub_results_list) + v]] <- summary_data
  }
}

all_summary_data <- bind_rows(all_summary_list)


method_colors <- c(
  "Lasso" = "#D3D3D3", "naive Trans-Lasso" = "#377EB8", "Trans-Lasso" = "#E41A1C"     
  ,"PtLR" = "#D3D3D3", "naive Trans-PtLR" = "#377EB8", "Trans-PtLR" = "#E41A1C"        
  ,"PGCR" = "#D3D3D3", "naive Trans-PGCR" = "#377EB8",  "Trans-PGCR" = "#E41A1C" 
)

method_shapes <- c(
  "Lasso" = 0, "naive Trans-Lasso" = 0, "Trans-Lasso" = 0,             
  "PtLR" = 2, "naive Trans-PtLR" = 2, "Trans-PtLR" = 2,  
  "PGCR" = 16,"naive Trans-PGCR" = 16,  "Trans-PGCR" = 16         
)


method_linetypes <- c(
  "Lasso" = 2, "naive Trans-Lasso" = 2, "Trans-Lasso" = 2,           
  "PtLR" = 6, "naive Trans-PtLR" = 6, "Trans-PtLR" = 6,       
  "PGCR" = 1, "naive Trans-PGCR" = 1  , "Trans-PGCR" = 1          
)

func_labels <- c(
  "exp" = "Exponential",
  "Phi" = "Gaussian CDF",
  "mixed" = "Mixed",
  "linear" = "Linear"
)


diff_labels2 <- c(
  "2" = "italic(h)==2",
  "5" = "italic(h)==5",
  "8" = "italic(h)==8"
)

plot_all_mse2 <- ggplot(
  all_summary_data,
  aes(x = K, y = Mean_MSE, color = Method, shape = Method, linetype = Method, group = Method)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3.5) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) +
  scale_y_continuous(labels = function(x) sprintf("%.2f", x)) +
  
  scale_color_manual(values = method_colors, name = "Methods") +
  scale_shape_manual(values = method_shapes, name = "Methods") +
  scale_linetype_manual(values = method_linetypes, name = "Methods") +
  
  facet_grid2(
    diff ~ func,
    scales = "free_y", 
    independent = "y", 
    labeller = labeller(
      func = as_labeller(func_labels), 
      diff = as_labeller(diff_labels2, label_parsed)
    )
  ) +
  
  labs(
    x = x_label_set,
    y = "Mean prediction error"
  ) +
  theme_bw() +
  guides(
    color = guide_legend(title = "Methods", ncol = 4, override.aes = list(size = 2.5)),
    shape = guide_legend(title = "Methods", ncol = 4),
    linetype = guide_legend(title = "Methods", ncol = 4)
  ) +
  theme(
    strip.background = element_rect(fill = "grey90", color = "grey70"),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "bottom",
    legend.box = "horizontal",
    axis.title.y = element_text(size = 14, margin = margin(r = 10)) 
  )


plot_all_beta_mse2 <- ggplot(
  all_summary_data,
  aes(x = K, y = Mean_beta_MSE, color = Method, shape = Method, linetype = Method, group = Method)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3.5) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) +
  scale_y_continuous(labels = function(x) sprintf("%.2f", x)) +
  
  scale_color_manual(values = method_colors, name = "Methods") +
  scale_shape_manual(values = method_shapes, name = "Methods") +
  scale_linetype_manual(values = method_linetypes, name = "Methods") +

  facet_grid2(
    diff ~ func,
    scales = "free_y",
    space  = "fixed",
    independent = "y", 
    labeller = labeller(
      func = as_labeller(func_labels),
      diff = as_labeller(diff_labels2, label_parsed)
    )
  ) +
  
  labs(
    x = x_label_set,
    y = "Estimation error"
  ) +
  theme_bw() +
  guides(
    color = guide_legend(title = "Methods", ncol = 4, override.aes = list(size = 2.5)),
    shape = guide_legend(title = "Methods", ncol = 4),
    linetype = guide_legend(title = "Methods", ncol = 4)
  ) +
  theme(
    strip.background = element_rect(fill = "grey90", color = "grey70"),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "bottom",
    legend.box = "horizontal",
    axis.title.x = element_text(size = 14),

    axis.title.y = element_text(size = 14, margin = margin(r = 10)), 
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )

plot_all_mse2
plot_all_beta_mse2

ver <- '-v1'
suffix <- '-1' 
date_mark <- format(Sys.time(), "%Y-%m-%d")

path_output_plots <- paste0('output/simulation/plots','/',date_mark,'-',ver)
path_output_tables <- paste0('output/simulation/tables','/',date_mark,'-',ver)

dir.create(path_output_plots,recursive = TRUE)
dir.create(path_output_tables,recursive = TRUE)

ggsave(paste('MSE2_',date_mark,'_', suffix, ver,'.pdf',sep = ''),plot = plot_all_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
ggsave(paste('MSE2_',date_mark,'_', suffix,ver,'.png',sep = ''),plot = plot_all_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
ggsave(paste('MSE2_',date_mark,'_', suffix,ver,'.eps',sep = ''),plot = plot_all_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
ggsave(paste('MSE2_',date_mark,'_', suffix,ver,'.tiff',sep = ''),plot = plot_all_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)


ggsave(paste('beta_MSE2_',date_mark,'_', suffix,ver,'.pdf',sep = ''),plot = plot_all_beta_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
ggsave(paste('beta_MSE2_',date_mark,'_', suffix,ver,'.png',sep = ''),plot = plot_all_beta_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
ggsave(paste('beta_MSE2_',date_mark,'_', suffix,ver,'.eps',sep = ''),plot = plot_all_beta_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
ggsave(paste('beta_MSE2_',date_mark,'_', suffix,ver,'.tiff',sep = ''),plot = plot_all_beta_mse2, bg="white", path = path_output_plots, height = 9,width = 12,dpi = 600)
