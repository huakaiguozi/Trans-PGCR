# Trans-PGCR: Transfer Learning based Penalized Gaussian Copula Regression for High-Dimensional Data

This repository implements **Trans-PGCR** (Transfer Learning based Penalized Gaussian Copula Regression). This method addresses high-dimensional regression problems, particularly when the target dataset has a limited sample size but multiple, potentially heterogeneous auxiliary (source) datasets are available.

Trans-PGCR leverages the Gaussian Copula framework to handle non-Gaussian data and employs a novel transfer learning mechanism to identify and integrate useful information from auxiliary datasets, thereby improving prediction performance and variable selection accuracy on the target data.

## 📋 Table of Contents

- [Key Features](https://www.google.com/search?q=%23-key-features)
- [Prerequisites](https://www.google.com/search?q=%23-prerequisites)
- [Project Structure](https://www.google.com/search?q=%23-project-structure)
- [Installation & Compilation](https://www.google.com/search?q=%23-installation--compilation)
- [Usage](https://www.google.com/search?q=%23-usage)
  - [1. Quick Start](https://www.google.com/search?q=%231-quick-start)
  - [2. Example Script Details](https://www.google.com/search?q=%232-example-script-details)
- [License](https://www.google.com/search?q=%23-license)

## ✨ Key Features

- **Semiparametric Copula Modeling**: Supports various marginal transformations (e.g., `exp`, `log`, `tanh`, `sigmoid`, etc.), relaxing the assumption of normality for the data.
- **Transfer Learning & Source Selection**: Includes an automatic screening mechanism (`select_sources_copula_tl`) that identifies and filters out auxiliary datasets containing misleading information (Negative Transfer), retaining only the "transferable" sources.
- **High-Dimensional Sparsity**: Incorporates Lasso (`L1`) penalization to achieve effective variable selection in high-dimensional settings.
- **Efficient Computation**: The core algorithms are implemented in C++ using `Rcpp` and utilize Coordinate Descent for significant speed improvements.

## 🛠 Prerequisites

This project is primarily developed in **R** and depends on **C++** code. Please ensure the following R packages are installed:

```
install.packages(c(
  "data.table",
  "glmnet",
  "MASS",
  "ggplot2",
  "reshape2",
  "tidyverse",
  "stringr",
  "Matrix",
  "copula",
  "hqreg",
  "lbfgs",
  "pcaPP",
  "matrixStats",
  "parallel",
  "Rcpp"
))
```

**Note**: Windows users may need to install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) to compile the C++ source files.

## 📂 Project Structure

```
Trans-PGCR/
├── src/
│   ├── Functions.R              # R helper functions (data generation, preprocessing, etc.)
│   └── cd_copula_engine.cpp     # C++ core algorithm (coordinate descent, cross-validation engine)
│   └── Drawing-Simulation.R     # Plotting code for the results of Simulation_Marginal_Transformation.R
│   └── Drawing-Sensitivity.R    # Plotting code for the results of Simulation_Hyperparameter_Sensitivity.R 
│   └── Transfer learning.R      # R code for the PtLR method
│   └── updatebeta.cpp           # C++ script file required for the PtLR method computation
├── Trans-PGCR_example.R          # Complete example script (data generation, Implementation of PGCR, naive Trans-PGCR, and Trans-PGCR methods)
├── Simulation_Marginal_Transformation.R       # Complete simulation code (including parallelized repeated simulation experiments, method comparisons and so on)
├── Simulation_Hyperparameter_Sensitivity.R    # Simulation code for sensitivity analysis of the hyperparameter alpha
└── README.md                    # Project documentation
```

## 🚀 Installation & Compilation

Before using the method, you need to load the R functions and compile the C++ engine. Execute the following commands in your R script:

```
source('src/Functions.R')                     # Load R functions
Rcpp::sourceCpp('src/cd_copula_engine.cpp')   # Compile and load C++ functions
```

## 📖 Usage

We provide a complete example script, `Trans-PGCR_example.R`, which demonstrates the full usage of the method.

### 1. Quick Start

You can simply run the example script in the root directory to reproduce the entire workflow:

```
# Run the complete example
source('Trans-PGCR_example.R')
```

This script automatically performs the following steps:

1. **Data Generation**: Simulates high-dimensional Target data and multiple heterogeneous Source datasets.
   - Default settings: $n_{target}=100, p=300$.
   - Includes 6 Informative auxiliary datasets and 6 Non-informative auxiliary datasets.
2. **Model Training**: Trains three different models for comparison.
   - **PGCR**: Uses only Target data.
   - **Naive Trans-PGCR**: Forces transfer from all auxiliary datasets.
   - **Trans-PGCR (Proposed)**: Automatically selects auxiliary datasets before transfer.
3. **Evaluation**: Outputs regression coefficients and performance metrics for each model.

### 2. Example Script Details

The `Trans-PGCR_example.R` script illustrates how to use the core functions. The main workflow is as follows:

#### A. Core Parameter Configuration

Key parameters for data generation are defined in the script and can be modified as needed:

```
n_target_train <- 100      # Target sample size
n_source_samples <- 120    # Source sample size
p_X <- 300                 # Dimension
# ... see script for more parameters
```

#### B. Running Trans-PGCR

The script demonstrates how to utilize the selection mechanism:

```
# 1. Precompute auxiliary data statistics (Accelerates computation)
prepared_data_global <- prepare_source_stats(datas_source, CV_parameters)

# 2. Intelligent Source Selection (Core Step)
# Automatically identifies and filters negative transfer sources.
# alpha_t_star is a hyperparameter controlling the threshold.
sel_idx <- select_sources_copula_tl(X_target, Y_target, 
                                    prepared_sources = prepared_data_global, 
                                    CV_parameters = CV_parameters, 
                                    train_ratio = 2/3, 
                                    alpha_t_star = 0.5)

# 3. Train model on the selected set
data_sel <- if(length(sel_idx) > 0) datas_source[sel_idx] else list()
model_STL <- run_algorithm1_copula_tl(X_target, Y_target, data_sel, CV_parameters)
```

For more details (such as specific data generation calls and cross-validation settings), please refer directly to the code and comments in `Trans-PGCR_example.R`.


## ⚖️ License

This project is licensed under the MIT License – see the [LICENSE](LICENSE) file for details.

## 🙏 Acknowledgements

This repository includes code originally published as Supplementary Material (S1 Code) in the following paper:

> Pan L, Gao Q, Wei K, Yu Y, Qin G, Wang T (2025). A robust transfer learning approach for high-dimensional linear regression to support integration of multi-source gene expression data. *PLoS Computational Biology* 21(1): e1012739.  
> https://doi.org/10.1371/journal.pcbi.1012739

The files [`src/Transfer learning.R`](src/Transfer%20learning.R) and [`src/updatebeta.cpp`](src/updatebeta.cpp) are reused under the **Creative Commons Attribution 4.0 International License (CC BY 4.0)**.  
Original copyright holders: Pan et al. (2025).

We thank the authors for making their implementation publicly available.

If you have any questions or suggestions, please feel free to submit an Issue or contact the author.

