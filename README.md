# The super learner for time-to-event outcomes: A tutorial

Code accompanying the paper:

> Keogh RH, Diaz-Ordaz K, van Geloven N, Gran JM, Tanner KT. The super learner for time-to-event outcomes: A tutorial. arXiv:2509.03315, 2026. <https://arxiv.org/abs/2509.03315>

The vignettes apply the super learner (SL) methods described in the paper to the Rotterdam breast cancer data (from the `survival` package), and reproduce the results in Section 6 of the paper and the Supplementary Materials.

## Vignettes

| Vignette | Contents | View |
|---|---|---|
| `vignette_SL_packages.Rmd` | SLs implemented using the available R packages and code: discrete-time SL (`SuperLearner`), continuous-time ensemble SLs (`survSuperLearner`, `survivalSL`), joint survival SL (`jossl`), and the SL based on pseudo-observations | [HTML](https://ruthkeogh.github.io/superlearner_survival_tutorial/vignette_SL_packages.html) |
| `vignette_SL_byhand.Rmd` | 'By hand' implementations of the discrete-time SL (including the IPCW loss) and the joint survival SL, showing each step of the algorithms | [HTML](https://ruthkeogh.github.io/superlearner_survival_tutorial/vignette_SL_byhand.html) |

## Running the vignettes

1. Download or clone this repository and open the `.Rproj` file in RStudio, so that the working directory is the repository folder.
2. Install the required packages:
   ```r
   install.packages(c("tidyverse", "survival", "riskRegression", "glmnet",
                      "randomForestSRC", "ranger", "nnls", "gam", "pch", data.table",
                      "SuperLearner", "survivalSL", "timeROC", "xgboost", "arm",
                      "pseudo", "kernlab", "polspline", "rpart"))
   devtools::install_github("tedwestling/survSuperLearner")
   ```
3. For the joint survival SL, download the code from <https://github.com/amnudn/joint-survival-super-learner> (it is not a package) and set the parameter `jossl_path` in the header of `vignette_SL_packages.Rmd` to its `R-code/functions` folder. If this folder is not found, that section is skipped.
4. The SLs using richer sets of candidate learners take much longer to run. Set `run_richer: false` in the header of `vignette_SL_packages.Rmd` to skip them.
5. Knit the vignettes in RStudio.

## Files

The `setup/` folder contains code sourced by the vignettes:

- `rotterdam_setup.R`: prepares the Rotterdam data and splits it into training and test sets
- `functions.R`: functions for the performance measures (Brier score, scaled Brier score, C-index, AUC)
- `censoring_weights_KM.R`: censoring weights for evaluation in the test data, using the Kaplan-Meier estimator
- `censoring_weights_discretetime_SL.R`, `censoring_weights_continuoustime_SL_Westling.R`, `censoring_weights_continuoustime_SL_MunchGerds.R`: alternative censoring weights estimated using a SL for the censoring distribution
- `functions_pseudoobs.R`: functions for the SL based on pseudo-observations, adapted from <https://github.com/sachsmc/pseupersims>

## Contact

Ruth Keogh, London School of Hygiene & Tropical Medicine
