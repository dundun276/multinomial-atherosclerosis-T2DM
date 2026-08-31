# ==============================================================================
# External validation sample size calculation for multinomial prediction model
# ==============================================================================
# Methodology framework:
#   Primary reference: Riley et al. Stat Med. 2021;40:4230-4251. doi:10.1002/sim.9025
#   Code from: Collins GS. Logistic-regression-external-validation-sample-size GitHub repository:
#              https://github.com/gscollins1973/Logistic-regression-external-validation-sample-size
# 
# Key methodological adaption:
#   Extended Riley's binary outcome methodology to multinomial setting by 
#   decomposing into multiple binary submodels
#   Gehringer et al. J Clin Epidemiol. 2024;174:111481. doi:10.1016/j.jclinepi.2024.111481
#   GitHub: https://github.com/celinagehringer/multinomial_risk_prediction_RA
#           (File: Section3.3.3.1_external_sampsize.R)
#
# Net benefit calculation exclusion - methodological justification:
#   Riley's net benefit framework is designed for binary outcomes and cannot be 
#   directly applied to multinomial prediction models without substantial modification
# 
# Adapted by: Yongqi Zheng | Contact: dundun276@126.com
# Usage: For academic non-commercial research only. Citation required.
# ==============================================================================
library(dplyr) # version 1.1.4

### Sample size for O/E ratio
N_OE <- function(phi, SE_OE = 0.051){
  # phi = prevalence
  # SE_OE = standard error of O/E
  # Rearranged to solve for N: N = (1 - phi)/(phi * SE_OE^2)
  round((1 - phi) / (phi * SE_OE^2), 0)
  }


### Sample size for the calibration slope
N_slope <- function(LP, beta0 = 0, beta1 = 1, SE_slope = 0.051){
  # LP = linear predictor (vector)
  # beta0 = calibration intercept 
  # beta1 = calibration slope
  # SE_slope = standard error of the calibration slope
  # Based on Fisher information matrix for logistic regression
  I00 <- mean(exp(beta0 + (beta1 * LP)) / ((1 + exp(beta0 + (beta1 * LP)))^2))
  I01 <- mean(LP * exp(beta0 + (beta1 * LP)) / ((1 + exp(beta0 + (beta1 * LP)))^2))
  I11 <- mean(LP * LP * exp(beta0 + (beta1 * LP)) / ((1 + exp(beta0 + (beta1 * LP)))^2))
  round(I00 / (SE_slope^2 * (I00 * I11 - I01^2)), 0)
  }


### Sample size for the c-statistic
N_C <- function(c.index = 0.7, phi = 0.1, target.se = 0.0255, min.opt = 100, max.opt = 10000){
  # c.index = expected c-statistic
  # phi = prevalence
  # target.se = target standard error of the c-statistic
  # Based on Newcombe's non-parametric variance formula for AUC
  se.c <- function(n, cc = c.index, phi2 = phi, target.se2 = target.se){
    zz <- sqrt((cc * (1 - cc) * (1 + (n/2 - 1) * ((1 - cc)/(2 - cc)) + 
                                   ((n/2 - 1) * cc / (1 + cc)))) / (n^2 * phi2 * (1 - phi2)))
    abs(zz - target.se2)
    }
  round(optimize(se.c, c(min.opt, max.opt), tol = 0.0001)$minimum, 0)
  }


### Sample size for net benefit
# Riley's net benefit framework (N_nb function) is designed specifically for 
# binary outcomes and requires a single risk threshold for clinical decision-making
#
# For multinomial prediction models:
#   No established methodology exists for net benefit calculation
#   Multiple outcome categories complicate benefit-harm tradeoff assessments  
#   Clinical utility requires alternative approaches (e.g., decision curve analysis 
#   adapted for multiple categories, cost-effectiveness analysis)
# 
# N_nb <- function(sens, spec, phi, pt, se.nb = 0.051){
#   # sens = sensitivity
#   # spec = specificity
#   # phi = prevalence
#   # pt = threshold
#   # se.nb = standard error of net benefit
#   w    <- (1 - phi) / phi * (pt / (1 - pt))
#   round((sens * (1-sens)/phi + w^2 * spec * (1-spec)/(1-phi) + 
#            w^2 * (1-spec)^2/(phi * (1-phi))) / se.nb^2, 0)
#   }


### Minimum sample size for accurate estimate of Observed / Expected
# SE = 0.102    95% CI width    0.4 (for rare outcomes, phi < 0.3)
# SE = 0.051    95% CI width    0.2 (for common outcomes, phi > 0.3)

# Submodel 1: prevalence of thickening in TOTAL population = p.2 = 102/1123 = 0.091    rare outcome
N_OE_1 <- N_OE(phi = p.2, SE_OE = 0.102) 
N_OE_1 # 962

# Submodel 2: prevalence of plaque in TOTAL population     = p.3 = 554/1123 = 0.493    common outcome
N_OE_2 <- N_OE(phi = p.3, SE_OE = 0.051) 
N_OE_2 # 395


### Minimum sample size for accurate estimate of calibration slope
# Different LP distributions for different submodels reflect varying prediction patterns
# LP parameters should be obtained from development data
N <- 1000000  # Large sample for stable estimation of information matrix terms

# Submodel 1: LP ~ N(-0.339, 1.1282)
submodel1_data <- prob_and_lp_means %>% 
  filter(Outcome %in% c("0", "1")) # The codes 0 and 1 in this study represent outcomes 1 and 2
lp_stats_model1 <- submodel1_data %>%
  summarise(
    mean_LP = mean(lp_avg_cat2, na.rm = TRUE),
    sd_LP = sd(lp_avg_cat2, na.rm = TRUE),
    min_LP = min(lp_avg_cat2, na.rm = TRUE),
    max_LP = max(lp_avg_cat2, na.rm = TRUE),
    n = n(),
    n_outcome1 = sum(Outcome == "1"),
    n_outcome2 = sum(Outcome == "2"),
    prevalence_outcome2 = n_outcome2 / n()
    )
round(lp_stats_model1$mean_LP, 3) # -0.339
round(lp_stats_model1$sd_LP, 3)   # 1.128

LP_model1 <- rnorm(N, mean = -0.339, sd = 1.128)
N_slope_1 <- N_slope(LP_model1, SE_slope = 0.072)
N_slope_1 # 1187

# Submodel 2: LP ~ N(0.067, 1.4952)
submodel2_data <- prob_and_lp_means %>% 
  filter(Outcome %in% c("0", "2")) # The codes 0 and 2 in this study represent outcomes 1 and 3
lp_stats_model2 <- submodel2_data %>%
  summarise(
    mean_LP = mean(lp_avg_cat3, na.rm = TRUE),
    sd_LP = sd(lp_avg_cat3, na.rm = TRUE),
    min_LP = min(lp_avg_cat3, na.rm = TRUE),
    max_LP = max(lp_avg_cat3, na.rm = TRUE),
    n = n(),
    n_outcome1 = sum(Outcome == "1"),
    n_outcome3 = sum(Outcome == "3"),
    prevalence_outcome3 = n_outcome3 / n()
    )
round(lp_stats_model2$mean_LP, 3) # -0.067
round(lp_stats_model2$sd_LP, 3)   # 1.495
LP_model2 <- rnorm(N, mean = 0.067, sd = 1.495)
N_slope_2 <- N_slope(LP_model2, SE_slope = 0.072)
N_slope_2 # 923


### Minimum sample size for accurate estimate of concordance statistic
# Riley: "We suggest assuming C-statistics that are the same or about 0.05 lower than 
#         the C-statistic reported for model development"
# SE = 0.0300    95% CI width    0.12 for rare outcomes
# SE = 0.0255    95% CI width    0.10 for common outcomes

# Submodel 1: rare outcome, anticipated C-statistic = 0.74 (internal validation corrected value)
N_C_1 <- N_C(c.index = 0.74, phi = p.2, target.se = 0.0300)
N_C_1 # 819

# Submodel 2: common outcome, anticipated C-statistic = 0.79 (internal validation corrected value)
N_C_2 <- N_C(c.index = 0.79, phi = p.3, target.se = 0.0255)
N_C_2 # 315


### Summary
external_sample_size <- max(N_OE_1, N_slope_1, N_C_1, N_OE_2, N_slope_2, N_C_2)
external_sample_size # 1187

### Minimum sample size: n = 1187



# ==============================================================================
# Temporal validation (same center, non-overlapping period)
# ==============================================================================
# Model coefficients and calibration parameters are fixed from development cohort
# Validation cohort is not refit
# From CAS 2.5.1 (calculate_pdi_3cat, calculate_cstat, calculate_brier,
#     calculate_calibration_stats, etc.)
# ==============================================================================
library(mice)     # version 3.17.0
library(nnet)     # version 7.3-20
library(dplyr)    # version 1.1.4
library(VGAM)     # version 1.1-13
library(pROC)     # version 1.18.5
library(ggplot2)  # version 3.5.0
library(dcurves)  # version 0.5.0
library(patchwork)# version 1.2.0

set.seed(123)


### Step 1: Read and preprocess the validation cohort
# Predictor set: the 6 variables retained by the development cohort's final model
final_vars <- step2_result$final_vars
final_vars # "Age" "Smoking" "Hypertension" "CEA" "GFR" "NEU"

# Preprocessing: drop missing outcomes, factorize categorical variables, numeric-ize continuous variables
CAS_validation_processed <- CAS_validation_raw %>%
  filter(!is.na(Outcome)) %>%
  mutate(
    Outcome = factor(Outcome, levels = c("0", "1", "2")),
    Smoking = factor(Smoking, levels = c("0", "1")),
    Hypertension = factor(Hypertension, levels = c("0", "1")),
    Age = as.numeric(Age),
    CEA = as.numeric(CEA),
    GFR = as.numeric(GFR),
    NEU = as.numeric(NEU)
    ) %>%
  select(all_of(final_vars), Outcome)

cat("Validation cohort after removing missing outcomes:", nrow(CAS_validation_processed), "\n")
cat("Outcome distribution:", paste(table(CAS_validation_processed$Outcome), collapse = ", "), "\n")
cat("Outcome proportions:", paste(round(prop.table(table(CAS_validation_processed$Outcome)), 3), collapse = ", "), "\n")


### Step 2: Multiple imputation (m = 5), consistent with the development cohort
# Reuse the development cohort's per-variable imputation methods
dev_mice <- step1_result$imputed_data
dev_method_map <- dev_mice$method[c(final_vars, "Outcome")]
dev_method_map["Outcome"] <- ""  # Outcome has no missingness after filtering, never imputed
dev_method_map                   # e.g. Age = "pmm", ...

val_predictor_matrix <- mice::make.predictorMatrix(CAS_validation_processed)

CAS_validation_imp <- mice(
  CAS_validation_processed,
  m = 5,
  method = dev_method_map,
  predictorMatrix = val_predictor_matrix,
  seed = 123,
  printFlag = FALSE
  )
cat("Multiple imputation of the validation cohort completed: m =", CAS_validation_imp$m, "\n")

# Export stacked imputed validation data (optional)
stacked_validation_imp <- complete(CAS_validation_imp, action = "long", include = FALSE)
write.csv(stacked_validation_imp, "CAS_validation_mice_data.csv", row.names = FALSE)
cat("Stacked imputed validation data exported to CAS_validation_mice_data.csv\n")


### Step 3: Predicted probabilities from the development cohort's final coefficients
# Extract final weighted-model coefficients (Outcome 2 vs 1, Outcome 3 vs 1)
# Called directly from the development cohort; not re-estimated here
dev_coeffs_cat2 <- pooled_sum %>%
  filter(comparison == "Outcome2_vs_Outcome1") %>%
  select(term, estimate)
dev_coeffs_cat3 <- pooled_sum %>%
  filter(comparison == "Outcome3_vs_Outcome1") %>%
  select(term, estimate)

# Stack the 5 imputed validation datasets and compute the linear predictors
form <- as.formula(paste("Outcome ~", paste(final_vars, collapse = " + ")))
stacked_validation <- complete(CAS_validation_imp, action = "long", include = FALSE)
design_mat_val <- model.matrix(form, data = stacked_validation)
design_vars <- colnames(design_mat_val)

get_design_cols <- function(coeff_terms, design_vars) {
  sapply(coeff_terms, function(term) {
    if (term == "(Intercept)") return("(Intercept)")
    if (term %in% design_vars) return(term)
    pattern <- paste0("^", term, "[0-9]*$")
    matched <- grep(pattern, design_vars, value = TRUE)
    if (length(matched) > 0) return(matched[1])
    stop(paste("Cannot find column for", term))
    })
  }

cols_cat2 <- get_design_cols(dev_coeffs_cat2$term, design_vars)
cols_cat3 <- get_design_cols(dev_coeffs_cat3$term, design_vars)

design_cat2 <- design_mat_val[, cols_cat2, drop = FALSE]
design_cat3 <- design_mat_val[, cols_cat3, drop = FALSE]

lp2_val <- as.numeric(design_cat2 %*% dev_coeffs_cat2$estimate)
lp3_val <- as.numeric(design_cat3 %*% dev_coeffs_cat3$estimate)

pred_results_val <- stacked_validation %>%
  mutate(
    lp_cat2 = lp2_val,
    lp_cat3 = lp3_val
    ) %>%
  bind_cols(calculate_multinomial_probs(lp2_val, lp3_val))

# Combine the 5 imputations by Rubin's rules (i.e. average predictions per subject)
prob_and_lp_means_val <- pred_results_val %>%
  group_by(.id) %>%
  summarise(
    Outcome = unique(Outcome),
    .groups = 'drop',
    prob_avg_cat1 = mean(prob_cat1),
    prob_avg_cat2 = mean(prob_cat2),
    prob_avg_cat3 = mean(prob_cat3),
    lp_avg_cat2 = mean(lp_cat2),
    lp_avg_cat3 = mean(lp_cat3)
    )

original_probs_val <- prob_and_lp_means_val %>%
  select(prob_avg_cat1, prob_avg_cat2, prob_avg_cat3) %>%
  as.matrix()
table(round(rowSums(original_probs_val), 10)) # sanity check: rows sum to 1


### Step 4: Development cohort's frozen calibration parameters
# Final (non-CV) One-vs-Rest Platt scaling, fit on the full development sample
dev_final_platt <- lapply(0:2, function(class_idx) {
  probs <- individual_data[[paste0("Pi", class_idx + 1)]]
  fit_calibration_model(probs, individual_data$Outcome, class_idx)
  })
names(dev_final_platt) <- paste0("Outcome_", 1:3)

# Final (non-CV) Polytomous recalibration, fit on the full development sample
dev_final_polcal_df <- data.frame(
  outcome = factor(individual_data$Outcome, levels = c("0", "1", "2")),
  LP2 = individual_data$LP2_mean,
  LP3 = individual_data$LP3_mean
  )
dev_final_polcal_model <- vglm(outcome ~ LP2 + LP3, family = multinomial(refLevel = "0"),
                               data = dev_final_polcal_df)


### Step 5: Apply the frozen calibration parameters to the validation cohort
# Platt scaling
apply_platt <- function(probs_matrix, platt_params) {
  n_obs <- nrow(probs_matrix)
  calibrated <- matrix(NA, n_obs, 3)
  for (class_idx in 0:2) {
    p <- probs_matrix[, class_idx + 1]
    p_safe <- pmax(pmin(as.numeric(p), 0.999), 0.001)
    logit_p <- log(p_safe / (1 - p_safe))
    params <- platt_params[[paste0("Outcome_", class_idx + 1)]]
    if (params$converged) {
      cal_logit <- params$intercept + params$slope * logit_p
      calibrated[, class_idx + 1] <- 1 / (1 + exp(-cal_logit))
      } else {
      calibrated[, class_idx + 1] <- p_safe
      }
    }
  row_sums <- rowSums(calibrated, na.rm = TRUE)
  valid_rows <- !is.na(row_sums) & row_sums > 0
  calibrated[valid_rows, ] <- calibrated[valid_rows, ] / row_sums[valid_rows]
  return(calibrated)
  }
platt_probs_val <- apply_platt(original_probs_val, dev_final_platt)

# Polytomous recalibration
newdata_val <- data.frame(LP2 = prob_and_lp_means_val$lp_avg_cat2, LP3 = prob_and_lp_means_val$lp_avg_cat3)
polcal_probs_val <- predict(dev_final_polcal_model, newdata = newdata_val, type = "response")


### Step 6: Evaluate discrimination and calibration on the validation cohort
# Discrimination (PDI, pairwise C-statistics) is evaluated once on the original uncalibrated probabilities
pdi_val <- calculate_pdi_3cat(prob_and_lp_means_val$Outcome, original_probs_val)
pdi_val$pdi_weight # Weighted PDI, temporal validation cohort

prob_mean_cat2_val <- prob_and_lp_means_val %>%
  select(.id, Outcome, prob_avg_cat2) %>%
  rename(prob_avg = prob_avg_cat2)
cstat_cat2_val <- calculate_cstat(prob_mean_cat2_val, 2,
                                  "Submodel 1 (Outcome 2vs1) - Temporal validation")

prob_mean_cat3_val <- prob_and_lp_means_val %>%
  select(.id, Outcome, prob_avg_cat3) %>%
  rename(prob_avg = prob_avg_cat3)
cstat_cat3_val <- calculate_cstat(prob_mean_cat3_val, 1,
                                  "Submodel 2 (Outcome 3vs1) - Temporal validation")

# Calibration slope/intercept for all three probability sets
cal_original_val <- calculate_calibration_stats(original_probs_val, prob_and_lp_means_val$Outcome)
cal_platt_val <- calculate_calibration_stats(platt_probs_val, prob_and_lp_means_val$Outcome)
cal_polcal_val <- calculate_calibration_stats(polcal_probs_val, prob_and_lp_means_val$Outcome)

# Brier score for all three probability sets
brier_original_val <- calculate_brier(original_probs_val, prob_and_lp_means_val$Outcome)
brier_platt_val <- calculate_brier(platt_probs_val, prob_and_lp_means_val$Outcome)
brier_polcal_val <- calculate_brier(polcal_probs_val, prob_and_lp_means_val$Outcome)
nagelkerke_r2_val <- calculate_nagelkerke_r2(prob_and_lp_means_val)


### Step 7: Assemble and export results
Temporal_validation_results <- data.frame(
  Metric = c(
    "PDI (Weighted)",
    "C-statistic (Outcome 2 vs 1)",
    "C-statistic (Outcome 3 vs 1)",
    "Calibration Slope (Outcome 1)",
    "Calibration Intercept (Outcome 1)",
    "Calibration Slope (Outcome 2)",
    "Calibration Intercept (Outcome 2)",
    "Calibration Slope (Outcome 3)",
    "Calibration Intercept (Outcome 3)",
    "Nagelkerke R2",
    "Brier Score (Overall)",
    "Brier Score (Outcome 1)",
    "Brier Score (Outcome 2)",
    "Brier Score (Outcome 3)"
    ),
  Original = c(
    pdi_val$pdi_weight,
    as.numeric(cstat_cat2_val$auc),
    as.numeric(cstat_cat3_val$auc),
    cal_original_val$Outcome_0$slope, cal_original_val$Outcome_0$intercept,
    cal_original_val$Outcome_1$slope, cal_original_val$Outcome_1$intercept,
    cal_original_val$Outcome_2$slope, cal_original_val$Outcome_2$intercept,
    nagelkerke_r2_val$nagelkerke,
    brier_original_val$overall_brier,
    brier_original_val$class_brier[1], brier_original_val$class_brier[2], brier_original_val$class_brier[3]
    ),
  Platt_scaling = c(
    NA, NA, NA,
    cal_platt_val$Outcome_0$slope, cal_platt_val$Outcome_0$intercept,
    cal_platt_val$Outcome_1$slope, cal_platt_val$Outcome_1$intercept,
    cal_platt_val$Outcome_2$slope, cal_platt_val$Outcome_2$intercept,
    NA,
    brier_platt_val$overall_brier,
    brier_platt_val$class_brier[1], brier_platt_val$class_brier[2], brier_platt_val$class_brier[3]
    ),
  Polytomous_recalibration = c(
    NA, NA, NA,
    cal_polcal_val$Outcome_0$slope, cal_polcal_val$Outcome_0$intercept,
    cal_polcal_val$Outcome_1$slope, cal_polcal_val$Outcome_1$intercept,
    cal_polcal_val$Outcome_2$slope, cal_polcal_val$Outcome_2$intercept,
    NA,
    brier_polcal_val$overall_brier,
    brier_polcal_val$class_brier[1], brier_polcal_val$class_brier[2], brier_polcal_val$class_brier[3]
    ),
  stringsAsFactors = FALSE
  )
Temporal_validation_results[, 2:4] <- round(Temporal_validation_results[, 2:4], 4)

write.csv(Temporal_validation_results, "Temporal_validation_results.csv", row.names = FALSE)

cat("\n=== Temporal Validation Results ===\n")
print(Temporal_validation_results, row.names = FALSE)

cat(sprintf(
  "\nTemporal validation completed: n = %d, Weighted PDI = %.3f, Brier score (Original/Platt/Polytomous) = %.4f/%.4f/%.4f\n",
  nrow(CAS_validation_processed), pdi_val$pdi_weight,
  brier_original_val$overall_brier, brier_platt_val$overall_brier, brier_polcal_val$overall_brier
  ))


### Temporal validation: calibration plots (2 rows x 3 columns)
validation_cal_plots <- create_calibration_plot(
  original_probs_val,
  platt_probs_val,
  polcal_probs_val,
  prob_and_lp_means_val$Outcome
  )

if (exists("calibration_plots") && length(calibration_plots) == 3 &&
    length(validation_cal_plots) == 3) {
  dev_titles <- c("Normal Group", "Thickening Group", "Plaque Group")
  
  # Modify development plots (A-C)
  for (i in 1:3) {
    calibration_plots[[i]] <- calibration_plots[[i]] +
      ggtitle(paste0("(", LETTERS[i], ") Development - ", dev_titles[i])) +
      theme(
        plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
        legend.position = c(0.22, 0.88),
        legend.text = element_text(size = 14),
        legend.title = element_blank(),
        legend.background = element_blank()
        )
    }
  
  # Modify validation plots (D-F)
  for (i in 1:3) {
    validation_cal_plots[[i]] <- validation_cal_plots[[i]] +
      ggtitle(paste0("(", LETTERS[i+3], ") Validation - ", dev_titles[i])) +
      theme(
        plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
        legend.position = c(0.22, 0.88),
        legend.text = element_text(size = 14),
        legend.title = element_blank(),
        legend.background = element_blank()
        )
    }
  
  # Combine into 2 rows x 3 columns
  combined_plots <- list()
  for (i in 1:3) {
    combined_plots[[i]] <- calibration_plots[[i]] / validation_cal_plots[[i]]
    }
  fig_calibration_combined <- wrap_plots(combined_plots, ncol = 3)
  
  ggsave("Figure_Calibration_Combined.png", plot = fig_calibration_combined,
         width = 28, height = 15, units = "in", dpi = 300, bg = "white")
  cat("Combined calibration plot saved: Figure_Calibration_Combined.png\n")
  }


### Temporal validation: decision curve analysis (2 rows x 3 columns)
dca_data_val <- prob_and_lp_means_val %>%
  mutate(
    outcome_num = as.integer(as.character(Outcome)),
    binary_plaque = as.integer(outcome_num == 2),
    pred_plaque = prob_avg_cat3,
    binary_any = as.integer(outcome_num > 0),
    pred_any = prob_avg_cat2 + prob_avg_cat3
    )

prev_plaque_val <- mean(dca_data_val$binary_plaque)
prev_any_val <- mean(dca_data_val$binary_any)

### Temporal validation: DCA calculation
dca_plaque_val <- dca(binary_plaque ~ pred_plaque,
                      data = dca_data_val,
                      thresholds = seq(0, 1, by = 0.01),
                      label = list(pred_plaque = "MLR Model"))

dca_any_val <- dca(binary_any ~ pred_any,
                   data = dca_data_val,
                   thresholds = seq(0, 1, by = 0.01),
                   label = list(pred_any = "MLR Model"))

### Temporal validation: sNB curves
nb_plaque_val <- as_tibble(dca_plaque_val) %>%
  mutate(snb = net_benefit / prev_plaque_val)

nb_any_val <- as_tibble(dca_any_val) %>%
  mutate(snb = net_benefit / prev_any_val)

sp1_val <- create_snb_panel(nb_plaque_val, c(0, 1),
                            "(E) Validation - Plaque vs. Non-Plaque")
sp2_val <- create_snb_panel(nb_any_val, c(0, 1),
                            "(F) Validation - Any Abnormality vs. Normal")

### Temporal validation: DCA numerical results (wAUCsNB, IwAUCsNB)
dist_scenarios <- list(
  Uniform = list(
    plaque = list(dist = "uniform", params = list(min = 0.30, max = 0.70)),
    any    = list(dist = "uniform", params = list(min = 0.40, max = 0.80))
    ),
  Centered = list(
    plaque = list(dist = "normal", params = list(mean = 0.50, sd = 0.10)),
    any    = list(dist = "normal", params = list(mean = 0.60, sd = 0.10))
    ),
  `Risk-averse` = list(
    plaque = list(dist = "normal", params = list(mean = 0.40, sd = 0.05)),
    any    = list(dist = "normal", params = list(mean = 0.50, sd = 0.05))
    ),
  `Risk-tolerant` = list(
    plaque = list(dist = "normal", params = list(mean = 0.60, sd = 0.05)),
    any    = list(dist = "normal", params = list(mean = 0.70, sd = 0.05))
    )
  )

compute_wAUCsNB_val <- function(dca_obj, variable_name, prevalence,
                                threshold_dist, dist_params,
                                n_mc = 20000, n_boot = 1000) {
  snb_df <- as_tibble(dca_obj) %>%
    filter(variable == variable_name) %>%
    mutate(snb = net_benefit / prevalence) %>%
    filter(is.finite(snb)) %>%
    arrange(threshold)
  if (threshold_dist == "uniform") {
    r_samp <- runif(n_mc, dist_params$min, dist_params$max)
    } else {
    r_samp <- pmax(0.001, pmin(0.99, rnorm(n_mc, dist_params$mean, dist_params$sd)))
    }
  snb_at_r <- approx(snb_df$threshold, snb_df$snb, xout = r_samp, rule = 2)$y
  est <- mean(snb_at_r, na.rm = TRUE)
  boot_vals <- replicate(n_boot, {
    idx <- sample(n_mc, replace = TRUE)
    mean(snb_at_r[idx], na.rm = TRUE)
    })
  ci <- quantile(boot_vals, c(0.025, 0.975))
  list(estimate = est, ci_lower = ci[[1]], ci_upper = ci[[2]])
  }

compute_wAUCsNB_ref_val <- function(dca_obj, ref_var, prevalence,
                                    threshold_dist, dist_params,
                                    n_mc = 20000, n_boot = 1000) {
  snb_df <- as_tibble(dca_obj) %>%
    filter(variable == ref_var) %>%
    mutate(snb = net_benefit / prevalence) %>%
    filter(is.finite(snb)) %>%
    arrange(threshold)
  if (threshold_dist == "uniform") {
    r_samp <- runif(n_mc, dist_params$min, dist_params$max)
    } else {
    r_samp <- pmax(0.001, pmin(0.99, rnorm(n_mc, dist_params$mean, dist_params$sd)))
    }
  snb_at_r <- approx(snb_df$threshold, snb_df$snb, xout = r_samp, rule = 2)$y
  est <- mean(snb_at_r, na.rm = TRUE)
  boot_vals <- replicate(n_boot, {
    idx <- sample(n_mc, replace = TRUE)
    mean(snb_at_r[idx], na.rm = TRUE)
    })
  ci <- quantile(boot_vals, c(0.025, 0.975))
  list(estimate = est, ci_lower = ci[[1]], ci_upper = ci[[2]])
  }

compute_IwAUC_fixed_w_val <- function(w_plaque_fixed,
                                      dca_plaque, dca_any,
                                      prev_plaque, prev_any,
                                      dist_plaque, dist_any,
                                      n_mc = 20000) {
  if (dist_plaque$dist == "uniform") {
    r_p <- runif(n_mc, dist_plaque$params$min, dist_plaque$params$max)
    } else {
    r_p <- pmax(0.001, pmin(0.999, rnorm(n_mc, dist_plaque$params$mean, dist_plaque$params$sd)))
    }
  if (dist_any$dist == "uniform") {
    r_a <- runif(n_mc, dist_any$params$min, dist_any$params$max)
    } else {
    r_a <- pmax(0.001, pmin(0.999, rnorm(n_mc, dist_any$params$mean, dist_any$params$sd)))
    }
  snb_p_df <- as_tibble(dca_plaque) %>%
    filter(variable == "pred_plaque") %>%
    mutate(snb = net_benefit / prev_plaque) %>% arrange(threshold)
  snb_a_df <- as_tibble(dca_any) %>%
    filter(variable == "pred_any") %>%
    mutate(snb = net_benefit / prev_any) %>% arrange(threshold)
  snb_p <- approx(snb_p_df$threshold, snb_p_df$snb, xout = r_p, rule = 2)$y
  snb_a <- approx(snb_a_df$threshold, snb_a_df$snb, xout = r_a, rule = 2)$y
  mean(w_plaque_fixed * snb_p + (1 - w_plaque_fixed) * snb_a, na.rm = TRUE)
  }

wAUC_table_val <- data.frame()
for (sc_name in names(dist_scenarios)) {
  sc <- dist_scenarios[[sc_name]]
  r_p  <- compute_wAUCsNB_val(dca_plaque_val, "pred_plaque", prev_plaque_val,
                              sc$plaque$dist, sc$plaque$params)
  r_a  <- compute_wAUCsNB_val(dca_any_val, "pred_any", prev_any_val,
                              sc$any$dist, sc$any$params)
  ta_p <- compute_wAUCsNB_ref_val(dca_plaque_val, "all", prev_plaque_val,
                                  sc$plaque$dist, sc$plaque$params)
  ta_a <- compute_wAUCsNB_ref_val(dca_any_val, "all", prev_any_val,
                                  sc$any$dist, sc$any$params)
  wAUC_table_val <- bind_rows(wAUC_table_val, data.frame(
    Scenario       = sc_name,
    Strategy       = c("MLR Model", "Treat All", "Treat None"),
    wAUCsNB_Plaque = c(r_p$estimate, ta_p$estimate, 0),
    wAUC_P_lo      = c(r_p$ci_lower,  ta_p$ci_lower,  0),
    wAUC_P_hi      = c(r_p$ci_upper,  ta_p$ci_upper,  0),
    wAUCsNB_Any    = c(r_a$estimate, ta_a$estimate, 0),
    wAUC_A_lo      = c(r_a$ci_lower,  ta_a$ci_lower,  0),
    wAUC_A_hi      = c(r_a$ci_upper,  ta_a$ci_upper,  0)
    ))
  }

compute_IwAUCsNB_val <- function(dca_plaque, dca_any, prev_plaque, prev_any,
                                 dist_plaque, dist_any,
                                 beta_a = 20, beta_b = 10,
                                 n_mc = 20000, n_boot = 1000) {
  if (dist_plaque$dist == "uniform") {
    r_p <- runif(n_mc, dist_plaque$params$min, dist_plaque$params$max)
    } else {
    r_p <- pmax(0.001, pmin(0.99, rnorm(n_mc, dist_plaque$params$mean, dist_plaque$params$sd)))
    }
  if (dist_any$dist == "uniform") {
    r_a <- runif(n_mc, dist_any$params$min, dist_any$params$max)
    } else {
    r_a <- pmax(0.001, pmin(0.99, rnorm(n_mc, dist_any$params$mean, dist_any$params$sd)))
    }
  w_plaque <- rbeta(n_mc, beta_a, beta_b)
  
  snb_p_df <- as_tibble(dca_plaque) %>% filter(variable == "pred_plaque") %>%
    mutate(snb = net_benefit / prev_plaque) %>% filter(is.finite(snb)) %>% arrange(threshold)
  snb_a_df <- as_tibble(dca_any) %>% filter(variable == "pred_any") %>%
    mutate(snb = net_benefit / prev_any) %>% filter(is.finite(snb)) %>% arrange(threshold)
  
  snb_p <- approx(snb_p_df$threshold, snb_p_df$snb, xout = r_p, rule = 2)$y
  snb_a <- approx(snb_a_df$threshold, snb_a_df$snb, xout = r_a, rule = 2)$y
  IwAUC_samp <- w_plaque * snb_p + (1 - w_plaque) * snb_a
  IwAUC_est  <- mean(IwAUC_samp, na.rm = TRUE)
  
  ta_p_df <- as_tibble(dca_plaque) %>% filter(variable == "all") %>%
    mutate(snb = net_benefit / prev_plaque) %>% filter(is.finite(snb)) %>% arrange(threshold)
  ta_a_df <- as_tibble(dca_any) %>% filter(variable == "all") %>%
    mutate(snb = net_benefit / prev_any) %>% filter(is.finite(snb)) %>% arrange(threshold)
  
  snb_ta_p <- approx(ta_p_df$threshold, ta_p_df$snb, xout = r_p, rule = 2)$y
  snb_ta_a <- approx(ta_a_df$threshold, ta_a_df$snb, xout = r_a, rule = 2)$y
  IwAUC_ta <- mean(w_plaque * snb_ta_p + (1 - w_plaque) * snb_ta_a, na.rm = TRUE)
  
  boot_IwAUC <- replicate(n_boot, {
    idx <- sample(n_mc, replace = TRUE)
    mean(IwAUC_samp[idx], na.rm = TRUE)
    })
  ci <- quantile(boot_IwAUC, c(0.025, 0.975))
  
  list(MLR_IwAUCsNB = IwAUC_est, ci_lower = ci[[1]], ci_upper = ci[[2]],
       TreatAll_IwAUCsNB = IwAUC_ta, TreatNone_IwAUCsNB = 0)
  }

IwAUC_table_val <- data.frame()
for (sc_name in names(dist_scenarios)) {
  sc <- dist_scenarios[[sc_name]]
  res <- compute_IwAUCsNB_val(dca_plaque_val, dca_any_val,
                              prev_plaque_val, prev_any_val,
                              sc$plaque, sc$any, beta_a = 20, beta_b = 10)
  IwAUC_table_val <- bind_rows(IwAUC_table_val, data.frame(
    Scenario           = sc_name,
    MLR_IwAUCsNB       = res$MLR_IwAUCsNB,
    CI_lower           = res$ci_lower,
    CI_upper           = res$ci_upper,
    TreatAll_IwAUCsNB  = res$TreatAll_IwAUCsNB,
    TreatNone_IwAUCsNB = 0
    ))
  }

write.csv(wAUC_table_val,  "Temporal_wAUCsNB.csv",  row.names = FALSE)
write.csv(IwAUC_table_val, "Temporal_IwAUCsNB.csv", row.names = FALSE)

cat("\n=== Temporal Validation DCA Summary ===\n")
print(IwAUC_table_val)

### Temporal validation: DCA sensitivity analysis
w_seq <- seq(0, 1, by = 0.025)
weight_sens_df_val <- data.frame()
for (sc_name in names(dist_scenarios)) {
  sc <- dist_scenarios[[sc_name]]
  IwAUC_vals <- sapply(w_seq, function(w) {
    compute_IwAUC_fixed_w_val(w, dca_plaque_val, dca_any_val,
                              prev_plaque_val, prev_any_val,
                              sc$plaque, sc$any)
    })
  weight_sens_df_val <- bind_rows(weight_sens_df_val, data.frame(
    w_plaque = w_seq,
    IwAUCsNB = IwAUC_vals,
    Scenario = sc_name
    ))
  }

p_weight_sens_val <- ggplot(weight_sens_df_val,
                            aes(x = w_plaque, y = IwAUCsNB,
                                color = Scenario, linetype = Scenario)) +
  geom_line(linewidth = 1.15) +
  geom_point(data = weight_sens_df_val %>% filter(abs(w_plaque - 0.667) < 0.013),
             shape = 17, size = 3, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  annotate("text", x = 0.70, y = 0.018, size = 3.2, color = "gray40",
           label = "Beta(20,10) mean") +
  scale_x_continuous(
    name = bquote(bold(w[Plaque] ~ "(relative priority: plaque vs. any-abnormality comparison)")),
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25)
    ) +
  scale_y_continuous(name = "Integrated wAUCsNB") +
  scale_color_brewer(palette = "Dark2",
                     name = "Clinician Threshold Preference f(r)") +
  scale_linetype_manual(
    values = c("Uniform" = "solid", "Centered" = "dashed",
               "Risk-averse" = "dotdash", "Risk-tolerant" = "dotted"),
    name = "Clinician Threshold Preference f(r)"
    ) +
  guides(
    color = guide_legend(override.aes = list(linewidth = 2.2, linetype = "solid")),
    linetype = "none"
    ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 19, hjust = 0.5, face = "bold"),
    axis.title.x = element_text(size = 13, face = "bold"),
    axis.title.y = element_text(size = 13, face = "bold"),
    legend.position = c(0.26, 0.18),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12, face = "bold"),
    legend.background = element_blank(),
    legend.key = element_blank(),
    panel.border = element_rect(color = "gray60", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "gray93", linewidth = 0.35)
    ) +
  ggtitle("(D) Validation - Sensitivity to Outcome Prioritization")

### Combine and save DCA plots (Development: A-C, Validation: D-F)
if (exists("p_weight_sens") && exists("sp1") && exists("sp2")) {
  # Format development plots
  p_weight_sens <- p_weight_sens +
    ggtitle("(A) Development - Sensitivity to Outcome Prioritization") +
    theme(
      legend.position = c(0.26, 0.18),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14)
      )
  sp1 <- sp1 +
    ggtitle("(B) Development - Plaque vs. Non-Plaque") +
    theme(
      legend.position = c(0.86, 0.88),
      legend.text = element_text(size = 14),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14)
      )
  sp2 <- sp2 +
    ggtitle("(C) Development - Any Abnormality vs. Normal") +
    theme(
      legend.position = c(0.86, 0.88),
      legend.text = element_text(size = 14),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14)
      )
  
  # Format validation plots
  p_weight_sens_val <- p_weight_sens_val +
    ggtitle("(D) Validation - Sensitivity to Outcome Prioritization") +
    theme(
      legend.position = c(0.26, 0.18),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14)
      )
  sp1_val <- sp1_val +
    ggtitle("(E) Validation - Plaque vs. Non-Plaque") +
    theme(
      legend.position = c(0.86, 0.88),
      legend.text = element_text(size = 14),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14)
      )
  sp2_val <- sp2_val +
    ggtitle("(F) Validation - Any Abnormality vs. Normal") +
    theme(
      legend.position = c(0.86, 0.88),
      legend.text = element_text(size = 14),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14)
      )
  
  fig_dca_combined <- (p_weight_sens | sp1 | sp2) /
    (p_weight_sens_val | sp1_val | sp2_val) +
    plot_layout(heights = c(1, 1)) +
    theme(plot.margin = unit(c(10, 12, 6, 7), "mm"))
  
  ggsave("CAS_DCA_Combined.png", plot = fig_dca_combined,
         width = 28, height = 15, units = "in", dpi = 300, bg = "white")
  cat("Combined DCA plot saved: CAS_DCA_Combined.png\n")
  }
