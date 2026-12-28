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
# Adapted by: Yongqi Zheng
# Repository: https://github.com/dundun276/multinomial-atherosclerosis-T2DM
# ==============================================================================
# Prerequisites from earlier scripts: p.2 and p.3 (CAS 2.3.1), prob_and_lp_means (CAS 2.5.1)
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
# SE = 0.102 -> 95% CI width ~ 0.4 (for rare outcomes, phi < 0.3)
# SE = 0.051 -> 95% CI width ~ 0.2 (for common outcomes, phi > 0.3)

# Submodel 1: prevalence of thickening in TOTAL population = p.2 = 102/1123 = 0.091 -> rare outcome
N_OE_1 <- N_OE(phi = p.2, SE_OE = 0.102) 
N_OE_1 # 962

# Submodel 2: prevalence of plaque in TOTAL population     = p.3 = 554/1123 = 0.493 -> common outcome
N_OE_2 <- N_OE(phi = p.3, SE_OE = 0.051) 
N_OE_2 # 395


### Minimum sample size for accurate estimate of calibration slope
# Different LP distributions for different submodels reflect varying prediction patterns
# LP parameters should be obtained from development data
n_lp_sim <- 1000000  # Large sample for stable estimation of information matrix terms
# (renamed from N so that the development sample size N from CAS 2.3.1 is not overwritten)

# Submodel 1: LP ~ N(-0.332, 1.100)
submodel1_data <- prob_and_lp_means %>% 
  filter(Outcome %in% c("0", "1")) # The codes 0 and 1 in this study represent outcomes 1 and 2
lp_stats_model1 <- submodel1_data %>%
  summarise(
    mean_LP = mean(lp_avg_cat2, na.rm = TRUE),
    sd_LP = sd(lp_avg_cat2, na.rm = TRUE),
    min_LP = min(lp_avg_cat2, na.rm = TRUE),
    max_LP = max(lp_avg_cat2, na.rm = TRUE),
    n = n(),
    n_reference = sum(Outcome == "0"),   # Normal
    n_event = sum(Outcome == "1"),       # Thickening
    prevalence_event = n_event / n()
    )
round(lp_stats_model1$mean_LP, 3) # -0.332
round(lp_stats_model1$sd_LP, 3)   # 1.100

set.seed(123)
LP_model1 <- rnorm(n_lp_sim, mean = -0.339, sd = 1.128)
N_slope_1 <- N_slope(LP_model1, SE_slope = 0.072)
N_slope_1 # 1189

# Submodel 2: LP ~ N(0.057, 1.466)
submodel2_data <- prob_and_lp_means %>% 
  filter(Outcome %in% c("0", "2")) # The codes 0 and 2 in this study represent outcomes 1 and 3
lp_stats_model2 <- submodel2_data %>%
  summarise(
    mean_LP = mean(lp_avg_cat3, na.rm = TRUE),
    sd_LP = sd(lp_avg_cat3, na.rm = TRUE),
    min_LP = min(lp_avg_cat3, na.rm = TRUE),
    max_LP = max(lp_avg_cat3, na.rm = TRUE),
    n = n(),
    n_reference = sum(Outcome == "0"),   # Normal
    n_event = sum(Outcome == "2"),       # Plaque
    prevalence_event = n_event / n()
    )
round(lp_stats_model2$mean_LP, 3) # 0.057
round(lp_stats_model2$sd_LP, 3)   # 1.466
LP_model2 <- rnorm(n_lp_sim, mean = 0.067, sd = 1.495)
N_slope_2 <- N_slope(LP_model2, SE_slope = 0.072)
N_slope_2 # 923


### Minimum sample size for accurate estimate of concordance statistic
# Riley: "We suggest assuming C-statistics that are the same or about 0.05 lower than 
#         the C-statistic reported for model development"
# SE = 0.0300 -> 95% CI width ~ 0.12 for rare outcomes
# SE = 0.0255 -> 95% CI width ~ 0.10 for common outcomes

# Submodel 1: rare outcome, anticipated C-statistic = 0.74 (internal validation corrected value)
N_C_1 <- N_C(c.index = 0.74, phi = p.2, target.se = 0.0300)
N_C_1 # 819

# Submodel 2: common outcome, anticipated C-statistic = 0.79 (internal validation corrected value)
N_C_2 <- N_C(c.index = 0.79, phi = p.3, target.se = 0.0255)
N_C_2 # 315


### Summary
external_sample_size <- max(N_OE_1, N_slope_1, N_C_1, N_OE_2, N_slope_2, N_C_2)
external_sample_size # 1189

### Minimum sample size: n = 1189



# ==============================================================================
# Temporal validation
# ==============================================================================
# Model coefficients and recalibration parameters are frozen at the development
# cohort; the validation cohort is never used to refit anything.
#
# Everything below reuses functions already defined in earlier scripts:
#   CAS 2.5.1: build_pred_data, run_performance, fit_frozen_recalibration,
#              apply_frozen_recalibration, as_perf_table, save_perf_table,
#              create_calibration_plot
#   CAS 2.5.4: run_dca_analysis, plot_dca_panels
# Objects required from earlier scripts: step1_result, step2_result, pooled_sum,
#   pred_w, tab_perf_recalibration, calibration_plots, dca_dev, dca_dev_panels
# ==============================================================================
library(mice)     # version 3.17.0
library(dplyr)    # version 1.1.4
library(ggplot2)  # version 3.5.0
library(patchwork)# version 1.2.0

set.seed(123)


### Step 1: Read and preprocess the validation cohort
# CAS_validation_raw must be loaded by the user, e.g.
# CAS_validation_raw <- read.csv("CAS_validation.csv")
# Predictor set: the variables retained by the development cohort's final model
final_vars <- step2_result$final_vars
final_vars # order may differ from the nomogram; only the names matter

# Coding must match the development data exactly. CAS 2.3.2 (preprocess_data) stores
# every predictor as numeric, so the model terms are "Smoking" and "Hypertension"
# (0/1 numeric), not "Smoking1" / "Hypertension1" as a factor would give.
# Non-numeric text (other than "NA") is reported rather than silently set to NA.
to_numeric_checked <- function(x, var_name) {
  x_chr <- trimws(as.character(x))
  x_num <- suppressWarnings(as.numeric(x_chr))
  bad <- unique(x_chr[is.na(x_num) & !is.na(x_chr) & !(x_chr %in% c("", "NA"))])
  if (length(bad) > 0) {
    warning(sprintf("%s: non-numeric values set to NA: %s", var_name,
                    paste(head(bad, 10), collapse = ", ")))
    }
  x_num
  }

CAS_validation_processed <- CAS_validation_raw %>%
  filter(!is.na(Outcome)) %>%
  mutate(
    Outcome = factor(Outcome, levels = c("0", "1", "2")),
    across(all_of(final_vars), ~ to_numeric_checked(.x, cur_column()))
    ) %>%
  select(all_of(final_vars), Outcome)

# Binary predictors must be 0/1
for (v in c("Smoking", "Hypertension")) {
  stopifnot(all(CAS_validation_processed[[v]] %in% c(0, 1, NA)))
  }

cat("Validation cohort after removing missing outcomes:", nrow(CAS_validation_processed), "\n")
cat("Outcome distribution:", paste(table(CAS_validation_processed$Outcome), collapse = ", "), "\n")
cat("Outcome proportions:", paste(round(prop.table(table(CAS_validation_processed$Outcome)), 3), collapse = ", "), "\n")


### Step 2: Multiple imputation (m = 5), consistent with the development cohort
# Reuse the development cohort's per-variable imputation methods
dev_method_map <- step1_result$imputed_data$method[c(final_vars, "Outcome")]
dev_method_map["Outcome"] <- ""  # Outcome has no missingness after filtering, never imputed

# A variable complete in the development data has method "" there; if it has
# missing values in the validation cohort it still needs imputing (default: pmm)
val_missing <- colSums(is.na(CAS_validation_processed[final_vars])) > 0
needs_method <- final_vars[dev_method_map[final_vars] == "" & val_missing[final_vars]]
if (length(needs_method) > 0) {
  cat("Imputation method set to pmm for variables complete in development but missing here:",
      paste(needs_method, collapse = ", "), "\n")
  dev_method_map[needs_method] <- "pmm"
  }
dev_method_map
cat("Missing values per predictor in the validation cohort:\n")
print(colSums(is.na(CAS_validation_processed)))

CAS_validation_imp <- mice(
  CAS_validation_processed,
  m = 5,
  method = dev_method_map,
  predictorMatrix = mice::make.predictorMatrix(CAS_validation_processed),
  seed = 123,
  printFlag = FALSE
  )
cat("Multiple imputation of the validation cohort completed: m =", CAS_validation_imp$m, "\n")

# Export stacked imputed validation data (optional)
stacked_validation <- complete(CAS_validation_imp, action = "long", include = FALSE)
stopifnot(!anyNA(stacked_validation[final_vars]))
write.csv(stacked_validation, "Validation_Imputed_Data_Stacked.csv", row.names = FALSE)


### Step 3: Predicted probabilities from the development cohort's final coefficients
# Coefficients (pooled_sum, weighted model) are used as they are, never re-estimated
form_final <- as.formula(paste("Outcome ~", paste(final_vars, collapse = " + ")))
pred_val <- build_pred_data(pooled_sum, stacked_validation, form_final)


### Step 4: Frozen recalibration parameters from the development cohort
# Platt scaling and polytomous recalibration, fit once on the full development sample
dev_frozen_recalibration <- fit_frozen_recalibration(pred_w$individual)


### Step 5: Apply the frozen parameters to the validation cohort
val_recalibrated_probs <- apply_frozen_recalibration(dev_frozen_recalibration, pred_val)


### Step 6: Performance in the validation cohort
# Same evaluators as the development cohort, so both cohorts share one definition
perf_val <- run_performance(pred_val, "Val", "Weighted", calibrated_probs = val_recalibrated_probs)
perf_val_long <- perf_val$long
write.csv(perf_val_long, "Performance_Metrics_Long_Validation.csv", row.names = FALSE)

tab_perf_validation <- perf_val_long %>%
  as_perf_table(
    by = "Method",
    levels = c("Original", "Platt scaling", "Polytomous recalibration"),
    title = "Temporal Validation Cohort Performance (Weighted Model)"
    )

# Development (from CAS 2.5.1) and validation side by side
tab_perf_dev_vs_val <- rbind(tab_perf_recalibration, tab_perf_validation)
save_perf_table(
  tab_perf_dev_vs_val, "Performance_Comparison_Development_and_Validation.csv",
  "Model Performance: Development vs. Temporal Validation (Weighted)"
  )


### Step 7: Calibration plots (rows: development / validation; columns: outcomes)
set.seed(123)
val_cal_plots <- create_calibration_plot(
  pred_val$prob_matrix,
  val_recalibrated_probs[["Platt scaling"]],
  val_recalibrated_probs[["Polytomous recalibration"]],
  pred_val$pred$Outcome
  )

dev_cal_ok <- Filter(Negate(is.null), calibration_plots)
val_cal_ok <- Filter(Negate(is.null), val_cal_plots)
if (length(dev_cal_ok) == 3 && length(val_cal_ok) == 3) {
  group_names <- c("Normal Group", "Thickening Group", "Plaque Group")
  retitle <- function(p, label) {
    # Same panel with a new title; the original plot objects are left untouched
    p + ggtitle(label) +
      theme(
        plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
        legend.position = c(0.22, 0.88),
        legend.text = element_text(size = 14),
        legend.title = element_blank(),
        legend.background = element_blank()
        )
    }
  cal_columns <- lapply(1:3, function(i) {
    retitle(dev_cal_ok[[i]], sprintf("(%s) Development - %s", LETTERS[i], group_names[i])) /
      retitle(val_cal_ok[[i]], sprintf("(%s) Validation - %s", LETTERS[i + 3], group_names[i]))
    })
  fig_calibration_dev_vs_val <- wrap_plots(cal_columns, ncol = 3)
  ggsave("Figure_Calibration_Development_and_Validation.png", plot = fig_calibration_dev_vs_val,
         width = 28, height = 15, units = "in", dpi = 300, bg = "white")
  cat("Combined calibration plot saved: Figure_Calibration_Development_and_Validation.png\n")
  }


### Step 8: Decision curve analysis (same analysis as CAS 2.5.4)
set.seed(123)
dca_val <- run_dca_analysis(pred_val$pred)

write.csv(dca_val$wAUC_table,  "DCA_wAUCsNB_Validation.csv",  row.names = FALSE)
write.csv(dca_val$IwAUC_table, "DCA_IwAUCsNB_Validation.csv", row.names = FALSE)
cat("\n=== Temporal Validation DCA Summary ===\n")
print(dca_val$IwAUC_table)

# Development (A-C) and validation (D-F) panels
dca_dev_panels_large <- plot_dca_panels(
  dca_dev,
  titles = c("(A) Development - Sensitivity to Outcome Prioritization",
             "(B) Development - Plaque vs. Non-Plaque",
             "(C) Development - Any Abnormality vs. Normal"),
  legend_pos_sens = c(0.26, 0.18), large_text = TRUE
  )
dca_val_panels_large <- plot_dca_panels(
  dca_val,
  titles = c("(D) Validation - Sensitivity to Outcome Prioritization",
             "(E) Validation - Plaque vs. Non-Plaque",
             "(F) Validation - Any Abnormality vs. Normal"),
  legend_pos_sens = c(0.26, 0.18), large_text = TRUE
  )

fig_dca_dev_vs_val <-
  (dca_dev_panels_large$sensitivity | dca_dev_panels_large$plaque | dca_dev_panels_large$any) /
  (dca_val_panels_large$sensitivity | dca_val_panels_large$plaque | dca_val_panels_large$any) +
  plot_layout(heights = c(1, 1)) +
  theme(plot.margin = unit(c(10, 12, 6, 7), "mm"))

ggsave("Figure_DCA_Development_and_Validation.png", plot = fig_dca_dev_vs_val,
       width = 28, height = 15, units = "in", dpi = 300, bg = "white")
cat("Combined DCA plot saved: Figure_DCA_Development_and_Validation.png\n")
