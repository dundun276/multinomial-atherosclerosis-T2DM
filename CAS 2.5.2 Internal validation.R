# ==============================================================================
# Bootstrap optimism assessment framework
# ==============================================================================
# Independent development:
# This bootstrap validation system was built from clinical requirements for
# robust internal validation with comprehensive discrimination + calibration
# assessment.
#
# Key innovations:
#   Stratified protected bootstrap sampling for minority classes
#   Consistent multiple imputation across bootstrap samples
#   Class-weighted multinomial regression integration
#   Modular architecture for maintainability and extensibility
#   Comprehensive performance metrics integration
#
# Three analysis logics (swap function calls as needed):
#   Logic 1: Fixed 6-var model, re-impute+refit only      B=1000 (main text)
#   Logic 2: Full pipeline (selection + fit), pilot test   B=50
#   Logic 3: Full pipeline (selection + fit), final        B=1000
#
# Dependencies: step1/step2 selection functions + performance calculators
#               (sourced from "CAS 2.3.2" and "CAS 2.5.1")
# ==============================================================================
library(mice)      # version 3.17.0
library(nnet)      # version 7.3-20
library(dplyr)     # version 1.1.4
library(pROC)      # version 1.18.5
library(glmnet)    # required for the LASSO step used by Logic 2 / Logic 3

set.seed(123)

# Shared utilities - used by all three logics, kept as a single copy
# ============================================================================
### Hierarchical bootstrap sampling
stratified_bootstrap_protected <- function(data, outcome_col) {
  outcome_table <- table(data[[outcome_col]])
  bootstrap_indices <- c()
  for (level in names(outcome_table)) {
    level_indices <- which(data[[outcome_col]] == level)
    original_size <- length(level_indices)
    target_size <- max(original_size, 10)
    sampled_indices <- sample(level_indices, size = target_size, replace = TRUE)
    bootstrap_indices <- c(bootstrap_indices, sampled_indices)
    }
  return(data[bootstrap_indices, ])
  }


### Consistency interpolation
apply_consistent_imputation <- function(new_data, original_mice_obj, m = 5) {
  original_method <- original_mice_obj$method
  original_pred_matrix <- original_mice_obj$predictorMatrix
  new_imp <- mice(new_data,
                   m = m,
                   method = original_method,
                   predictorMatrix = original_pred_matrix,
                   printFlag = FALSE,
                   seed = sample(1:10000, 1))
  return(new_imp)
  }


### Calibration parameter extraction
evaluate_calibration_parameters <- function(pred_results) {
  calibration_params <- list()
  original_cal_stats <- calculate_calibration_stats(pred_results$prob_matrix, pred_results$outcomes)
  for (class_idx in 0:2) {
    class_key <- paste0("Outcome_", class_idx)
    if (class_key %in% names(original_cal_stats)) {
      calibration_params[[paste0("original_slope_", class_idx + 1)]] <- original_cal_stats[[class_key]]$slope
      calibration_params[[paste0("original_intercept_", class_idx + 1)]] <- original_cal_stats[[class_key]]$intercept
    } else {
      calibration_params[[paste0("original_slope_", class_idx + 1)]] <- NA
      calibration_params[[paste0("original_intercept_", class_idx + 1)]] <- NA
      }
    }
  return(calibration_params)
  }


### Format seconds as HH:MM:SS for progress reporting (Logic 2 / 3)
format_duration <- function(seconds) {
  seconds <- max(0, seconds)
  h <- floor(seconds / 3600)
  m <- floor((seconds %% 3600) / 60)
  s <- floor(seconds %% 60)
  sprintf("%02d:%02d:%02d", h, m, s)
  }


### Silently run an expression, discarding its console output (Logic 2 / 3)
capture_quiet <- function(expr) {
  invisible(utils::capture.output(result <- expr))
  result
  }


### Weighted multinomial regression fitting (Logic 1: fixed 6-variable formula)
fit_weighted_multinomial_L1 <- function(mice_obj, class_weights = NULL) {
  if (is.null(class_weights)) {
    stacked_data <- complete(mice_obj, action = "long", include = FALSE)
    outcome_counts <- table(stacked_data$Outcome)
    class_weights <- sum(outcome_counts) / (length(outcome_counts) * outcome_counts)
    # Clean up temporary data immediately
    rm(stacked_data)
    gc(verbose = FALSE)
    }
  # Fit weighted polynomial logistic regression model
  weighted_model <- with(mice_obj, {
    current_data <- data.frame(
      Outcome = Outcome,
      Age = Age,
      Smoking = Smoking,
      Hypertension = Hypertension,
      CEA = CEA,
      GFR = GFR,
      NEU = NEU
      )
    weights <- rep(1, nrow(current_data))
    for (level in names(class_weights)) {
      weights[current_data$Outcome == level] <- class_weights[level]
      }
    multinom(Outcome ~ Age + Smoking + Hypertension + CEA + GFR + NEU,
             weights = weights,
             model = FALSE,
             trace = FALSE,
             maxit = 1000)
    })
  # Clean memory
  gc(verbose = FALSE)
  return(weighted_model)
  }


### Get model predictions (Logic 1: fixed 6-variable formula)
get_model_predictions_L1 <- function(mice_obj, model_obj) {
  ## Get pooled results
  pooled_results <- pool(model_obj)
  pooled_sum <- summary(pooled_results)
  n_vars <- 7
  n_outcomes <- 2
  pooled_sum <- pooled_sum[1:(n_outcomes * n_vars), ]
  pooled_sum$outcome_level <- rep(1:n_outcomes, each = n_vars)
  pooled_sum$comparison <- rep(c("Outcome2_vs_Outcome1", "Outcome3_vs_Outcome1"), each = n_vars)

  ## Extract coefficients
  coeffs_cat2 <- pooled_sum %>%
    filter(comparison == "Outcome2_vs_Outcome1") %>%
    select(term, estimate)
  coeffs_cat3 <- pooled_sum %>%
    filter(comparison == "Outcome3_vs_Outcome1") %>%
    select(term, estimate)

  ## Build design matrix
  stacked_data <- complete(mice_obj, action = "long", include = FALSE)
  form <- as.formula(Outcome ~ Age + Smoking + Hypertension + CEA + GFR + NEU)
  design_mat <- model.matrix(form, data = stacked_data)
  # Calculate LP
  linear_pred_2 <- as.numeric(cbind(1, design_mat[, coeffs_cat2$term[-1]]) %*% coeffs_cat2$estimate)
  linear_pred_3 <- as.numeric(cbind(1, design_mat[, coeffs_cat3$term[-1]]) %*% coeffs_cat3$estimate)
  # Calculate probabilities
  pred_results <- stacked_data %>%
    filter(.imp != 0) %>%
    mutate(
      lp_cat2 = linear_pred_2,
      lp_cat3 = linear_pred_3
      ) %>%
    bind_cols(calculate_multinomial_probs(linear_pred_2, linear_pred_3))
  # Calculate individual-level means
  prob_and_lp_means <- pred_results %>%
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
  # Create probability matrix
  prob_matrix <- prob_and_lp_means %>%
    select(prob_avg_cat1, prob_avg_cat2, prob_avg_cat3) %>%
    as.matrix()

  return(list(
    individual_data = prob_and_lp_means,
    prob_matrix = prob_matrix,
    outcomes = prob_and_lp_means$Outcome
    ))
  }


### Evaluate comprehensive performance (Logic 1: fixed 6-variable formula)
evaluate_comprehensive_performance_L1 <- function(mice_obj, model_obj) {
  ## Get prediction results
  pred_results <- get_model_predictions_L1(mice_obj, model_obj)

  performance_metrics <- list()
  ## Calculate PDI
  tryCatch({
    pdi_result <- calculate_pdi_3cat(pred_results$outcomes, pred_results$prob_matrix)
    performance_metrics$pdi <- pdi_result$pdi_mean
    }, error = function(e) {
      performance_metrics$pdi <- NA
      })

  ## Calculate C-statistics
  prob_mean_cat2 <- pred_results$individual_data %>%
    select(.id, Outcome, prob_avg_cat2) %>%
    rename(prob_avg = prob_avg_cat2)
  prob_mean_cat3 <- pred_results$individual_data %>%
    select(.id, Outcome, prob_avg_cat3) %>%
    rename(prob_avg = prob_avg_cat3)
  tryCatch({
    sink(tempfile())
    cstat_result_2vs1 <- calculate_cstat(prob_mean_cat2, 2, "Submodel 1")
    sink()
    performance_metrics$cstat_2vs1 <- as.numeric(cstat_result_2vs1$auc)
    }, error = function(e) {
      sink()
      performance_metrics$cstat_2vs1 <- NA
      })
  tryCatch({
    sink(tempfile())
    cstat_result_3vs1 <- calculate_cstat(prob_mean_cat3, 1, "Submodel 2")
    sink()
    performance_metrics$cstat_3vs1 <- as.numeric(cstat_result_3vs1$auc)
    }, error = function(e) {
      sink()
      performance_metrics$cstat_3vs1 <- NA
      })

  ## Calculate nagelkerke R2
  tryCatch({
    sink(tempfile())
    r2_result <- calculate_nagelkerke_r2(pred_results$individual_data)
    sink()
    performance_metrics$nagelkerke_r2 <- r2_result$nagelkerke
    }, error = function(e) {
      sink()
      performance_metrics$nagelkerke_r2 <- NA
      })

  ## Calculate brier Score
  tryCatch({
    brier_result <- calculate_brier(pred_results$prob_matrix, pred_results$outcomes)
    performance_metrics$brier_score <- brier_result$overall_brier
    }, error = function(e) {
      performance_metrics$brier_score <- NA
      })

  ## Calibration parameters evaluation
  calibration_metrics <- evaluate_calibration_parameters(pred_results)

  ## Combine all metrics
  all_metrics <- c(performance_metrics, calibration_metrics)

  return(list(
    metrics = all_metrics,
    pred_results = pred_results
    ))
  }


### Main bootstrap analysis (Logic 1: refit-only, fixed 6-variable model)
bootstrap_optimism_analysis_L1 <- function(original_data, original_mice, B) {
  cat("\n=== Performing bootstrap optimism assessment analysis (Logic 1) ===\n")
  cat(sprintf("Number of Bootstrap iterations: %d\n", B))

  ## Calculate class weights for the original data
  stacked_data <- complete(original_mice, action = "long", include = FALSE)
  outcome_counts <- table(stacked_data$Outcome)
  class_weights <- sum(outcome_counts) / (length(outcome_counts) * outcome_counts)
  cat("Original data class distribution:\n")
  print(outcome_counts)
  cat("Outcome weights:\n")
  print(round(class_weights, 3))

  ##################################
  # Evaluate original data performance
  ##################################
  cat("\n=== Evaluating original data performance ===\n")
  original_model <- fit_weighted_multinomial_L1(original_mice, class_weights)
  original_performance <- evaluate_comprehensive_performance_L1(original_mice, original_model)
  cat("Original data performance metrics:\n")
  cat(sprintf("  PDI: %.4f\n", original_performance$metrics$pdi))
  cat(sprintf("  C-stat (2vs1): %.4f\n", original_performance$metrics$cstat_2vs1))
  cat(sprintf("  C-stat (3vs1): %.4f\n", original_performance$metrics$cstat_3vs1))
  cat(sprintf("  Nagelkerke R2: %.4f\n", original_performance$metrics$nagelkerke_r2))
  cat(sprintf("  Brier Score: %.4f\n", original_performance$metrics$brier_score))

  ##################################
  # Bootstrap loop
  ##################################
  cat("\n=== Starting bootstrap sampling ===\n")

  ## Initialize results storage
  bootstrap_results <- data.frame(
    iteration = 1:B,
    pdi = rep(NA, B),
    cstat_2vs1 = rep(NA, B),
    cstat_3vs1 = rep(NA, B),
    nagelkerke_r2 = rep(NA, B),
    brier_score = rep(NA, B),
    original_slope_1 = rep(NA, B),
    original_intercept_1 = rep(NA, B),
    original_slope_2 = rep(NA, B),
    original_intercept_2 = rep(NA, B),
    original_slope_3 = rep(NA, B),
    original_intercept_3 = rep(NA, B),
    success = rep(FALSE, B)
    )
  successful_iterations <- 0
  for (b in 1:B) {
    if (b %% 50 == 0) {
      progress_pct <- round(100 * b / B, 1)
      progress_bar <- paste(rep("#", floor(progress_pct / 2)), collapse = "")
      progress_space <- paste(rep(" ", 50 - floor(progress_pct / 2)), collapse = "")
      cat(sprintf("\rProgress: %d/%d [%s%s] %.1f%% (Successful: %d, Success Rate: %.1f%%)",
                  b, B, progress_bar, progress_space, progress_pct,
                  successful_iterations, 100 * successful_iterations / max(1, b - 1)))
      if (b == B) cat("\n")
      }
    tryCatch({
      # Stratified Bootstrap sampling
      boot_data <- stratified_bootstrap_protected(original_data, "Outcome")
      # Check the sampled data
      boot_table <- table(boot_data$Outcome)
      if (any(boot_table < 5)) {
        stop(paste("Insufficient sample size for some classes:", paste(boot_table, collapse = ", ")))
        }
      # Apply consistent imputation
      boot_mice <- apply_consistent_imputation(boot_data, original_mice, m = 5)
      # Check if imputation was successful
      if (is.null(boot_mice) || boot_mice$m == 0) {
        stop("Imputation failed")
        }
      # Fit weighted model
      boot_model <- fit_weighted_multinomial_L1(boot_mice, class_weights)
      # Check if model fitting was successful
      if (is.null(boot_model) || length(boot_model$analyses) == 0) {
        stop("Model fitting failed")
        }
      # Evaluate performance
      boot_performance <- evaluate_comprehensive_performance_L1(boot_mice, boot_model)
      # Check if performance evaluation was successful
      if (is.null(boot_performance) || is.null(boot_performance$metrics)) {
        stop("Performance evaluation failed")
        }

      ## Store all results
      bootstrap_results[b, "pdi"] <- boot_performance$metrics$pdi
      bootstrap_results[b, "cstat_2vs1"] <- boot_performance$metrics$cstat_2vs1
      bootstrap_results[b, "cstat_3vs1"] <- boot_performance$metrics$cstat_3vs1
      bootstrap_results[b, "nagelkerke_r2"] <- boot_performance$metrics$nagelkerke_r2
      bootstrap_results[b, "brier_score"] <- boot_performance$metrics$brier_score
      bootstrap_results[b, "original_slope_1"] <- boot_performance$metrics$original_slope_1
      bootstrap_results[b, "original_intercept_1"] <- boot_performance$metrics$original_intercept_1
      bootstrap_results[b, "original_slope_2"] <- boot_performance$metrics$original_slope_2
      bootstrap_results[b, "original_intercept_2"] <- boot_performance$metrics$original_intercept_2
      bootstrap_results[b, "original_slope_3"] <- boot_performance$metrics$original_slope_3
      bootstrap_results[b, "original_intercept_3"] <- boot_performance$metrics$original_intercept_3
      bootstrap_results[b, "success"] <- TRUE
      successful_iterations <- successful_iterations + 1
      }, error = function(e) {
        if (b <= 10) {  # Report detailed information for the first 10 failures
          cat(sprintf("Bootstrap %d failed: %s\n", b, as.character(e$message)))
          }
      })
    }
  success_rate <- successful_iterations / B
  cat(sprintf("\nBootstrap completed.\n"))
  cat(sprintf("Overall success rate: %d/%d (%.1f%%)\n", successful_iterations, B, 100 * success_rate))

  ##################################
  # Calculate optimism and corrected performance
  ##################################
  cat("\n=== Calculating optimism ===\n")

  valid_results <- bootstrap_results[bootstrap_results$success, ]
  original_cal_params <- evaluate_calibration_parameters(original_performance$pred_results)

  ## Create summary table
  metrics_summary <- data.frame(
    Metric = c("PDI", "C-stat (2vs1)", "C-stat (3vs1)", "Nagelkerke R2", "Brier Score",
               "Cal Slope (Class 1)", "Cal Intercept (Class 1)",
               "Cal Slope (Class 2)", "Cal Intercept (Class 2)",
               "Cal Slope (Class 3)", "Cal Intercept (Class 3)"),
    Original = c(
      original_performance$metrics$pdi,
      original_performance$metrics$cstat_2vs1,
      original_performance$metrics$cstat_3vs1,
      original_performance$metrics$nagelkerke_r2,
      original_performance$metrics$brier_score,
      original_cal_params$original_slope_1,
      original_cal_params$original_intercept_1,
      original_cal_params$original_slope_2,
      original_cal_params$original_intercept_2,
      original_cal_params$original_slope_3,
      original_cal_params$original_intercept_3
      ),
    Bootstrap_Mean = c(
      mean(valid_results$pdi, na.rm = TRUE),
      mean(valid_results$cstat_2vs1, na.rm = TRUE),
      mean(valid_results$cstat_3vs1, na.rm = TRUE),
      mean(valid_results$nagelkerke_r2, na.rm = TRUE),
      mean(valid_results$brier_score, na.rm = TRUE),
      mean(valid_results$original_slope_1, na.rm = TRUE),
      mean(valid_results$original_intercept_1, na.rm = TRUE),
      mean(valid_results$original_slope_2, na.rm = TRUE),
      mean(valid_results$original_intercept_2, na.rm = TRUE),
      mean(valid_results$original_slope_3, na.rm = TRUE),
      mean(valid_results$original_intercept_3, na.rm = TRUE)
      ),
    stringsAsFactors = FALSE
    )

  # Calculate optimism
  metrics_summary$Optimism <- metrics_summary$Bootstrap_Mean - metrics_summary$Original
  # Calculate corrected performance
  metrics_summary$Corrected <- metrics_summary$Original - metrics_summary$Optimism
  # Special handling for Brier Score
  brier_index <- which(metrics_summary$Metric == "Brier Score")
  if (length(brier_index) > 0) {
    if (metrics_summary$Optimism[brier_index] > 0) {
      metrics_summary$Corrected[brier_index] <- metrics_summary$Original[brier_index] + abs(metrics_summary$Optimism[brier_index])
    }
  }

  return(list(
    logic = "L1_original",
    original_metrics = c(original_performance$metrics, original_cal_params),
    bootstrap_results = bootstrap_results,
    valid_results = valid_results,
    metrics_summary = metrics_summary,
    success_rate = success_rate,
    sample_sizes = list(
      original = nrow(original_data),
      bootstrap_mean = nrow(original_data)
      )
    ))
  }


### Result reporting function
report_bootstrap_results_L1 <- function(bootstrap_analysis) {
  cat("\n", paste(rep("=", 80), collapse = ""), "\n")
  cat("Final report of bootstrap optimism assessment (Logic 1)\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")

  cat(sprintf("\nBootstrap Settings:\n"))
  cat(sprintf("  Total bootstrap iterations: %d\n", nrow(bootstrap_analysis$bootstrap_results)))
  cat(sprintf("  Successful iterations: %d\n", nrow(bootstrap_analysis$valid_results)))
  cat(sprintf("  Success rate: %.1f%%\n", 100 * bootstrap_analysis$success_rate))

  cat(sprintf("\n=== Discrimination performance metrics comparison ===\n"))
  summary_table <- bootstrap_analysis$metrics_summary
  perf_table <- summary_table[1:5, ]
  cat(sprintf("%-20s %10s %10s %10s %10s\n", "Metric", "Original", "Bootstrap", "Optimism", "Corrected"))
  cat(paste(rep("-", 70), collapse = ""), "\n")
  for (i in 1:nrow(perf_table)) {
    cat(sprintf("%-20s %10.4f %10.4f %10.4f %10.4f\n",
                perf_table$Metric[i], perf_table$Original[i], perf_table$Bootstrap_Mean[i],
                perf_table$Optimism[i], perf_table$Corrected[i]))
    }

  cat(sprintf("\n=== Calibration parameters comparison ===\n"))
  cal_table <- summary_table[6:11, ]
  cat(sprintf("%-25s %10s %10s %10s %10s\n", "Calibration Parameter", "Original", "Bootstrap", "Optimism", "Corrected"))
  cat(paste(rep("-", 75), collapse = ""), "\n")
  for (i in 1:nrow(cal_table)) {
    if (!is.na(cal_table$Original[i])) {
      cat(sprintf("%-25s %10.4f %10.4f %10.4f %10.4f\n",
                  cal_table$Metric[i], cal_table$Original[i], cal_table$Bootstrap_Mean[i],
                  cal_table$Optimism[i], cal_table$Corrected[i]))
      } else {
        cat(sprintf("%-25s %10s %10s %10s %10s\n", cal_table$Metric[i], "NA", "NA", "NA", "NA"))
      }
    }

  cat(sprintf("\n=== Bootstrap 95%% confidence intervals ===\n"))
  valid_data <- bootstrap_analysis$valid_results
  cat("Discrimination metrics:\n")
  perf_metrics <- c("pdi", "cstat_2vs1", "cstat_3vs1", "nagelkerke_r2", "brier_score")
  perf_names <- c("PDI", "C-stat (2vs1)", "C-stat (3vs1)", "Nagelkerke R2", "Brier Score")
  for (i in 1:length(perf_metrics)) {
    metric_data <- valid_data[[perf_metrics[i]]]
    if (any(!is.na(metric_data))) {
      cat(sprintf("%-20s [%.4f, %.4f]\n", perf_names[i],
                  quantile(metric_data, 0.025, na.rm = TRUE), quantile(metric_data, 0.975, na.rm = TRUE)))
      }
    }
  cat("\nCalibration parameters:\n")
  cal_metrics <- c("original_slope_1", "original_intercept_1",
                    "original_slope_2", "original_intercept_2",
                    "original_slope_3", "original_intercept_3")
  cal_names <- c("Cal Slope (Class 1)", "Cal Intercept (Class 1)",
                 "Cal Slope (Class 2)", "Cal Intercept (Class 2)",
                 "Cal Slope (Class 3)", "Cal Intercept (Class 3)")
  for (i in 1:length(cal_metrics)) {
    metric_data <- valid_data[[cal_metrics[i]]]
    if (any(!is.na(metric_data))) {
      cat(sprintf("%-25s [%.4f, %.4f]\n", cal_names[i],
                  quantile(metric_data, 0.025, na.rm = TRUE), quantile(metric_data, 0.975, na.rm = TRUE)))
      }
    }
  cat("\n", paste(rep("=", 80), collapse = ""), "\n")
  cat("Notes:\n")
  cat("- Optimism = Bootstrap Mean - Original\n")
  cat("- Corrected = Original - Optimism (Special handling for Brier Score)\n")
  cat("- Calibration Parameters: A slope close to 1.0 and an intercept close to 0.0 indicate good calibration\n")
  cat(paste(rep("-", 70), collapse = ""), "\n")
  }


### Logic 1 entry point
run_logic1_original <- function(original_data, original_mice, B = 1000) {
  results <- bootstrap_optimism_analysis_L1(original_data = original_data, original_mice = original_mice, B = B)
  report_bootstrap_results_L1(results)
  return(results)
  }



# FULL-PIPELINE ENGINE - shared by Logic 2 (pilot) and Logic 3 (final)
# ==============================================================================
### GENERALIZED weighted multinomial fitting - accepts an arbitrary predictor
# vector (`vars`) instead of a hard-coded 6-variable formula, so it works
# for whatever predictor set each bootstrap resample happens to select.
fit_weighted_multinomial_full <- function(mice_obj, class_weights, vars) {
  form <- as.formula(paste("Outcome ~", paste(vars, collapse = " + ")))
  weighted_model <- with(mice_obj, {
    weights <- rep(1, length(Outcome))
    for (level in names(class_weights)) {
      weights[Outcome == level] <- class_weights[level]
      }
    environment(form) <- environment()
    multinom(form, weights = weights, model = FALSE, trace = FALSE, maxit = 1000)
    })
  gc(verbose = FALSE)
  return(weighted_model)
  }


### GENERALIZED prediction extraction (takes `vars`)
get_model_predictions_full <- function(mice_obj, model_obj, vars) {
  pooled_results <- pool(model_obj)
  pooled_sum <- summary(pooled_results)
  n_vars <- length(vars) + 1L   # + intercept
  n_outcomes <- 2
  pooled_sum <- pooled_sum[1:(n_outcomes * n_vars), ]
  pooled_sum$outcome_level <- rep(1:n_outcomes, each = n_vars)
  pooled_sum$comparison <- rep(c("Outcome2_vs_Outcome1", "Outcome3_vs_Outcome1"), each = n_vars)

  coeffs_cat2 <- pooled_sum %>%
    filter(comparison == "Outcome2_vs_Outcome1") %>%
    select(term, estimate)
  coeffs_cat3 <- pooled_sum %>%
    filter(comparison == "Outcome3_vs_Outcome1") %>%
    select(term, estimate)

  stacked_data <- complete(mice_obj, action = "long", include = FALSE)
  form <- as.formula(paste("Outcome ~", paste(vars, collapse = " + ")))
  design_mat <- model.matrix(form, data = stacked_data)

  linear_pred_2 <- as.numeric(cbind(1, design_mat[, coeffs_cat2$term[-1]]) %*% coeffs_cat2$estimate)
  linear_pred_3 <- as.numeric(cbind(1, design_mat[, coeffs_cat3$term[-1]]) %*% coeffs_cat3$estimate)

  pred_results <- stacked_data %>%
    filter(.imp != 0) %>%
    mutate(lp_cat2 = linear_pred_2, lp_cat3 = linear_pred_3) %>%
    bind_cols(calculate_multinomial_probs(linear_pred_2, linear_pred_3))

  prob_and_lp_means <- pred_results %>%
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

  prob_matrix <- prob_and_lp_means %>%
    select(prob_avg_cat1, prob_avg_cat2, prob_avg_cat3) %>%
    as.matrix()

  return(list(
    individual_data = prob_and_lp_means,
    prob_matrix = prob_matrix,
    outcomes = prob_and_lp_means$Outcome
    ))
  }


### GENERALIZED comprehensive performance evaluation (takes `vars`)
evaluate_comprehensive_performance_full <- function(mice_obj, model_obj, vars) {
  pred_results <- get_model_predictions_full(mice_obj, model_obj, vars)
  performance_metrics <- list()

  tryCatch({
    pdi_result <- calculate_pdi_3cat(pred_results$outcomes, pred_results$prob_matrix)
    performance_metrics$pdi <- pdi_result$pdi_mean
    }, error = function(e) performance_metrics$pdi <<- NA)

  prob_mean_cat2 <- pred_results$individual_data %>%
    select(.id, Outcome, prob_avg_cat2) %>% rename(prob_avg = prob_avg_cat2)
  prob_mean_cat3 <- pred_results$individual_data %>%
    select(.id, Outcome, prob_avg_cat3) %>% rename(prob_avg = prob_avg_cat3)

  tryCatch({
    sink(tempfile())
    cstat_result_2vs1 <- calculate_cstat(prob_mean_cat2, 2, "Submodel 1")
    sink()
    performance_metrics$cstat_2vs1 <- as.numeric(cstat_result_2vs1$auc)
    }, error = function(e) { sink(); performance_metrics$cstat_2vs1 <<- NA })

  tryCatch({
    sink(tempfile())
    cstat_result_3vs1 <- calculate_cstat(prob_mean_cat3, 1, "Submodel 2")
    sink()
    performance_metrics$cstat_3vs1 <- as.numeric(cstat_result_3vs1$auc)
    }, error = function(e) { sink(); performance_metrics$cstat_3vs1 <<- NA })

  tryCatch({
    sink(tempfile())
    r2_result <- calculate_nagelkerke_r2(pred_results$individual_data)
    sink()
    performance_metrics$nagelkerke_r2 <- r2_result$nagelkerke
    }, error = function(e) { sink(); performance_metrics$nagelkerke_r2 <<- NA })

  tryCatch({
    brier_result <- calculate_brier(pred_results$prob_matrix, pred_results$outcomes)
    performance_metrics$brier_score <- brier_result$overall_brier
    }, error = function(e) performance_metrics$brier_score <<- NA)

  calibration_metrics <- evaluate_calibration_parameters(pred_results)
  all_metrics <- c(performance_metrics, calibration_metrics)

  return(list(metrics = all_metrics, pred_results = pred_results))
}


### Single "full pipeline" bootstrap iteration
run_full_pipeline_bootstrap_iteration <- function(original_raw_data, class_weights,
                                                    m = 5, p_threshold = 0.05,
                                                    max_vars = 6, lasso_alpha = 1,
                                                    cv_folds = 10) {
  boot_data <- stratified_bootstrap_protected(original_raw_data, "Outcome")
  boot_table <- table(boot_data$Outcome)
  if (any(boot_table < 5)) {
    stop(paste("Insufficient sample size for some classes:", paste(boot_table, collapse = ", ")))
    }

  # Re-run Step 1 (univariate screening + imputation) and Step 2 (LASSO +
  # stepwise) on this bootstrap sample. Console output from these functions
  # is suppressed to keep the progress bar readable.
  step1_boot <- suppressWarnings(capture_quiet(
    step1_robust_imputation_screening(boot_data, m = m, p_threshold = p_threshold)
    ))
  step2_boot <- suppressWarnings(capture_quiet(
    step2_advanced_selection(step1_boot, max_vars = max_vars,
                              lasso_alpha = lasso_alpha, cv_folds = cv_folds)
    ))

  vars_boot <- step2_boot$final_vars
  if (length(vars_boot) == 0) stop("No variables selected in this bootstrap sample")

  boot_mice <- step1_boot$imputed_data
  boot_model <- fit_weighted_multinomial_full(boot_mice, class_weights, vars_boot)
  boot_performance <- evaluate_comprehensive_performance_full(boot_mice, boot_model, vars_boot)

  list(performance = boot_performance, vars = vars_boot)
  }


### MAIN full-pipeline bootstrap analysis (shared engine for Logic 2 / Logic 3)
bootstrap_optimism_analysis_full <- function(original_data, original_mice, B,
                                              run_label = "full pipeline",
                                              max_vars = 6, lasso_alpha = 1, cv_folds = 10,
                                              m = 5, p_threshold = 0.05) {
  cat(sprintf("\n=== Bootstrap optimism assessment (%s) ===\n", run_label))
  cat(sprintf("Number of Bootstrap iterations: %d\n", B))

  # Class weights are fixed from the ORIGINAL data
  stacked_data <- complete(original_mice, action = "long", include = FALSE)
  outcome_counts <- table(stacked_data$Outcome)
  class_weights <- sum(outcome_counts) / (length(outcome_counts) * outcome_counts)
  cat("Original data class distribution:\n"); print(outcome_counts)
  cat("Outcome weights:\n"); print(round(class_weights, 3))

  # The optimism reported here is directly comparable to Logic 1's numbers.
  fixed_vars <- c("Age", "Smoking", "Hypertension", "CEA", "GFR", "NEU")

  cat("\n=== Evaluating original (apparent) performance ===\n")
  original_model <- fit_weighted_multinomial_full(original_mice, class_weights, fixed_vars)
  original_performance <- evaluate_comprehensive_performance_full(original_mice, original_model, fixed_vars)
  cat(sprintf("  PDI: %.4f | C-stat(2v1): %.4f | C-stat(3v1): %.4f | R2: %.4f | Brier: %.4f\n",
              original_performance$metrics$pdi, original_performance$metrics$cstat_2vs1,
              original_performance$metrics$cstat_3vs1, original_performance$metrics$nagelkerke_r2,
              original_performance$metrics$brier_score))

  bootstrap_results <- data.frame(
    iteration = 1:B,
    pdi = NA_real_, cstat_2vs1 = NA_real_, cstat_3vs1 = NA_real_,
    nagelkerke_r2 = NA_real_, brier_score = NA_real_,
    original_slope_1 = NA_real_, original_intercept_1 = NA_real_,
    original_slope_2 = NA_real_, original_intercept_2 = NA_real_,
    original_slope_3 = NA_real_, original_intercept_3 = NA_real_,
    n_vars_selected = NA_integer_,
    success = FALSE
    )
  selected_vars_log <- vector("list", B)

  successful_iterations <- 0
  start_time <- Sys.time()

  cat("\n=== Starting bootstrap sampling ===\n")
  for (b in 1:B) {
    set.seed(1000 + b)
    tryCatch({
      iter_result <- run_full_pipeline_bootstrap_iteration(
        original_data, class_weights, m = m, p_threshold = p_threshold,
        max_vars = max_vars, lasso_alpha = lasso_alpha, cv_folds = cv_folds
        )
      boot_performance <- iter_result$performance
      n_sel <- length(iter_result$vars)
      vars_sel <- iter_result$vars

      bootstrap_results[b, "pdi"] <- boot_performance$metrics$pdi
      bootstrap_results[b, "cstat_2vs1"] <- boot_performance$metrics$cstat_2vs1
      bootstrap_results[b, "cstat_3vs1"] <- boot_performance$metrics$cstat_3vs1
      bootstrap_results[b, "nagelkerke_r2"] <- boot_performance$metrics$nagelkerke_r2
      bootstrap_results[b, "brier_score"] <- boot_performance$metrics$brier_score
      bootstrap_results[b, "original_slope_1"] <- boot_performance$metrics$original_slope_1
      bootstrap_results[b, "original_intercept_1"] <- boot_performance$metrics$original_intercept_1
      bootstrap_results[b, "original_slope_2"] <- boot_performance$metrics$original_slope_2
      bootstrap_results[b, "original_intercept_2"] <- boot_performance$metrics$original_intercept_2
      bootstrap_results[b, "original_slope_3"] <- boot_performance$metrics$original_slope_3
      bootstrap_results[b, "original_intercept_3"] <- boot_performance$metrics$original_intercept_3
      bootstrap_results[b, "n_vars_selected"] <- n_sel
      bootstrap_results[b, "success"] <- TRUE
      selected_vars_log[[b]] <- vars_sel
      successful_iterations <- successful_iterations + 1
      }, error = function(e) {
        if (b <= 10) cat(sprintf("\nBootstrap %d failed: %s\n", b, conditionMessage(e)))
        })

    # Progress bar + cumulative elapsed time, updated every 5 iterations
    if (b %% 5 == 0 || b == B) {
      elapsed_sec <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
      avg_per_iter <- elapsed_sec / b
      remaining_sec <- avg_per_iter * (B - b)
      pct <- 100 * b / B
      bar_len <- 30
      filled <- floor(bar_len * b / B)
      bar <- paste0("[", strrep("=", filled), strrep(" ", bar_len - filled), "]")
      cat(sprintf("\r%s %d/%d (%.1f%%) | elapsed %s | ETA %s | ok %d/%d   ",
                  bar, b, B, pct,
                  format_duration(elapsed_sec),
                  format_duration(remaining_sec),
                  successful_iterations, b))
      if (b == B) cat("\n")
      }
    }

  total_elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  cat(sprintf("\nBootstrap completed in %s (%s).\n", format_duration(total_elapsed), run_label))

  success_rate <- successful_iterations / B
  cat(sprintf("Overall success rate: %d/%d (%.1f%%)\n", successful_iterations, B, 100 * success_rate))

  valid_results <- bootstrap_results[bootstrap_results$success, ]
  original_cal_params <- evaluate_calibration_parameters(original_performance$pred_results)

  metrics_summary <- data.frame(
    Metric = c("PDI", "C-stat (2vs1)", "C-stat (3vs1)", "Nagelkerke R2", "Brier Score",
               "Cal Slope (Class 1)", "Cal Intercept (Class 1)",
               "Cal Slope (Class 2)", "Cal Intercept (Class 2)",
               "Cal Slope (Class 3)", "Cal Intercept (Class 3)"),
    Original = c(
      original_performance$metrics$pdi, original_performance$metrics$cstat_2vs1,
      original_performance$metrics$cstat_3vs1, original_performance$metrics$nagelkerke_r2,
      original_performance$metrics$brier_score,
      original_cal_params$original_slope_1, original_cal_params$original_intercept_1,
      original_cal_params$original_slope_2, original_cal_params$original_intercept_2,
      original_cal_params$original_slope_3, original_cal_params$original_intercept_3
      ),
    Bootstrap_Mean = c(
      mean(valid_results$pdi, na.rm = TRUE), mean(valid_results$cstat_2vs1, na.rm = TRUE),
      mean(valid_results$cstat_3vs1, na.rm = TRUE), mean(valid_results$nagelkerke_r2, na.rm = TRUE),
      mean(valid_results$brier_score, na.rm = TRUE),
      mean(valid_results$original_slope_1, na.rm = TRUE), mean(valid_results$original_intercept_1, na.rm = TRUE),
      mean(valid_results$original_slope_2, na.rm = TRUE), mean(valid_results$original_intercept_2, na.rm = TRUE),
      mean(valid_results$original_slope_3, na.rm = TRUE), mean(valid_results$original_intercept_3, na.rm = TRUE)
      ),
    stringsAsFactors = FALSE
    )
  metrics_summary$Optimism <- metrics_summary$Bootstrap_Mean - metrics_summary$Original
  metrics_summary$Corrected <- metrics_summary$Original - metrics_summary$Optimism
  brier_index <- which(metrics_summary$Metric == "Brier Score")
  if (length(brier_index) > 0 && metrics_summary$Optimism[brier_index] > 0) {
    metrics_summary$Corrected[brier_index] <- metrics_summary$Original[brier_index] + abs(metrics_summary$Optimism[brier_index])
    }

  # Variable selection stability across bootstrap resamples
  all_selected <- unlist(selected_vars_log[bootstrap_results$success])
  variable_stability <- NULL
  if (length(all_selected) > 0) {
    freq_table <- table(all_selected)
    variable_stability <- data.frame(
      Variable = names(freq_table),
      Selection_Count = as.integer(freq_table),
      Selection_Frequency = round(as.integer(freq_table) / successful_iterations, 3),
      stringsAsFactors = FALSE
      )
    variable_stability <- variable_stability[order(-variable_stability$Selection_Count), ]
    cat("\n=== Variable selection frequency across bootstrap resamples ===\n")
    print(variable_stability, row.names = FALSE)
    }

  return(list(
    logic = run_label,
    original_metrics = c(original_performance$metrics, original_cal_params),
    bootstrap_results = bootstrap_results,
    valid_results = valid_results,
    metrics_summary = metrics_summary,
    variable_stability = variable_stability,
    success_rate = success_rate,
    total_elapsed_sec = total_elapsed,
    sample_sizes = list(original = nrow(original_data), bootstrap_mean = nrow(original_data))
    ))
  }


### Result reporting function (full pipeline; adds runtime + variable-stability table)
report_bootstrap_results_full <- function(bootstrap_analysis) {
  cat("\n", paste(rep("=", 80), collapse = ""), "\n")
  cat(sprintf("Final report of bootstrap optimism assessment (%s)\n", bootstrap_analysis$logic))
  cat(paste(rep("=", 80), collapse = ""), "\n")

  cat(sprintf("\nBootstrap Settings:\n"))
  cat(sprintf("  Total bootstrap iterations: %d\n", nrow(bootstrap_analysis$bootstrap_results)))
  cat(sprintf("  Successful iterations: %d\n", nrow(bootstrap_analysis$valid_results)))
  cat(sprintf("  Success rate: %.1f%%\n", 100 * bootstrap_analysis$success_rate))
  cat(sprintf("  Total runtime: %s\n", format_duration(bootstrap_analysis$total_elapsed_sec)))

  cat(sprintf("\n=== Discrimination performance metrics comparison ===\n"))
  summary_table <- bootstrap_analysis$metrics_summary
  perf_table <- summary_table[1:5, ]
  cat(sprintf("%-20s %10s %10s %10s %10s\n", "Metric", "Original", "Bootstrap", "Optimism", "Corrected"))
  cat(paste(rep("-", 70), collapse = ""), "\n")
  for (i in 1:nrow(perf_table)) {
    cat(sprintf("%-20s %10.4f %10.4f %10.4f %10.4f\n",
                perf_table$Metric[i], perf_table$Original[i], perf_table$Bootstrap_Mean[i],
                perf_table$Optimism[i], perf_table$Corrected[i]))
    }

  cat(sprintf("\n=== Calibration parameters comparison ===\n"))
  cal_table <- summary_table[6:11, ]
  cat(sprintf("%-25s %10s %10s %10s %10s\n", "Calibration Parameter", "Original", "Bootstrap", "Optimism", "Corrected"))
  cat(paste(rep("-", 75), collapse = ""), "\n")
  for (i in 1:nrow(cal_table)) {
    if (!is.na(cal_table$Original[i])) {
      cat(sprintf("%-25s %10.4f %10.4f %10.4f %10.4f\n",
                  cal_table$Metric[i], cal_table$Original[i], cal_table$Bootstrap_Mean[i],
                  cal_table$Optimism[i], cal_table$Corrected[i]))
      } else {
        cat(sprintf("%-25s %10s %10s %10s %10s\n", cal_table$Metric[i], "NA", "NA", "NA", "NA"))
      }
    }

  cat(sprintf("\n=== Bootstrap 95%% confidence intervals ===\n"))
  valid_data <- bootstrap_analysis$valid_results
  perf_metrics <- c("pdi", "cstat_2vs1", "cstat_3vs1", "nagelkerke_r2", "brier_score")
  perf_names <- c("PDI", "C-stat (2vs1)", "C-stat (3vs1)", "Nagelkerke R2", "Brier Score")
  cat("Discrimination metrics:\n")
  for (i in seq_along(perf_metrics)) {
    md <- valid_data[[perf_metrics[i]]]
    if (any(!is.na(md))) {
      cat(sprintf("%-20s [%.4f, %.4f]\n", perf_names[i],
                  quantile(md, 0.025, na.rm = TRUE), quantile(md, 0.975, na.rm = TRUE)))
      }
    }
  cal_metrics <- c("original_slope_1", "original_intercept_1", "original_slope_2",
                    "original_intercept_2", "original_slope_3", "original_intercept_3")
  cal_names <- c("Cal Slope (Class 1)", "Cal Intercept (Class 1)", "Cal Slope (Class 2)",
                 "Cal Intercept (Class 2)", "Cal Slope (Class 3)", "Cal Intercept (Class 3)")
  cat("\nCalibration parameters:\n")
  for (i in seq_along(cal_metrics)) {
    md <- valid_data[[cal_metrics[i]]]
    if (any(!is.na(md))) {
      cat(sprintf("%-25s [%.4f, %.4f]\n", cal_names[i],
                  quantile(md, 0.025, na.rm = TRUE), quantile(md, 0.975, na.rm = TRUE)))
      }
    }

  if (!is.null(bootstrap_analysis$variable_stability)) {
    cat(sprintf("\n=== Variable selection frequency across %d full-pipeline bootstrap resamples ===\n",
                nrow(bootstrap_analysis$valid_results)))
    print(bootstrap_analysis$variable_stability, row.names = FALSE)
    }

  cat("\n", paste(rep("=", 80), collapse = ""), "\n")
  cat("Notes:\n")
  cat("- Optimism = Bootstrap Mean - Original\n")
  cat("- Corrected = Original - Optimism (special handling for Brier Score)\n")
  cat("- Calibration: slope near 1.0 and intercept near 0.0 indicate good calibration\n")
  cat("- This mode repeats univariate screening + LASSO/stepwise selection within\n")
  cat("  every bootstrap resample; the variable selection frequency above reflects\n")
  cat("  the stability of the predictor set under resampling.\n")
  cat(paste(rep("-", 70), collapse = ""), "\n")
  }


### Logic 2 entry point - full-pipeline PILOT run (small B, sanity check)
run_logic2_full_pilot <- function(original_data, original_mice, B = 50,
                                   max_vars = 6, lasso_alpha = 1, cv_folds = 10,
                                   m = 5, p_threshold = 0.05) {
  results <- bootstrap_optimism_analysis_full(
    original_data = original_data, original_mice = original_mice, B = B,
    run_label = "Logic 2: full-pipeline PILOT",
    max_vars = max_vars, lasso_alpha = lasso_alpha, cv_folds = cv_folds,
    m = m, p_threshold = p_threshold
    )
  report_bootstrap_results_full(results)
  return(results)
  }


### Logic 3 entry point - full-pipeline FINAL run (reporting scale)
run_logic3_full_final <- function(original_data, original_mice, B = 1000,
                                   max_vars = 6, lasso_alpha = 1, cv_folds = 10,
                                   m = 5, p_threshold = 0.05) {
  results <- bootstrap_optimism_analysis_full(
    original_data = original_data, original_mice = original_mice, B = B,
    run_label = "Logic 3: full-pipeline FINAL",
    max_vars = max_vars, lasso_alpha = lasso_alpha, cv_folds = cv_folds,
    m = m, p_threshold = p_threshold
  )
  report_bootstrap_results_full(results)
  return(results)
}



# USAGE - three logics, simplified to one call each
# ==============================================================================
# Logic 1: fixed 6 predictors model (only re-imputation + refitting, boot = 1000)
#
#   logic1_results <- run_logic1_original(
#     step1_result$data_clean, step1_result$imputed_data, B = 1000
#   )
#
#
# Logic 2: full-pipeline PILOT (re-selects variables every resample, boot = 50)
# 
#   logic2_pilot <- run_logic2_full_pilot(
#     step1_result$data_clean, step1_result$imputed_data, B = 50
#   )
#
#
# Logic 3: full-pipeline FINAL (re-selects variables every resample, boot = 1000)
#
#   logic3_final <- run_logic3_full_final(
#     step1_result$data_clean, step1_result$imputed_data, B = 1000
#   )
