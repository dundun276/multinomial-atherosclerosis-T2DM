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
#   Optimism = train performance - test performance on the original data
#   Apparent values reconciled with CAS 2.5.1; results saved automatically
#
# Three analysis logics (swap function calls as needed):
#   Logic 1: Fixed 6-var model, re-impute+refit only      B=1000
#   Logic 2: Full pipeline (selection + fit), pilot test   B=50
#   Logic 3: Full pipeline (selection + fit), final        B=1000
#
# Dependencies: step1/step2 selection functions (CAS 2.3.2), performance
#               calculators and perf_dev_long (CAS 2.5.1), pooled_sum (CAS 2.4)
# ==============================================================================
library(mice)      # version 3.17.0
library(nnet)      # version 7.3-20
library(dplyr)     # version 1.1.4
library(pROC)      # version 1.18.5
library(glmnet)    # required for the LASSO step used by Logic 2 / Logic 3

set.seed(123)

# Shared utilities - used by all three logics, kept as a single copy
# ==============================================================================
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



# Optimism bookkeeping and export
# ==============================================================================
### Metric registry
# Keys match the names returned by evaluate_comprehensive_performance_*
# ref_metric / ref_group locate the same metric in perf_dev_long (CAS 2.5.1)
metric_registry <- data.frame(
  key = c("pdi", "cstat_2vs1", "cstat_3vs1", "nagelkerke_r2", "brier_score",
          "original_slope_1", "original_intercept_1",
          "original_slope_2", "original_intercept_2",
          "original_slope_3", "original_intercept_3"),
  label = c("PDI", "C-stat (2vs1)", "C-stat (3vs1)", "Nagelkerke R2", "Brier Score",
            "Cal Slope (Class 1)", "Cal Intercept (Class 1)",
            "Cal Slope (Class 2)", "Cal Intercept (Class 2)",
            "Cal Slope (Class 3)", "Cal Intercept (Class 3)"),
  ref_metric = c("PDI", "Cstat_N_vs_T", "Cstat_N_vs_P", "NagelkerkeR2", "Brier",
                 "Slope", "Intercept", "Slope", "Intercept", "Slope", "Intercept"),
  ref_group = c(NA, NA, NA, NA, "Overall",
                "Normal", "Normal", "Thickening", "Thickening", "Plaque", "Plaque"),
  stringsAsFactors = FALSE)


### Metrics list to named vector
metrics_to_row <- function(metrics) {
  vapply(metric_registry$key, function(k) {
    v <- metrics[[k]]
    if (is.null(v) || length(v) == 0) NA_real_ else as.numeric(v)[1]
    }, numeric(1))
  }


### Development reference from CAS 2.5.1
get_dev_reference <- function() {
  if (!exists("perf_dev_long", envir = .GlobalEnv)) return(NULL)
  dev <- get("perf_dev_long", envir = .GlobalEnv)
  dev <- dev[dev$Weighting == "Weighted" & dev$Method == "Original", ]
  ref <- sapply(seq_len(nrow(metric_registry)), function(i) {
    g <- metric_registry$ref_group[i]
    same_group <- if (is.na(g)) is.na(dev$Group) else (!is.na(dev$Group) & dev$Group == g)
    v <- dev$Value[dev$Metric == metric_registry$ref_metric[i] & same_group]
    if (length(v) == 0) NA_real_ else v[1]
    })
  names(ref) <- metric_registry$key
  return(ref)
  }


### Refit vs. CAS 2.4 coefficients
# A non-zero difference means the refit here is not exactly the model reported in CAS 2.4
check_refit_coefficients <- function(model_obj) {
  if (!exists("pooled_sum", envir = .GlobalEnv)) return(invisible(NULL))
  dev_est <- get("pooled_sum", envir = .GlobalEnv)$estimate
  refit_est <- summary(pool(model_obj))$estimate
  n <- min(length(dev_est), length(refit_est))
  diffs <- refit_est[seq_len(n)] - dev_est[seq_len(n)]
  cat(sprintf("Refit vs. CAS 2.4 pooled coefficients: max |diff| = %.6f\n", max(abs(diffs))))
  invisible(diffs)
  }


### Reconciliation with CAS 2.5.1
reconcile_with_dev <- function(refit, reference, tol = 5e-4) {
  if (is.null(reference)) {
    cat("CAS 2.5.1 reference (perf_dev_long) not found; Apparent will come from the refit in this script.\n")
    return(invisible(NULL))
    }
  tab <- data.frame(Metric = metric_registry$label,
                    Refit = unname(refit[metric_registry$key]),
                    Dev_2.5.1 = unname(reference[metric_registry$key]),
                    stringsAsFactors = FALSE)
  tab$Diff <- tab$Refit - tab$Dev_2.5.1
  print(tab, digits = 4, row.names = FALSE)
  if (any(abs(tab$Diff) > tol, na.rm = TRUE)) {
    cat("\nWARNING: the refit differs from the CAS 2.5.1 weighted development values.\n")
    cat("Apparent in the final table is taken from CAS 2.5.1.\n")
    } else {
    cat("\nThe refit reproduces the CAS 2.5.1 weighted development values.\n")
    }
  invisible(tab)
  }


### Optimism summary
# boot_app / boot_test: successful iterations x metrics (train and test performance)
summarise_optimism <- function(boot_app, boot_test, refit, reference = NULL) {
  opt_b <- boot_app - boot_test
  apparent <- if (is.null(reference)) refit else reference
  tab <- data.frame(
    Metric = metric_registry$label,
    Key = metric_registry$key,
    Apparent = unname(apparent[metric_registry$key]),
    Refit = unname(refit[metric_registry$key]),
    Train_Mean = unname(colMeans(boot_app, na.rm = TRUE)),
    Test_Mean = unname(colMeans(boot_test, na.rm = TRUE)),
    Optimism = unname(colMeans(opt_b, na.rm = TRUE)),
    Opt_Lower = unname(apply(opt_b, 2, quantile, probs = 0.025, na.rm = TRUE)),
    Opt_Upper = unname(apply(opt_b, 2, quantile, probs = 0.975, na.rm = TRUE)),
    N_Valid = unname(colSums(!is.na(opt_b))),
    stringsAsFactors = FALSE)
  tab$Corrected <- tab$Apparent - tab$Optimism
  return(tab)
  }


### Iteration results to data frame
# Per-iteration train (app_) and test (test_) values, one row per resample
build_bootstrap_results <- function(app_mat, test_mat, success) {
  keys <- metric_registry$key
  out <- data.frame(iteration = seq_along(success), success = success)
  out <- cbind(out,
               setNames(as.data.frame(app_mat), paste0("app_", keys)),
               setNames(as.data.frame(test_mat), paste0("test_", keys)))
  return(out)
  }


### Formatting the optimism-corrected performance table
format_optimism_table <- function(summary_table, digits = 3) {
  # Define the row layout of the final output table
  table_layout <- data.frame(
    Label = c("Pairwise C-statistic", "Thickening vs. Normal", "Plaque vs. Normal",
              "Polytomous discrimination index", "Nagelkerke R2",
              "Calibration slope", "Normal group", "Thickening group", "Plaque group",
              "Calibration intercept", "Normal group", "Thickening group", "Plaque group",
              "Brier score"),
    Key = c(NA, "cstat_2vs1", "cstat_3vs1", "pdi", "nagelkerke_r2",
            NA, "original_slope_1", "original_slope_2", "original_slope_3",
            NA, "original_intercept_1", "original_intercept_2", "original_intercept_3",
            "brier_score"),
    stringsAsFactors = FALSE
    )
  
  # Find the row indices in the raw summary table
  match_indices <- match(table_layout$Key, summary_table$Key)
  
  # Helper function to format numbers to specified decimals, keeping NA as "-"
  format_numeric <- function(values, match_idx) {
    ifelse(is.na(match_idx), "", ifelse(is.na(values), "-", sprintf(paste0("%.", digits, "f"), values)))
    }
  
  # Assemble the final formatted table
  formatted_table <- data.frame(
    Metric = table_layout$Label,
    Apparent = format_numeric(summary_table$Apparent[match_indices], match_indices),
    Optimism = format_numeric(summary_table$Optimism[match_indices], match_indices),
    Adjusted = format_numeric(summary_table$Corrected[match_indices], match_indices),
    stringsAsFactors = FALSE
    )
  
  return(formatted_table)
  }

### Save bootstrap outputs
# Formatted table, per-iteration values and the full result object
save_bootstrap_results <- function(res, prefix) {
  files <- c(table = paste0("Performance_Optimism_Corrected_", prefix, ".csv"),
             raw = paste0("Bootstrap_Iterations_", prefix, ".csv"),
             rds = paste0("Bootstrap_Model_Object_", prefix, ".rds"))

  write.csv(format_optimism_table(res$metrics_summary), files[["table"]], row.names = FALSE)
  write.csv(res$bootstrap_results, files[["raw"]], row.names = FALSE)
  saveRDS(res, files[["rds"]])
  
  cat(sprintf("\n[Output Saved] Optimism-corrected table: %s\n", files[["table"]]))
  cat(sprintf("[Output Saved] Per-iteration values: %s\n", files[["raw"]]))
  cat(sprintf("[Output Saved] Full result object: %s\n", files[["rds"]]))
  invisible(files)
  }


### Re-summarise saved results
# Recompute the table from stored iterations without rerunning the bootstrap,
# e.g. res <- resummarise_bootstrap(readRDS("Bootstrap_Logic1_B1000.rds"))
resummarise_bootstrap <- function(res, reference = get_dev_reference()) {
  br <- res$bootstrap_results[res$bootstrap_results$success, ]
  keys <- metric_registry$key
  res$reference <- reference
  res$metrics_summary <- summarise_optimism(
    as.matrix(br[, paste0("app_", keys)]), as.matrix(br[, paste0("test_", keys)]),
    res$refit_apparent, reference)
  return(res)
  }


### Result reporting function
report_bootstrap_results <- function(res) {
  line <- paste(rep("=", 80), collapse = "")
  cat("\n", line, "\n")
  cat(sprintf("Final report of bootstrap optimism assessment (%s)\n", res$logic))
  cat(line, "\n")

  cat("\nBootstrap Settings:\n")
  cat(sprintf("  Total bootstrap iterations: %d\n", nrow(res$bootstrap_results)))
  cat(sprintf("  Successful iterations: %d\n", nrow(res$valid_results)))
  cat(sprintf("  Success rate: %.1f%%\n", 100 * res$success_rate))
  if (!is.null(res$total_elapsed_sec)) {
    cat(sprintf("  Total runtime: %s\n", format_duration(res$total_elapsed_sec)))
    }

  st <- res$metrics_summary
  cat("\n=== Optimism-corrected performance ===\n")
  cat(sprintf("%-25s %9s %9s %9s %9s %9s   %s\n", "Metric", "Apparent", "Train", "Test",
              "Optimism", "Adjusted", "Optimism 95% range"))
  cat(paste(rep("-", 100), collapse = ""), "\n")
  for (i in seq_len(nrow(st))) {
    cat(sprintf("%-25s %9.4f %9.4f %9.4f %9.4f %9.4f   [%.4f, %.4f]\n",
                st$Metric[i], st$Apparent[i], st$Train_Mean[i], st$Test_Mean[i],
                st$Optimism[i], st$Corrected[i], st$Opt_Lower[i], st$Opt_Upper[i]))
    }

  cat("\n=== Optimism-corrected performance table ===\n")
  print(format_optimism_table(st), row.names = FALSE)

  if (!is.null(res$variable_stability)) {
    cat(sprintf("\n=== Variable selection frequency across %d full-pipeline bootstrap resamples ===\n",
                nrow(res$valid_results)))
    print(res$variable_stability, row.names = FALSE)
    }

  cat("\n", line, "\n")
  cat("Notes:\n")
  cat("- Apparent: weighted development model (CAS 2.5.1 values when available)\n")
  cat("- Train: bootstrap model evaluated on its own resample; Test: same model evaluated on the original data\n")
  cat("- Optimism = mean(Train - Test) over iterations; Adjusted = Apparent - Optimism\n")
  cat("- Calibration: slope near 1.0 and intercept near 0.0 indicate good calibration\n")
  cat(paste(rep("-", 70), collapse = ""), "\n")
  }



# Logic 1: fixed 6-variable model
# ==============================================================================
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
get_model_predictions_L1 <- function(mice_obj, model_obj, eval_mice = mice_obj) {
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
  # Coefficients come from model_obj; predictions are made on eval_mice
  stacked_data <- complete(eval_mice, action = "long", include = FALSE)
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
evaluate_comprehensive_performance_L1 <- function(mice_obj, model_obj, eval_mice = mice_obj) {
  ## Get prediction results
  pred_results <- get_model_predictions_L1(mice_obj, model_obj, eval_mice)

  performance_metrics <- list()
  ## Calculate PDI
  tryCatch({
    pdi_result <- calculate_pdi_3cat(pred_results$outcomes, pred_results$prob_matrix)
    performance_metrics$pdi <- pdi_result$pdi_mean
    }, error = function(e) {
      performance_metrics$pdi <<- NA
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
      performance_metrics$cstat_2vs1 <<- NA
      })
  tryCatch({
    sink(tempfile())
    cstat_result_3vs1 <- calculate_cstat(prob_mean_cat3, 1, "Submodel 2")
    sink()
    performance_metrics$cstat_3vs1 <- as.numeric(cstat_result_3vs1$auc)
    }, error = function(e) {
      sink()
      performance_metrics$cstat_3vs1 <<- NA
      })

  ## Calculate nagelkerke R2
  tryCatch({
    sink(tempfile())
    r2_result <- calculate_nagelkerke_r2(pred_results$individual_data)
    sink()
    performance_metrics$nagelkerke_r2 <- r2_result$nagelkerke
    }, error = function(e) {
      sink()
      performance_metrics$nagelkerke_r2 <<- NA
      })

  ## Calculate brier Score
  tryCatch({
    brier_result <- calculate_brier(pred_results$prob_matrix, pred_results$outcomes)
    performance_metrics$brier_score <- brier_result$overall_brier
    }, error = function(e) {
      performance_metrics$brier_score <<- NA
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
  # Apparent performance and reconciliation
  ##################################
  cat("\n=== Evaluating apparent performance ===\n")
  original_model <- fit_weighted_multinomial_L1(original_mice, class_weights)
  original_performance <- evaluate_comprehensive_performance_L1(original_mice, original_model)
  refit_apparent <- metrics_to_row(original_performance$metrics)
  reference <- get_dev_reference()
  check_refit_coefficients(original_model)
  cat("\n=== Reconciliation with CAS 2.5.1 (weighted development model) ===\n")
  reconcile_with_dev(refit_apparent, reference)

  ##################################
  # Bootstrap loop
  ##################################
  cat("\n=== Starting bootstrap sampling ===\n")
  keys <- metric_registry$key
  app_mat <- matrix(NA_real_, B, length(keys), dimnames = list(NULL, keys))
  test_mat <- app_mat
  success <- rep(FALSE, B)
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
      boot_table <- table(boot_data$Outcome)
      if (any(boot_table < 5)) {
        stop(paste("Insufficient sample size for some classes:", paste(boot_table, collapse = ", ")))
        }
      # Apply consistent imputation
      boot_mice <- apply_consistent_imputation(boot_data, original_mice, m = 5)
      if (is.null(boot_mice) || boot_mice$m == 0) {
        stop("Imputation failed")
        }
      # Fit weighted model with the class weights of the original data
      boot_model <- fit_weighted_multinomial_L1(boot_mice, class_weights)
      if (is.null(boot_model) || length(boot_model$analyses) == 0) {
        stop("Model fitting failed")
        }
      # Train: bootstrap model on its own resample; Test: same model on the original data
      boot_train <- evaluate_comprehensive_performance_L1(boot_mice, boot_model)
      boot_test <- evaluate_comprehensive_performance_L1(boot_mice, boot_model, eval_mice = original_mice)
      if (is.null(boot_train$metrics) || is.null(boot_test$metrics)) {
        stop("Performance evaluation failed")
        }
      app_mat[b, ] <- metrics_to_row(boot_train$metrics)
      test_mat[b, ] <- metrics_to_row(boot_test$metrics)
      success[b] <- TRUE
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
  if (successful_iterations == 0) stop("No successful bootstrap iterations")

  ##################################
  # Calculate optimism and corrected performance
  ##################################
  cat("\n=== Calculating optimism ===\n")
  metrics_summary <- summarise_optimism(app_mat[success, , drop = FALSE],
                                        test_mat[success, , drop = FALSE],
                                        refit_apparent, reference)
  bootstrap_results <- build_bootstrap_results(app_mat, test_mat, success)

  return(list(
    logic = "Logic 1: fixed 6-variable model",
    refit_apparent = refit_apparent,
    reference = reference,
    bootstrap_results = bootstrap_results,
    valid_results = bootstrap_results[success, ],
    metrics_summary = metrics_summary,
    success_rate = success_rate,
    sample_sizes = list(
      original = nrow(original_data),
      bootstrap_mean = nrow(original_data)
      )
    ))
  }


### Logic 1 entry point
run_logic1_original <- function(original_data, original_mice, B = 1000,
                                out_prefix = "Fixed_Model") {
  results <- bootstrap_optimism_analysis_L1(original_data = original_data, 
                                            original_mice = original_mice, B = B)
  report_bootstrap_results(results)
  save_bootstrap_results(results, out_prefix)
  set.seed(123)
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
get_model_predictions_full <- function(mice_obj, model_obj, vars, eval_mice = mice_obj) {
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

  # Coefficients come from model_obj; predictions are made on eval_mice
  stacked_data <- complete(eval_mice, action = "long", include = FALSE)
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
evaluate_comprehensive_performance_full <- function(mice_obj, model_obj, vars, eval_mice = mice_obj) {
  pred_results <- get_model_predictions_full(mice_obj, model_obj, vars, eval_mice)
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
run_full_pipeline_bootstrap_iteration <- function(original_raw_data, original_mice, class_weights,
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
  # Train: on the resample; Test: the same model (selected variables) on the original data
  boot_train <- evaluate_comprehensive_performance_full(boot_mice, boot_model, vars_boot)
  boot_test <- evaluate_comprehensive_performance_full(boot_mice, boot_model, vars_boot,
                                                       eval_mice = original_mice)

  list(train = boot_train, test = boot_test, vars = vars_boot)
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

  cat("\n=== Evaluating apparent performance ===\n")
  original_model <- fit_weighted_multinomial_full(original_mice, class_weights, fixed_vars)
  original_performance <- evaluate_comprehensive_performance_full(original_mice, original_model, fixed_vars)
  refit_apparent <- metrics_to_row(original_performance$metrics)
  reference <- get_dev_reference()
  check_refit_coefficients(original_model)
  cat("\n=== Reconciliation with CAS 2.5.1 (weighted development model) ===\n")
  reconcile_with_dev(refit_apparent, reference)

  keys <- metric_registry$key
  app_mat <- matrix(NA_real_, B, length(keys), dimnames = list(NULL, keys))
  test_mat <- app_mat
  success <- rep(FALSE, B)
  selected_vars_log <- vector("list", B)

  successful_iterations <- 0
  start_time <- Sys.time()

  cat("\n=== Starting bootstrap sampling ===\n")
  for (b in 1:B) {
    set.seed(1000 + b)
    tryCatch({
      iter_result <- run_full_pipeline_bootstrap_iteration(
        original_data, original_mice, class_weights, m = m, p_threshold = p_threshold,
        max_vars = max_vars, lasso_alpha = lasso_alpha, cv_folds = cv_folds
        )
      app_mat[b, ] <- metrics_to_row(iter_result$train$metrics)
      test_mat[b, ] <- metrics_to_row(iter_result$test$metrics)
      selected_vars_log[[b]] <- iter_result$vars
      success[b] <- TRUE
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
  if (successful_iterations == 0) stop("No successful bootstrap iterations")

  metrics_summary <- summarise_optimism(app_mat[success, , drop = FALSE],
                                        test_mat[success, , drop = FALSE],
                                        refit_apparent, reference)
  bootstrap_results <- build_bootstrap_results(app_mat, test_mat, success)
  bootstrap_results$n_vars_selected <- vapply(selected_vars_log, length, integer(1))
  bootstrap_results$selected_vars <- vapply(selected_vars_log, paste, character(1), collapse = ";")

  # Variable selection stability across bootstrap resamples
  all_selected <- unlist(selected_vars_log[success])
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
    }

  return(list(
    logic = run_label,
    refit_apparent = refit_apparent,
    reference = reference,
    bootstrap_results = bootstrap_results,
    valid_results = bootstrap_results[success, ],
    metrics_summary = metrics_summary,
    variable_stability = variable_stability,
    success_rate = success_rate,
    total_elapsed_sec = total_elapsed,
    sample_sizes = list(original = nrow(original_data), bootstrap_mean = nrow(original_data))
    ))
  }


### Logic 2 entry point - full-pipeline PILOT run (small B, sanity check)
run_logic2_full_pilot <- function(original_data, original_mice, B = 50,
                                  max_vars = 6, lasso_alpha = 1, cv_folds = 10,
                                  m = 5, p_threshold = 0.05,
                                  out_prefix = "Pilot") {
  results <- bootstrap_optimism_analysis_full(
    original_data = original_data, original_mice = original_mice, B = B,
    run_label = "Logic 2: full-pipeline PILOT",
    max_vars = max_vars, lasso_alpha = lasso_alpha, cv_folds = cv_folds,
    m = m, p_threshold = p_threshold
    )
  report_bootstrap_results(results)
  save_bootstrap_results(results, out_prefix)
  set.seed(123)
  return(results)
  }


### Logic 3 entry point - full-pipeline FINAL run (reporting scale)
run_logic3_full_final <- function(original_data, original_mice, B = 1000,
                                  max_vars = 6, lasso_alpha = 1, cv_folds = 10,
                                  m = 5, p_threshold = 0.05,
                                  out_prefix = "Full_Pipeline") {
  results <- bootstrap_optimism_analysis_full(
    original_data = original_data, original_mice = original_mice, B = B,
    run_label = "Logic 3: full-pipeline FINAL",
    max_vars = max_vars, lasso_alpha = lasso_alpha, cv_folds = cv_folds,
    m = m, p_threshold = p_threshold
    )
  report_bootstrap_results(results)
  save_bootstrap_results(results, out_prefix)
  set.seed(123)
  return(results)
  }



# USAGE - three logics, simplified to one call each
# ==============================================================================
# Quick check that Apparent is read correctly (a few minutes):
# check_run <- run_logic1_original(
#   step1_result$data_clean, step1_result$imputed_data, B = 50
#   )
#
# Logic 1: fixed 6 predictors model (only re-imputation + refitting, boot = 1000)
# logic1_results <- run_logic1_original(
#   step1_result$data_clean, step1_result$imputed_data, B = 1000
#   )
#
#
# Logic 2: full-pipeline PILOT (re-selects variables every resample, boot = 50)
# logic2_pilot <- run_logic2_full_pilot(
#   step1_result$data_clean, step1_result$imputed_data, B = 50
#   )
#
#
# Logic 3: full-pipeline FINAL (re-selects variables every resample, boot = 1000)
# logic3_final <- run_logic3_full_final(
#   step1_result$data_clean, step1_result$imputed_data, B = 1000
#   )
#
#
# Re-summarise a saved run without rerunning it:
# logic1_results <- resummarise_bootstrap(readRDS("Bootstrap_Model_Object_Fixed_Model.rds"))
# report_bootstrap_results(logic1_results)
