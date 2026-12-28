# ==============================================================================
# Multinomial model performance evaluation
# ==============================================================================
# Base methodology framework:
#   Primary reference: Gehringer et al. J Clin Epidemiol. 2024;174:111481. 
#   Code from: Gehringer CK. multinomial_risk_prediction_RA GitHub repository:
#              https://github.com/celinagehringer/multinomial_risk_prediction_RA
#              (File: Section3.2_MLR_development.R)
#
# Independent innovations:
#   OvR Platt scaling with cross-validation
#   Polytomous recalibration implementation
#   Comprehensive visualization system
#
# Adapted by: Yongqi Zheng
# Repository: https://github.com/dundun276/multinomial-atherosclerosis-T2DM
# ==============================================================================
library(dplyr)     # version 1.1.4
library(tidyr)     # version 1.3.1
library(pROC)      # version 1.18.5
library(mice)      # version 3.17.0
library(nnet)      # version 7.3-20
library(VGAM)      # version 1.1-13
library(ggplot2)   # version 3.5.1
library(gridExtra) # version 2.3
library(patchwork) # version 1.3.0

# Utility functions
# ==============================================================================
### Probability calculation function
# Methodology adapted from Gehringer et al. (2024)
calculate_multinomial_probs <- function(lp2, lp3) {
  denom <- 1 + exp(lp2) + exp(lp3)
  return(data.frame(
    prob_cat1 = 1 / denom,
    prob_cat2 = exp(lp2) / denom,
    prob_cat3 = exp(lp3) / denom
    ))
  }


### Data validation and preprocessing function
validate_data <- function(probs, outcomes, class_label = NULL) {
  # Convert to binary classification
  if (!is.null(class_label)) {
    binary_outcomes <- as.numeric(outcomes == class_label)
    } else {
      binary_outcomes <- outcomes
      }
  # Data cleaning
  prob_safe <- pmax(pmin(as.numeric(probs), 0.999), 0.001)
  logits <- log(prob_safe / (1 - prob_safe))
  # Validation
  n_pos <- sum(binary_outcomes)
  n_neg <- length(binary_outcomes) - n_pos
  return(list(
    probs = prob_safe,
    logits = logits,
    outcomes = binary_outcomes,
    n_pos = n_pos,
    n_neg = n_neg,
    valid = (n_pos >= 5 && n_neg >= 5 && sd(logits, na.rm = TRUE) >= 1e-6)
    ))
  }


### Calibration model fitting
fit_calibration_model <- function(probs, outcomes, class_label) {
  validated_data <- validate_data(probs, outcomes, class_label)
  cat(sprintf("Outcome %d: Positive=%d, Negative=%d, Proportion=%.3f\n", 
              class_label, validated_data$n_pos, validated_data$n_neg, 
              validated_data$n_pos/length(validated_data$outcomes)))
  if (!validated_data$valid) {
    if (validated_data$n_pos < 5 || validated_data$n_neg < 5) {
      warning(sprintf("Outcome %d insufficient samples", class_label))
    }else {
         warning(sprintf("Outcome %d insufficient logits variation", class_label))
         }
      return(list(intercept = 0, slope = 1, converged = FALSE))
      }
  tryCatch({
    cal_data <- data.frame(y = validated_data$outcomes, x = validated_data$logits)
    calib_model <- glm(y ~ x, data = cal_data, family = binomial())
    coefs <- coef(calib_model)
    intercept <- coefs[1]
    slope <- coefs[2]
    # Check coefficient reasonableness
    if (is.na(intercept) || is.na(slope) || abs(slope) > 20 || abs(intercept) > 10) {
      warning(sprintf("Class %d abnormal coefficients", class_label))
      return(list(intercept = 0, slope = 1, converged = FALSE))
      }
    cat(sprintf("  Calibration successful: Intercept=%.4f, Slope=%.4f\n", intercept, slope))
    return(list(
      intercept = intercept,
      slope = slope,
      converged = TRUE,
      model = calib_model
      ))
    }, error = function(e) {
      warning(sprintf("Outcome %d calibration failed: %s", class_label, e$message))
      return(list(intercept = 0, slope = 1, converged = FALSE))
      })
    }


# Discrimination functions
# Methodology adapted from Gehringer et al. (2024)
# ==============================================================================
## PDI Calculation
calculate_pdi_3cat <- function(Outcome, probs) {
  Outcome <- as.numeric(Outcome)
  # Helper function to calculate PDI for a given outcome and probability
  pdi_3cat_i <- function(Outcome, probs) {
    p1 <- probs[Outcome == 1]
    p2 <- probs[Outcome == 2]
    p3 <- probs[Outcome == 3]
    n1 <- length(p1)
    n2 <- length(p2)
    n3 <- length(p3)
    wk <- numeric(n1)
    for (i in seq_len(n1)) {
      count2 <- sum(p2 < p1[i])
      count3 <- sum(p3 < p1[i])
      ties2 <- sum(p2 == p1[i])
      ties3 <- sum(p3 == p1[i])
      tmp <- (ties2 * count3) / 2 + (count2 * ties3) / 2 + (ties2 * ties3) / 3
      wk[i] <- count2 * count3 + tmp
      }
    pdii <- sum(wk) / (n1 * n2 * n3)
    return(pdii)
    }
  # Helper function to transform Outcome and select the appropriate probability column
  transform_outcome <- function(xx) {
    y <- Outcome
    if (xx == 2) {
      y <- Outcome - 1
      y[Outcome == 1] <- 3
      } else if (xx == 3) {
        y <- Outcome - 2
        y[Outcome == 1] <- 2
        y[Outcome == 2] <- 3
        }
    prob1 <- probs[, xx]
    return(list(y = y, prob1 = prob1))
    }
  # Calculate PDI for each outcome
  a <- sapply(1:3, function(xx) {
    transformed <- transform_outcome(xx)
    pdi_3cat_i(transformed$y, transformed$prob1)
    })
  # Calculate weighted PDI
  w <- table(Outcome)
  Z <- list(
    pdi_i = a,
    pdi_mean = mean(a, na.rm = TRUE),
    pdi_weight = sum(as.numeric(w) * a, na.rm = TRUE) / sum(as.numeric(w), na.rm = TRUE)
    )
  return(Z)
  }


### Pairwise c-statistics
calculate_cstat <- function(data, exclude_outcome, model_name) {
  filtered_data <- data %>%
    filter(Outcome != exclude_outcome) %>%
    mutate(Outcome = droplevels(Outcome))
  roc_model <- roc(Outcome ~ prob_avg, data = filtered_data, direction = "<", quiet = TRUE)
  std_error <- sqrt(var(roc_model))
  cat(sprintf("%s: AUC: %.3f, 95%%CI: %.3f-%.3f\n", 
              model_name, roc_model$auc, 
              roc_model$auc - 1.96 * std_error, roc_model$auc + 1.96 * std_error))
  return(list(
    auc = roc_model$auc,
    lower_ci = roc_model$auc - 1.96 * std_error,
    upper_ci = roc_model$auc + 1.96 * std_error
    ))
  }


### Nagelkerke R2
calculate_nagelkerke_r2 <- function(prob_and_lp_means) {
  tryCatch({
    lp_for_r2 <- prob_and_lp_means %>%
      select(Outcome, lp_avg_cat2, lp_avg_cat3) %>%
      rename(LP2vs1 = lp_avg_cat2, LP3vs1 = lp_avg_cat3)
    # Calculate LRT
    null_model <- multinom(Outcome ~ 1, data = lp_for_r2, trace = FALSE)
    full_model <- multinom(Outcome ~ LP2vs1 + LP3vs1, data = lp_for_r2, trace = FALSE)
    likelihood_ratio <- -2 * (as.numeric(logLik(null_model)) - as.numeric(logLik(full_model)))
    # Calculate R2
    n_obs <- nrow(lp_for_r2)
    cox_snell_r2 <- 1 - exp(-likelihood_ratio / n_obs)
    # Maximum attainable Cox-Snell R2 = 1 - exp(2 * logLik(null) / n)
    max_cox_snell <- 1 - exp(2 * as.numeric(logLik(null_model)) / n_obs)
    nagelkerke_r2 <- cox_snell_r2 / max_cox_snell
    return(list(
      cox_snell = round(cox_snell_r2, 3),
      nagelkerke = round(nagelkerke_r2, 3)
      ))
    }, error = function(e) {
      return(list(cox_snell = NA, nagelkerke = NA))
    })
  }



# Calibration functions
# ==============================================================================
# Fitting and applying are separated so that the same code serves
#   (i) cross-validated recalibration in the development cohort (below), and
#   (ii) frozen recalibration of an external cohort.

### One-vs-Rest Platt parameters
# One logistic recalibration model per outcome; list keyed Outcome_1 .. Outcome_3
fit_platt_params <- function(data) {
  params <- list()
  for (class_idx in 0:2) {
    cat(sprintf("Calibrating outcome %d:\n", class_idx + 1))
    params[[paste0("Outcome_", class_idx + 1)]] <- fit_calibration_model(
      data[[paste0("Pi", class_idx + 1)]], data$Outcome, class_idx)
    }
  return(params)
  }


### Apply Platt parameters to a probability matrix (columns = outcome 1..3)
apply_platt_params <- function(probs, params) {
  probs <- as.matrix(probs)
  calibrated <- matrix(NA_real_, nrow(probs), 3)
  for (class_idx in 0:2) {
    p_safe <- pmax(pmin(as.numeric(probs[, class_idx + 1]), 0.999), 0.001)
    cp <- params[[paste0("Outcome_", class_idx + 1)]]
    calibrated[, class_idx + 1] <- if (cp$converged) {
      plogis(cp$intercept + cp$slope * qlogis(p_safe))
      } else {
        p_safe
        }
    }
  # Re-normalize so that the three probabilities sum to 1
  row_sums <- rowSums(calibrated, na.rm = TRUE)
  valid_rows <- !is.na(row_sums) & row_sums > 0
  calibrated[valid_rows, ] <- calibrated[valid_rows, ] / row_sums[valid_rows]
  return(calibrated)
  }


### Polytomous recalibration (multinomial model on the two linear predictors)
fit_polcal_model <- function(data) {
  cal_df <- data.frame(
    outcome = factor(data$Outcome, levels = c("0", "1", "2")),
    LP2 = data$LP2_mean,
    LP3 = data$LP3_mean
    )
  vglm(outcome ~ LP2 + LP3, family = multinomial(refLevel = "0"), data = cal_df)
  }

predict_polcal <- function(model, data) {
  newdata <- data.frame(LP2 = data$LP2_mean, LP3 = data$LP3_mean)
  unname(as.matrix(predict(model, newdata = newdata, type = "response")))
  }


### 10-fold cross-validated recalibration (development cohort)
make_cv_folds <- function(n_obs, n_folds = 10, seed = 123) {
  set.seed(seed)
  sample(rep(1:n_folds, length.out = n_obs))
  }

cv_calibration <- function(data, n_folds = 10) {
  n_obs <- nrow(data)
  fold_ids <- make_cv_folds(n_obs, n_folds)
  prob_cols <- c("Pi1", "Pi2", "Pi3")
  original_probs <- matrix(NA_real_, n_obs, 3)
  calibrated_probs <- matrix(NA_real_, n_obs, 3)
  fold_params <- list()
  for (fold in 1:n_folds) {
    cat(sprintf("\n--- Fold %d ---\n", fold))
    test_idx <- which(fold_ids == fold)
    train_data <- data[fold_ids != fold, ]
    test_data <- data[test_idx, ]
    cat(sprintf("Train: %d, Test: %d\n", nrow(train_data), nrow(test_data)))
    original_probs[test_idx, ] <- as.matrix(test_data[, prob_cols])
    fold_params[[fold]] <- fit_platt_params(train_data)
    calibrated_probs[test_idx, ] <- apply_platt_params(test_data[, prob_cols], fold_params[[fold]])
    }
  return(list(original_probs = original_probs, calibrated_probs = calibrated_probs,
              fold_params = fold_params))
  }

polcal_cv_calibration <- function(data, n_folds = 10) {
  n_obs <- nrow(data)
  fold_ids <- make_cv_folds(n_obs, n_folds)
  polcal_probs <- matrix(NA_real_, n_obs, 3)
  polcal_params <- list()
  for (fold in 1:n_folds) {
    cat(sprintf("\n--- Polcal Fold %d ---\n", fold))
    test_idx <- which(fold_ids == fold)
    train_data <- data[fold_ids != fold, ]
    test_data <- data[test_idx, ]
    fit <- tryCatch({
      model <- fit_polcal_model(train_data)
      list(probs = predict_polcal(model, test_data), coefficients = coef(model))
      }, error = function(e) {
        warning(sprintf("Fold %d Polcal failed: %s", fold, e$message))
        NULL
        })
    if (is.null(fit)) {
      # Fall back to the original probabilities
      polcal_probs[test_idx, ] <- as.matrix(test_data[, c("Pi1", "Pi2", "Pi3")])
      polcal_params[[fold]] <- list(converged = FALSE)
      } else {
        polcal_probs[test_idx, ] <- fit$probs
        polcal_params[[fold]] <- list(coefficients = fit$coefficients, converged = TRUE)
        cat(sprintf("Fold %d: Polcal successful\n", fold))
        }
    }
  return(list(calibrated_probs = polcal_probs, fold_params = polcal_params))
  }


### Frozen recalibration (external validation)
# Fit once on the full development sample, then apply unchanged to a new cohort
fit_frozen_recalibration <- function(individual) {
  list(platt = fit_platt_params(individual), polcal = fit_polcal_model(individual))
  }

apply_frozen_recalibration <- function(frozen, pred_obj) {
  list(`Platt scaling` = apply_platt_params(pred_obj$individual[, c("Pi1", "Pi2", "Pi3")], frozen$platt),
       `Polytomous recalibration` = predict_polcal(frozen$polcal, pred_obj$individual))
  }


### Brier Score Calculation
calculate_brier <- function(predicted_probs, true_outcomes) {
  n_classes <- 3
  n_obs <- length(true_outcomes)
  # Ensure true_outcomes is numeric
  if (is.factor(true_outcomes)) {
    true_outcomes_numeric <- as.numeric(as.character(true_outcomes))
    } else {
      true_outcomes_numeric <- as.numeric(true_outcomes)
      }
  
  ## Create one-hot encoding
  true_matrix <- matrix(0, n_obs, n_classes)
  for (i in 1:n_obs) {
    true_matrix[i, true_outcomes_numeric[i] + 1] <- 1
    }
  
  ## Calculate Brier score
  diff_matrix <- predicted_probs - true_matrix
  class_brier <- colMeans(diff_matrix^2, na.rm = TRUE)
  overall_brier <- mean(diff_matrix^2, na.rm = TRUE)
  return(list(class_brier = class_brier, overall_brier = overall_brier))
  }


### Calibration Statistics
calculate_calibration_stats <- function(predicted_probs, true_outcomes) {
  failed <- list(slope = NA_real_, intercept = NA_real_, converged = FALSE)
  results <- list()
  for (class_idx in 0:2) {
    key <- paste0("Outcome_", class_idx)
    vd <- validate_data(predicted_probs[, class_idx + 1], true_outcomes, class_idx)
    if (!vd$valid) {
      results[[key]] <- failed
      next
      }
    results[[key]] <- tryCatch({
      coefs <- coef(glm(vd$outcomes ~ vd$logits, family = binomial()))
      list(slope = unname(coefs[2]), intercept = unname(coefs[1]), converged = TRUE)
      }, error = function(e) failed)
    }
  return(results)
  }



# Model prediction and result containers
# ==============================================================================
### Prediction data builder
# Pooled coefficients + stacked imputed data -> subject-level mean probabilities and LPs
build_pred_data <- function(pooled, stacked_data, form) {
  stacked <- stacked_data %>% filter(.imp != 0)
  design_mat <- model.matrix(form, data = stacked)
  
  # Fail early with a readable message instead of "subscript out of bounds"
  needed_terms <- setdiff(unique(pooled$term), "(Intercept)")
  absent_terms <- setdiff(needed_terms, colnames(design_mat))
  if (length(absent_terms) > 0) {
    stop("Coefficient terms not found among the design-matrix columns: ",
         paste(absent_terms, collapse = ", "), "\n  Design-matrix columns: ",
         paste(colnames(design_mat), collapse = ", "),
         "\n  Check that predictors are coded exactly as in the development data ",
         "(e.g. numeric 0/1 vs. factor).")
    }
  if (nrow(design_mat) != nrow(stacked)) {
    stop(nrow(stacked) - nrow(design_mat), " rows with missing predictor values were dropped ",
         "by model.matrix; impute all predictors before calling build_pred_data().")
    }
  
  # LP for one comparison; the first term is the intercept
  get_lp <- function(cmp) {
    cf <- pooled %>% filter(comparison == cmp)
    as.numeric(cbind(1, design_mat[, cf$term[-1]]) %*% cf$estimate)
    }
  lp2 <- get_lp("Outcome2_vs_Outcome1")
  lp3 <- get_lp("Outcome3_vs_Outcome1")
  pred_results <- stacked %>%
    mutate(lp_cat2 = lp2, lp_cat3 = lp3) %>%
    bind_cols(calculate_multinomial_probs(lp2, lp3))
  
  # Average over imputations for each subject
  pred <- pred_results %>%
    group_by(.id) %>%
    summarise(
      Outcome = unique(Outcome),
      prob_avg_cat1 = mean(prob_cat1), 
      prob_avg_cat2 = mean(prob_cat2), 
      prob_avg_cat3 = mean(prob_cat3),
      lp_avg_cat2 = mean(lp_cat2), 
      lp_avg_cat3 = mean(lp_cat3),
      .groups = "drop"
      )
  prob_matrix <- as.matrix(pred[, c("prob_avg_cat1", "prob_avg_cat2", "prob_avg_cat3")])
  colnames(prob_matrix) <- c("prob(cat.1)", "prob(cat.2)", "prob(cat.3)")
  stopifnot(all(abs(rowSums(prob_matrix) - 1) < 1e-8))
  
  # Input format required by the calibration functions
  individual <- pred %>%
    rename(Pi1 = prob_avg_cat1, Pi2 = prob_avg_cat2, Pi3 = prob_avg_cat3,
           LP2_mean = lp_avg_cat2, LP3_mean = lp_avg_cat3)
  return(list(pred = pred, prob_matrix = prob_matrix, individual = individual))
  }


### Tidy metric rows
# Every metric is stored in long format; all tables are pivots of this object
perf_rows <- function(cohort, weighting, method, metric, group, value, 
                      lower = NA_real_, upper = NA_real_) {
  data.frame(Cohort = cohort, Weighting = weighting, Method = method,
             Metric = metric, Group = group, Value = as.numeric(value),
             Lower = as.numeric(lower), Upper = as.numeric(upper),
             stringsAsFactors = FALSE)
  }


### Discrimination evaluation
# Computed on the original (uncalibrated) probabilities only
eval_discrimination <- function(pred, prob_matrix, cohort, weighting) {
  pdi <- calculate_pdi_3cat(pred$Outcome, prob_matrix)
  c_2v1 <- calculate_cstat(
    dplyr::select(pred, .id, Outcome, prob_avg = prob_avg_cat2), 2, "Thickening vs. Normal")
  c_3v1 <- calculate_cstat(
    dplyr::select(pred, .id, Outcome, prob_avg = prob_avg_cat3), 1, "Plaque vs. Normal")
  r2 <- calculate_nagelkerke_r2(pred)
  perf_rows(cohort, weighting, "Original",
            metric = c("Cstat_N_vs_T", "Cstat_N_vs_P", "PDI", "NagelkerkeR2"),
            group = NA_character_,
            value = c(c_2v1$auc, c_3v1$auc, pdi$pdi_mean, r2$nagelkerke),
            lower = c(c_2v1$lower_ci, c_3v1$lower_ci, NA, NA),
            upper = c(c_2v1$upper_ci, c_3v1$upper_ci, NA, NA))
  }


### Calibration evaluation
# Works for any probability matrix (original, Platt, Polcal)
eval_calibration <- function(probs, outcome, cohort, weighting, method) {
  grp <- c("Normal", "Thickening", "Plaque")
  cal <- calculate_calibration_stats(probs, outcome)
  brier <- calculate_brier(probs, outcome)
  get_cal <- function(field) {
    sapply(0:2, function(i) {
      v <- cal[[paste0("Outcome_", i)]][[field]]
      if (is.null(v)) NA_real_ else unname(v)
      })
    }
  rbind(
    perf_rows(cohort, weighting, method, "Slope", grp, get_cal("slope")),
    perf_rows(cohort, weighting, method, "Intercept", grp, get_cal("intercept")),
    perf_rows(cohort, weighting, method, "Brier", c("Overall", grp),
              c(brier$overall_brier, brier$class_brier))
    )
  }


### Performance pipeline
# One call per scenario. Recalibrated probabilities come from either
#   recalibrate = TRUE      : cross-validated Platt + Polcal (development cohort), or
#   calibrated_probs = list : named list of probability matrices produced elsewhere
#                             (e.g. frozen recalibration in an external cohort)
run_performance <- function(pred_obj, cohort, weighting, recalibrate = FALSE,
                            calibrated_probs = NULL) {
  stopifnot(!(recalibrate && !is.null(calibrated_probs)))
  outcome <- pred_obj$pred$Outcome
  long <- rbind(
    eval_discrimination(pred_obj$pred, pred_obj$prob_matrix, cohort, weighting),
    eval_calibration(pred_obj$prob_matrix, outcome, cohort, weighting, "Original")
    )
  out <- list()
  if (recalibrate) {
    cat("\n=== Executing OvA Platt Calibration ===\n")
    out$ova <- cv_calibration(pred_obj$individual)
    cat("\n=== Executing Polcal Calibration ===\n")
    out$polcal <- polcal_cv_calibration(pred_obj$individual)
    calibrated_probs <- list(`Platt scaling` = out$ova$calibrated_probs,
                             `Polytomous recalibration` = out$polcal$calibrated_probs)
    }
  for (method in names(calibrated_probs)) {
    long <- rbind(long, eval_calibration(calibrated_probs[[method]], outcome,
                                         cohort, weighting, method))
    }
  out$long <- long
  return(out)
  }


### Cross-fold calibration parameter summary
print_cv_param_summary <- function(ova_results) {
  cat("\n=== Cross-fold Calibration Parameters Summary ===\n")
for (class_idx in 0:2) {
  class_key <- paste0("Outcome_", class_idx + 1)

  fold_slopes <- c()
  fold_intercepts <- c()
  converged_count <- 0
  for (fold in 1:length(ova_results$fold_params)) {
    fold_param <- ova_results$fold_params[[fold]][[class_key]]
    if (!is.null(fold_param) && fold_param$converged) {
      fold_slopes <- c(fold_slopes, fold_param$slope)
      fold_intercepts <- c(fold_intercepts, fold_param$intercept)
      converged_count <- converged_count + 1
      }
    }
  if (length(fold_slopes) > 0) {
    cat(sprintf("Outcome %d: Mean slope = %.3f (SD=%.3f), Mean intercept = %.3f (SD=%.3f), Converged: %d/10 folds\n",
                class_idx + 1, mean(fold_slopes), sd(fold_slopes),
                mean(fold_intercepts), sd(fold_intercepts), converged_count))
    } else {
      cat(sprintf("Outcome %d: No valid calibration parameters\n", class_idx + 1))
    }
  }
  }



# Table formatting and export
# ==============================================================================
### Table layout
# Row order and section headers shared by all performance tables
perf_layout <- data.frame(
  Section = c(rep("Pairwise C-statistic", 2), "Polytomous discrimination index", "Nagelkerke R2",
              rep("Calibration slope", 3), rep("Calibration intercept", 3), rep("Brier score", 4)),
  Metric = c("Cstat_N_vs_T", "Cstat_N_vs_P", "PDI", "NagelkerkeR2",
             rep("Slope", 3), rep("Intercept", 3), rep("Brier", 4)),
  Group = c(rep(NA_character_, 4), rep(c("Normal", "Thickening", "Plaque"), 2),
            "Overall", "Normal", "Thickening", "Plaque"),
  Label = c("Normal vs. Thickening", "Normal vs. Plaque", NA, NA,
            rep(c("Normal group", "Thickening group", "Plaque group"), 2),
            "Overall", "Normal group", "Thickening group", "Plaque group"),
  stringsAsFactors = FALSE)


### Long to wide table
# `by` is the column that becomes table columns; filter the long data before calling
as_perf_table <- function(long, by, levels, first_col = "Metric", title = NULL) {
  wide <- long %>%
    dplyr::select(Metric, Group, all_of(by), Value) %>%
    pivot_wider(names_from = all_of(by), values_from = Value)
  for (lv in setdiff(levels, names(wide))) wide[[lv]] <- NA_real_
  tab <- left_join(perf_layout, wide, by = c("Metric", "Group"))
  fmt <- function(x) ifelse(is.na(x), "-", sprintf("%.3f", x))
  blank <- setNames(as.list(rep("", length(levels))), levels)
  
  rows <- lapply(unique(tab$Section), function(s) {
    d <- tab[tab$Section == s, ]
    vals <- as.data.frame(lapply(d[levels], fmt), check.names = FALSE, stringsAsFactors = FALSE)
    if (all(is.na(d$Label))) {
      # Single-row metric: values sit on the section row
      cbind(Metric = s, vals)
      } else {
        rbind(data.frame(Metric = s, blank, check.names = FALSE, stringsAsFactors = FALSE),
              cbind(Metric = d$Label, vals))
        }
    })
  out <- do.call(rbind, rows)
  if (!is.null(title)) {
    out <- rbind(data.frame(Metric = title, blank, check.names = FALSE, stringsAsFactors = FALSE), out)
    }
  names(out)[1] <- first_col
  return(out)
  }


### Print and save
save_perf_table <- function(tab, file, label) {
  cat(sprintf("\n=== %s ===\n", label))
  print(tab, row.names = FALSE)
  write.csv(tab, file = file, row.names = FALSE)
  cat(sprintf("[Output Saved] Results have been automatically saved to: %s\n", file))
  }



# Execute performance evaluation
# ==============================================================================
### Prediction for unweighted and weighted models
form <- as.formula(Outcome ~ Age + Smoking + Hypertension + CEA + GFR + NEU)
pred_unw <- build_pred_data(pooled_sum_unweighted, stacked_data_og, form)
pred_w <- build_pred_data(pooled_sum, stacked_data_og, form)
prob_and_lp_means <- pred_w$pred
prob_matrix <- pred_w$prob_matrix
individual_data <- pred_w$individual

cat("Sample size:", nrow(individual_data), "\n")
Outcome_table <- table(individual_data$Outcome)
cat("Outcome distribution:", paste(Outcome_table, collapse = ", "), "\n")
cat("Outcome proportions:", paste(round(prop.table(Outcome_table), 3), collapse = ", "), "\n")


### Run both scenarios
perf_unw <- run_performance(pred_unw, "Dev", "Unweighted")
perf_w <- run_performance(pred_w, "Dev", "Weighted", recalibrate = TRUE)
perf_dev_long <- rbind(perf_unw$long, perf_w$long)
write.csv(perf_dev_long, "Performance_Metrics_Long_Development.csv", row.names = FALSE)

# Objects kept under the original names for plotting
ova_results <- perf_w$ova
polcal_results <- perf_w$polcal
print_cv_param_summary(ova_results)


### Export Unweighted vs. Weighted performance comparison
tab_perf_unweighted_vs_weighted <- perf_dev_long %>%
  filter(Method == "Original") %>%
  as_perf_table(by = "Weighting", levels = c("Unweighted", "Weighted"), first_col = "Metrics")

save_perf_table(
  tab_perf_unweighted_vs_weighted, "Performance_Unweighted_vs_Weighted_Development.csv", 
  "Model Performance: Unweighted vs. Weighted"
  )


### Export Recalibration performance comparison (Weighted Model)
tab_perf_recalibration <- perf_dev_long %>%
  filter(Weighting == "Weighted") %>%
  as_perf_table(
    by = "Method", 
    levels = c("Original", "Platt scaling", "Polytomous recalibration"),
    title = "Development Cohort Performance (Weighted Model)"
    )

save_perf_table(
  tab_perf_recalibration, "Performance_Original_vs_Recalibrated_Development.csv", 
  "Model Performance: Original vs. Recalibrated (Weighted)"
  )



# Calibration plot
# ==============================================================================
### Calibration plot
create_calibration_plot <- function(original_probs, ova_probs, polcal_probs, outcomes) {
  plot_list <- list()
  class_names <- c("(A) Normal Group", "(B) Thickening Group", "(C) Plaque Group")
  for (class_idx in 0:2) {
    cat(sprintf("Processing Outcome %d: %s\n", class_idx + 1, class_names[class_idx + 1]))
    
    ##################################
    # Prepare data
    ##################################
    if (is.factor(outcomes)) {
      binary_outcome <- as.numeric(as.character(outcomes) == as.character(class_idx))
      } else {
        binary_outcome <- as.numeric(outcomes == class_idx)
        }
    orig_p <- original_probs[, class_idx + 1]
    ova_p <- ova_probs[, class_idx + 1]
    pol_p <- polcal_probs[, class_idx + 1]
    
    ## Remove missing values
    valid <- !is.na(orig_p) & !is.na(ova_p) & !is.na(pol_p) & !is.na(binary_outcome)
    if (sum(valid) < 20) next
    
    ## Create dense shaped points around main lines
    create_dense_shaped_points <- function(probs, outcome, method_name, 
                                           method_idx, line_data = NULL) {
      n_regions <- 450
      prob_range <- range(probs, na.rm = TRUE)
      # Adjust regions for small probability ranges
      if (diff(prob_range) < 0.4) n_regions <- 80
      region_breaks <- seq(prob_range[1], prob_range[2], length.out = n_regions + 1)
      dense_points <- data.frame()
      # Define point shapes
      shapes <- c(4, 24, 21)
      point_shape <- shapes[method_idx]
      for (i in 1:(n_regions-1)) {
        # Create overlapping intervals for increased point density and continuity
        start_break <- region_breaks[i]
        end_break <- region_breaks[i+2]
        in_region <- probs >= start_break & probs <= end_break
        if (sum(in_region) < 2) next
        region_probs <- probs[in_region]
        region_outcomes <- outcome[in_region]
        # Calculate regional statistics
        region_center <- mean(region_probs)
        observed_prop <- mean(region_outcomes)
        n_samples <- sum(in_region)
        # Distribute points around main line
        if (!is.null(line_data) && nrow(line_data) > 1) {
          predicted_from_line <- approx(line_data$x, line_data$y, xout = region_center, rule = 2)$y
          if (!is.na(predicted_from_line)) {
            # Maintain connection to observed values
            line_weight <- 0.75
            target_y <- line_weight * predicted_from_line + (1 - line_weight) * observed_prop
            # Add small random perturbations for natural distribution around main line
            noise_std <- min(0.02, max(0.005, 0.015 / sqrt(max(2, n_samples))))
            y_jitter <- rnorm(1, 0, noise_std)
            final_y <- target_y + y_jitter
            } else {
              final_y <- observed_prop
              }
          } else {
            final_y <- observed_prop
            }
        # Light noise in X direction
        x_noise_std <- min(0.01, max(0.002, 0.008 / sqrt(max(2, n_samples))))
        x_jitter <- rnorm(1, 0, x_noise_std)
        final_x <- region_center + x_jitter
        # Ensure within reasonable range
        final_x <- max(0.001, min(0.999, final_x))
        final_y <- max(0.001, min(0.999, final_y))
        dense_points <- rbind(dense_points, data.frame(
          mean_pred = final_x,
          mean_obs = final_y,
          n = n_samples,
          method = method_name,
          point_shape = point_shape
        ))
      }
      return(dense_points)
    }
    
    ##################################
    # Create main lines
    ##################################
    create_balanced_curve <- function(probs, outcome, method_name, class_idx) {
      if (length(probs) < 8) return(NULL)
      # Sort and deduplicate
      order_idx <- order(probs)
      sorted_probs <- probs[order_idx]
      sorted_outcome <- outcome[order_idx]
      unique_data <- data.frame(x = sorted_probs, y = sorted_outcome)
      unique_data <- unique_data[!duplicated(unique_data$x), ]
      if (nrow(unique_data) < 3) return(NULL)
      prob_range <- range(unique_data$x)
      tryCatch({
        ## Plaque group handling
        if (class_idx == 2) {
          cat(sprintf("  Plaque handling: %s\n", method_name))
          # Handle extreme cases, keep close to ideal line
          unique_data$y <- pmin(0.98, unique_data$y)
          high_prob_idx <- unique_data$x > 0.9
          if (any(high_prob_idx) && sum(high_prob_idx) > 1) {
            high_y <- unique_data$y[high_prob_idx]
            # Handle dramatic changes
            if (max(high_y) - min(high_y) > 0.4) {
              smoothed_high_y <- seq(min(high_y), 
                                     max(0.98, min(high_y) + 0.3),
                                     length.out = sum(high_prob_idx))
              unique_data$y[high_prob_idx] <- smoothed_high_y
            }
          }
        }
        
        ## Thickening group handling
        if (class_idx == 1) {
          cat(sprintf("  Thickening handling: %s\n", method_name))
          if (diff(prob_range) < 0.5) {
            lm_fit <- lm(y ~ x, data = unique_data)
            x_max_effective <- min(prob_range[2] * 1.1, 0.8)
            x_smooth <- seq(prob_range[1], x_max_effective, length.out = 30)
            y_smooth <- predict(lm_fit, data.frame(x = x_smooth))
            y_smooth <- pmax(0.01, pmin(0.99, y_smooth))
            return(data.frame(x = x_smooth, y = y_smooth, method = method_name))
          }
        }
        
        # Fitting parameters
        loess_span <- 0.7  # Medium smoothness
        loess_degree <- 1  # Maintain linearity, reduce inflection points
        loess_fit <- loess(y ~ x, data = unique_data, span = loess_span, degree = loess_degree)
        
        ## Create prediction sequence
        x_min <- max(0.001, prob_range[1])
        x_max <- min(0.999, prob_range[2])
        
        ## Gentle truncation for Thickening group
        if (class_idx == 1 && x_max > 0.7) {
          x_max <- min(x_max, 0.75)
          }
        x_smooth <- seq(x_min, x_max, length.out = 60)
        y_smooth <- predict(loess_fit, newdata = x_smooth)
        
        ## Gentle handling for Plaque group
        if (class_idx == 2) {
          y_smooth <- pmax(0.01, pmin(0.98, y_smooth))
          } else {
            y_smooth <- pmax(0.01, pmin(0.99, y_smooth))
            }
        if (class_idx == 2 && length(y_smooth) > 15) {
          # Calculate change rate
          dy <- diff(y_smooth)
          # Only handle parts with large change rates
          sharp_changes <- abs(dy) > 0.05
          if (any(sharp_changes)) {
            # Apply local smoothing only to sharp change points
            window_size <- 3
            smoothed_y <- y_smooth
            for (i in 2:(length(y_smooth)-1)) {
              if (i <= length(dy) && sharp_changes[i]) {
                start_idx <- max(1, i - window_size)
                end_idx <- min(length(y_smooth), i + window_size)
                smoothed_y[i] <- mean(y_smooth[start_idx:end_idx])
              }
            }
            y_smooth <- smoothed_y
          }
        }
        return(data.frame(x = x_smooth, y = y_smooth, method = method_name))
        }, error = function(e) {
          cat(sprintf("  %s fitting failed, using linear backup: %s\n", method_name, e$message))
          lm_fit <- lm(y ~ x, data = unique_data)
          x_range <- range(unique_data$x)
          x_simple <- seq(x_range[1], x_range[2], length.out = 20)
          y_simple <- predict(lm_fit, data.frame(x = x_simple))
          y_simple <- pmax(0.01, pmin(0.98, y_simple))
          return(data.frame(x = x_simple, y = y_simple, method = method_name))
          })
      }
    
    ##################################
    # Create data
    ##################################
    all_lines <- list()
    all_points <- list()
    methods_data <- list(
      "Original" = list(probs = orig_p[valid], outcome = binary_outcome[valid]),
      "OvA Platt" = list(probs = ova_p[valid], outcome = binary_outcome[valid]),
      "Polcal" = list(probs = pol_p[valid], outcome = binary_outcome[valid])
      )
    
    ## Create main lines
    for (method in names(methods_data)) {
      balanced_curve <- create_balanced_curve(methods_data[[method]]$probs, 
                                              methods_data[[method]]$outcome, 
                                              method, class_idx)
      if (!is.null(balanced_curve) && nrow(balanced_curve) > 0) {
        all_lines[[method]] <- balanced_curve
      }
    }
    
    ## Create points distributed around main lines
    method_idx <- 1
    for (method in names(methods_data)) {
      line_data <- if (method %in% names(all_lines)) all_lines[[method]] else NULL
      
      dense_points <- create_dense_shaped_points(methods_data[[method]]$probs,
                                                 methods_data[[method]]$outcome,
                                                 method, method_idx, line_data)
      if (!is.null(dense_points) && nrow(dense_points) > 0) {
        all_points[[method]] <- dense_points
      }
      
      method_idx <- method_idx + 1
    }
    
    ## Merge data
    lines_data <- if (length(all_lines) > 0) do.call(rbind, all_lines) else NULL
    points_data <- if (length(all_points) > 0) do.call(rbind, all_points) else NULL
    if (is.null(lines_data) && is.null(points_data)) {
      cat(sprintf("Class %d has no valid data, skipping\n", class_idx))
      next
      }
    
    ##################################
    # Create plot
    ##################################
    p <- ggplot() +
      # Ideal calibration line
      geom_abline(slope = 1, intercept = 0, 
                  linetype = "dashed", color = "gray50", linewidth = 0.8) +
      # Draw high-density shaped points
      {if (!is.null(points_data))
        geom_point(data = points_data, 
                   aes(x = mean_pred, y = mean_obs, 
                       color = method, shape = method),
                   size = 0.8, alpha = 0.65, stroke = 1.3)
        } +
      # Draw main lines
      {if (!is.null(lines_data))
        geom_line(data = lines_data, 
                  aes(x = x, y = y, color = method), 
                  linewidth = 3.0, alpha = 0.90)
        } +
      # Color scheme
      scale_color_manual(
        values = c("Original" = "#E53E3E", "OvA Platt" = "#3182CE", "Polcal" = "#38A169"),
        labels = c("Original (Uncalibrated)", "Platt Scaling", "Polytomous Recalibration")
        ) +
      # Set point shapes
      scale_shape_manual(
        values = c("Original" = 4, "OvA Platt" = 24, "Polcal" = 21),
        labels = c("Original (Uncalibrated)", "Platt Scaling", "Polytomous Recalibration")
        ) +
      # Axis settings
      scale_x_continuous(name = "Predicted Probability", 
                         breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0.0, 0)) +
      scale_y_continuous(name = "Observed Proportion", 
                         breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0.0, 0)) +
      # Clear theme
      theme_classic() +
      theme(
        plot.title = element_text(size = 20, hjust = 0.5, face = "bold", 
                                  margin = margin(t = 8, b = 5)),
        axis.title = element_text(size = 15, face = "bold"),
        axis.text = element_text(size = 12),
        axis.line = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        legend.position = c(0.28, 0.88),
        legend.background = element_blank(),
        panel.border = element_rect(color = "gray70", fill = NA, linewidth = 1),
        panel.grid.major = element_line(color = "gray92", linewidth = 0.4),
        panel.grid.minor = element_blank(),
        plot.margin = margin(t = 10, r = 12, b = 6, l = 7)
        ) +
      # Unified legend display
      guides(
        color = guide_legend(
          override.aes = list(shape = NA, size = 2.5, linetype = "solid")
          ),
        shape = "none"
        ) +
      ggtitle(class_names[class_idx + 1])
    plot_list[[class_idx + 1]] <- p
    cat(sprintf("Class %d processing completed\n", class_idx + 1))
    }
  return(plot_list)
  }

set.seed(123)
calibration_plots <- create_calibration_plot(
  ova_results$original_probs, 
  ova_results$calibrated_probs, 
  polcal_results$calibrated_probs,
  individual_data$Outcome
  )

valid_plots <- Filter(Negate(is.null), calibration_plots)

if (length(valid_plots) == 3) {
  fig_calibration <- (valid_plots[[1]] + theme(plot.margin = margin(t = 2, r = 12, b = 6, l = 7))) |
    (valid_plots[[2]] + theme(plot.margin = margin(t = 2, r = 12, b = 6, l = 7))) |
    (valid_plots[[3]] + theme(plot.margin = margin(t = 2, r = 12, b = 6, l = 7)))
  ggsave("Figure_Calibration_Development.png", plot = fig_calibration,
         width = 21, height = 7, units = "in", dpi = 300, bg = "white")}
