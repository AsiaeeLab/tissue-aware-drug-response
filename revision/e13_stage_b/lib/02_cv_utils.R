# E10 CHANGE: isolated copy of doc/bioinformatics/revision/code/e1_nested/lib/02_cv_utils.R; E10 paths and adaptations below.
# Provenance: methods/02_cv_utils.R, lines 1-196; byte-identical source below.
#' =============================================================================
#' Drug Response Prediction - Cross-Validation Utilities
#' =============================================================================
#'
#' This script provides cross-validation functions with CORRECT standard error
#' calculation. This fixes the SE vs SD bug in the original implementation.
#'
#' Key fix: cvsd = sd(cv_errors) / sqrt(K)  [SE, not SD]
#'
#' Usage:
#'   library(here)
#'   source(here("methods", "00_paths.R"))
#'   source(here("methods", "01_data_utils.R"))
#'   source(here("methods", "02_cv_utils.R"))
#'
#' =============================================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(caret)
})

#' -----------------------------------------------------------------------------
#' Custom Cross-Validation with Correct SE
#' -----------------------------------------------------------------------------

#' Cross-validation for elastic net with proper per-fold preprocessing
#'
#' This function performs CV with feature selection INSIDE each fold,
#' avoiding data leakage. It returns standard ERROR (not SD).
#'
#' @param x Feature matrix
#' @param y Response vector
#' @param alpha Elastic net mixing parameter
#' @param nfolds Number of CV folds
#' @param lambda Optional lambda sequence
#' @param var_thresh Variance threshold for feature filtering
#' @param cor_thresh Correlation threshold for feature filtering
#' @param seed Random seed for fold creation
#' @return List with cvm (mean CV error), cvse (standard error), lambda, etc.
my_cv_glmnet <- function(x, y, alpha = 0.5, nfolds = CV_NFOLDS,
                          lambda = NULL, var_thresh = VARIANCE_THRESHOLD,
                          cor_thresh = CORRELATION_THRESHOLD,
                          seed = NULL,
                          foldid = NULL) {

  n <- nrow(x)

  # Create folds (allow externally provided fold IDs)
  if (!is.null(foldid)) {
    folds <- foldid
  } else {
    if (!is.null(seed)) set.seed(seed)
    folds <- createFolds(y, k = nfolds, list = FALSE)
  }

  # Storage for results
  cv_errors <- NULL
  internal_lambda <- lambda

  for (k in 1:nfolds) {
    # Split data
    train_idx <- folds != k
    test_idx <- folds == k

    x_train <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test <- x[test_idx, , drop = FALSE]
    y_test <- y[test_idx]

    # Preprocess TRAINING data only (feature selection + scaling)
    preproc <- preprocess_features(x_train, y_train,
                                    var_thresh = var_thresh,
                                    cor_thresh = cor_thresh,
                                    scale_features = TRUE)

    x_train_proc <- preproc$x

    # Skip if too few features
    if (ncol(x_train_proc) < 2) {
      warning(sprintf("Fold %d: Only %d features after filtering, skipping",
                      k, ncol(x_train_proc)))
      next
    }

    # Apply same preprocessing to TEST data
    x_test_proc <- apply_preprocessing(x_test, preproc)

    # Ensure same features in train and test
    common_features <- intersect(colnames(x_train_proc), colnames(x_test_proc))
    x_train_proc <- x_train_proc[, common_features, drop = FALSE]
    x_test_proc <- x_test_proc[, common_features, drop = FALSE]

    # Fit model on training data
    if (k == 1 && is.null(lambda)) {
      # First fold: let glmnet determine lambda sequence
      fit <- glmnet(x_train_proc, y_train, alpha = alpha, nlambda = 100)
      internal_lambda <- fit$lambda
      cv_errors <- matrix(NA, nrow = nfolds, ncol = length(internal_lambda))
    } else {
      fit <- glmnet(x_train_proc, y_train, alpha = alpha,
                    lambda = internal_lambda)
    }

    # Predict on test data
    y_pred <- predict(fit, newx = x_test_proc, s = internal_lambda)

    # Compute MSE for each lambda
    fold_mse <- colMeans((y_test - y_pred)^2)

    # Store results (handle potential lambda mismatch)
    if (length(fold_mse) == ncol(cv_errors)) {
      cv_errors[k, ] <- fold_mse
    } else {
      # Lambda sequences might differ slightly - interpolate if needed
      cv_errors[k, 1:min(length(fold_mse), ncol(cv_errors))] <-
        fold_mse[1:min(length(fold_mse), ncol(cv_errors))]
    }
  }

  # Remove any all-NA rows (failed folds)
  valid_folds <- rowSums(!is.na(cv_errors)) > 0
  cv_errors <- cv_errors[valid_folds, , drop = FALSE]
  n_valid_folds <- sum(valid_folds)

  if (n_valid_folds < 2) {
    stop("Fewer than 2 valid folds completed")
  }

  # Compute mean and STANDARD ERROR (not SD!)
  cvm <- colMeans(cv_errors, na.rm = TRUE)
  cvsd <- apply(cv_errors, 2, sd, na.rm = TRUE)
  cvse <- cvsd / sqrt(n_valid_folds)  # THIS IS THE KEY FIX

  # Find optimal lambda
  min_idx <- which.min(cvm)
  lambda_min <- internal_lambda[min_idx]

  # Find lambda.1se (largest lambda within 1 SE of minimum)
  threshold <- cvm[min_idx] + cvse[min_idx]
  lambda_1se_idx <- max(which(cvm <= threshold))
  lambda_1se <- internal_lambda[lambda_1se_idx]

  return(list(
    lambda = internal_lambda,
    cvm = cvm,
    cvse = cvse,              # Standard ERROR
    cvsd = cvsd,              # Also keep SD for reference
    nfolds = n_valid_folds,
    lambda.min = lambda_min,
    lambda.1se = lambda_1se,
    alpha = alpha,
    cv_errors = cv_errors     # Raw fold errors for diagnostics
  ))
}

#' Grid search over alpha values
#'
#' @param x Feature matrix
#' @param y Response vector
#' @param alphas Vector of alpha values to try
#' @param nfolds Number of CV folds
#' @param seed Random seed
#' @return List with results for each alpha and optimal parameters
cv_tune_alpha <- function(x, y, alphas = ALPHA_GRID, nfolds = CV_NFOLDS,
                           seed = GLOBAL_SEED, foldid = NULL) {

  results <- list()
  min_errors <- numeric(length(alphas))

  for (i in seq_along(alphas)) {
    alpha <- alphas[i]
    message(sprintf("  Testing alpha = %.1f", alpha))

    cv_result <- my_cv_glmnet(x, y, alpha = alpha, nfolds = nfolds,
                              seed = seed, foldid = foldid)
    results[[i]] <- cv_result
    min_errors[i] <- min(cv_result$cvm, na.rm = TRUE)
  }

  # Find best alpha
  best_idx <- which.min(min_errors)
  best_alpha <- alphas[best_idx]
  best_result <- results[[best_idx]]

  return(list(
    alphas = alphas,
    all_results = results,
    min_errors = min_errors,
    alpha.min = best_alpha,
    lambda.min = best_result$lambda.min,
    lambda.1se = best_result$lambda.1se,
    best_cvm = min(best_result$cvm),
    best_cvse = best_result$cvse[which.min(best_result$cvm)]
  ))
}
