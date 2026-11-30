# Nuisance-training subset of the user-supplied helpers_LinLiu.R.
# Matching upstream: Kerollos Wanis (2023), src/estimation_functions.R,
# Falsification-using-higher-order-influence-functions, commit
# 07318b6c7125df11e6173178b0d9b6b2d2b3732d.
# https://github.com/KerollosWanis/Falsification-using-higher-order-influence-functions
# Copyright (c) 2023 KerollosWanis. MIT: third_party/LICENSE-Wanis.txt.
# See REPRODUCIBILITY.md for the code comparison and BibTeX citation.
# The supplied file modifies the upstream tuning functions. Their bodies are
# preserved here, including known RNG, tie-selection and spline-basis issues.
# Requires parallel, pbapply, gbm, ranger, splines and glmnet to be attached by
# the caller, as in the original application workflow.

calc_mse <- function(true, pred){

  mse <- sum((true-pred)^2) / length(pred)

  return(mse)
}

calc_logloss <- function(true, pred){

  pred <- pmax(pmin(1-1e-15, pred), 1e-15)

  logloss <- -sum(true*log(pred) + (1-true)*log(1-pred)) / length(pred)

  return(logloss)
}

get_CV_ids <- function(data, k){

  folds_ids <- sample(cut(1:nrow(data), breaks = k, labels = FALSE),
                      size = nrow(data),
                      replace = FALSE)

  return(folds_ids)

}

find_params_boosted_tree_model <- function(x, y, loss, family, nfold, tree_depth,
                                           shrinkage_factor, num_trees, num_cores){

  params <- expand.grid(n.trees = num_trees, interaction.depth = tree_depth,
                        shrinkage = shrinkage_factor)

  cv_test_loss <- vector(length=nrow(params))

  test_preds <- vector(length=nrow(x))

  cl <- makeCluster(num_cores)

  clusterEvalQ(cl, library(gbm))

  clusterExport(cl, c('params', 'nfold', 'y', 'x', 'get_CV_ids', 'loss',
                      'calc_mse', 'test_preds'),
                envir=environment())

  gbm_out <-
    pbsapply(1:nrow(params), function(iter){

      cv_ids <- get_CV_ids(x, k=nfold)

      for (k in 1:nfold) {

        train_indices <- which(cv_ids != k)

        test_indices <- which(cv_ids == k)

        model <-
          gbm(formula = Y~., data = data.frame(Y=y[train_indices], x[train_indices, ,drop=FALSE]),
              n.trees = params$n.trees[iter], interaction.depth = params$interaction.depth[iter], shrinkage = params$shrinkage[iter],
              distribution = family)

        test_preds[which(cv_ids == k)] <- predict(model, type='response', n.trees = model$n.trees,
                                                  newdata = x[test_indices, ,drop=FALSE])

      }

      loss(y, test_preds)

    }, cl=cl)

  stopCluster(cl)

  best_params <- as.list(c(params[which(gbm_out == min(gbm_out)), ]))
  best_params$attempted_params <- params
  best_params$loss <- gbm_out

  return(best_params)

}

find_params_random_forest_model <- function(x, y, nfold, loss, family,
                                            num_trees, num_vars, num_cores){

  params <- expand.grid(num.trees = num_trees, mtry = num_vars)

  cv_test_logloss <- vector(length=nrow(params))

  test_preds <- vector(length=nrow(x))

  cl <- makeCluster(num_cores)

  clusterEvalQ(cl, library(ranger))

  clusterExport(cl, c('params', 'nfold', 'y',
                      'x', 'get_CV_ids', 'loss', 'test_preds'),
                envir=environment())

  rf_out <-
    pbsapply(1:nrow(params), function(iter){

      cv_ids <- get_CV_ids(x, k=nfold)

      for (k in 1:nfold) {

        train_indices <- which(cv_ids != k)

        test_indices <- which(cv_ids == k)

        if(family == "bernoulli") {
          model <-
            ranger(formula = Y~.,
                   data = data.frame(Y=as.factor(y[train_indices]),
                                     x[train_indices, ,drop=FALSE]),
                   num.trees = params$num.trees[iter],
                   mtry = params$mtry[iter],
                   probability = TRUE, oob.error = FALSE)
          test_preds[which(cv_ids == k)] <- predict(model, type='response',
                                                    data = x[test_indices, ,drop=FALSE])$predictions[, 2]

        }
        if(family == "gaussian") {
          model <-
            ranger(formula = Y~.,
                   data = data.frame(Y=y[train_indices],
                                     x[train_indices, ,drop=FALSE]),
                   num.trees = params$num.trees[iter],
                   mtry = params$mtry[iter],
                   probability = FALSE, oob.error = FALSE)
          test_preds[which(cv_ids == k)] <- predict(model, type='response',
                                                    data = x[test_indices, ,drop=FALSE])$predictions
        }
      }

      loss(y, test_preds)

    }, cl=cl)

  stopCluster(cl)

  best_params <- as.list(c(params[which(rf_out == min(rf_out)), ]))
  best_params$attempted_params <- params
  best_params$loss <- rf_out

  return(best_params)

}

find_params_lasso <- function(x, y, binary_vars = NULL, continuous_vars = NULL, nfold,
                              continuous_var_spline_knots = 3, degree_of_interactions = 1, family = "gaussion"){

  params <- list()

  continuous_vars_splined <- switch(
    is.null(continuous_vars) + 1,
    paste0('ns(', continuous_vars, ',', continuous_var_spline_knots - 1, ')'),
    NULL
  )

  formula_vars <- c(
    switch(is.null(binary_vars) + 1, binary_vars, NULL),
    switch(is.null(continuous_vars_splined) + 1, continuous_vars_splined, NULL)
  )

  if (degree_of_interactions > 1) {

    formula_RHS <- paste('(',paste(formula_vars, collapse = " + "), ')^', degree_of_interactions)

  } else {

    formula_RHS <- paste(formula_vars, collapse = " + ")

  }

  params$model_formula <- as.formula(paste('~', formula_RHS))

  X_matrix <- model.matrix(params$model_formula, x)[,-1]

  params$lambda <- cv.glmnet(y = y, x = X_matrix, family=family, alpha=1, intercept=T, nfolds=nfold)$lambda.min

  return(params)

}

# Application loss, tuning-summary and result-formatting utilities.
square_loss <- function(u, w) sum((u-w)^2) / length(u)
log_loss <- function(u, w){

  w <- pmax(pmin(1-1e-15, w), 1e-15)

  logloss <- -sum(u*log(w) + (1-u)*log(1-w)) / length(w)

  return(logloss)
}
`%||%` <- function(x, y) if (!is.null(x)) x else y

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}

choose_df_10x <- function(run_once) {
  chosen <- replicate(10, {
    fit <- run_once()
    fit$df.or.h %||% NA_real_
  })
  df_final <- as.integer(round(safe_median(chosen)))
  list(chosen = chosen, final = df_final)
}

choose_h_10x <- function(run_once) {
  chosen <- replicate(10, {
    fit <- run_once()
    fit$df.or.h %||% NA_real_
  })
  h_final <- safe_median(chosen)
  list(chosen = chosen, final = h_final)
}

choose_lprobust_h_10x <- function(run_once) {
  chosen <- replicate(10, {
    fit <- try(run_once(), silent = TRUE)
    if (inherits(fit, "try-error")) return(NA_real_)
    mean(fit$Estimate[, "h"], na.rm = TRUE)
  })
  h_final <- safe_median(chosen)
  list(chosen = chosen, final = h_final)
}

run_with_fixed_df <- function(run_once, df_value) {
  run_once(df.seq = df_value)
}

run_with_fixed_h <- function(run_once, h_value) {
  run_once(hseq = h_value)
}

run_lprobust_with_fixed_h <- function(run_once, h_value) {
  run_once(h = h_value)
}

lpoly_fmt <- function(lp) list(
  est    = lp$Estimate[,"tau.us"],
  se     = lp$Estimate[,"se.us"],
  est.bc = lp$Estimate[,"tau.bc"],
  se.rb  = lp$Estimate[,"se.rb"],
  h      = mean(lp$Estimate[,"h"])
)

