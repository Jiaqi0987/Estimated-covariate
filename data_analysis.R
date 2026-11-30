#!/usr/bin/env Rscript
# NLSY97 application: sample preparation, nuisance training, conditional
# treatment-effect estimation and figures. Run from the project root.

# ---- 1. Files and settings ----
data_file <- file.path("data", "edurose_socioeconomicsubet_nlsy97_20221125.dta")
results_dir <- file.path("results", "application")
figures_dir <- "figures"
num_cores <- 7L

input_path <- normalizePath(data_file, mustWork = TRUE)
helper_path <- normalizePath("src/application_helpers.R", mustWork = TRUE)
source(helper_path)
cores <- num_cores
stopifnot(length(cores) == 1L, is.finite(cores), cores >= 1L)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
if (any(file.exists(file.path(results_dir, c("application.rds", "nuisances.rds")))))
  stop("Use a new results directory to preserve the existing fitted inputs.")
outdir <- results_dir

# ---- 2. Read the prepared survey data and define the analysis sample ----
dat <- haven::read_dta(input_path)
library(nprobust)
library(pbapply)
library(dplyr)
library(parallel)
library(splines)
library(ranger)
library(glmnet)
library(gbm)
## Pre-processing ##
# Historical complete-case restriction covers ALL columns of the prepared file,
# not only the model variables. Changing its columns can change the sample.
dat <- dat %>% filter(complete.cases(.))
x_names <- c("male", "black", "hisp", "i_daded", "i_momed", "i_parinc",
             "i_intact", "i_sibsz", "i_rural", "i_south", "i_abil",
             "i_gpa", "i_hsprog", "i_mar18", "i_parent18", "i_delinq",
             "i_freduasp", "i_tchgd", "i_schsafe","good")

y_name <- "unempprop"
a_name <- "compcoll25"

y <- pull(dat, y_name)
a <- pull(dat, a_name)
x <- dat %>% dplyr::select(x_names)
n <- length(y)
stopifnot(n >= 10, all(is.finite(y)), all(a %in% c(0, 1)))
# Labels in a Stata file are retained by haven; do not treat negative survey
# missing codes as ordinary values without checking the upstream preparation.
n.trt = sum(a==1)
n.ctrl = sum(a==0)
# ---- 3. Define outer folds and initialize nuisance predictions ----
nsplits <- 5;
set.seed(10)
s<- sample(rep(1:nsplits, ceiling(n/nsplits))[1:n])

# store nuisance estimates
nuisance_pi <- data.frame(pihat_gbm=numeric(n),
                          pihat_rf=numeric(n),
                          pihat_gam=numeric(n),
                          pihat_lasso=numeric(n),
                          pihat_glm = numeric(n),
                          pihat_stacked=numeric(n))
nuisance_mu1 <- data.frame(mu1hat_gbm=numeric(n),
                           mu1hat_rf=numeric(n),
                           mu1hat_gam=numeric(n),
                           mu1hat_lasso=numeric(n),
                           mu1hat_lm = numeric(n),
                           mu1hat_stacked=numeric(n))
nuisance_mu0 <- data.frame(mu0hat_gbm=numeric(n),
                           mu0hat_rf=numeric(n),
                           mu0hat_gam=numeric(n),
                           mu0hat_lasso=numeric(n),
                           mu0hat_lm = numeric(n),
                           mu0hat_stacked=numeric(n))

continuous_vars <- c("i_parinc", "i_abil", "i_daded", "i_momed", "i_sibsz", "i_gpa")
binary_vars <- setdiff(colnames(x), continuous_vars)




# ---- 4. Tune and fit nuisance learners within each outer split ----
for(k in 1:nsplits) {

  print(paste0("Considering split # ", k, " out of ", nsplits))

  test.idx <- k == s
  train.idx <- k != s

  if(all(!train.idx)) train.idx <- test.idx

  x.tr <- x[train.idx, ]
  x.te <- x[test.idx, ]
  y.tr <- y[train.idx]
  y.te <- y[test.idx]
  a.tr <- a[train.idx]
  a.te <- a[test.idx]

  dat.pi <- cbind(a=a.tr, x.tr)
  dat1.mu <- cbind(y=y.tr[a.tr==1], x.tr[a.tr==1, ])
  dat0.mu <- cbind(y=y.tr[a.tr==0], x.tr[a.tr==0, ])
  # Tuning parameter
  params_gbm_pi <- find_params_boosted_tree_model(x = x.tr,
                                                  y = a.tr,
                                                  loss = log_loss,
                                                  family = "bernoulli",
                                                  nfold = 5,
                                                  tree_depth = 1:3,
                                                  shrinkage_factor = c(0.1, 0.05, 0.01, 0.005),
                                                  num_trees = c(200, 500, 1000, 2000),
                                                  num_cores = cores)

  params_gbm_mu1 <- find_params_boosted_tree_model(x = x.tr[a.tr==1, ],
                                                   y = y.tr[a.tr==1],
                                                   loss = square_loss,
                                                   family = "gaussian",
                                                   nfold = 5,
                                                   tree_depth = 1:3,
                                                   shrinkage_factor = c(0.1, 0.05, 0.01, 0.005),
                                                   num_trees = c(200, 500, 1000, 2000),
                                                   num_cores = cores)

  params_gbm_mu0 <- find_params_boosted_tree_model(x = x.tr[a.tr==0, ],
                                                   y = y.tr[a.tr==0],
                                                   loss = square_loss,
                                                   family = "gaussian",
                                                   nfold = 5,
                                                   tree_depth = 1:3,
                                                   shrinkage_factor = c(0.1, 0.05, 0.01, 0.005),
                                                   num_trees = c(200, 500, 1000, 2000),
                                                   num_cores = cores)

  params_rf_pi <- find_params_random_forest_model(x = x.tr,
                                                  y = a.tr,
                                                  loss = log_loss,
                                                  family = "bernoulli",
                                                  nfold = 5,
                                                  num_trees = c(200, 500, 1000, 2000),
                                                  num_vars = c(2, 3, 5, 7),
                                                  num_cores = cores)

  params_rf_mu1 <- find_params_random_forest_model(x = x.tr[a.tr == 1, ],
                                                   y = y.tr[a.tr == 1],
                                                   loss = square_loss,
                                                   family = "gaussian",
                                                   nfold = 5,
                                                   num_trees = c(200, 500, 1000, 2000),
                                                   num_vars = c(2, 3, 5, 7),
                                                   num_cores = cores)

  params_rf_mu0 <- find_params_random_forest_model(x = x.tr[a.tr == 0, ],
                                                   y = y.tr[a.tr == 0],
                                                   loss = square_loss,
                                                   family = "gaussian",
                                                   nfold = 5,
                                                   num_trees = c(200, 500, 1000, 2000),
                                                   num_vars = c(2, 3, 5, 7),
                                                   num_cores = cores)
  params_lasso_mu1 = find_params_lasso(x = x.tr[a.tr==1, ], y = y.tr[a.tr == 1],
                                       binary_vars = binary_vars, continuous_vars = continuous_vars, nfold = 5,
                                       continuous_var_spline_knots = 3, degree_of_interactions = 2, family = "gaussian")
  params_lasso_mu0 = find_params_lasso(x = x.tr[a.tr==0, ], y = y.tr[a.tr == 0],
                                       binary_vars = binary_vars, continuous_vars = continuous_vars, nfold = 5,
                                       continuous_var_spline_knots = 3, degree_of_interactions = 2, family = "gaussian")
  params_lasso_pi = find_params_lasso(x = x.tr, y = a.tr, binary_vars = binary_vars, continuous_vars = continuous_vars, nfold = 5,
                                      continuous_var_spline_knots = 3, degree_of_interactions = 2, family = "binomial")

  # fit learners on the train dataset
  gbm_pi <- gbm(formula = a~.,
                data = dat.pi,
                interaction.depth = params_gbm_pi$interaction.depth,
                shrinkage = params_gbm_pi$shrinkage,
                n.trees = params_gbm_pi$n.trees,
                distribution = "bernoulli")

  gbm_mu1 <- gbm(formula = y~.,
                 data = dat1.mu,
                 interaction.depth = params_gbm_mu1$interaction.depth,
                 shrinkage = params_gbm_mu1$shrinkage,
                 n.trees = params_gbm_mu1$n.trees,
                 distribution = "gaussian")

  gbm_mu0 <- gbm(formula = y~.,
                 data = dat0.mu,
                 interaction.depth = params_gbm_mu0$interaction.depth,
                 shrinkage = params_gbm_mu0$shrinkage,
                 n.trees = params_gbm_mu0$n.trees,
                 distribution = "gaussian")

  rf_pi <- ranger(formula = a~.,
                  data = cbind(a = factor(a.tr, levels = c(0,1)), x.tr),
                  num.trees = params_rf_pi$num.trees,
                  mtry = params_rf_pi$mtry,
                  probability = T, oob.error = F)

  rf_mu0 <- ranger(formula = y~.,
                   data = dat0.mu,
                   num.trees = params_rf_mu0$num.trees,
                   mtry = params_rf_mu0$mtry,
                   probability = F, oob.error = F)

  rf_mu1 <- ranger(formula = y~.,
                   data = dat1.mu,
                   num.trees = params_rf_mu1$num.trees,
                   mtry = params_rf_mu1$mtry,
                   probability = F, oob.error = F)

  X_tr_mu1 <- model.matrix(params_lasso_mu1$model_formula, x.tr[a.tr ==1,])[,-1]
  lasso_mu1 =  glmnet(y = y.tr[a.tr ==1], x = X_tr_mu1,
                      family="gaussian", alpha=1, intercept=T, lambda = params_lasso_mu1$lambda)
  X_tr_mu0 <- model.matrix(params_lasso_mu0$model_formula, x.tr[a.tr ==0,])[,-1]
  lasso_mu0 = glmnet(y = y.tr[a.tr ==0], x = X_tr_mu0,
                     family="gaussian", alpha=1, intercept=T, lambda = params_lasso_mu0$lambda)
  X_tr_pi <- model.matrix(params_lasso_pi$model_formula, x.tr)[,-1]
  lasso_pi = glmnet(y = a.tr, x = X_tr_pi, family = "binomial", alpha = 1, intercept = T, lambda = params_lasso_pi$lambda)

  gam_pi <- mgcv::gam(a ~ s(i_parinc, k=20) + s(i_abil, k = 20) +
                        (male + black + hisp + i_daded + i_momed + i_intact +
                           i_sibsz + i_south + i_rural  + i_gpa + i_hsprog + i_mar18
                         + i_parent18 + i_delinq + i_freduasp + i_tchgd +
                           i_schsafe),
                      data = dat.pi, family=binomial())

  gam_mu1 <- mgcv::gam(y ~ s(i_parinc, k=20) + s(i_abil, k = 20) +
                         (male + black + hisp + i_daded + i_momed + i_intact +
                            i_sibsz + i_south + i_rural  + i_gpa + i_hsprog + i_mar18
                          + i_parent18 + i_delinq + i_freduasp + i_tchgd +
                            i_schsafe),
                       data = dat1.mu, family=gaussian())

  gam_mu0 <- mgcv::gam(y ~ s(i_parinc, k=20) + s(i_abil, k = 20) +
                         (male + black + hisp + i_daded + i_momed + i_intact +
                            i_sibsz + i_south + i_rural  + i_gpa + i_hsprog + i_mar18
                          + i_parent18 + i_delinq + i_freduasp + i_tchgd +
                            i_schsafe),
                       data = dat0.mu, family=gaussian())
  glm_pi = glm(a~. , data = dat.pi, family = binomial)
  lm_mu1 = lm(y~., data = dat1.mu)
  lm_mu0 = lm(y~., data = dat0.mu)


  # predict on the test set
  nuisance_pi[test.idx, "pihat_gbm"] <- predict(gbm_pi, type='response',
                                              n.trees=gbm_pi$n.trees,
                                              newdata = x.te)

  nuisance_mu1[test.idx, "mu1hat_gbm"] <- predict(gbm_mu1, type='response',
                                               n.trees=gbm_mu1$n.trees,
                                               newdata = x.te)

  nuisance_mu0[test.idx, "mu0hat_gbm"] <- predict(gbm_mu0, type='response',
                                               n.trees=gbm_mu0$n.trees,
                                               newdata = x.te)

  nuisance_pi[test.idx, "pihat_rf"] <- predict(rf_pi, type='response',
                                             data = x.te)$predictions[,2]
  nuisance_mu0[test.idx, "mu0hat_rf"] <- predict(rf_mu0,
                                             data = x.te)$predictions
  nuisance_mu1[test.idx, "mu1hat_rf"] <- predict(rf_mu1,
                                             data = x.te)$predictions

  X_te <- model.matrix(params_lasso_mu0$model_formula, x.te)[,-1]
  nuisance_mu0[test.idx, "mu0hat_lasso"] =  predict(lasso_mu0, type='response',
                                                 newx = X_te) %>% as.numeric()
  X_te <- model.matrix(params_lasso_mu1$model_formula, x.te)[,-1]
  nuisance_mu1[test.idx, "mu1hat_lasso"] =  predict(lasso_mu1, type='response',
                                                 newx = X_te) %>% as.numeric()
  X_te <- model.matrix(params_lasso_pi$model_formula, x.te)[,-1]
  nuisance_pi[test.idx, "pihat_lasso"] =  predict(lasso_pi, type='response',
                                                 newx = X_te) %>% as.numeric()
  nuisance_mu0[test.idx, "mu0hat_gam"] <- predict(gam_mu0, type="response",
                                                  newdata = x.te)
  nuisance_mu1[test.idx, "mu1hat_gam"] <- predict(gam_mu1, type="response",
                                                  newdata = x.te)
  nuisance_pi[test.idx, "pihat_gam"] <- predict(gam_pi, type="response",
                                                newdata=x.te)
  nuisance_pi[test.idx, "pihat_glm"] = predict(glm_pi, newdata = x.te, type ="response")
  nuisance_mu1[test.idx,"mu1hat_lm"] = predict(lm_mu1, newdata = x.te)
  nuisance_mu0[test.idx,"mu0hat_lm"] = predict(lm_mu0, newdata = x.te)


  # Historical stacking fits the meta learner on this outer test fold itself.
  # These stacked predictions are NOT fully out-of-fold; see the application audit.
  meta_model_pi <- glm(
    a~.,
    data    = data.frame(cbind(a =  a.te, nuisance_pi[test.idx,1:5])),
    family  = binomial()
  )

  # meta model to predict mu1hat
  meta_model_mu1 <- glm(
    y~.,
    data    = data.frame(cbind(y = y.te[a.te==1], nuisance_mu1[test.idx,1:5][a.te==1,])),
    family  = gaussian()
  )

  # meta model to predict mu0hat
  meta_model_mu0 <- glm(
    y~.,
    data    = data.frame(cbind(y = y.te[a.te==0], nuisance_mu0[test.idx,1:5][a.te==0,])),
    family  = gaussian()
  )


  # combine the estimation into the meta model
  nuisance_pi[test.idx, "pihat_stacked"] = predict(meta_model_pi, newdata  = nuisance_pi[test.idx,], type = "response")
  nuisance_mu1[test.idx,"mu1hat_stacked"] = predict(meta_model_mu1, newdata = nuisance_mu1[test.idx,])
  nuisance_mu0[test.idx,"mu0hat_stacked"] = predict(meta_model_mu0, newdata = nuisance_mu0[test.idx,])

}


# ---- 5. Save aligned inputs and plot nuisance losses ----
# Save raw observed y here. The historical exploratory script instead exported
# a pseudo-outcome under the name y; using a pseudo-outcome again in the next stage
# would apply the AIPW transformation twice.
ids <- if ("R0000100" %in% names(dat)) dat$R0000100 else seq_len(n)
provenance <- list(input_md5=tools::md5sum(input_path),
                   helper_md5=tools::md5sum(helper_path), seed=10L,
                   session=sessionInfo(), stacked_cross_fitted=FALSE)
saveRDS(list(y=y, a=a, id=ids, fold=s, x_names=x_names,
             outcome=y_name, treatment=a_name, provenance=provenance),
        file.path(outdir,"application.rds"))
saveRDS(list(nuisance_pi=nuisance_pi, nuisance_mu0=nuisance_mu0,
             nuisance_mu1=nuisance_mu1, id=ids, fold=s, provenance=provenance),
        file.path(outdir,"nuisances.rds"))
# These two files contain individual records and MUST remain local.
source("process_application_outputs.R", local=TRUE)
plot_cv_nuisance_losses(nuisance_pi,nuisance_mu1,nuisance_mu0,y,a,s,
  filename=file.path(figures_dir,"cv_nuisance_losses.pdf"),width=8,height=5)

# ---- 6. Build the effect pseudo-outcome from observed y and stacked nuisances ----
# Reload the saved inputs so this stage uses the same aligned files as a rerun.
application_path <- normalizePath(file.path(results_dir, "application.rds"), mustWork = TRUE)
nuisances_path <- normalizePath(file.path(results_dir, "nuisances.rds"), mustWork = TRUE)
outdir <- figures_dir
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
  library(nprobust); library(splines); library(splines2)
  library(MASS); library(glmnet)
})

source("src/estimator_functions.R", local=TRUE)

# ---- load data ----
# Observed outcomes and nuisance predictions must have identical observation order.
dat <- readRDS(application_path)
nuisances <- readRDS(nuisances_path)
# New prepared inputs carry IDs; old inputs require manually verified ordering.
if (!is.null(dat$id) || !is.null(nuisances$id)) {
  stopifnot(!is.null(dat$id), !is.null(nuisances$id), identical(dat$id,nuisances$id))
}
a <- as.numeric(dat$a)
y_observed <- as.numeric(dat$y)
pihat <- as.numeric(nuisances$nuisance_pi$pihat_stacked)
mu0hat <- as.numeric(nuisances$nuisance_mu0$mu0hat_stacked)
mu1hat <- as.numeric(nuisances$nuisance_mu1$mu1hat_stacked)
n <- length(y_observed)
stopifnot(n > 0, length(a) == n, length(pihat) == n,
          length(mu0hat) == n, length(mu1hat) == n,
          all(a %in% c(0, 1)), all(is.finite(y_observed)),
          all(is.finite(pihat)), all(pihat > 0 & pihat < 1),
          all(is.finite(mu0hat)), all(is.finite(mu1hat)))
muhat <- mu1hat - mu0hat
# Augmented inverse-probability-weighted treatment-effect pseudo-outcome.
y <- muhat + a * (y_observed - mu1hat) / pihat -
  (1 - a) * (y_observed - mu0hat) / (1 - pihat)
stopifnot(all(is.finite(y)))
eval.pts <- seq(quantile(pihat, 0.05), quantile(pihat, 0.95), length.out = 50)
input_provenance <- list(
  application_path = application_path, nuisances_path = nuisances_path,
  md5 = tools::md5sum(c(application_path, nuisances_path)),
  nuisance_choice = "stacked", evaluation_quantiles = c(0.05, 0.95),
  outcome = "mu1-mu0 + a*(observed_y-mu1)/p - (1-a)*(observed_y-mu0)/(1-p)",
  seed = 20261123L)
set.seed(input_provenance$seed)
if (capabilities("cairo")) options(bitmapType = "cairo")

message("n = ", n, "  |  pihat range: [", round(min(pihat),3),
        ", ", round(max(pihat),3), "]")
message("eval.pts range: [", round(min(eval.pts),3),
        ", ", round(max(eval.pts),3), "]")

# ---- calibrate pihat via isotonic regression ----
eps <- 1e-6
rhat_star_fit <- isoreg(x = pihat, y = a)
rhat_star     <- numeric(n)
rhat_star[order(pihat)] <- rhat_star_fit$yf
pihat_cali <- pmin(pmax(rhat_star, eps), 1 - eps)

# ---- estimate derivative m'(pihat) via lprobust ----
eval_dense <- seq(min(pihat) - 0.01, max(pihat) + 0.01, length.out = 200)
eval_dense <- pmax(pmin(eval_dense, 1 - eps), eps)

der_fit   <- lprobust(y = y, x = pihat, eval = eval_dense,
                      deriv = 1, kernel = "gau")$Estimate[, "tau.us"]
der.est      <- approx(x = eval_dense, y = der_fit, xout = pihat,      rule = 2)$y
der.est_cali <- approx(x = eval_dense, y = der_fit, xout = pihat_cali, rule = 2)$y

# ---- tuning grids ----
df.seq.fourier <- seq(1,9)
df.seq.poly    <- seq(1,9)
df.seq.bs      <- seq(1,9)
h.seq          <- seq(0.05, 0.2, length.out = 15)

# ---- repeated tuning and final estimators ----
tuning <- list()

# ---- 7. Tune and fit PI, CPI, BC and calibrated estimators ----
message("Running PI tuning ...")
tuning$PI <- list(
  fourier = choose_df_10x(function(df.seq = df.seq.fourier) {
    cpi.spline(y = y, rhat = pihat, a = a, eval = eval.pts,
               der.est = 0, df.seq = df.seq, basis = "fourier")
  }),
  bs = choose_df_10x(function(df.seq = df.seq.bs) {
    cpi.spline(y = y, rhat = pihat, a = a, eval = eval.pts,
               der.est = 0, df.seq = df.seq, basis = "bspline")
  }),
  poly = choose_df_10x(function(df.seq = df.seq.poly) {
    cpi.spline(y = y, rhat = pihat, a = a, eval = eval.pts,
               der.est = 0, df.seq = df.seq, basis = "polynomial")
  }),
  lpoly = choose_lprobust_h_10x(function(h = NULL) {
    if (is.null(h)) {
      lprobust(y = y, x = pihat, eval = eval.pts, kernel = "gau")
    } else {
      lprobust(y = y, x = pihat, eval = eval.pts, kernel = "gau", h = h)
    }
  })
)
pi.fourier <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y, rhat = pihat, a = a, eval = eval.pts,
             der.est = 0, df.seq = df.seq, basis = "fourier")
}, tuning$PI$fourier$final)
pi.bs <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y, rhat = pihat, a = a, eval = eval.pts,
             der.est = 0, df.seq = df.seq, basis = "bspline")
}, tuning$PI$bs$final)
pi.poly <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y, rhat = pihat, a = a, eval = eval.pts,
             der.est = 0, df.seq = df.seq, basis = "polynomial")
}, tuning$PI$poly$final)
pi.lpoly <- run_lprobust_with_fixed_h(function(h) {
  lprobust(y = y, x = pihat, eval = eval.pts, kernel = "gau", h = h)
}, tuning$PI$lpoly$final)

message("Running CPI tuning ...")
tuning$CPI <- list(
  fourier = choose_df_10x(function(df.seq = df.seq.fourier) {
    cpi.spline(y = y - der.est * (a - pihat), rhat = pihat, a = a,
               eval = eval.pts, der.est = der.est, df.seq = df.seq, basis = "fourier")
  }),
  bs = choose_df_10x(function(df.seq = df.seq.bs) {
    cpi.spline(y = y - der.est * (a - pihat), rhat = pihat, a = a,
               eval = eval.pts, der.est = der.est, df.seq = df.seq, basis = "bspline")
  }),
  poly = choose_df_10x(function(df.seq = df.seq.poly) {
    cpi.spline(y = y - der.est * (a - pihat), rhat = pihat, a = a,
               eval = eval.pts, der.est = der.est, df.seq = df.seq, basis = "polynomial")
  }),
  lpoly = choose_lprobust_h_10x(function(h = NULL) {
    if (is.null(h)) {
      lprobust(y = y - der.est * (a - pihat), x = pihat,
               eval = eval.pts, kernel = "gau")
    } else {
      lprobust(y = y - der.est * (a - pihat), x = pihat,
               eval = eval.pts, kernel = "gau", h = h)
    }
  })
)
cpi.fourier <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y - der.est * (a - pihat), rhat = pihat, a = a,
             eval = eval.pts, der.est = der.est, df.seq = df.seq, basis = "fourier")
}, tuning$CPI$fourier$final)
cpi.bs <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y - der.est * (a - pihat), rhat = pihat, a = a,
             eval = eval.pts, der.est = der.est, df.seq = df.seq, basis = "bspline")
}, tuning$CPI$bs$final)
cpi.poly <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y - der.est * (a - pihat), rhat = pihat, a = a,
             eval = eval.pts, der.est = der.est, df.seq = df.seq, basis = "polynomial")
}, tuning$CPI$poly$final)
cpi.lpoly <- run_lprobust_with_fixed_h(function(h) {
  lprobust(y = y - der.est * (a - pihat), x = pihat,
           eval = eval.pts, kernel = "gau", h = h)
}, tuning$CPI$lpoly$final)

message("Running BC tuning ...")
tuning$BC <- list(
  fourier = choose_df_10x(function(df.seq = df.seq.fourier) {
    bc.spline(y = y, rhat = pihat, a = a, muhat = muhat,
              eval = eval.pts, df.seq = df.seq, basis = "fourier", g_type = "linear")
  }),
  bs = choose_df_10x(function(df.seq = df.seq.bs) {
    bc.spline(y = y, rhat = pihat, a = a, muhat = muhat,
              eval = eval.pts, df.seq = df.seq, basis = "bspline", g_type = "linear")
  }),
  poly = choose_df_10x(function(df.seq = df.seq.poly) {
    bc.spline(y = y, rhat = pihat, a = a, muhat = muhat,
              eval = eval.pts, df.seq = df.seq, basis = "polynomial", g_type = "linear")
  }),
  lpoly = choose_h_10x(function(hseq = h.seq) {
    bc.estimator(y = y, rhat = pihat, a = a, muhat = muhat,
                 eval = eval.pts, hseq = hseq, deg = 1, g_type = "linear")
  })
)
bc.fourier <- run_with_fixed_df(function(df.seq) {
  bc.spline(y = y, rhat = pihat, a = a, muhat = muhat,
            eval = eval.pts, df.seq = df.seq, basis = "fourier", g_type = "linear")
}, tuning$BC$fourier$final)
bc.bs <- run_with_fixed_df(function(df.seq) {
  bc.spline(y = y, rhat = pihat, a = a, muhat = muhat,
            eval = eval.pts, df.seq = df.seq, basis = "bspline", g_type = "linear")
}, tuning$BC$bs$final)
bc.poly <- run_with_fixed_df(function(df.seq) {
  bc.spline(y = y, rhat = pihat, a = a, muhat = muhat,
            eval = eval.pts, df.seq = df.seq, basis = "polynomial", g_type = "linear")
}, tuning$BC$poly$final)
bc.lpoly <- run_with_fixed_h(function(hseq) {
  bc.estimator(y = y, rhat = pihat, a = a, muhat = muhat,
               eval = eval.pts, hseq = hseq, deg = 1, g_type = "linear")
}, tuning$BC$lpoly$final)

message("Running PI_cali tuning ...")
tuning$PI_cali <- list(
  fourier = choose_df_10x(function(df.seq = df.seq.fourier) {
    cpi.spline(y = y - der.est_cali * (a - pihat_cali), rhat = pihat_cali, a = a,
               eval = eval.pts, der.est = der.est_cali, df.seq = df.seq, basis = "fourier")
  }),
  bs = choose_df_10x(function(df.seq = df.seq.bs) {
    cpi.spline(y = y - der.est_cali * (a - pihat_cali), rhat = pihat_cali, a = a,
               eval = eval.pts, der.est = der.est_cali, df.seq = df.seq, basis = "bspline")
  }),
  poly = choose_df_10x(function(df.seq = df.seq.poly) {
    cpi.spline(y = y - der.est_cali * (a - pihat_cali), rhat = pihat_cali, a = a,
               eval = eval.pts, der.est = der.est_cali, df.seq = df.seq, basis = "polynomial")
  }),
  lpoly = choose_lprobust_h_10x(function(h = NULL) {
    if (is.null(h)) {
      lprobust(y = y - der.est_cali * (a - pihat_cali), x = pihat_cali,
               eval = eval.pts, kernel = "gau")
    } else {
      lprobust(y = y - der.est_cali * (a - pihat_cali), x = pihat_cali,
               eval = eval.pts, kernel = "gau", h = h)
    }
  })
)
pi.cali.fourier <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y - der.est_cali * (a - pihat_cali), rhat = pihat_cali, a = a,
             eval = eval.pts, der.est = der.est_cali, df.seq = df.seq, basis = "fourier")
}, tuning$PI_cali$fourier$final)
pi.cali.bs <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y - der.est_cali * (a - pihat_cali), rhat = pihat_cali, a = a,
             eval = eval.pts, der.est = der.est_cali, df.seq = df.seq, basis = "bspline")
}, tuning$PI_cali$bs$final)
pi.cali.poly <- run_with_fixed_df(function(df.seq) {
  cpi.spline(y = y - der.est_cali * (a - pihat_cali), rhat = pihat_cali, a = a,
             eval = eval.pts, der.est = der.est_cali, df.seq = df.seq, basis = "polynomial")
}, tuning$PI_cali$poly$final)
pi.cali.lpoly <- try(
  run_lprobust_with_fixed_h(function(h) {
    lprobust(y = y - der.est_cali * (a - pihat_cali), x = pihat_cali,
             eval = eval.pts, kernel = "gau", h = h)
  }, tuning$PI_cali$lpoly$final),
  silent = TRUE
)
if (inherits(pi.cali.lpoly, "try-error")) {
  message("Automatic lprobust failed for pi.cali.lpoly; retrying with cpi.lpoly bandwidth.")
  pi.cali.lpoly <- lprobust(y = y - der.est_cali * (a - pihat_cali), x = pihat_cali,
                            eval = eval.pts, kernel = "gau",
                            h = mean(cpi.lpoly$Estimate[, "h"]))
}

message("Running BC_cali tuning ...")
tuning$BC_cali <- list(
  fourier = choose_df_10x(function(df.seq = df.seq.fourier) {
    bc.spline(y = y, rhat = pihat_cali, a = a, muhat = muhat,
              eval = eval.pts, df.seq = df.seq, basis = "fourier", g_type = "linear")
  }),
  bs = choose_df_10x(function(df.seq = df.seq.bs) {
    bc.spline(y = y, rhat = pihat_cali, a = a, muhat = muhat,
              eval = eval.pts, df.seq = df.seq, basis = "bspline", g_type = "linear")
  }),
  poly = choose_df_10x(function(df.seq = df.seq.poly) {
    bc.spline(y = y, rhat = pihat_cali, a = a, muhat = muhat,
              eval = eval.pts, df.seq = df.seq, basis = "polynomial", g_type = "linear")
  }),
  lpoly = choose_h_10x(function(hseq = h.seq) {
    bc.estimator(y = y, rhat = pihat_cali, a = a, muhat = muhat,
                 eval = eval.pts, hseq = hseq, deg = 1, g_type = "linear")
  })
)
bc.cali.fourier <- run_with_fixed_df(function(df.seq) {
  bc.spline(y = y, rhat = pihat_cali, a = a, muhat = muhat,
            eval = eval.pts, df.seq = df.seq, basis = "fourier", g_type = "linear")
}, tuning$BC_cali$fourier$final)
bc.cali.bs <- run_with_fixed_df(function(df.seq) {
  bc.spline(y = y, rhat = pihat_cali, a = a, muhat = muhat,
            eval = eval.pts, df.seq = df.seq, basis = "bspline", g_type = "linear")
}, tuning$BC_cali$bs$final)
bc.cali.poly <- run_with_fixed_df(function(df.seq) {
  bc.spline(y = y, rhat = pihat_cali, a = a, muhat = muhat,
            eval = eval.pts, df.seq = df.seq, basis = "polynomial", g_type = "linear")
}, tuning$BC_cali$poly$final)
bc.cali.lpoly <- run_with_fixed_h(function(hseq) {
  bc.estimator(y = y, rhat = pihat_cali, a = a, muhat = muhat,
               eval = eval.pts, hseq = hseq, deg = 1, g_type = "linear")
}, tuning$BC_cali$lpoly$final)

# ---- 8. Collect estimates and export the application figure ----
results <- list(
  PI       = list(fourier=pi.fourier,    bs=pi.bs,    poly=pi.poly,
                  lpoly=lpoly_fmt(pi.lpoly)),
  CPI      = list(fourier=cpi.fourier,   bs=cpi.bs,   poly=cpi.poly,
                  lpoly=lpoly_fmt(cpi.lpoly)),
  BC       = list(fourier=bc.fourier,    bs=bc.bs,    poly=bc.poly,
                  lpoly=bc.lpoly),
  PI_cali  = list(fourier=pi.cali.fourier, bs=pi.cali.bs, poly=pi.cali.poly,
                  lpoly=lpoly_fmt(pi.cali.lpoly)),
  BC_cali  = list(fourier=bc.cali.fourier, bs=bc.cali.bs, poly=bc.cali.poly,
                  lpoly=bc.cali.lpoly)
)

# Save evaluation-grid summaries only. Never serialize person-level outcomes,
# treatments, propensity scores or nuisance predictions into repository outputs.
saveRDS(list(results=results, tuning=tuning, eval.pts=eval.pts, n=n,
             input_provenance=input_provenance),
        file.path(outdir, "application_results.rds"))
source("process_application_outputs.R", local=TRUE)
plot_application(results, eval.pts, outdir)
