#!/usr/bin/env Rscript
# Complete application figure code: effect curves and nuisance-model losses.
# Run from the repository root. Sourcing defines the functions without drawing.

# Input contains only evaluation-grid results, never raw study observations.
plot_application <- function(results, eval.pts, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  `%||%` <- function(x, y) if (!is.null(x)) x else y
# ---- build plot data ----
PALETTE <- c(
  "PI"      = "#FC8D62", "CPI"     = "#1F78B4",
  "BC"      = "#33A02C", "PI_cali" = "#E7298A",
  "BC_cali" = "#FCC5C0"
)
BASIS_LABELS <- c(fourier="Cosine", bs="B-spline",lpoly="Local linear")

get_est_se <- function(obj) {
  if (!is.null(obj$est)) {
    list(est = as.numeric(obj$est),
         se  = as.numeric(obj$se.adj %||% obj$se))
  } else NULL
}

rows <- list()
for (est in c("PI"  ,    "CPI" ,    "BC", "PI_cali","BC_cali" )) {
  for (bas in names(results[[est]])) {
    obj <- results[[est]][[bas]]
    es  <- get_est_se(obj)
    if (is.null(es)) next
    rows[[length(rows)+1]] <- data.frame(
      t         = eval.pts,
      estimate  = es$est,
      se        = es$se,
      estimator = est,
      basis     = bas
    )
  }
}
df <- bind_rows(rows) %>%
  mutate(
    lo        = estimate - 1.96 * se,
    hi        = estimate + 1.96 * se,
    estimator = factor(estimator, levels = names(PALETTE)),
    basis_f   = factor(BASIS_LABELS[basis], levels = unname(BASIS_LABELS))
  ) %>%
  filter(!is.na(basis_f))

# ---- plot ----
## Math labels for estimators
EST_LABELS <- c(
  PI      = expression(bold(widehat(tau)['pi'])),
  CPI     = expression(bold(widehat(tau)[cpi])),
  BC      = expression(bold(widehat(tau)[bc])),
  OR      = expression(bold(widehat(tau)[or])),
  PI_cali = expression(bold(widehat(tau)['pi'~"."~cali])),
  BC_cali = expression(bold(widehat(tau)[bc~"."~cali])),
  CPI_or  = expression(bold(widehat(tau)[cpi~"."~or])),
  BC_or   = expression(bold(widehat(tau)[bc~"."~or]))
)

## keep only labels for estimators present in df
est_levels <- intersect(names(EST_LABELS), unique(as.character(df$estimator)))

df$estimator <- factor(df$estimator, levels = est_levels)

p <- ggplot(df, aes(x = t, y = estimate, color = estimator, fill = estimator)) +
  geom_ribbon(
    aes(ymin = lo, ymax = hi),
    alpha = 0.12,
    color = NA,
    show.legend = FALSE
  ) +
  geom_line(linewidth = 1.4, alpha = 0.95) +
  facet_wrap(~ basis_f, nrow = 1, scales = "fixed") +
  scale_color_manual(
    values = PALETTE[est_levels],
    labels = EST_LABELS[est_levels],
    name = NULL
  ) +
  scale_fill_manual(
    values = PALETTE[est_levels],
    labels = EST_LABELS[est_levels],
    name = NULL
  ) +
  labs(
    x = "Propensity score",
    y = "Effect"
  ) +
  theme_bw(base_size = 16) +
  theme(
    strip.text = element_text(face = "bold", size = 19, hjust = 0.5),
    axis.title.x = element_text(size = 21, face = "bold"),
    axis.title.y = element_text(size = 21, face = "bold"),
    axis.text.x  = element_text(size = 18, colour = "black"),
    axis.text.y  = element_text(size = 19, colour = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 24, face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.key.width = grid::unit(2.8, "lines"),
    legend.key.height = grid::unit(1.5, "lines"),
    legend.margin = margin(10, 0, 0, 0),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.6, "lines"),
    plot.margin = margin(12, 20, 20, 14)
  ) +
  guides(
    color = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(linewidth = 1.8, alpha = 1)
    ),
    fill = "none"
  )

# Effect-curve panels only, matching the paper's three-column figures.
ggsave(file.path(outdir, "application_plot.pdf"), p,
       width = 15, height = 6.5, bg = "white")
ggsave(file.path(outdir, "application_plot.png"), p,
       width = 15, height = 6.5, dpi = 300, bg = "white")
message("Saved: application_plot.pdf and application_plot.png")


  invisible(p)
}

# Historical S16: grey points are outer-fold base-learner losses; red is the
# unweighted mean of fold losses. Stacked learners are omitted by label mapping.
square_loss <- function(u, w) sum((u-w)^2) / length(u)
log_loss <- function(u, w){

  w <- pmax(pmin(1-1e-15, w), 1e-15)

  logloss <- -sum(u*log(w) + (1-u)*log(1-w)) / length(w)

  return(logloss)
}
plot_cv_nuisance_losses <- function(pred_pi, pred_mu1, pred_mu0,
                                    y, a, fold,
                                    loss_pi = log_loss, loss_mu = square_loss,
                                    filename = NULL,
                                    width = 8, height = 10, dpi = 300) {
  library(dplyr)
  library(ggplot2)
  library(patchwork)

  compute_cv_loss <- function(pred_list, true, fold_id, loss_fun) {
    bind_rows(lapply(names(pred_list), function(m) {
      data.frame(
        model = m,
        fold  = fold_id,
        pred  = pred_list[[m]],
        true  = true
      )
    })) %>%
      filter(!grepl("meta", model, ignore.case = TRUE)) %>%
      group_by(model, fold) %>%
      summarise(loss = loss_fun(true, pred), .groups = "drop")
  }

  df_pi  <- compute_cv_loss(pred_pi,  a,        fold, loss_pi)
  df_mu1 <- compute_cv_loss(pred_mu1[a == 1, ], y[a == 1], fold[a == 1], loss_mu)
  df_mu0 <- compute_cv_loss(pred_mu0[a == 0, ], y[a == 0], fold[a == 0], loss_mu)

  label_map <- c(
    rf    = "Random Forest",
    gbm   = "Gradient Boosting",
    gam   = "GAM",
    lasso = "Lasso",
    lm    = "Linear",
    glm   = "Logistic"
  )

  relabel <- function(df) {
    df %>%
      mutate(
        est = gsub("^(pihat_|mu1hat_|mu0hat_)", "", model),
        est = unname(label_map[est])
      ) %>%
      filter(!is.na(est)) %>%
      mutate(est = factor(est, levels = unname(label_map)))
  }

  df_pi  <- relabel(df_pi)
  df_mu1 <- relabel(df_mu1)
  df_mu0 <- relabel(df_mu0)

  med_pi  <- df_pi  %>% group_by(est) %>% summarise(med = mean(loss), .groups = "drop")
  med_mu1 <- df_mu1 %>% group_by(est) %>% summarise(med = mean(loss), .groups = "drop")
  med_mu0 <- df_mu0 %>% group_by(est) %>% summarise(med = mean(loss), .groups = "drop")

  p_pi <- ggplot(df_pi, aes(x = loss, y = est)) +
    geom_point(alpha = 0.35, size = 1.5) +
    geom_point(data = med_pi, aes(x = med, y = est), color = "red", size = 3) +
    labs(title = expression(r), x = NULL, y = NULL) +
    coord_cartesian(xlim = c(0, NA)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_bw(base_size = 14)

  p_mu1 <- ggplot(df_mu1, aes(x = loss, y = est)) +
    geom_point(alpha = 0.35, size = 1.5) +
    geom_point(data = med_mu1, aes(x = med, y = est), color = "red", size = 3) +
    labs(title = expression(mu[1]), x = NULL, y = NULL) +
    coord_cartesian(xlim = c(0, NA)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_bw(base_size = 14)

  p_mu0 <- ggplot(df_mu0, aes(x = loss, y = est)) +
    geom_point(alpha = 0.35, size = 1.5) +
    geom_point(data = med_mu0, aes(x = med, y = est), color = "red", size = 3) +
    labs(title = expression(mu[0]), x = "Loss", y = NULL) +
    coord_cartesian(xlim = c(0, NA)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_bw(base_size = 14)

  final_plot <- p_pi / p_mu1 / p_mu0 +
    plot_annotation(
      theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
    )

  print(final_plot)

  if (!is.null(filename)) {
    ggsave(
      filename = filename,
      plot = final_plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }

  invisible(list(
    plot = final_plot,
    pi = med_pi,
    mu1 = med_mu1,
    mu0 = med_mu0
  ))
}

# ---- Read saved inputs and generate the requested figure ----
if (sys.nframe() == 0L) {
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || !args[1] %in% c("application","nuisance")) stop(paste(
  "Usage: Rscript process_application_outputs.R application LOCAL_RESULTS_RDS OUTPUT_DIR",
  "or: Rscript process_application_outputs.R nuisance APPLICATION_RDS NUISANCES_RDS OUTPUT_PDF",
  sep="\n"))
mode <- args[1]
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(tidyr);library(patchwork)})
if(mode=="application") {
  if(length(args)!=3L) stop("Usage: Rscript process_application_outputs.R application LOCAL_RESULTS_RDS OUTPUT_DIR")
  x <- readRDS(args[2])
  stopifnot(is.list(x$results),is.numeric(x$eval.pts),all(is.finite(x$eval.pts)))
  plot_application(x$results,x$eval.pts,args[3])
} else {
  if(length(args)!=4L) stop("Usage: Rscript process_application_outputs.R nuisance APPLICATION_RDS NUISANCES_RDS OUTPUT_PDF")
  dat <- readRDS(args[2]); pred <- readRDS(args[3])
  stopifnot(!is.null(dat$fold),!is.null(dat$id),identical(dat$id,pred$id),
            identical(dat$fold,pred$fold),length(dat$fold)==length(dat$y))
  plot_cv_nuisance_losses(pred$nuisance_pi,pred$nuisance_mu1,pred$nuisance_mu0,
    dat$y,dat$a,dat$fold,filename=args[4],width=8,height=5)
}
}
