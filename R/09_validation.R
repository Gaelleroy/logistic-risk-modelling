# 09_validation.R
#
# Internal validation: discrimination, calibration, and
# optimism-corrected performance via bootstrap.
#
# ===================================================================
# What we actually want to know
# ===================================================================
#
# How well does our model predict risk FOR PEOPLE WE HAVE NOT YET
# SEEN? Apparent performance (metrics computed on the training
# data) overstates this. There are three ways to get an honest
# estimate without new data:
#
#   A. Split the sample into train / test. Simple but wasteful,
#      and unstable when n is small.
#
#   B. K-fold cross-validation. Averaged out-of-fold metrics.
#      Standard for machine-learning models, works fine for GLMs.
#
#   C. Harrell's optimism-corrected bootstrap. Fit on B bootstrap
#      samples, evaluate on both the bootstrap sample (optimistic
#      apparent performance) and the original sample (realistic
#      test performance). The average difference IS the optimism.
#      Subtract it from the apparent metric on the original fit.
#      See Harrell (2015), ch. 5; Steyerberg (2019), ch. 17.
#
# C is the textbook default in clinical prediction modelling because
# it uses every observation for both training and testing. We
# implement it here.
#
# ===================================================================
# What to report
# ===================================================================
#
# Three metrics cover the clinically-relevant questions:
#
#   DISCRIMINATION: the C-statistic (equivalently AUC). "If I pick a
#     random case and a random non-case, what is the probability the
#     model gives the case the higher predicted probability?"
#     0.5 = coin flip. 0.7-0.8 is modest. >0.85 is strong.
#
#   CALIBRATION: whether predicted probabilities match observed
#     event rates. A model can rank patients perfectly (AUC = 1) and
#     still output probabilities that are systematically too high or
#     too low. For insurance pricing this is as important as
#     discrimination. Three summaries:
#       - calibration slope (should be 1.0, apparent = 1 by
#         construction; the optimism-corrected slope is the useful one)
#       - calibration intercept / Brier score decomposition
#       - loess or spline calibration plot
#
#   OVERALL ACCURACY: Brier score = mean((p - y)^2). Combines
#     discrimination and calibration into one number.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(pROC)
  library(ggplot2)
})

# -------------------------------------------------------------------
# Apparent performance
# -------------------------------------------------------------------

apparent_performance <- function(model, cohort) {
  p <- stats::predict(model, newdata = cohort, type = "response")
  y <- cohort$metsyn

  # Discrimination
  roc <- pROC::roc(y, p, quiet = TRUE)
  auc <- as.numeric(pROC::auc(roc))

  # Calibration: logistic recalibration of y on linear predictor.
  lp <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  calib <- stats::glm(y ~ lp, family = stats::binomial())
  slope  <- stats::coef(calib)["lp"]
  interc <- stats::coef(calib)["(Intercept)"]

  # Overall accuracy
  brier <- mean((p - y)^2)

  tibble::tibble(
    AUC                = auc,
    calibration_slope  = as.numeric(slope),
    calibration_interc = as.numeric(interc),
    Brier              = brier
  )
}

# -------------------------------------------------------------------
# Optimism-corrected bootstrap
# -------------------------------------------------------------------
#
# For B replicates:
#   1. Draw a bootstrap sample from the original data.
#   2. Fit the model on the bootstrap sample.
#   3. Compute performance on the bootstrap sample (apparent_boot).
#   4. Compute performance on the ORIGINAL sample (test_boot).
#   5. optimism_b = apparent_boot - test_boot.
#
# The optimism is averaged over B. The reported corrected metric is
# apparent_original - mean_optimism.

bootstrap_optimism <- function(formula, cohort, B = 500, seed = 2026,
                               link = "logit") {
  set.seed(seed)
  N <- nrow(cohort)
  fam <- stats::binomial(link = link)

  # Apparent performance on original fit
  original_fit <- stats::glm(formula, data = cohort, family = fam)
  app <- apparent_performance(original_fit, cohort)

  optimism_rows <- purrr::map_dfr(seq_len(B), function(b) {
    idx <- sample(N, N, replace = TRUE)
    boot <- cohort[idx, , drop = FALSE]
    fit_b <- tryCatch(stats::glm(formula, data = boot, family = fam),
                      error = function(e) NULL)
    if (is.null(fit_b)) return(NULL)

    app_b  <- apparent_performance(fit_b, boot)
    test_b <- apparent_performance(fit_b, cohort)

    tibble::tibble(
      AUC_opt   = app_b$AUC   - test_b$AUC,
      slope_opt = app_b$calibration_slope - test_b$calibration_slope,
      Brier_opt = app_b$Brier - test_b$Brier
    )
  })

  if (nrow(optimism_rows) == 0) {
    stop("No successful bootstrap fits.")
  }

  opt <- colMeans(optimism_rows)

  tibble::tibble(
    metric            = c("AUC", "Calibration slope", "Brier"),
    apparent          = c(app$AUC, app$calibration_slope, app$Brier),
    optimism          = c(opt["AUC_opt"], opt["slope_opt"],
                          opt["Brier_opt"]),
    optimism_corrected = c(app$AUC - opt["AUC_opt"],
                           app$calibration_slope - opt["slope_opt"],
                           app$Brier - opt["Brier_opt"])
  )
}

# -------------------------------------------------------------------
# Calibration plot (loess-smoothed)
# -------------------------------------------------------------------

calibration_plot <- function(model, cohort) {
  p <- stats::predict(model, newdata = cohort, type = "response")
  y <- cohort$metsyn

  dat <- tibble::tibble(pred = p, obs = y)

  ggplot2::ggplot(dat, ggplot2::aes(pred, obs)) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x,
                         se = TRUE, colour = "steelblue",
                         fill = "grey80") +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                         linetype = "dashed", colour = "red") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Predicted probability",
                  y = "Observed event rate",
                  caption = paste0(
                    "Loess smoothed. Dashed red: perfect calibration.")) +
    ggplot2::theme_minimal(base_size = 11)
}

# -------------------------------------------------------------------
# Decision-curve analysis
# -------------------------------------------------------------------
#
# Net benefit at threshold pt =
#   (TP / N) - (FP / N) * (pt / (1 - pt))
# where TP, FP are from classifying as positive when p >= pt.
#
# Compare against "treat all" and "treat none" strategies. If the
# model's net benefit exceeds both across the clinically relevant
# range of thresholds, it has clinical utility.

decision_curve <- function(model, cohort,
                           thresholds = seq(0.05, 0.60, by = 0.01)) {
  p <- stats::predict(model, newdata = cohort, type = "response")
  y <- cohort$metsyn
  N <- length(y)
  prev <- mean(y)

  purrr::map_dfr(thresholds, function(pt) {
    pred_pos <- p >= pt
    TP <- sum(pred_pos & y == 1)
    FP <- sum(pred_pos & y == 0)
    nb_model <- (TP / N) - (FP / N) * (pt / (1 - pt))
    nb_all   <- prev   - (1 - prev) * (pt / (1 - pt))
    nb_none  <- 0
    tibble::tibble(
      threshold = pt,
      model     = nb_model,
      treat_all = nb_all,
      treat_none = nb_none
    )
  })
}
