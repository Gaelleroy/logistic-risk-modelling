# 07_nonlinear_splines.R
#
# Model the continuous predictors non-linearly: restricted cubic
# splines (via `rms`) and generalised additive models (via `mgcv`).
#
# ===================================================================
# Why non-linearity matters
# ===================================================================
#
# A plain logistic regression assumes each continuous predictor has
# a linear effect on the log-odds of the outcome:
#
#   log(p / (1-p)) = beta0 + beta_age * age + ...
#
# Health outcomes almost never obey this. Age effects are usually
# accelerating in late life; BMI effects are J-shaped (both very low
# and very high BMI are bad). Forcing linearity on the log-odds scale
# produces biased coefficients for the OTHER predictors too, because
# the misspecified age effect leaks into their estimates.
#
# ===================================================================
# Two ways to relax linearity
# ===================================================================
#
# A. Restricted cubic splines (RCS). Place k knots along the range
#    of the predictor. Between knots the fit is a cubic polynomial;
#    at the extremes it is forced to be linear (that is the
#    "restricted" part). Transparent and reproducible: once you pick
#    the knot positions, the design matrix is fixed. Harrell's `rms`
#    package provides `rcs()` which handles this cleanly.
#
# B. Generalised additive models (GAM). Replace the linear term with
#    a smooth function f(x) estimated from the data by penalised
#    regression splines. The smoothness is chosen automatically by
#    GCV or REML. More flexible than RCS but less portable (the
#    smoothed curve is a function of the training data).
#
# For a model that will be deployed as a points-based score, RCS is
# preferable because the final functional form is explicit. For
# exploratory curve shapes, GAM is preferable because it adapts.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# -------------------------------------------------------------------
# Restricted cubic spline via rms
# -------------------------------------------------------------------
#
# Default knots at 5 positions covering the 5th, 27.5th, 50th, 72.5th,
# and 95th percentiles (Harrell's standard spacing). Fit with the
# rms::lrm() interface because its summary, calibration, and
# validation methods interoperate.

fit_spline_model <- function(cohort) {
  if (!requireNamespace("rms", quietly = TRUE)) {
    stop("Install `rms` to use fit_spline_model().")
  }
  # rms::Predict() needs predictor ranges registered via datadist.
  # We set it as a side effect so plot_spline_effect() works without
  # the caller having to remember.
  dd <- rms::datadist(cohort)
  options(datadist = "dd")
  assign("dd", dd, envir = globalenv())

  # Note: knot counts are hard-coded (not parameters) because
  # rms::rcs needs its second argument to be a literal when the
  # fitted model is rebuilt by Predict() with a fresh environment.
  rms::lrm(
    metsyn ~ rms::rcs(age, 4) +
             sex + race + education + smoker + activity + alcohol +
             rms::rcs(bmi, 4) + family_dm,
    data = cohort,
    x    = TRUE, y = TRUE   # retained for rms::validate / rms::calibrate
  )
}

# Plot the partial effect of a single continuous predictor from the
# fitted spline model. Shows the estimated log-odds as a function of
# the predictor, with pointwise 95% CI.
plot_spline_effect <- function(spline_fit, predictor = "age") {
  if (!requireNamespace("rms", quietly = TRUE)) {
    stop("Install `rms`.")
  }
  pred <- rms::Predict(spline_fit, name = predictor)
  ggplot2::ggplot(as.data.frame(pred),
                  ggplot2::aes(x = .data[[predictor]],
                               y = yhat)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                         alpha = 0.2, fill = "steelblue") +
    ggplot2::geom_line(colour = "steelblue", linewidth = 0.7) +
    ggplot2::labs(x = predictor,
                  y = "Log-odds of metsyn (95% CI)",
                  caption = "Partial effect from restricted cubic spline") +
    ggplot2::theme_minimal(base_size = 11)
}

# -------------------------------------------------------------------
# GAM via mgcv
# -------------------------------------------------------------------
#
# Smooth terms with default basis (cubic regression splines). The
# smoothness penalty is chosen by REML; k = -1 defers the basis
# dimension to the default for each term.

fit_gam_model <- function(cohort) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Install `mgcv` to use fit_gam_model().")
  }
  mgcv::gam(
    metsyn ~ s(age) + sex + race + education + smoker +
             activity + alcohol + s(bmi) + family_dm,
    family = stats::binomial(),
    data   = cohort,
    method = "REML"
  )
}

# Approximate test for non-linearity: compare the spline model to a
# linear-in-the-predictor model via likelihood ratio.
test_nonlinearity <- function(linear_fit, spline_fit) {
  if (!requireNamespace("lmtest", quietly = TRUE)) {
    message("Install `lmtest` for lrtest() output; using anova instead.")
    return(stats::anova(linear_fit, spline_fit, test = "LRT"))
  }
  lmtest::lrtest(linear_fit, spline_fit)
}
