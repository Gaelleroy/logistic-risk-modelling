# 05_multivariable_glm.R
#
# Multivariable logistic regression. The core workhorse.
#
# ===================================================================
# Model building philosophy
# ===================================================================
#
# Two camps:
#
#   A. Pre-specified model. List the variables up front from subject
#      knowledge, fit once, report. No fishing. Favoured by
#      epidemiologists and biostatisticians (Harrell 2015, Royston &
#      Sauerbrei 2008). This is the honest default.
#
#   B. Stepwise / data-driven selection. Let AIC / BIC / p-values
#      decide what to keep. Produces optimistic coefficients and
#      biased standard errors (Steyerberg 2019 ch 11). Common in
#      older teaching, now largely superseded.
#
# We fit both for teaching contrast. The pre-specified model is the
# one we carry forward.
#
# ===================================================================
# Assumptions of a basic logistic regression
# ===================================================================
#
# 1. Independent observations. We have one row per participant.
#
# 2. Linear relationship between each continuous predictor and the
#    log-odds of the outcome. Addressed in script 07 (splines / GAM).
#
# 3. No perfect multicollinearity. We check VIF.
#
# 4. Large enough events per variable (EPV >= 10 is a common rule
#    of thumb; see Peduzzi 1996 and van Smeden 2019 for refinements).

suppressPackageStartupMessages({
  library(dplyr)
  library(MASS)
  library(broom)
  library(tibble)
})

# -------------------------------------------------------------------
# Pre-specified multivariable logistic regression
# -------------------------------------------------------------------
#
# All predictors are entered; no automatic selection. Continuous
# predictors enter linearly in log-odds (relaxed in script 07).
#
fit_multivariable <- function(cohort,
                              predictors = c("age_decades", "sex",
                                             "race", "education",
                                             "smoker", "activity",
                                             "alcohol", "bmi_5units",
                                             "family_dm")) {
  f <- stats::reformulate(predictors, response = "metsyn")
  stats::glm(f, family = stats::binomial(link = "logit"),
             data = cohort)
}

# Tidy table of adjusted odds ratios with 95% CI.
summarise_multivariable <- function(model) {
  broom::tidy(model, conf.int = TRUE, exponentiate = TRUE) |>
    dplyr::transmute(
      term     = term,
      OR       = estimate,
      OR_lower = conf.low,
      OR_upper = conf.high,
      SE       = std.error,
      z        = statistic,
      p_value  = p.value
    )
}

# Variance inflation factors for the continuous and categorical
# predictors in the fitted model. VIF > 5 is a yellow flag; > 10 is
# red. For categorical predictors we report GVIF^(1/(2 df)) which is
# comparable across predictors of different sizes.
vif_table <- function(model) {
  if (!requireNamespace("car", quietly = TRUE)) {
    message("Install `car` to compute VIFs.")
    return(invisible(NULL))
  }
  vif_out <- car::vif(model)
  if (is.matrix(vif_out)) {
    tibble::tibble(
      term     = rownames(vif_out),
      gvif     = vif_out[, "GVIF"],
      df       = vif_out[, "Df"],
      gvif_adj = vif_out[, "GVIF^(1/(2*Df))"]
    )
  } else {
    tibble::tibble(term = names(vif_out),
                   vif  = unname(vif_out))
  }
}

# -------------------------------------------------------------------
# Stepwise (for didactic contrast only)
# -------------------------------------------------------------------
#
# Backward elimination by AIC. The coefficients printed from this
# fit are over-fitted and their standard errors ignore the selection
# process. DO NOT use for inference; use to show the reader what
# selection would have changed.

fit_stepwise <- function(cohort,
                         predictors = c("age_decades", "sex",
                                        "race", "education",
                                        "smoker", "activity",
                                        "alcohol", "bmi_5units",
                                        "family_dm")) {
  full <- fit_multivariable(cohort, predictors)
  MASS::stepAIC(full, direction = "backward", trace = 0)
}

# -------------------------------------------------------------------
# Likelihood-ratio test of nested models
# -------------------------------------------------------------------
#
# Useful for formally testing "does adding this block of terms
# improve the fit?". Returns an anova table.

lr_test <- function(model_small, model_large) {
  stats::anova(model_small, model_large, test = "LRT")
}
