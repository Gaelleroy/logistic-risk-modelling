# 04_univariable.R
#
# Per-predictor logistic regression, one variable at a time.
#
# ===================================================================
# What this step is for
# ===================================================================
#
# This is a SCREENING step, not a model. For each candidate predictor,
# we fit a single-variable logistic regression on the outcome. The
# output is an unadjusted odds ratio with 95% CI and p-value.
#
# Three uses:
#
#   1. Sanity-checking the direction of each predictor. If current
#      smoking comes out protective, something is coded backwards.
#
#   2. Flagging sparse-cell problems. If a level of a categorical
#      predictor has few events, the univariable CI will be very
#      wide and the model fit may be unstable.
#
#   3. Documentation. In many clinical reports, Table 2 is the
#      "unadjusted vs adjusted" comparison, and the unadjusted column
#      comes from this exact script.
#
# ===================================================================
# What this step is NOT for
# ===================================================================
#
# Variable selection. The old habit of "include only univariable
# p<0.25 variables in the multivariable model" is widely criticised
# (Bursac et al. 2008; Royston & Sauerbrei 2008). It drops
# confounders that are weak marginally but important jointly. The
# pre-specified multivariable model in script 05 does not rely on
# this screen.

suppressPackageStartupMessages({
  library(dplyr)
  library(broom)
  library(tibble)
})

# Fit one single-predictor logistic regression and return a tidy row.
univariable_one <- function(cohort, predictor, outcome = "metsyn") {
  f <- stats::reformulate(predictor, response = outcome)
  fit <- stats::glm(f, family = stats::binomial(link = "logit"),
                    data = cohort)

  broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE) |>
    dplyr::filter(term != "(Intercept)") |>
    dplyr::transmute(
      predictor = predictor,
      term      = term,
      OR        = estimate,
      OR_lower  = conf.low,
      OR_upper  = conf.high,
      p_value   = p.value,
      n         = stats::nobs(fit),
      events    = sum(fit$y)
    )
}

# Apply univariable_one across every candidate predictor.
univariable_table <- function(cohort,
                              predictors = c("age", "sex", "race",
                                             "education", "smoker",
                                             "activity", "alcohol",
                                             "bmi", "family_dm")) {
  purrr::map_dfr(predictors, function(p) univariable_one(cohort, p))
}

# Forest-style plot of the unadjusted OR per predictor level. Useful
# for the report.
plot_univariable_forest <- function(univ_tbl,
                                    log_scale = TRUE) {
  p <- ggplot2::ggplot(univ_tbl,
                       ggplot2::aes(y = reorder(interaction(predictor,
                                                            term,
                                                            sep = ": "),
                                                OR),
                                    x = OR)) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = OR_lower,
                                         xmax = OR_upper),
                            height = 0.2) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed",
                        colour = "red") +
    ggplot2::labs(x = "Unadjusted odds ratio (95% CI)",
                  y = NULL) +
    ggplot2::theme_minimal(base_size = 10)
  if (log_scale) p <- p + ggplot2::scale_x_log10()
  p
}
