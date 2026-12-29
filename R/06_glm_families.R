# 06_glm_families.R
#
# Three canonical binary-outcome links on the same predictor set:
# logit, probit, complementary log-log.
#
# ===================================================================
# What a link function is
# ===================================================================
#
# A GLM relates the expected outcome to the linear predictor through
# a link function g():
#
#   g(E[Y]) = X beta
#
# For binary Y, E[Y] is a probability p in [0, 1]. The link sends
# p onto the real line so the linear predictor is unbounded.
#
# Three canonical binary links:
#
# 1. LOGIT.    g(p) = log(p / (1 - p)).         Default. Coefficients
#                                                are log odds ratios.
#                                                Symmetric around p=0.5.
#
# 2. PROBIT.   g(p) = qnorm(p).                 Smoother tails.
#                                                Coefficients are shifts
#                                                in standard-normal units
#                                                of latent utility.
#                                                Common in econometrics.
#
# 3. CLOGLOG.  g(p) = log(-log(1 - p)).         Asymmetric. Used in
#                                                discrete-time survival
#                                                because the model is
#                                                equivalent to a
#                                                piecewise-exponential
#                                                hazard. Directly
#                                                relevant to actuarial
#                                                mortality work.
#
# ===================================================================
# Do they give different answers?
# ===================================================================
#
# For the middle of the probability range (roughly 0.1 to 0.9) the
# three fitted probabilities are nearly indistinguishable; the
# coefficients just rescale. Differences appear in the extreme
# tails, and in the interpretation.
#
# In this didactic project we fit all three and show that the
# predicted-probability calibration curves overlap almost completely.
# What differs is the SEMANTICS of the coefficients.

suppressPackageStartupMessages({
  library(dplyr)
  library(broom)
  library(tibble)
})

fit_family <- function(cohort, link = c("logit", "probit", "cloglog"),
                       predictors = c("age_decades", "sex", "race",
                                      "education", "smoker",
                                      "activity", "alcohol",
                                      "bmi_5units", "family_dm")) {
  link <- match.arg(link)
  f <- stats::reformulate(predictors, response = "metsyn")
  stats::glm(f,
             family = stats::binomial(link = link),
             data   = cohort)
}

# Fit all three links on the same predictor set and return a
# side-by-side coefficient table.
compare_links <- function(cohort,
                          predictors = c("age_decades", "sex", "race",
                                         "education", "smoker",
                                         "activity", "alcohol",
                                         "bmi_5units", "family_dm")) {
  links <- c("logit", "probit", "cloglog")
  purrr::map_dfr(links, function(lk) {
    fit <- fit_family(cohort, link = lk, predictors = predictors)
    broom::tidy(fit, conf.int = TRUE) |>
      dplyr::transmute(link = lk, term,
                       estimate, std.error,
                       conf.low, conf.high, p.value)
  })
}

# Compare predicted probabilities across the three links at every
# observation. Returns one row per observation with three columns
# of predictions (pi_logit, pi_probit, pi_cloglog) plus the observed
# outcome.
predict_each_link <- function(cohort,
                              predictors = c("age_decades", "sex", "race",
                                             "education", "smoker",
                                             "activity", "alcohol",
                                             "bmi_5units", "family_dm")) {
  tibble::tibble(
    obs       = cohort$metsyn,
    pi_logit  = stats::predict(fit_family(cohort, "logit",
                                          predictors),
                                type = "response"),
    pi_probit = stats::predict(fit_family(cohort, "probit",
                                          predictors),
                                type = "response"),
    pi_cloglog = stats::predict(fit_family(cohort, "cloglog",
                                           predictors),
                                 type = "response")
  )
}
