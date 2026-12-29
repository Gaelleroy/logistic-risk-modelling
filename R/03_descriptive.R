# 03_descriptive.R
#
# Descriptive statistics and bivariate exploration before any model
# is fitted.
#
# Teaching note. Three things to verify before touching a regression:
#
#   1. The outcome exists, has non-trivial prevalence, and is not
#      mislabelled (do zeros really mean "no event"?).
#
#   2. Each predictor's distribution. Continuous variables with heavy
#      tails or implausible values should be flagged. Categorical
#      variables with sparse levels need collapsing.
#
#   3. The marginal association of each predictor with the outcome.
#      This informs which variables to screen in and how to model
#      the functional form of continuous ones.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# Overall sample size and outcome prevalence.
cohort_summary <- function(cohort) {
  tibble::tibble(
    n_total        = nrow(cohort),
    n_events       = sum(cohort$metsyn == 1),
    prevalence     = mean(cohort$metsyn == 1),
    female_pct     = mean(cohort$sex == "female"),
    median_age     = stats::median(cohort$age),
    median_bmi     = stats::median(cohort$bmi),
    pct_smoker     = mean(cohort$smoker == 1),
    pct_family_dm  = mean(cohort$family_dm == 1)
  )
}

# Table 1: baseline characteristics by outcome. The "unformatted"
# version returns numeric columns so other scripts can transform;
# the report wraps this with kable for display.
table1_by_outcome <- function(cohort) {
  cohort |>
    dplyr::group_by(metsyn) |>
    dplyr::summarise(
      n              = dplyr::n(),
      age_mean       = mean(age),
      age_sd         = stats::sd(age),
      pct_female     = mean(sex == "female") * 100,
      bmi_mean       = mean(bmi),
      bmi_sd         = stats::sd(bmi),
      pct_smoker     = mean(smoker == 1) * 100,
      pct_active_mod = mean(activity == "moderate") * 100,
      pct_active_hi  = mean(activity == "high") * 100,
      pct_family_dm  = mean(family_dm == 1) * 100,
      pct_coll_edu   = mean(education == "College+") * 100,
      .groups        = "drop"
    )
}

# Bivariate event rate by level of a categorical predictor.
event_rate_by <- function(cohort, var) {
  cohort |>
    dplyr::group_by(.data[[var]]) |>
    dplyr::summarise(
      n     = dplyr::n(),
      events = sum(metsyn == 1),
      rate   = events / n,
      .groups = "drop"
    )
}

# Smoothed event rate across a continuous predictor. Useful to
# visually inspect whether the log-odds relationship looks linear
# before committing to a functional form.
event_rate_smoother <- function(cohort, var,
                                family = "binomial") {
  ggplot2::ggplot(cohort,
                  ggplot2::aes(.data[[var]], as.integer(metsyn))) +
    ggplot2::geom_smooth(method = "gam",
                         formula = y ~ s(x, bs = "cs"),
                         method.args = list(family = family),
                         colour = "steelblue", fill = "grey80") +
    ggplot2::geom_rug(sides = "b", alpha = 0.1) +
    ggplot2::labs(x = var, y = "P(metsyn)") +
    ggplot2::theme_minimal(base_size = 11)
}

# Prevalence by age band, by sex: the headline descriptive plot.
plot_prevalence_by_age <- function(cohort) {
  cohort |>
    dplyr::mutate(
      age_band = cut(age,
                     breaks = c(18, 25, 35, 45, 55, 65, 80),
                     right = FALSE,
                     include.lowest = TRUE)
    ) |>
    dplyr::group_by(age_band, sex) |>
    dplyr::summarise(prev = mean(metsyn == 1),
                     n = dplyr::n(),
                     .groups = "drop") |>
    ggplot2::ggplot(ggplot2::aes(age_band, prev, group = sex,
                                 colour = sex)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 2) +
    ggplot2::labs(x = "Age band",
                  y = "Observed prevalence of metsyn",
                  colour = "Sex") +
    ggplot2::theme_minimal(base_size = 11)
}
