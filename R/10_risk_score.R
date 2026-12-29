# 10_risk_score.R
#
# Translate the final logistic model into a points-based risk score.
#
# ===================================================================
# Why bother
# ===================================================================
#
# A clinician or an insurance underwriter rarely wants to compute
# `logit = -4.8 + 0.44 * (age - 40) / 10 + ...` in their head.
# They want to look up values from a small reference table, sum
# points, and convert the total into a risk category.
#
# Framingham, ASCVD, FRAX, and most life underwriting manuals use
# this format. It is also the format in which the output of this
# project is most useful to a non-statistician reader.
#
# ===================================================================
# The algorithm
# ===================================================================
#
# Step 1. Choose a REFERENCE RISK (say, the sample mean predicted
#         probability). Each variable's points come from its
#         deviation from a reference category.
#
# Step 2. For each predictor:
#           - Split continuous variables into clinically meaningful
#             intervals.
#           - Identify the reference level (lowest-risk category).
#           - Compute the difference in linear predictor between
#             each non-reference level and the reference, using the
#             fitted beta.
#
# Step 3. Choose a POINTS-PER-UNIT constant B. A common convention
#         (Sullivan et al 2004) is one point per
#         0.1 * sigma(linear predictor) worth of log-odds. We pick
#         B so the final score runs from 0 to ~50.
#
# Step 4. Points per category = round( (beta * delta_x) / B ).
#
# Step 5. Lookup table: total points -> predicted probability.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# Build the points table given a fitted model and a list of
# predictor-level bins. The caller specifies the bins so the
# resulting table reads naturally.
build_points_table <- function(model,
                               bins,
                               points_per_unit = 0.1) {
  beta <- stats::coef(model)
  # Each bin is a list(name, term, delta, reference = logical).
  purrr::map_dfr(bins, function(b) {
    delta_x    <- b$delta
    contribution <- beta[[b$term]] * delta_x
    pts <- round(contribution / points_per_unit)
    tibble::tibble(
      variable  = b$variable,
      category  = b$category,
      beta_term = b$term,
      delta     = b$delta,
      beta      = unname(beta[[b$term]]),
      points    = pts,
      reference = isTRUE(b$reference)
    )
  })
}

# Default bins for the project's final model. Age binned by decade
# anchor; BMI binned by WHO cutoffs; the remaining variables use
# their original factor levels.
default_bins <- function() {
  list(
    # Age
    list(variable = "Age", category = "<30 years",
         term = "age_decades", delta = (25 - 40) / 10, reference = TRUE),
    list(variable = "Age", category = "30 to 39 years",
         term = "age_decades", delta = (35 - 40) / 10),
    list(variable = "Age", category = "40 to 49 years",
         term = "age_decades", delta = (45 - 40) / 10),
    list(variable = "Age", category = "50 to 59 years",
         term = "age_decades", delta = (55 - 40) / 10),
    list(variable = "Age", category = "60 to 69 years",
         term = "age_decades", delta = (65 - 40) / 10),
    list(variable = "Age", category = ">=70 years",
         term = "age_decades", delta = (72 - 40) / 10),
    # Sex (reference = female)
    list(variable = "Sex", category = "Female",
         term = "sexmale", delta = 0, reference = TRUE),
    list(variable = "Sex", category = "Male",
         term = "sexmale", delta = 1),
    # BMI
    list(variable = "BMI", category = "<25 kg/m2 (normal)",
         term = "bmi_5units", delta = (22.5 - 25) / 5, reference = TRUE),
    list(variable = "BMI", category = "25 to 29 kg/m2 (overweight)",
         term = "bmi_5units", delta = (27 - 25) / 5),
    list(variable = "BMI", category = "30 to 34 kg/m2 (obese I)",
         term = "bmi_5units", delta = (32 - 25) / 5),
    list(variable = "BMI", category = ">=35 kg/m2 (obese II+)",
         term = "bmi_5units", delta = (37.5 - 25) / 5),
    # Current smoking
    list(variable = "Smoking", category = "Non-smoker",
         term = "smoker", delta = 0, reference = TRUE),
    list(variable = "Smoking", category = "Current smoker",
         term = "smoker", delta = 1),
    # Family history of diabetes
    list(variable = "Family history of DM", category = "No",
         term = "family_dm", delta = 0, reference = TRUE),
    list(variable = "Family history of DM", category = "Yes",
         term = "family_dm", delta = 1)
  )
}

# Build a lookup table: total points -> predicted probability.
# For every plausible total-point value in the empirical score
# distribution, compute what the back-transformed probability is.
score_lookup <- function(model, points_tbl, cohort,
                         points_per_unit = 0.1) {
  intercept <- stats::coef(model)[["(Intercept)"]]
  min_pts <- sum(dplyr::filter(points_tbl, reference)$points)
  # We walk the plausible score range and translate back to a
  # linear predictor.
  score_vec <- seq(min(points_tbl$points),
                   sum(points_tbl$points, na.rm = TRUE), by = 1)
  tibble::tibble(
    total_points = score_vec,
    linear_pred  = intercept + score_vec * points_per_unit,
    predicted_p  = 1 / (1 + exp(-(intercept + score_vec * points_per_unit)))
  )
}
