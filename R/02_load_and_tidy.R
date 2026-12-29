# 02_load_and_tidy.R
#
# Single source of truth for the analytic cohort. Every downstream
# script calls load_cohort() and gets the same table with the same
# variable types.
#
# Two sources are supported, both producing the same schema:
#   "synthetic" (default): read data/synthetic/cohort.csv.
#   "nhanes":              pull a real NHANES cycle via `nhanesA`.
#
# The nhanesA path is a stub that documents how to wire up a real
# pull; the main didactic pipeline runs on the synthetic cohort.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
})

# Factor levels used throughout the project, so levels are consistent
# in every table and plot.
SEX_LEVELS       <- c("female", "male")
RACE_LEVELS      <- c("NH-White", "NH-Black", "Hispanic",
                      "NH-Asian", "Other")
EDUC_LEVELS      <- c("<HS", "HS", "College+")
ACTIVITY_LEVELS  <- c("none", "moderate", "high")
ALCOHOL_LEVELS   <- c("none", "moderate", "heavy")

default_cohort_path <- function() {
  "data/synthetic/cohort.csv"
}

load_cohort <- function(source = c("synthetic", "nhanes"),
                        path   = default_cohort_path()) {
  source <- match.arg(source)

  if (source == "nhanes") {
    return(load_cohort_nhanes())
  }

  if (!file.exists(path)) {
    stop("Cohort file not found at: ", path,
         "\nRun R/01_generate_synthetic.R first.")
  }

  raw <- readr::read_csv(path, show_col_types = FALSE)

  raw |>
    dplyr::mutate(
      sex       = factor(.data$sex,       levels = SEX_LEVELS),
      race      = factor(.data$race,      levels = RACE_LEVELS),
      education = factor(.data$education, levels = EDUC_LEVELS),
      activity  = factor(.data$activity,  levels = ACTIVITY_LEVELS),
      alcohol   = factor(.data$alcohol,   levels = ALCOHOL_LEVELS),
      smoker    = as.integer(.data$smoker),
      family_dm = as.integer(.data$family_dm),
      metsyn    = as.integer(.data$metsyn),
      # A few derived variables used repeatedly downstream.
      age_decades  = (.data$age - 40) / 10,
      bmi_5units   = (.data$bmi - 25) / 5,
      bmi_cat      = cut(.data$bmi,
                         breaks = c(0, 18.5, 25, 30, 35, Inf),
                         labels = c("underweight", "normal",
                                    "overweight", "obese I",
                                    "obese II+"),
                         right = FALSE)
    )
}

# Stub: pull real NHANES data via the nhanesA package. Intentionally
# minimal so the main pipeline is not blocked by an external download.
# To use: install nhanesA and uncomment the body.
load_cohort_nhanes <- function() {
  stop("Real NHANES pull is not implemented in this proof of concept. ",
       "Install nhanesA and extend load_cohort_nhanes() to pull ",
       "DEMO_J, BMX_J, GHB_J, TRIGLY_J, HDL_J, BPX_J, ",
       "then recompute metsyn per ATP III.")
}

# Convenience: a weight vector and a one-hot design matrix for the
# predictors used in every model. The design matrix is produced here
# once so that scripts 04-10 see the same contrasts.
build_design <- function(cohort) {
  x_terms <- c("age_decades", "sex", "race", "education",
               "smoker", "activity", "alcohol",
               "bmi_5units", "family_dm")
  stats::model.matrix(
    stats::reformulate(x_terms, response = NULL),
    data = cohort
  )[, -1, drop = FALSE]   # drop intercept column
}
