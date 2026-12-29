# Function contract tests.
library(testthat)
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

source("../../R/02_load_and_tidy.R")
source("../../R/04_univariable.R")
source("../../R/05_multivariable_glm.R")
source("../../R/06_glm_families.R")
source("../../R/09_validation.R")

cohort <- load_cohort()

test_that("univariable_one returns tidy row with expected columns", {
  out <- univariable_one(cohort, "age")
  expect_true(all(c("predictor", "term", "OR", "OR_lower",
                    "OR_upper", "p_value", "n", "events") %in%
                  names(out)))
  expect_true(all(out$OR > 0))
})

test_that("fit_multivariable returns a binomial GLM", {
  mod <- fit_multivariable(cohort)
  expect_s3_class(mod, "glm")
  expect_equal(mod$family$family, "binomial")
})

test_that("compare_links produces three link rows per term", {
  tbl <- compare_links(cohort)
  per_term <- tbl |> dplyr::count(term)
  expect_true(all(per_term$n == 3))
})

test_that("apparent_performance returns a one-row tibble", {
  mod <- fit_multivariable(cohort)
  out <- apparent_performance(mod, cohort)
  expect_equal(nrow(out), 1L)
  expect_true(all(c("AUC", "calibration_slope",
                    "calibration_interc", "Brier") %in% names(out)))
  expect_gt(out$AUC, 0.5)
})
