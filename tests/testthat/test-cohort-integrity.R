# Integrity checks on the loaded cohort.
library(testthat)
suppressPackageStartupMessages(library(dplyr))

source("../../R/02_load_and_tidy.R")

cohort <- load_cohort()

test_that("cohort has every expected column", {
  expected <- c("id", "age", "sex", "race", "education", "smoker",
                "activity", "alcohol", "bmi", "family_dm", "metsyn",
                "age_decades", "bmi_5units", "bmi_cat")
  expect_true(all(expected %in% names(cohort)))
})

test_that("outcome is binary and non-trivial", {
  expect_true(all(cohort$metsyn %in% c(0L, 1L)))
  expect_gt(mean(cohort$metsyn), 0.10)
  expect_lt(mean(cohort$metsyn), 0.60)
})

test_that("factor variables have expected levels", {
  expect_equal(levels(cohort$sex), c("female", "male"))
  expect_equal(levels(cohort$education), c("<HS", "HS", "College+"))
  expect_equal(levels(cohort$activity),
               c("none", "moderate", "high"))
})

test_that("continuous variables are in plausible ranges", {
  expect_true(all(cohort$age >= 18 & cohort$age <= 100))
  expect_true(all(cohort$bmi >= 10 & cohort$bmi <= 80))
})

test_that("no missing values in any column", {
  expect_true(all(!is.na(cohort)))
})
