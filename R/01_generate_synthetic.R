# 01_generate_synthetic.R
#
# Simulate a cross-sectional cohort that mirrors the joint structure
# of a representative NHANES cycle: demographic distributions and
# marginal / joint prevalences broadly consistent with published
# US adult values, so the illustrative regression results sit in a
# plausible range.
#
# ===================================================================
# Why ship synthetic data at all
# ===================================================================
#
# NHANES is public, but:
#   - Each cycle is >50 MB and would bloat the repo.
#   - A fresh clone should not require an internet download to
#     produce the same numbers as the committed reports.
#   - Synthesising the cohort forces the data-generating process to
#     be explicit (see TRUE_BETAS below). When the pipeline recovers
#     those coefficients within sampling noise, we have evidence
#     that the machinery works.
#
# ===================================================================
# What the DGP looks like
# ===================================================================
#
# 1. Draw demographics: age, sex, race/ethnicity, education.
# 2. Draw behaviours conditional on demographics (smoking and
#    physical activity depend on age / sex / education).
# 3. Draw a latent metabolic burden Z that depends on age, sex, BMI,
#    family history, smoking, and activity (the TRUE_BETAS vector).
# 4. Sample metabolic syndrome as Bernoulli(sigmoid(Z)).
# 5. Write a flat panel CSV with one row per participant.
#
# Downstream scripts treat this file exactly as they would treat a
# real NHANES extract.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

set.seed(20261229)

# -------------------------------------------------------------------
# Data-generating parameters (the truth)
# -------------------------------------------------------------------
#
# Coefficients are on the LOG-ODDS scale. Baseline prevalence is set
# by INTERCEPT so that roughly 35% of adults are classified as having
# metabolic syndrome, which matches NHANES-reported US adult
# prevalence.

N <- 5000

TRUE_BETAS <- c(
  intercept        = -2.30,   # tuned so mean(sigmoid(Z)) ~ 0.35
  age_per_10yr     =  0.45,   # +0.45 log-odds per decade of age
  male             =  0.35,   # men higher prevalence
  bmi_per_5units   =  0.80,   # +0.80 log-odds per 5 BMI units
  smoker_current   =  0.30,
  activity_high    = -0.55,   # protective
  activity_mod     = -0.25,
  familyhist_dm    =  0.55,
  nonhispanic_asia =  0.20,   # race/ethnicity contrasts
  hispanic         =  0.15,
  nonhispanic_blk  = -0.10,
  education_hs     = -0.15,
  education_coll   = -0.35,
  alcohol_heavy    =  0.20
)

# -------------------------------------------------------------------
# Demographics
# -------------------------------------------------------------------

# Age uniform 18-79 is unrealistic; we use a truncated gamma centred
# at middle age.
ages <- round(pmin(79, pmax(18, rgamma(N, shape = 7, scale = 7) + 15)))

sexes <- sample(c("female", "male"), N, replace = TRUE,
                prob = c(0.51, 0.49))

races <- sample(
  c("NH-White", "NH-Black", "Hispanic", "NH-Asian", "Other"),
  N, replace = TRUE,
  prob = c(0.60, 0.13, 0.17, 0.06, 0.04)
)

# Education depends weakly on age (younger cohort more educated).
educ <- vapply(ages, function(a) {
  p <- if (a < 35) c(0.10, 0.30, 0.60)
       else if (a < 60) c(0.15, 0.40, 0.45)
       else c(0.25, 0.45, 0.30)
  sample(c("<HS", "HS", "College+"), 1, prob = p)
}, character(1))

# -------------------------------------------------------------------
# Behavioural
# -------------------------------------------------------------------

# Current smoking: ~18% overall, more common in <HS and middle-aged.
smk_prob <- 0.14 +
            0.06 * (educ == "<HS") +
            0.03 * (ages >= 30 & ages < 60)
smoker <- rbinom(N, 1, smk_prob)

# Physical activity: three-level, more active among younger and
# higher-educated. Levels: none, moderate, high.
activity <- vapply(seq_len(N), function(i) {
  base <- c(0.30, 0.45, 0.25)
  if (educ[i] == "College+") base <- c(0.20, 0.45, 0.35)
  if (ages[i] >= 65)         base <- c(0.45, 0.40, 0.15)
  sample(c("none", "moderate", "high"), 1, prob = base)
}, character(1))

# Alcohol: light/moderate/heavy. Heavier in men.
alcohol <- vapply(sexes, function(s) {
  p <- if (s == "male") c(0.30, 0.50, 0.20)
       else c(0.45, 0.45, 0.10)
  sample(c("none", "moderate", "heavy"), 1, prob = p)
}, character(1))

# -------------------------------------------------------------------
# Clinical
# -------------------------------------------------------------------

# BMI: lognormal centred on 28 with sex / age modulation.
bmi <- rlnorm(N, meanlog = log(27) + 0.002 * (ages - 40),
              sdlog = 0.18)
bmi <- pmin(55, pmax(15, bmi))

# Family history of diabetes: ~30% population, correlated with race
# and age modestly.
fh_prob <- 0.25 +
           0.08 * (races %in% c("Hispanic", "NH-Black", "NH-Asian")) +
           0.03 * (ages >= 50)
family_dm <- rbinom(N, 1, fh_prob)

# -------------------------------------------------------------------
# Linear predictor and outcome
# -------------------------------------------------------------------

Z <- with(data.frame(), {
  TRUE_BETAS["intercept"] +
    TRUE_BETAS["age_per_10yr"]   * (ages - 40) / 10 +
    TRUE_BETAS["male"]           * (sexes == "male") +
    TRUE_BETAS["bmi_per_5units"] * (bmi - 25) / 5 +
    TRUE_BETAS["smoker_current"] * smoker +
    TRUE_BETAS["activity_high"]  * (activity == "high") +
    TRUE_BETAS["activity_mod"]   * (activity == "moderate") +
    TRUE_BETAS["familyhist_dm"]  * family_dm +
    TRUE_BETAS["nonhispanic_asia"] * (races == "NH-Asian") +
    TRUE_BETAS["hispanic"]       * (races == "Hispanic") +
    TRUE_BETAS["nonhispanic_blk"] * (races == "NH-Black") +
    TRUE_BETAS["education_hs"]   * (educ == "HS") +
    TRUE_BETAS["education_coll"] * (educ == "College+") +
    TRUE_BETAS["alcohol_heavy"]  * (alcohol == "heavy")
})

prob_metsyn <- 1 / (1 + exp(-Z))
metsyn <- rbinom(N, 1, prob_metsyn)

# -------------------------------------------------------------------
# Assemble and write
# -------------------------------------------------------------------

cohort <- tibble::tibble(
  id        = sprintf("P%05d", seq_len(N)),
  age       = ages,
  sex       = sexes,
  race      = races,
  education = educ,
  smoker    = smoker,
  activity  = activity,
  alcohol   = alcohol,
  bmi       = round(bmi, 1),
  family_dm = family_dm,
  metsyn    = metsyn
)

dir.create("data/synthetic", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(cohort, "data/synthetic/cohort.csv")

readr::write_csv(
  tibble::tibble(name = names(TRUE_BETAS),
                 value = unname(TRUE_BETAS)),
  "data/synthetic/truth.csv"
)

cat("Wrote data/synthetic/cohort.csv with", nrow(cohort),
    "rows and", ncol(cohort), "columns.\n")
cat("Marginal prevalence of metsyn:",
    round(mean(cohort$metsyn), 3), "\n")
