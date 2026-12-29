# Logistic regression for health risk modelling

An end-to-end R project that builds a calibrated binary-outcome risk
model from a public health survey, demonstrating every step a mortality
or clinical risk team actually performs. The goal is didactic: each
script relaxes one assumption or adds one layer of methodological
honesty on top of the previous one.

The pipeline uses cross-sectional NHANES survey data to predict
metabolic syndrome (a standard ATP III binary definition based on
waist circumference, triglycerides, HDL, blood pressure and fasting
glucose). The methods generalise to any binary health or insurance
outcome.

## What this project does that a textbook logistic regression does not

A textbook workflow fits `glm(y ~ ., family = binomial)` and reports
odds ratios. This repository adds:

1. **Family comparison.** Logit, probit, and complementary-log-log
   links on the same outcome. Cloglog is the link used in actuarial
   discrete-time survival, so a side-by-side comparison is useful
   training for underwriting work.
2. **Non-linear covariate effects** via restricted cubic splines and
   generalised additive models. Age almost never has a linear log-odds
   effect on health outcomes; pretending it does biases every other
   coefficient.
3. **Regularised regression** (ridge, lasso, elastic net) for
   coefficient shrinkage and automatic variable selection on
   correlated predictors.
4. **Internal validation** with Harrell's optimism-corrected bootstrap:
   the honest alternative to a naive AUC or R^2 reported on the
   training data.
5. **Discrimination AND calibration.** AUC alone is not enough;
   calibration slope, intercept, and loess calibration plots show
   whether the predicted probabilities match observed event rates.
6. **Decision-curve analysis**, which asks whether using the model is
   actually better than treating-all or treating-none at the relevant
   decision thresholds.
7. **Points-based risk score** translation of the final model, mirroring
   the format of a clinical risk calculator or a life underwriting
   manual.

## Repository

```
R/01_generate_synthetic.R   produce a synthetic cohort matching NHANES structure
R/02_load_and_tidy.R        load cohort, derive variables, define outcome
R/03_descriptive.R          Table 1 characteristics, event rates, bivariate plots
R/04_univariable.R          per-predictor logistic regression and screening
R/05_multivariable_glm.R    multivariable logistic with stepwise and purposeful selection
R/06_glm_families.R         logit vs probit vs cloglog side by side
R/07_nonlinear_splines.R    restricted cubic splines and GAM for continuous predictors
R/08_regularization.R       ridge, lasso, elastic net via glmnet
R/09_validation.R           bootstrap optimism correction, discrimination, calibration, DCA
R/10_risk_score.R           translate the final model into a points-based score
reports/methodology.qmd     Quarto walkthrough of the full analysis (HTML + PDF)
protocol/METHODS.md         pre-specified analysis plan
tests/testthat/             data-integrity and function-contract tests
data/synthetic/             synthetic cohort (committed)
data/raw/                   real NHANES extracts (gitignored)
```

## Data

The real NHANES extracts are not committed because they are large and
mirror public downloads anyway. A synthetic cohort generator ships with
the repo so the whole pipeline runs end to end on a fresh clone without
any external downloads. The synthetic data mirror the marginal and
joint structure of a representative NHANES cross-section but the
numbers are fake; all inferential results are illustrative.

To use real NHANES data, install `nhanesA`, run the loader in
`R/02_load_and_tidy.R` with `source = "nhanes"`, and the pipeline will
work identically.

## Reproducibility

- Environment pinned via `renv` (see `renv.R` and `DESCRIPTION`).
- Synthetic data are seeded; every clone reproduces identical numbers.
- Render the full report with `quarto render reports/methodology.qmd`.
- Tests: `testthat::test_dir("tests/testthat")`.

## Connection to mortality and underwriting work

A life underwriting manual converts a set of clinical and behavioural
inputs into a mortality rating. The underlying machinery is a
calibrated risk model. Everything in this repository (variable
selection, linearity checking, regularisation, calibration,
points-based scoring) maps directly onto that pipeline. The outcome
in this demo is cross-sectional metabolic syndrome rather than
time-to-death because it is publicly available and ethically
redistributable; the methods generalise.

## Tech

R, dplyr, tidyr, ggplot2, broom, rms, mgcv, glmnet, pROC, rmda,
knitr, renv, Quarto, testthat.
