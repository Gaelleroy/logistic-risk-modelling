# Methodological protocol

## Objective

Build a transportable logistic regression model that predicts
metabolic syndrome from routinely collected demographic, behavioural,
and basic clinical covariates. Demonstrate the full binary-outcome
regression workflow: variable screening, multivariable modelling,
link-function comparison, non-linear effect modelling, regularisation,
optimism-corrected validation, discrimination and calibration
assessment, decision-curve analysis, and translation of the final
model into a points-based risk score.

## Study design

Cross-sectional. One observation per adult participant. No follow-up
time. Standard NHANES exam-cycle structure.

## Outcome

Binary indicator of metabolic syndrome, defined per ATP III
harmonised criteria as any three of:

- Waist circumference above sex-specific cut-off
- Triglycerides >= 150 mg/dL
- HDL cholesterol below sex-specific cut-off
- Systolic BP >= 130 or diastolic BP >= 85 mmHg
- Fasting glucose >= 100 mg/dL

Participants on specific pharmacologic therapy for each component
also count as meeting that component (standard in the ATP III
definition).

## Predictors

Demographic: age (continuous, years), sex, race/ethnicity, education.

Behavioural: current smoking, physical activity index, alcohol use.

Clinical: BMI (continuous, kg/m^2), self-reported family history of
diabetes.

Age, BMI, and other continuous predictors are examined for
non-linearity rather than assumed linear on the logit scale.

## Analysis plan

### Model building

**Model 1 (univariable).** For each candidate predictor, a single-
predictor logistic regression on the full cohort. Unadjusted
odds ratio and p-value reported. No selection yet; this is a
screening step whose output feeds into model 2.

**Model 2 (multivariable, pre-specified).** Logistic regression
including every predictor retained by subject-matter judgement
(not automatic p-value selection). This is the honest default:
pre-specified variables, no post-hoc trimming.

**Model 3 (stepwise).** Backward selection by AIC for comparison.
Reported strictly for didactic contrast with Model 2; stepwise
selection is known to produce over-fitted coefficients and
narrow CIs.

**Model 4 (link comparison).** Model 2 structure refit under probit
and complementary-log-log links to illustrate the practical
similarity of the three canonical binary links.

**Model 5 (non-linear).** Model 2 structure with restricted cubic
splines on continuous predictors (`rms::rcs`), plus a GAM
alternative with smooth terms (`mgcv::s`).

**Model 6 (regularised).** Lasso and elastic-net via `glmnet`,
with lambda chosen by cross-validation. Standardises predictors
internally. Comparison reports the retained predictor set and the
cross-validated deviance at the selected lambda.

### Validation

Internal validation only. Bootstrap optimism correction (Harrell's
method, B = 500) on the final retained model. Reports:

- Apparent C-statistic (AUC) and bootstrap-optimism-corrected AUC.
- Apparent and corrected calibration slope and intercept.
- Brier score.
- Loess calibration plot.

An external validation step (NHANES held-out cycle or an independent
dataset) is outside the scope of this proof of concept but the
pipeline is written so that `predict()` on a new data frame gives
calibrated probabilities.

### Decision-curve analysis

Net benefit of the final model across clinically relevant decision
thresholds, compared to "treat all" and "treat none" strategies.

### Risk score

The final model coefficients are rescaled into integer points so
that a non-statistician can compute a patient's risk by summing
points from a simple reference table. Total points map back to a
predicted probability via a published lookup. This is the format
used in clinical risk calculators (Framingham, ASCVD, FRAX) and
in life-underwriting manuals.

## Pre-specified decision rules

- Age and BMI are the two continuous predictors most likely to be
  non-linear. If their log-odds relationships look non-linear in
  bivariate inspection or in Model 5, retain the non-linear
  specification in the final model.
- Alpha for all inference set to 0.05.
- All reported model-performance metrics are
  optimism-corrected, not apparent.

## Not in scope

- External validation on an independent cohort.
- Causal interpretation of the odds ratios; these are predictive,
  not causal.
- Fairness audit across demographic subgroups; would require a
  subgroup-level evaluation plan and is outside the didactic focus.
- Time-to-event / survival modelling; the companion survival project
  covers that.

## Limitations

Metabolic syndrome is a cross-sectional risk marker, not an outcome
in itself. A real underwriting application would predict a
time-to-event outcome such as 10-year all-cause mortality. The
methods illustrated here (link choice, spline modelling,
regularisation, calibration) transfer directly to that setting.
