# 08_regularization.R
#
# Regularised logistic regression: ridge, lasso, elastic net.
#
# ===================================================================
# Why regularise
# ===================================================================
#
# Unpenalised logistic regression gives each predictor the
# coefficient that maximises the log-likelihood. With many correlated
# predictors, or few events per predictor, the coefficients become:
#
#   - unstable (small data changes flip signs);
#   - over-fitted (great on training data, poor on new data);
#   - difficult to interpret (sharing explanatory power).
#
# Penalising the coefficient magnitudes shrinks them toward zero.
# The shrinkage is deliberate bias-variance tradeoff: a bit of bias
# in exchange for a large variance reduction and more transportable
# predictions.
#
# ===================================================================
# Three penalties
# ===================================================================
#
# Ridge (L2):  minimise -loglik + lambda * sum(beta^2)
#   All coefficients shrink toward zero but none are exactly zero.
#   Best when all predictors matter a little.
#
# Lasso (L1):  minimise -loglik + lambda * sum(|beta|)
#   Shrinks some coefficients ALL THE WAY to zero: automatic variable
#   selection. Best when a sparse subset of predictors matters.
#
# Elastic net: minimise -loglik + lambda * [alpha * sum(|beta|)
#                                       + (1-alpha) * sum(beta^2)]
#   Mix of the two. alpha = 0.5 is a common default; alpha = 1 is
#   lasso; alpha = 0 is ridge.
#
# ===================================================================
# Choosing lambda
# ===================================================================
#
# K-fold cross-validation. glmnet::cv.glmnet() does this automatically.
# Two candidate lambdas are usually reported:
#
#   lambda.min: lambda that minimises the cross-validated deviance.
#   lambda.1se: largest lambda whose CV deviance is within 1 SE of
#               the minimum. More parsimonious; usually chosen for
#               a published risk model.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# -------------------------------------------------------------------
# Fit the three penalised models on the same design matrix
# -------------------------------------------------------------------

build_glmnet_matrices <- function(cohort) {
  # Expand categorical predictors into dummies; glmnet needs a plain
  # numeric matrix.
  x_terms <- c("age_decades", "sex", "race", "education", "smoker",
               "activity", "alcohol", "bmi_5units", "family_dm")
  mm <- stats::model.matrix(
    stats::reformulate(x_terms), data = cohort
  )[, -1, drop = FALSE]   # drop intercept column

  list(x = mm, y = cohort$metsyn)
}

fit_glmnet <- function(cohort,
                       alpha    = 1,         # 1 = lasso, 0 = ridge
                       nfolds   = 10,
                       seed     = 2026) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Install `glmnet`.")
  }
  xy <- build_glmnet_matrices(cohort)
  set.seed(seed)
  glmnet::cv.glmnet(
    x       = xy$x,
    y       = xy$y,
    family  = "binomial",
    alpha   = alpha,
    nfolds  = nfolds,
    type.measure = "deviance"
  )
}

# Return the coefficients at lambda.1se, which is the more
# parsimonious of the two glmnet-recommended lambdas.
glmnet_coefs_1se <- function(cv_fit) {
  cf <- stats::coef(cv_fit, s = "lambda.1se")
  # Keep non-zero coefficients.
  nz <- as.matrix(cf)[as.matrix(cf) != 0, , drop = FALSE]
  tibble::tibble(
    term     = rownames(nz),
    estimate = as.numeric(nz)
  )
}

# Compare the three penalties side-by-side: lambda.1se CV deviance,
# number of non-zero predictors, and (where estimable) classification
# metrics.
compare_penalties <- function(cohort,
                              nfolds = 10,
                              seed   = 2026) {
  alphas <- c(ridge = 0, elastic = 0.5, lasso = 1)
  purrr::map_dfr(seq_along(alphas), function(i) {
    alpha <- alphas[i]
    nm    <- names(alphas)[i]
    cv_fit <- fit_glmnet(cohort, alpha = alpha,
                         nfolds = nfolds, seed = seed)
    nz <- glmnet_coefs_1se(cv_fit)
    tibble::tibble(
      penalty      = nm,
      alpha        = alpha,
      lambda_1se   = cv_fit$lambda.1se,
      cv_deviance  = cv_fit$cvm[cv_fit$lambda == cv_fit$lambda.1se],
      n_nonzero    = nrow(nz) - as.integer(any(nz$term == "(Intercept)"))
    )
  })
}
