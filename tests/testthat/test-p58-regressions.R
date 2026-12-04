# P58 validation regressions. Each test failed on commit 07dce3a.

example_fit <- function(...) {
  dat <- read_example_studies()
  targets <- read_example_targets()
  suppressWarnings(fit_transport_engine(
    dat = dat, targets = targets,
    moderators = c("mean_age", "female_pct", "baseline_risk", "followup_months"),
    effect_scale = "log_rr", rob_col = "risk_of_bias", ...
  ))
}

test_that("target CIs use qnorm(0.975), matching metafor::predict()", {
  res <- example_fit()
  x <- as.matrix(res$targets[, res$spec$moderators])
  pr <- metafor::predict.rma(res$transport_fit, newmods = x)
  expect_equal(res$target_estimates$lci, pr$ci.lb, tolerance = 1e-12)
  # [B4] Prediction intervals are t-based (df = k - p) since the B4 fix; this assertion used to pin the z-based
  # rule (pi.ub of a test = "z" fit). The t-based reference is in test-b4-prediction-interval.R.
  expect_true(all(res$target_estimates$upi > pr$pi.ub))
  expect_equal(res$coefficients$lci, res$transport_fit$ci.lb, tolerance = 1e-12)
})

test_that("r2_meta is truncated at 0, as metafor's R2", {
  res <- example_fit()
  expect_gte(res$heterogeneity$r2_meta, 0)
  expect_equal(res$heterogeneity$r2_meta, res$transport_fit$R2 / 100, tolerance = 1e-12)
})

test_that("Mahalanobis distance is exact when the covariance is invertible", {
  res <- example_fit()
  z <- as.matrix(res$dat[, res$spec$moderators])
  d2 <- stats::mahalanobis(as.matrix(res$targets[, res$spec$moderators]), colMeans(z), stats::cov(z))
  expect_equal(res$extrapolation_scores$mahalanobis_d2, unname(d2), tolerance = 1e-10)
})

test_that("duplicate study labels do not stop the fit", {
  dat <- read_example_studies()
  dat$study[2] <- dat$study[1]
  res <- suppressWarnings(fit_transport_engine(dat = dat, targets = read_example_targets(),
    moderators = c("mean_age", "baseline_risk"), effect_scale = "log_rr"))
  expect_s3_class(res, "meta_transport_engine")
})
