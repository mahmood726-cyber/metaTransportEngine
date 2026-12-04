# [B4] Target prediction intervals must use the t distribution (df = k - p), as metafor::predict() does for a
# fit with test = "t", not the normal quantile. A z-based prediction interval equals the confidence interval
# whenever tau^2 = 0, which understates the uncertainty for a new setting (Cochrane Handbook v6.5: t, k - 1 df
# for a pooled mean; k - p for a meta-regression with p coefficients).

pi_reference <- function(fit, x_target) {
  refit <- metafor::rma.uni(yi = fit$yi, vi = fit$vi, mods = fit$X, intercept = FALSE,
                            method = fit$method, test = "t")
  metafor::predict.rma(refit, newmods = x_target)
}

test_that("target prediction intervals match metafor's t-based predict() (df = k - p)", {
  dat <- read_example_studies()
  targets <- read_example_targets()
  mods <- c("mean_age", "baseline_risk")
  res <- suppressWarnings(fit_transport_engine(dat = dat, targets = targets, moderators = mods,
                                               effect_scale = "log_rr"))
  x <- cbind(1, as.matrix(res$targets[, mods]))
  pr <- pi_reference(res$transport_fit, x)
  expect_equal(res$target_estimates$lpi, as.numeric(pr$pi.lb), tolerance = 1e-10)
  expect_equal(res$target_estimates$upi, as.numeric(pr$pi.ub), tolerance = 1e-10)
  # Confidence intervals for the transported mean keep metafor's default (z) for the fitted model.
  pz <- metafor::predict.rma(res$transport_fit, newmods = as.matrix(res$targets[, mods]))
  expect_equal(res$target_estimates$lci, as.numeric(pz$ci.lb), tolerance = 1e-12)
})

test_that("with tau^2 = 0 the prediction interval is still wider than the confidence interval", {
  dat <- read_example_studies()
  dat$yi <- 0.1 + 0.002 * (dat$mean_age - mean(dat$mean_age))  # no residual heterogeneity
  res <- suppressWarnings(fit_transport_engine(dat = dat, targets = read_example_targets(),
                                               moderators = c("mean_age"), effect_scale = "log_rr"))
  expect_equal(res$transport_fit$tau2, 0)
  width_pi <- res$target_estimates$upi - res$target_estimates$lpi
  width_ci <- res$target_estimates$uci - res$target_estimates$lci
  expect_true(all(width_pi > width_ci * (1 + 1e-6)))
})
