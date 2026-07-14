# Tests for the public adaGO() fitting function and its S3 methods.

sim_data <- function(seed = 1, n = 100, p = 20) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, p)
  beta <- c(rep(2, 4), rep(0, p - 4))
  y <- drop(x %*% beta) + rnorm(n)
  list(x = x, y = y, beta = beta)
}

test_that("adaGO() fits and returns a well-formed object", {
  d <- sim_data()
  fit <- adaGO(d$x, d$y)

  expect_s3_class(fit, "adaGO")
  expect_length(fit$coefficients, ncol(d$x) + 1L)
  expect_identical(names(fit$coefficients)[1], "(Intercept)")
  expect_true(fit$lambda2 %in% c(0, 0.01, 0.1, 1))
  expect_true(fit$kappa %in% c(0.3, 0.6, 0.9))
})

test_that("adaGO() recovers a sparse signal (BIC tuning, adaptive)", {
  d <- sim_data()
  fit <- adaGO(d$x, d$y)
  bh <- coef(fit)[-1]

  expect_true(all(abs(bh[1:4]) > 1))
  expect_gt(mean(abs(bh[5:length(bh)]) < 1e-8), 0.5)
})

test_that("adaptive = FALSE fits the non-adaptive GO estimator", {
  d <- sim_data()
  fit_go   <- adaGO(d$x, d$y, adaptive = FALSE)
  fit_adgo <- adaGO(d$x, d$y, adaptive = TRUE)

  expect_true(all(fit_go$weights == 1))
  expect_false(isTRUE(all.equal(fit_go$weights, fit_adgo$weights)))
})

test_that("criterion = 'cv' runs and returns a valid fit", {
  d <- sim_data()
  fit <- adaGO(d$x, d$y, criterion = "cv", nfolds = 3)

  expect_s3_class(fit, "adaGO")
  expect_identical(fit$criterion, "cv")
})

test_that("predict.adaGO matches manual intercept + linear predictor", {
  d <- sim_data()
  fit <- adaGO(d$x, d$y)
  pred <- predict(fit, newx = d$x[1:5, ])
  manual <- fit$a0 + drop(d$x[1:5, ] %*% fit$beta)

  expect_equal(pred, manual)
})

test_that("user-supplied weights override adaptive/gamma", {
  d <- sim_data()
  w <- rep(1, ncol(d$x))
  fit <- adaGO(d$x, d$y, weights = w)

  expect_equal(unname(fit$weights), w)
})

test_that("intercept = FALSE fits without centring", {
  d <- sim_data()
  fit <- adaGO(d$x, d$y, intercept = FALSE)

  expect_identical(unname(fit$coefficients["(Intercept)"]), 0)
})

test_that("adaGO() validates its inputs", {
  d <- sim_data()
  expect_error(adaGO(d$x, d$y[-1]), "match")
  expect_error(adaGO(d$x, replace(d$y, 1, NA)), "missing")
  expect_error(adaGO(d$x, d$y, weights = 1), "length")
  expect_error(adaGO(d$x, d$y, weights = rep(-1, ncol(d$x))), "positive")
})

test_that("print, coef, and plot methods run without error", {
  d <- sim_data()
  fit <- adaGO(d$x, d$y)

  expect_output(print(fit), "Call:")
  expect_type(coef(fit), "double")

  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  expect_no_error(plot(fit))
})
