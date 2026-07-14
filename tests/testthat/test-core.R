# Self-checks for the internal Ad-GO coordinate-descent engine.

test_that("ago_cd matches the closed-form update on an orthonormal design", {
  set.seed(1)
  n <- 200; p <- 5
  Q  <- qr.Q(qr(matrix(rnorm(n * p), n, p)))   # orthonormal columns
  Xs <- Q * sqrt(n)                            # (1/n) sum x_ij^2 = 1
  b  <- c(2, -1.5, 0, 0.8, 0)
  yc <- drop(Xs %*% b) + rnorm(n, 0, 0.01)
  yc <- yc - mean(yc)

  l1 <- 0.1; l2 <- 0.05; kap <- 0.3; w <- rep(1, p)
  bls <- drop(crossprod(Xs, yc)) / n            # univariate LS = projection
  closed <- adaGO:::soft_threshold((1 + kap * l2) * bls, l1 * w) / (1 + l2)
  cd <- adaGO:::ago_cd(Xs, yc, l1, l2, kap, w, tol = 1e-12, maxit = 5000)

  expect_lt(max(abs(cd - closed)), 1e-6)
})

test_that("GO (w = 1) recovers the support of a sparse signal", {
  set.seed(2)
  n <- 300; p <- 20
  X  <- matrix(rnorm(n * p), n, p)
  st <- adaGO:::standardize(X, drop(X %*% c(rep(3, 4), rep(0, p - 4))) + rnorm(n, 0, 0.5))
  l1seq <- adaGO:::make_l1seq(st$Xs, st$yc, rep(1, p), nl1 = 30)
  bh <- adaGO:::ago_bic(st$Xs, st$yc, rep(1, p), l1seq)$beta

  expect_true(all(abs(bh[1:4]) > 2))            # strong signals retained near 3
  expect_true(all(abs(bh[5:p]) < 0.2))          # noise coefficients near zero
  expect_gt(mean(abs(bh[5:p]) < 1e-8), 0.5)     # majority of noise exactly zero
})

test_that("a sufficiently large lambda1 shrinks all coefficients to zero", {
  set.seed(2)
  n <- 300; p <- 20
  X  <- matrix(rnorm(n * p), n, p)
  st <- adaGO:::standardize(X, drop(X %*% c(rep(3, 4), rep(0, p - 4))) + rnorm(n, 0, 0.5))
  big <- adaGO:::ago_cd(st$Xs, st$yc, lambda1 = 1e6, lambda2 = 0.1, kappa = 0.3,
                         w = rep(1, p))
  expect_true(all(big == 0))
})
