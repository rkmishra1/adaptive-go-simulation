#' Fit a Triple-Shrinkage (Adaptive) GO Regression Model
#'
#' Fits the Generalized O'Sullivan (GO) estimator or its adaptive variant
#' (Ad-GO) by pathwise coordinate descent, jointly selecting the three
#' shrinkage parameters \eqn{(\lambda_1, \lambda_2, \kappa)} by BIC or
#' K-fold cross-validation. Predictors are standardised internally so that
#' each column has mean zero (when `intercept = TRUE`) and
#' \eqn{(1/n)\sum_i x_{ij}^2 = 1}; returned coefficients are on the
#' original predictor scale.
#'
#' At a fixed \eqn{(\lambda_1, \lambda_2, \kappa)}, each coordinate update is
#' \deqn{\hat\beta_j = \frac{1}{1+\lambda_2} S\!\left((1+\kappa\lambda_2)\,
#' \beta_j^{ls},\ \lambda_1 w_j\right), \qquad S(z,t) = \mathrm{sign}(z)
#' (|z|-t)_+,}
#' where \eqn{\beta_j^{ls}} is the univariate least-squares coefficient of
#' the partial residual on column \eqn{j}, and \eqn{w_j} are the (adaptive
#' or unit) penalty weights. Setting `adaptive = FALSE` (all \eqn{w_j = 1})
#' recovers the non-adaptive GO estimator.
#'
#' @param x A numeric matrix or data frame of predictors, `n` observations
#'   by `p` variables.
#' @param y A numeric response vector of length `n`.
#' @param adaptive Logical. If `TRUE` (default), fit the adaptive Ad-GO
#'   estimator with penalty weights `1 / |beta_init|^gamma`. If `FALSE`, fit
#'   the non-adaptive GO estimator (all weights equal to 1). Ignored if
#'   `weights` is supplied.
#' @param gamma Adaptive-weight exponent; only used when `adaptive = TRUE`
#'   and `weights` is `NULL`.
#' @param weights Optional numeric vector of length `p` with user-supplied
#'   penalty weights, overriding `adaptive` and `gamma`.
#' @param lambda1 Optional numeric vector of candidate \eqn{\lambda_1}
#'   values (sparsity penalty). If `NULL` (default), a decreasing sequence
#'   of length `nlambda1` is generated automatically from the data.
#' @param nlambda1 Number of \eqn{\lambda_1} values in the automatically
#'   generated path. Ignored if `lambda1` is supplied.
#' @param lambda1.min.ratio Smallest \eqn{\lambda_1} value in the
#'   automatically generated path, as a fraction of the largest. Defaults to
#'   `0.01` when `p >= n` and `0.001` otherwise. Ignored if `lambda1` is
#'   supplied.
#' @param lambda2 Numeric vector of candidate \eqn{\lambda_2} values
#'   (ridge-type shrinkage toward `kappa * beta_ls`).
#' @param kappa Numeric vector of candidate \eqn{\kappa} values
#'   (shrinkage-target multiplier).
#' @param criterion Tuning criterion for jointly selecting
#'   \eqn{(\lambda_1, \lambda_2, \kappa)}: `"bic"` (default) or `"cv"`.
#' @param nfolds Number of cross-validation folds; only used when
#'   `criterion = "cv"`.
#' @param intercept Logical; fit an intercept term (default `TRUE`).
#' @param tol Convergence tolerance for coordinate descent (change in mean
#'   squared residual between sweeps).
#' @param maxit Maximum number of coordinate-descent sweeps per fit.
#'
#' @return An object of class `"adaGO"`, a list with components:
#' \describe{
#'   \item{coefficients}{Named numeric vector of fitted coefficients on the
#'     original predictor scale, including `(Intercept)`.}
#'   \item{lambda1, lambda2, kappa}{The selected shrinkage parameters.}
#'   \item{weights}{The penalty weights used.}
#'   \item{criterion}{The tuning criterion used (`"bic"` or `"cv"`).}
#'   \item{lambda1.path}{The full \eqn{\lambda_1} grid that was searched.}
#' }
#'
#' @examples
#' set.seed(1)
#' n <- 100; p <- 20
#' x <- matrix(rnorm(n * p), n, p)
#' beta <- c(rep(2, 4), rep(0, p - 4))
#' y <- drop(x %*% beta) + rnorm(n)
#'
#' fit <- adaGO(x, y, lambda2 = c(0, 0.1), kappa = 0.6)
#' coef(fit)
#' predict(fit, newx = x[1:5, ])
#'
#' \donttest{
#' # Full (lambda2, kappa) grid; non-adaptive GO, tuned by 5-fold CV
#' fit_full <- adaGO(x, y)
#' fit_go   <- adaGO(x, y, adaptive = FALSE, criterion = "cv")
#' }
#'
#' @seealso [predict.adaGO()], [coef.adaGO()], [plot.adaGO()]
#' @export
adaGO <- function(x, y,
                   adaptive = TRUE, gamma = 1, weights = NULL,
                   lambda1 = NULL, nlambda1 = 25L, lambda1.min.ratio = NULL,
                   lambda2 = c(0, 0.01, 0.1, 1), kappa = c(0.3, 0.6, 0.9),
                   criterion = c("bic", "cv"), nfolds = 5L,
                   intercept = TRUE,
                   tol = 1e-7, maxit = 1000L) {
  criterion <- match.arg(criterion)
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  y <- as.numeric(y)
  n <- nrow(x); p <- ncol(x)

  if (n != length(y))
    stop("nrow(x) and length(y) must match.")
  if (anyNA(x) || anyNA(y))
    stop("x and y must not contain missing values.")
  if (p < 1L)
    stop("x must have at least one column.")

  varnames <- colnames(x)
  if (is.null(varnames)) varnames <- paste0("V", seq_len(p))

  if (is.null(lambda1.min.ratio))
    lambda1.min.ratio <- if (n < p) 0.01 else 1e-3

  st <- standardize(x, y, center = intercept)
  Xs <- st$Xs; yc <- st$yc

  if (!is.null(weights)) {
    w <- as.numeric(weights)
    if (length(w) != p)
      stop("weights must have length ncol(x).")
    if (any(w <= 0))
      stop("weights must be strictly positive.")
  } else if (adaptive) {
    w <- adaptive_weights(init_coef(Xs, yc), gamma)
  } else {
    w <- rep(1, p)
  }

  l1seq <- if (is.null(lambda1)) {
    make_l1seq(Xs, yc, w, nlambda1, lambda1.min.ratio)
  } else {
    sort(as.numeric(lambda1), decreasing = TRUE)
  }

  sel <- if (criterion == "bic") {
    ago_bic(Xs, yc, w, l1seq, l2seq = lambda2, kapseq = kappa,
            tol = tol, maxit = maxit)
  } else {
    ago_cv(Xs, yc, w, l1seq, l2seq = lambda2, kapseq = kappa,
           nfolds = nfolds, tol = tol, maxit = maxit)
  }

  beta <- sel$beta / st$scale
  names(beta) <- varnames
  a0 <- if (intercept) st$ybar - sum(st$center * beta) else 0

  structure(
    list(
      call = match.call(),
      coefficients = c(`(Intercept)` = a0, beta),
      beta = beta,
      a0 = a0,
      lambda1 = sel$lambda1,
      lambda2 = sel$lambda2,
      kappa = sel$kappa,
      lambda1.path = l1seq,
      beta.path = sel$path / st$scale,
      weights = stats::setNames(w, varnames),
      criterion = criterion,
      adaptive = adaptive,
      gamma = gamma,
      x.center = st$center,
      x.scale = st$scale,
      y.mean = st$ybar,
      n = n, p = p,
      intercept = intercept,
      varnames = varnames
    ),
    class = "adaGO"
  )
}
