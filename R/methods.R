# ---------------------------------------------------------------------------
# S3 methods for objects of class "adaGO", as returned by adaGO().
# ---------------------------------------------------------------------------

#' @export
print.adaGO <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Call:\n")
  print(x$call)
  cat(sprintf(
    "\n%s estimator, tuned by %s\nSelected: lambda1 = %s, lambda2 = %s, kappa = %s\n",
    if (x$adaptive) "Ad-GO (adaptive)" else "GO (non-adaptive)",
    toupper(x$criterion),
    format(x$lambda1, digits = digits),
    format(x$lambda2, digits = digits),
    format(x$kappa, digits = digits)
  ))
  df <- sum(abs(x$beta) > 0)
  cat(sprintf("Nonzero coefficients: %d of %d\n", df, x$p))
  invisible(x)
}

#' Extract Coefficients from an adaGO Fit
#'
#' @param object An object of class `"adaGO"`, as returned by [adaGO()].
#' @param ... Currently ignored.
#' @return A named numeric vector of coefficients (including the intercept).
#' @export
coef.adaGO <- function(object, ...) {
  object$coefficients
}

#' Predict Method for adaGO Fits
#'
#' @param object An object of class `"adaGO"`, as returned by [adaGO()].
#' @param newx A numeric matrix or data frame of new predictor values, with
#'   the same columns as the `x` used to fit `object`. If omitted, fitted
#'   values for the training data are not available and an error is raised.
#' @param ... Currently ignored.
#' @return A numeric vector of predicted responses.
#' @export
predict.adaGO <- function(object, newx, ...) {
  newx <- as.matrix(newx)
  if (ncol(newx) != object$p)
    stop("newx must have ", object$p, " columns, matching the fitted model.")
  object$a0 + drop(newx %*% object$beta)
}

#' Plot Method for adaGO Fits
#'
#' Plots the Ad-GO coefficient path over the searched \eqn{\lambda_1} grid,
#' at the selected \eqn{(\lambda_2, \kappa)} pair, on the original predictor
#' scale. A vertical dashed line marks the selected \eqn{\lambda_1}.
#'
#' @param x An object of class `"adaGO"`, as returned by [adaGO()].
#' @param ... Additional arguments passed to [graphics::matplot()].
#' @return Invisibly returns `x`.
#' @export
plot.adaGO <- function(x, ...) {
  l1 <- x$lambda1.path
  B  <- x$beta.path
  graphics::matplot(log(l1), t(B), type = "l", lty = 1,
                     xlab = expression(log(lambda[1])), ylab = "Coefficients",
                     main = sprintf("Ad-GO path (lambda2 = %s, kappa = %s)",
                                     format(x$lambda2, digits = 3),
                                     format(x$kappa, digits = 3)),
                     ...)
  graphics::abline(v = log(x$lambda1), lty = 2, col = "gray40")
  invisible(x)
}
