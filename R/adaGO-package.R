#' adaGO: Triple-Shrinkage Adaptive Penalized Regression
#'
#' Fits the adaptive Generalized O'Sullivan (Ad-GO) estimator, a linear
#' regression penalty combining an L1 sparsity term, a ridge-type shrinkage
#' term toward a scaled least-squares fit, and adaptive per-coefficient
#' penalty weights. The three shrinkage parameters are selected jointly by
#' BIC or K-fold cross-validation via a pathwise coordinate-descent
#' algorithm. See [adaGO()] for the main fitting function.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats coef predict
## usethis namespace: end
NULL
