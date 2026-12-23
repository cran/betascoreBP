#' betascoreBP: Robust Breusch-Pagan and Koenker Tests for Heteroscedasticity
#'
#' Robust versions of the Breusch-Pagan and Koenker tests for heteroscedasticity
#' in linear regression models, based on the restricted minimum density power
#' divergence estimator. A tuning parameter \eqn{\beta \ge 0} balances
#' robustness and efficiency, and \eqn{\beta = 0} gives the classical tests.
#'
#' The main functions are
#' \describe{
#'   \item{\code{\link{bstest}}}{the test at a single value of \eqn{\beta},
#'     which returns an object of class \code{"htest"};}
#'   \item{\code{\link{bspath}}}{the test-statistics over a grid of values of
#'     \eqn{\beta}, with a \code{plot} method;}
#'   \item{\code{\link{bsfit}}}{the restricted minimum density power divergence
#'     estimator, with several starting values.}
#' }
#'
#' @references
#' Martin, N. (2023). Robust Breusch-Pagan and Koenker tests for
#' heteroscedasticity under outliers and non-normal errors. arXiv:2301.07245.
#' \doi{10.48550/arXiv.2301.07245}
#'
#' @importFrom graphics abline legend lines points
#' @importFrom stats formula mad median model.frame model.matrix model.response
#'   na.omit pchisq qchisq sd terms
#' @keywords internal
"_PACKAGE"
