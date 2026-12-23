# Internal: build the matrix of variables driving the heteroscedasticity -------
bs_zmatrix <- function(formula, varformula, data, white, mf) {
  if (is.null(varformula)) {
    Z <- stats::model.matrix(stats::terms(mf), mf)
  } else {
    mfz <- stats::model.frame(varformula, data = data, na.action = stats::na.omit)
    Z <- stats::model.matrix(stats::terms(mfz), mfz)
  }
  int <- which(colnames(Z) == "(Intercept)")
  if (length(int) > 0L) Z <- Z[, -int, drop = FALSE]
  if (white) Z <- whiteterms(Z)
  if (ncol(Z) == 0L)
    stop("no variables driving the heteroscedasticity were found")
  Z
}

#' Robust Breusch-Pagan and Koenker tests for heteroscedasticity
#'
#' Tests the null hypothesis of homoscedasticity in a linear regression model
#' against heteroscedasticity driven by a set of variables, with the
#' \eqn{\beta}-score Lagrange multipliers tests built on the restricted minimum
#' density power divergence estimator. The tuning parameter \code{beta} balances
#' robustness and efficiency, and \code{beta = 0} gives the classical tests.
#'
#' Three test-statistics are available.
#'
#' \describe{
#'   \item{\code{"breusch-pagan"}}{The Breusch-Pagan \eqn{\beta}-score LM
#'     test-statistic, the explained sum of squares of the regression of a
#'     bounded transformation of the standardized residuals on the variables
#'     driving the heteroscedasticity, divided by a constant that depends only
#'     on \code{beta}. Its asymptotic distribution relies on normal errors.}
#'   \item{\code{"koenker"}}{The Koenker \eqn{\beta}-score test-statistic, the
#'     studentized version, which replaces that constant by the sample second
#'     moment of the same transformation.}
#'   \item{\code{"orthogonalized"}}{The orthogonalized Koenker \eqn{\beta}-score
#'     test-statistic, which corrects the first order effect of the estimation
#'     of the regression coefficients. It is the only one of the three whose
#'     asymptotic distribution under the null hypothesis is chi-square for a
#'     general error distribution, and it is the default.}
#' }
#'
#' For \code{beta > 0} the estimating equations may have several solutions, and
#' the estimator is the one with the smallest value of the objective function,
#' searched for from several starting values. See \code{\link{bsfit}}. When two
#' solutions have close values of the objective function the decision can depend
#' on which one is taken, so it is advisable to look at the test-statistics as
#' functions of \code{beta} with \code{\link{bspath}}.
#'
#' Values of \code{beta} between 0.1 and 0.3 are recommended in practice, 0.1
#' when the errors may be asymmetric without outliers and 0.3 when contamination
#' is suspected.
#'
#' @param formula A model formula, as in \code{\link[stats]{lm}}, or a fitted
#'   object of class \code{"lm"}.
#' @param varformula A one sided formula with the variables driving the
#'   heteroscedasticity. The default, \code{NULL}, takes the regressors of
#'   \code{formula}.
#' @param data A data frame, list or environment containing the variables.
#' @param beta Scalar tuning parameter, \code{beta >= 0}.
#' @param type The test-statistic, one of \code{"orthogonalized"},
#'   \code{"koenker"} or \code{"breusch-pagan"}. Partial matching is allowed.
#' @param white If \code{TRUE}, the variables driving the heteroscedasticity are
#'   the ones selected, their squares and their cross-products, which gives
#'   White's version of the test. Constant and duplicated columns are dropped.
#' @param nstart Number of random elemental starts passed to \code{\link{bsfit}}.
#' @param ... Further arguments passed to \code{\link{bsfit}}.
#'
#' @return An object of class \code{"htest"}, with the usual components
#'   \code{statistic}, \code{parameter} (the degrees of freedom), \code{p.value},
#'   \code{method} and \code{data.name}, and in addition \code{statistics}, the
#'   three test-statistics, \code{fit}, the restricted fit, and \code{beta}.
#'
#' @references
#' Breusch, T. S. and Pagan, A. R. (1979). A simple test for heteroscedasticity
#' and random coefficient variation. \emph{Econometrica} 47, 1287-1294.
#'
#' Koenker, R. (1981). A note on studentizing a test for heteroscedasticity.
#' \emph{Journal of Econometrics} 17, 107-112.
#'
#' Martin, N. (2023). Robust Breusch-Pagan and Koenker tests for
#' heteroscedasticity under outliers and non-normal errors. arXiv:2301.07245.
#'
#' @examples
#' set.seed(1)
#' n <- 80
#' d <- data.frame(x1 = runif(n, 1, 31), x2 = rnorm(n))
#' d$y <- 1 + d$x1 + d$x2 + rnorm(n)
#' d$y[c(5, 40)] <- d$y[c(5, 40)] + 25     # two outliers
#'
#' # the classical tests are driven by the two outliers
#' bstest(y ~ x1 + x2, data = d, beta = 0)
#'
#' # the robust version is not
#' bstest(y ~ x1 + x2, data = d, beta = 0.3)
#'
#' # White's version
#' bstest(y ~ x1 + x2, data = d, beta = 0.3, white = TRUE)
#'
#' @seealso \code{\link{bspath}} for the test-statistics as functions of
#'   \code{beta}, \code{\link{bsfit}} for the estimator.
#' @export
bstest <- function(formula, varformula = NULL, data = parent.frame(),
                   beta = 0.3,
                   type = c("orthogonalized", "koenker", "breusch-pagan"),
                   white = FALSE, nstart = 100, ...) {
  type <- match.arg(type)
  dname <- paste(deparse(substitute(formula)), collapse = " ")
  if (inherits(formula, "lm")) {
    if (missing(data)) data <- stats::model.frame(formula)
    formula <- stats::formula(formula)
  }
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.omit)
  Z <- bs_zmatrix(formula, varformula, data, white, mf)

  fit <- bsfit(formula, data = data, beta = beta, nstart = nstart, ...)
  if (nrow(Z) != length(fit$residuals))
    stop("the variables driving the heteroscedasticity and the model do not have the same number of complete observations")

  st <- bs_statistics(fit$residuals, fit$sigma2, Z, beta)
  df <- ncol(Z)
  key <- switch(type, "breusch-pagan" = "R", "koenker" = "Q", "orthogonalized" = "Q.o")
  nm <- switch(type,
               "breusch-pagan" = "BP",
               "koenker" = "Q",
               "orthogonalized" = "Qo")
  stat <- st[[key]]
  names(stat) <- nm
  parameter <- df
  names(parameter) <- "df"
  meth <- paste0(switch(type,
                        "breusch-pagan" = "Breusch-Pagan",
                        "koenker" = "Koenker",
                        "orthogonalized" = "Orthogonalized Koenker"),
                 " beta-score test for heteroscedasticity (beta = ",
                 format(beta), ")")
  out <- list(statistic = stat,
              parameter = parameter,
              p.value = stats::pchisq(stat, df = df, lower.tail = FALSE),
              method = meth,
              data.name = dname,
              statistics = st[c("R", "Q", "Q.o")],
              kappa = unname(st[["kappa"]]),
              beta = beta,
              fit = fit)
  class(out) <- "htest"
  out
}
