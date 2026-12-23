# Internal: one run of the estimating equations from a starting value -----------
#
# Weighted least squares for the coefficients and a fixed point for the scale.
# Returns NULL when the scale leaves the positive half line or the weighted
# cross-product matrix becomes singular.
bs_iterate <- function(X, y, beta, b, s2, tol = 1e-10, maxit = 5000) {
  n <- length(y)
  cte <- beta / (beta + 1)^1.5
  r <- as.vector(y - X %*% b)
  conv <- FALSE
  for (it in seq_len(maxit)) {
    w <- exp(-beta * r^2 / (2 * s2))
    b.new <- tryCatch(as.vector(solve(crossprod(X, w * X), crossprod(X, w * y))),
                      error = function(e) NULL)
    if (is.null(b.new) || any(!is.finite(b.new))) return(NULL)
    r <- as.vector(y - X %*% b.new)
    for (k in 1:30) {
      w <- exp(-beta * r^2 / (2 * s2))
      s2 <- sum(w * r^2) / (sum(w) - n * cte)
      if (!is.finite(s2) || s2 <= 0) return(NULL)
    }
    done <- max(abs(b.new - b)) < tol * max(1, max(abs(b)))
    b <- b.new
    if (done) { conv <- TRUE; break }
  }
  list(coefficients = b, sigma2 = s2, residuals = r, converged = conv,
       iter = it, objective = dpd_objective(r, s2, beta))
}

# Internal: are two solutions different? ---------------------------------------
bs_isnew <- function(f, sols) {
  for (s in sols) {
    if (max(abs(s$coefficients - f$coefficients)) <
          1e-5 * max(1, max(abs(s$coefficients))) &&
        abs(s$sigma2 - f$sigma2) < 1e-5 * s$sigma2) return(FALSE)
  }
  TRUE
}

# Internal: starting values ----------------------------------------------------
#
# The least squares estimator, a robust start built from the median and the
# median absolute deviation of the least squares residuals, and nstart exact
# fits to subsets of p + 1 observations chosen at random.
bs_starts <- function(X, y, nstart) {
  n <- length(y)
  p1 <- ncol(X)
  b.ols <- as.vector(qr.solve(X, y))
  r.ols <- as.vector(y - X %*% b.ols)
  out <- list(list(b = b.ols, s2 = mean(r.ols^2)))
  b.rob <- b.ols
  b.rob[1] <- b.rob[1] + stats::median(r.ols)
  s.rob <- stats::mad(r.ols - stats::median(r.ols))^2
  if (is.finite(s.rob) && s.rob > 0) out[[length(out) + 1]] <- list(b = b.rob, s2 = s.rob)
  if (nstart > 0) {
    for (j in seq_len(nstart)) {
      id <- sample.int(n, p1)
      be <- tryCatch(as.vector(solve(X[id, , drop = FALSE], y[id])), error = function(e) NULL)
      if (is.null(be) || any(!is.finite(be))) next
      se <- stats::mad(as.vector(y - X %*% be))^2
      if (is.finite(se) && se > 0) out[[length(out) + 1]] <- list(b = be, s2 = se)
    }
  }
  out
}

# Internal: all the solutions reached from a list of starting values -----------
bs_solutions <- function(X, y, beta, starts, tol = 1e-10, maxit = 5000) {
  sols <- list()
  for (ini in starts) {
    f <- bs_iterate(X, y, beta, ini$b, ini$s2, tol = tol, maxit = maxit)
    if (is.null(f) || !f$converged) next
    if (bs_isnew(f, sols)) sols[[length(sols) + 1]] <- f
  }
  sols
}

#' Restricted minimum density power divergence estimator
#'
#' Fits the linear regression model under the null hypothesis of
#' homoscedasticity by minimum density power divergence, with tuning parameter
#' \code{beta}. The case \code{beta = 0} is the maximum likelihood estimator,
#' that is, ordinary least squares with the variance estimated by the mean of
#' the squared residuals.
#'
#' For \code{beta > 0} the weights \eqn{\exp\{-\beta g_i/2\}} are not a monotone
#' function of the residuals, so the estimating equations may have more than one
#' solution. The estimator is the solution with the smallest value of the
#' objective function, and it is searched for from several starting values, the
#' least squares estimator, a robust start and \code{nstart} exact fits to
#' subsets of observations chosen at random. Because of the random starts, set
#' the seed with \code{\link{set.seed}} if an exactly reproducible result is
#' needed.
#'
#' @param formula A model formula, as in \code{\link[stats]{lm}}.
#' @param data A data frame, list or environment containing the variables of
#'   \code{formula}.
#' @param beta Scalar tuning parameter, \code{beta >= 0}.
#' @param nstart Number of random elemental starts. Use \code{0} to start only
#'   from the least squares and the robust values.
#' @param tol Convergence tolerance for the coefficients.
#' @param maxit Maximum number of iterations from each starting value.
#' @param all.roots If \code{TRUE}, every distinct solution found is returned in
#'   the component \code{roots}, ordered by the objective function.
#'
#' @return An object of class \code{"bsfit"}, a list with components
#'   \code{coefficients}, \code{sigma2}, \code{residuals}, \code{objective},
#'   \code{converged}, \code{nroots}, the number of distinct solutions found,
#'   and, when \code{all.roots} is \code{TRUE}, \code{roots}.
#'
#' @references
#' Martin, N. (2023). Robust Breusch-Pagan and Koenker tests for
#' heteroscedasticity under outliers and non-normal errors. arXiv:2301.07245.
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = 1:50, y = 1:50 + rnorm(50))
#' d$y[10] <- d$y[10] + 30
#' bsfit(y ~ x, data = d, beta = 0.3, nstart = 20)
#'
#' @seealso \code{\link{bstest}}, \code{\link{bspath}}
#' @export
bsfit <- function(formula, data = parent.frame(), beta = 0.3, nstart = 100,
                  tol = 1e-10, maxit = 5000, all.roots = FALSE) {
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta) || beta < 0)
    stop("'beta' must be a single finite number, greater than or equal to zero")
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.omit)
  y <- as.vector(stats::model.response(mf))
  X <- stats::model.matrix(stats::terms(mf), mf)
  if (!is.numeric(y)) stop("the response must be numeric")
  if (nrow(X) <= ncol(X)) stop("not enough observations to fit the model")

  if (beta == 0) {
    b <- as.vector(qr.solve(X, y))
    r <- as.vector(y - X %*% b)
    names(b) <- colnames(X)
    out <- list(coefficients = b, sigma2 = mean(r^2), residuals = r,
                objective = NA_real_, converged = TRUE, iter = 0L, nroots = 1L)
    if (all.roots) out$roots <- list(out)
  } else {
    sols <- bs_solutions(X, y, beta, bs_starts(X, y, nstart), tol = tol, maxit = maxit)
    if (length(sols) == 0L)
      stop("the estimating equations did not converge from any starting value")
    ord <- order(vapply(sols, function(s) s$objective, numeric(1)))
    sols <- sols[ord]
    out <- sols[[1L]]
    names(out$coefficients) <- colnames(X)
    out$nroots <- length(sols)
    if (all.roots) {
      for (j in seq_along(sols)) names(sols[[j]]$coefficients) <- colnames(X)
      out$roots <- sols
    }
  }
  out$beta <- beta
  out$formula <- formula
  out$call <- match.call()
  out$x <- X
  out$y <- y
  class(out) <- "bsfit"
  out
}

#' @param x An object of class \code{"bsfit"}.
#' @param digits Number of significant digits.
#' @param ... Further arguments, currently ignored.
#' @rdname bsfit
#' @export
print.bsfit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nRestricted minimum density power divergence fit, beta =",
      format(x$beta, digits = digits), "\n\n")
  cat("Coefficients:\n")
  print.default(format(x$coefficients, digits = digits), print.gap = 2L, quote = FALSE)
  cat("\nsigma^2:", format(x$sigma2, digits = digits), "\n")
  if (!is.na(x$objective))
    cat("Objective function:", format(x$objective, digits = digits), "\n")
  if (x$nroots > 1L)
    cat("Distinct solutions of the estimating equations found:", x$nroots, "\n")
  cat("\n")
  invisible(x)
}
