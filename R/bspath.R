#' The beta-score test-statistics as functions of the tuning parameter
#'
#' Computes the three \eqn{\beta}-score test-statistics over a grid of values of
#' the tuning parameter, following each branch of solutions of the estimating
#' equations, and returns an object that can be plotted.
#'
#' Looking at the test-statistics along a whole interval of \code{beta} is the
#' way the method is meant to be used in practice. A decision that holds over
#' the interval is firm, and one that changes with \code{beta} deserves a closer
#' look at the data.
#'
#' For \code{beta > 0} the estimating equations may have several solutions. The
#' grid is swept forward and then backward, starting at each value of
#' \code{beta} from the least squares estimator, from a robust start, from the
#' solutions found at the adjacent values of \code{beta}, and, at the values in
#' \code{anchors}, from \code{nstart} exact fits to subsets of observations
#' chosen at random. This follows each branch. At every \code{beta} the
#' estimator is the solution with the smallest value of the objective function,
#' and when the minimum passes from one branch to another the curves jump. These
#' discontinuities are real and the plot leaves them open.
#'
#' Because of the random starts, set the seed with \code{\link{set.seed}} if an
#' exactly reproducible result is needed.
#'
#' @inheritParams bstest
#' @param beta Numeric vector, the grid of tuning parameters.
#' @param anchors Values of \code{beta} at which the random elemental starts are
#'   added. They need not belong to the grid exactly, the nearest grid point is
#'   used.
#' @param nstart Number of random elemental starts at each anchor.
#' @param tol Convergence tolerance for the coefficients.
#' @param maxit Maximum number of iterations from each starting value.
#'
#' @return An object of class \code{"bspath"}, a list with components
#'   \describe{
#'     \item{\code{path}}{A data frame with one row per value of \code{beta} and
#'       columns \code{beta}, the three test-statistics \code{R}, \code{Q} and
#'       \code{Q.o}, their p-values \code{p.R}, \code{p.Q} and \code{p.Q.o},
#'       \code{sigma2}, \code{objective}, \code{nroots}, the number of distinct
#'       solutions found, and \code{branch}, an integer that increases by one
#'       every time the minimum passes to another solution.}
#'     \item{\code{df}}{The degrees of freedom, the number of variables driving
#'       the heteroscedasticity.}
#'     \item{\code{coefficients}}{A matrix with the estimated coefficients at
#'       each value of \code{beta}.}
#'   }
#'
#' @examples
#' set.seed(1)
#' n <- 60
#' d <- data.frame(x = runif(n, 1, 31))
#' d$y <- 1 + d$x + rnorm(n)
#' d$y[c(5, 30)] <- d$y[c(5, 30)] + 25
#' pa <- bspath(y ~ x, data = d, beta = seq(0, 0.6, by = 0.05), nstart = 20)
#' pa
#' plot(pa)
#'
#' @seealso \code{\link{bstest}}, \code{\link{bsfit}}
#' @export
bspath <- function(formula, varformula = NULL, data = parent.frame(),
                   beta = seq(0, 0.75, by = 0.005), white = FALSE,
                   anchors = c(0.1, 0.3, 0.6), nstart = 300,
                   tol = 1e-10, maxit = 5000) {
  if (!is.numeric(beta) || length(beta) == 0L || any(!is.finite(beta)) || any(beta < 0))
    stop("'beta' must be a vector of finite numbers, greater than or equal to zero")
  beta <- sort(unique(beta))
  if (inherits(formula, "lm")) {
    if (missing(data)) data <- stats::model.frame(formula)
    formula <- stats::formula(formula)
  }
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.omit)
  y <- as.vector(stats::model.response(mf))
  X <- stats::model.matrix(stats::terms(mf), mf)
  Z <- bs_zmatrix(formula, varformula, data, white, mf)
  if (nrow(X) <= ncol(X)) stop("not enough observations to fit the model")

  nb <- length(beta)
  b.ols <- as.vector(qr.solve(X, y))
  r.ols <- as.vector(y - X %*% b.ols)
  base.starts <- bs_starts(X, y, 0)
  elem <- if (nstart > 0) bs_starts(X, y, nstart)[-seq_along(base.starts)] else list()

  # which grid points carry the elemental starts
  is.anchor <- rep(FALSE, nb)
  for (a in anchors) is.anchor[which.min(abs(beta - a))] <- TRUE

  as.starts <- function(sols) lapply(sols, function(s) list(b = s$coefficients, s2 = s$sigma2))

  all.sols <- vector("list", nb)
  previous <- list()
  for (j in seq_len(nb)) {
    if (beta[j] == 0) { all.sols[[j]] <- list(); next }
    st <- c(base.starts, as.starts(previous), if (is.anchor[j]) elem)
    all.sols[[j]] <- bs_solutions(X, y, beta[j], st, tol = tol, maxit = maxit)
    previous <- all.sols[[j]]
  }
  for (j in rev(seq_len(max(nb - 1L, 0L)))) {
    if (beta[j] == 0) next
    all.sols[[j]] <- bs_solutions(X, y, beta[j],
                                  c(as.starts(all.sols[[j]]), as.starts(all.sols[[j + 1L]])),
                                  tol = tol, maxit = maxit)
  }

  df <- ncol(Z)
  res <- data.frame(beta = beta, R = NA_real_, Q = NA_real_, Q.o = NA_real_,
                    sigma2 = NA_real_, objective = NA_real_,
                    nroots = NA_integer_, branch = NA_integer_)
  cf <- matrix(NA_real_, nrow = nb, ncol = ncol(X),
               dimnames = list(NULL, colnames(X)))
  prev.coef <- NULL
  branch <- 1L
  for (j in seq_len(nb)) {
    if (beta[j] == 0) {
      best <- list(coefficients = b.ols, sigma2 = mean(r.ols^2),
                   residuals = r.ols, objective = NA_real_)
      nr <- 1L
    } else {
      sols <- all.sols[[j]]
      if (length(sols) == 0L) next
      k <- which.min(vapply(sols, function(s) s$objective, numeric(1)))
      best <- sols[[k]]
      nr <- length(sols)
    }
    if (!is.null(prev.coef)) {
      d <- max(abs(best$coefficients - prev.coef))
      if (d > 1e-3 * max(1, max(abs(prev.coef)))) branch <- branch + 1L
    }
    prev.coef <- best$coefficients
    st <- bs_statistics(best$residuals, best$sigma2, Z, beta[j])
    res$R[j] <- st[["R"]]; res$Q[j] <- st[["Q"]]; res$Q.o[j] <- st[["Q.o"]]
    res$sigma2[j] <- best$sigma2
    res$objective[j] <- best$objective
    res$nroots[j] <- nr
    res$branch[j] <- branch
    cf[j, ] <- best$coefficients
  }
  res$p.R <- stats::pchisq(res$R, df = df, lower.tail = FALSE)
  res$p.Q <- stats::pchisq(res$Q, df = df, lower.tail = FALSE)
  res$p.Q.o <- stats::pchisq(res$Q.o, df = df, lower.tail = FALSE)
  res <- res[, c("beta", "R", "Q", "Q.o", "p.R", "p.Q", "p.Q.o",
                 "sigma2", "objective", "nroots", "branch")]

  out <- list(path = res, df = df, coefficients = cf,
              formula = formula, call = match.call())
  class(out) <- "bspath"
  out
}

#' @param x An object of class \code{"bspath"}.
#' @param digits Number of significant digits.
#' @param ... Further arguments, currently ignored.
#' @rdname bspath
#' @export
print.bspath <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  p <- x$path
  cat("\nbeta-score test-statistics over a grid of", nrow(p), "values of beta\n")
  cat("Range of beta:", format(min(p$beta), digits = digits), "to",
      format(max(p$beta), digits = digits), "\n")
  cat("Degrees of freedom:", x$df, "\n")
  if (any(p$branch > 1L, na.rm = TRUE)) {
    db <- diff(p$branch)
    sw <- p$beta[which(!is.na(db) & db != 0) + 1L]
    cat("The minimum passes to another solution near beta =",
        paste(format(sw, digits = digits), collapse = ", "), "\n")
  }
  cat("\nRejection of homoscedasticity at the 0.05 level:\n")
  for (nm in c("R", "Q", "Q.o")) {
    rej <- p$beta[!is.na(p[[paste0("p.", nm)]]) & p[[paste0("p.", nm)]] < 0.05]
    lab <- switch(nm, R = "Breusch-Pagan", Q = "Koenker", Q.o = "Orthog. Koenker")
    if (length(rej) == 0L) {
      cat("  ", format(lab, width = 16), "at no value of beta\n")
    } else if (length(rej) == nrow(p)) {
      cat("  ", format(lab, width = 16), "at every value of beta\n")
    } else {
      cat("  ", format(lab, width = 16), "at", length(rej), "of", nrow(p),
          "values, from beta =", format(min(rej), digits = digits),
          "to", format(max(rej), digits = digits), "\n")
    }
  }
  cat("\n")
  invisible(x)
}

#' @param which The test-statistics to draw, any subset of \code{"R"},
#'   \code{"Q"} and \code{"Q.o"}.
#' @param level Significance level of the horizontal threshold. Use \code{NULL}
#'   to leave it out.
#' @param col Colours of the curves, recycled to the length of \code{which}.
#' @param lty Line types of the curves, recycled to the length of \code{which}.
#' @param lwd Line width of the curves.
#' @param xlab,ylab,main Labels of the plot.
#' @param legend Logical, whether to draw the legend.
#' @rdname bspath
#' @export
plot.bspath <- function(x, which = c("R", "Q", "Q.o"), level = 0.05,
                        col = c("#2C6FBB", "#C8553D", "#1B7F5E"),
                        lty = 1L, lwd = 1.6,
                        xlab = expression(beta), ylab = "Test-statistic",
                        main = NULL, legend = TRUE, ...) {
  which <- match.arg(which, choices = c("R", "Q", "Q.o"), several.ok = TRUE)
  p <- x$path
  col <- rep_len(col, length(which))
  lty <- rep_len(lty, length(which))
  thr <- if (is.null(level)) NULL else stats::qchisq(1 - level, df = x$df)
  yr <- range(c(unlist(p[which]), thr), na.rm = TRUE)
  plot(range(p$beta), yr, type = "n", xlab = xlab, ylab = ylab, main = main, ...)
  if (!is.null(thr)) graphics::abline(h = thr, lty = 2, col = "grey40")
  for (k in seq_along(which)) {
    nm <- which[k]
    # break the line where the minimum passes to another solution
    for (b in unique(stats::na.omit(p$branch))) {
      id <- which(p$branch == b)
      if (length(id) == 1L) {
        graphics::points(p$beta[id], p[[nm]][id], col = col[k], pch = 16, cex = 0.5)
      } else {
        graphics::lines(p$beta[id], p[[nm]][id], col = col[k], lty = lty[k], lwd = lwd)
      }
    }
  }
  if (legend && length(which) > 1L) {
    labs <- c(R = "Breusch-Pagan", Q = "Koenker", Q.o = "Orthogonalized Koenker")
    graphics::legend("topright", legend = labs[which], col = col,
                     lty = lty, lwd = lwd, bty = "n")
  }
  invisible(x)
}
