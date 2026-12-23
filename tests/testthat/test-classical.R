test_that("beta = 0 reproduces the classical Breusch-Pagan and Koenker tests", {
  skip_if_not_installed("lmtest")
  set.seed(11)
  n <- 60
  d <- data.frame(x1 = runif(n, 1, 10), x2 = rnorm(n))
  d$y <- 1 + d$x1 + d$x2 + rnorm(n)

  bp <- lmtest::bptest(y ~ x1 + x2, data = d, studentize = FALSE)
  ko <- lmtest::bptest(y ~ x1 + x2, data = d, studentize = TRUE)

  ours <- bstest(y ~ x1 + x2, data = d, beta = 0, nstart = 0)

  expect_equal(unname(ours$statistics[["R"]]), unname(bp$statistic), tolerance = 1e-8)
  expect_equal(unname(ours$statistics[["Q"]]), unname(ko$statistic), tolerance = 1e-8)
  expect_equal(unname(ours$parameter), unname(bp$parameter))
})

test_that("the orthogonalized statistic equals the Koenker one at beta = 0", {
  set.seed(12)
  n <- 50
  d <- data.frame(x = runif(n, 1, 10))
  d$y <- 2 + 3 * d$x + rnorm(n)
  s <- bstest(y ~ x, data = d, beta = 0, nstart = 0)$statistics
  expect_equal(unname(s[["Q.o"]]), unname(s[["Q"]]), tolerance = 1e-8)
})

test_that("bsfit at beta = 0 is least squares", {
  set.seed(13)
  d <- data.frame(x = 1:40)
  d$y <- 1 - 2 * d$x + rnorm(40)
  f0 <- bsfit(y ~ x, data = d, beta = 0)
  fl <- lm(y ~ x, data = d)
  expect_equal(unname(f0$coefficients), unname(coef(fl)), tolerance = 1e-10)
  expect_equal(f0$sigma2, mean(residuals(fl)^2), tolerance = 1e-10)
})

test_that("the ARE is one at beta = 0 and increases with beta", {
  expect_equal(bsare(0), 1, tolerance = 1e-10)
  b <- seq(0, 1, by = 0.05)
  expect_true(all(diff(bsare(b)) > 0))
  expect_equal(round(bsare(0.2), 2), 1.09)
})
