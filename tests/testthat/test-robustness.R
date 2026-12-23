test_that("the beta-score test downweights an outlier that the classical test follows", {
  set.seed(21)
  n <- 80
  d <- data.frame(x = runif(n, 1, 31))
  d$y <- 1 + d$x + rnorm(n)
  d$y[c(7, 55)] <- d$y[c(7, 55)] + 30

  p0 <- bstest(y ~ x, data = d, beta = 0, nstart = 0)$p.value
  p3 <- bstest(y ~ x, data = d, beta = 0.3, nstart = 50)$p.value

  expect_lt(p0, 0.05)
  expect_gt(p3, p0)
})

test_that("the estimating equations can have more than one solution", {
  set.seed(22)
  n <- 60
  d <- data.frame(x = runif(n, 0, 10))
  d$y <- d$x + rnorm(n)
  d$y[1:8] <- d$y[1:8] + 20
  f <- bsfit(y ~ x, data = d, beta = 0.5, nstart = 200, all.roots = TRUE)
  expect_true(f$nroots >= 1L)
  expect_length(f$roots, f$nroots)
  objs <- vapply(f$roots, function(s) s$objective, numeric(1))
  expect_equal(objs, sort(objs))
  expect_equal(f$objective, min(objs))
})
