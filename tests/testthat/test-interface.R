test_that("whiteterms drops constant and duplicated columns", {
  X <- cbind(a = 1:10, b = rep(0:1, 5))
  W <- whiteterms(X)
  expect_true(all(apply(W, 2, sd) > 0))
  expect_false(any(duplicated(t(W))))
  expect_true("a" %in% colnames(W))
})

test_that("bstest and bspath agree at the same beta", {
  set.seed(31)
  n <- 50
  d <- data.frame(x = runif(n, 1, 10))
  d$y <- 1 + d$x + rnorm(n)
  tt <- bstest(y ~ x, data = d, beta = 0.3, nstart = 0)
  pa <- bspath(y ~ x, data = d, beta = 0.3, nstart = 0, anchors = numeric(0))
  expect_equal(pa$path$Q.o[1], unname(tt$statistics[["Q.o"]]), tolerance = 1e-8)
  expect_equal(pa$path$R[1],   unname(tt$statistics[["R"]]),   tolerance = 1e-8)
  expect_equal(pa$df, unname(tt$parameter))
})

test_that("varformula and white change the degrees of freedom", {
  set.seed(32)
  n <- 60
  d <- data.frame(x1 = runif(n), x2 = runif(n))
  d$y <- 1 + d$x1 + d$x2 + rnorm(n)
  expect_equal(unname(bstest(y ~ x1 + x2, data = d, beta = 0, nstart = 0)$parameter), 2)
  expect_equal(unname(bstest(y ~ x1 + x2, ~ x1, data = d, beta = 0, nstart = 0)$parameter), 1)
  expect_equal(unname(bstest(y ~ x1 + x2, data = d, beta = 0, nstart = 0,
                             white = TRUE)$parameter), 5)
})

test_that("invalid arguments are rejected", {
  d <- data.frame(x = 1:20, y = rnorm(20))
  expect_error(bsfit(y ~ x, data = d, beta = -1))
  expect_error(bsfit(y ~ x, data = d, beta = c(0.1, 0.2)))
})
