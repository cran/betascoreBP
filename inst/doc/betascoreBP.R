## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>",
                      fig.width = 7, fig.height = 4.2, fig.align = "center")
tiene.datos <- requireNamespace("wooldridge", quietly = TRUE)

## ----setup--------------------------------------------------------------------
library(betascoreBP)

## ----eval = tiene.datos-------------------------------------------------------
data("hprice1", package = "wooldridge")
fit <- lm(price ~ bdrms + lotsize + sqrft, data = hprice1)
plot(fitted(fit), residuals(fit), pch = 16, col = "grey40",
     xlab = "Fitted values", ylab = "Residuals")
abline(h = 0, lty = 2)

## ----eval = tiene.datos-------------------------------------------------------
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0)

## ----eval = tiene.datos-------------------------------------------------------
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0)$statistics

## ----eval = tiene.datos-------------------------------------------------------
set.seed(2026)
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0.3)

## ----eval = tiene.datos-------------------------------------------------------
set.seed(2026)
camino <- bspath(price ~ bdrms + lotsize + sqrft, data = hprice1,
                 beta = seq(0, 0.75, by = 0.01))
camino

## ----eval = tiene.datos-------------------------------------------------------
plot(camino)

## ----eval = tiene.datos-------------------------------------------------------
set.seed(2026)
ajuste <- bsfit(price ~ bdrms + lotsize + sqrft, data = hprice1,
                beta = 0.3, all.roots = TRUE)
ajuste
vapply(ajuste$roots, function(s) s$objective, numeric(1))

## ----eval = tiene.datos-------------------------------------------------------
table(camino$branch)

## ----eval = tiene.datos-------------------------------------------------------
bstest(price ~ bdrms + lotsize + sqrft, ~ lotsize + sqrft,
       data = hprice1, beta = 0.3)

## ----eval = tiene.datos-------------------------------------------------------
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1,
       beta = 0.3, white = TRUE)

## -----------------------------------------------------------------------------
b <- seq(0, 1, by = 0.005)
plot(b, bsare(b), type = "l", lwd = 2, col = "#2C6FBB",
     xlab = expression(beta), ylab = "Asymptotic relative efficiency")
points(0.2, bsare(0.2), pch = 16, col = "#2C6FBB")

