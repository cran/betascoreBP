# betascoreBP

Robust Breusch-Pagan and Koenker tests for heteroscedasticity in linear
regression models, based on the restricted minimum density power divergence
estimator.

A tuning parameter `beta >= 0` balances robustness and efficiency. The value
`beta = 0` gives the classical tests, and robustness against outliers increases
with `beta`. Values between 0.1 and 0.3 are recommended in practice.

The package implements the methods of

> Martin, N. (2023). Robust Breusch-Pagan and Koenker tests for
> heteroscedasticity under outliers and non-normal errors.
> arXiv:2301.07245. <https://doi.org/10.48550/arXiv.2301.07245>

## Installation

```r
# install.packages("remotes")
remotes::install_github("NMA-NMA-NMA/betascoreBP")
```

## The three test-statistics

| Statistic | Function argument | Valid under |
|---|---|---|
| Breusch-Pagan beta-score | `type = "breusch-pagan"` | normal errors |
| Koenker beta-score | `type = "koenker"` | symmetric errors |
| Orthogonalized Koenker beta-score | `type = "orthogonalized"` | a general error distribution |

The orthogonalized statistic is the default. It is the only one of the three
whose size stays close to the nominal level under normal, contaminated and
asymmetric errors.

## A first example

The Housing Price Data of Wooldridge, Example 8.4. Three outlying observations
drive the decision of the classical tests.

```r
library(betascoreBP)
data("hprice1", package = "wooldridge")

# the classical tests reject homoscedasticity
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0)

# with beta = 0.3 they do not, without deleting any observation
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0.3)
```

## Looking at the whole interval of beta

A decision that holds along the interval is firm. One that changes with `beta`
deserves a closer look at the data.

```r
set.seed(1)
pa <- bspath(price ~ bdrms + lotsize + sqrft, data = hprice1,
             beta = seq(0, 0.75, by = 0.01))
pa
plot(pa)
```

For `beta > 0` the estimating equations may have more than one solution. The
estimator is the solution with the smallest value of the objective function, the
grid is swept in both directions to follow each branch, and the curves are left
open where the minimum passes from one branch to another. Those gaps are real.

## White's version

The variables driving the heteroscedasticity can be given with a one sided
formula, or built as the regressors, their squares and their cross-products.

```r
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0.3, white = TRUE)
bstest(price ~ bdrms + lotsize + sqrft, ~ lotsize + sqrft,
       data = hprice1, beta = 0.3)
```

## Reproducing the classical tests

With `beta = 0` the package returns the classical statistics.

```r
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0)$statistics
lmtest::bptest(price ~ bdrms + lotsize + sqrft, data = hprice1, studentize = FALSE)
lmtest::bptest(price ~ bdrms + lotsize + sqrft, data = hprice1, studentize = TRUE)
```

## Reproducibility

The estimator is searched for from several starting values, some of them
random, so set the seed with `set.seed()` when an exactly reproducible result
is needed.

## License

GPL-3.
