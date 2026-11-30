# cgdgarch — Sparse ARCH/GARCH estimation in R

`cgdgarch` fits univariate ARCH and GARCH models by coordinate gradient descent. Start with a candidate lag order and use a penalty to shrink lag coefficients and select a sparse model. Compiled Rcpp routines accelerate the fitting procedure. Set `use_cpp = FALSE` in `cgd_garch()` to use the R implementation.

**Version documented** `0.1.21` · **License** GPL-3 · **Requires** R 4.1.0 or later, Rcpp, and a C++17 toolchain for source installation.

## Installation

Install the 0.1.21 source archive with `install.packages()`. In the local project layout the archive sits beside the `Github` folder, so these paths are relative to the root of the GitHub checkout.

```r
install.packages("Rcpp")  # if needed
install.packages("../cgdgarch_0.1.21.tar.gz", repos = NULL, type = "source")
library(cgdgarch)
packageVersion("cgdgarch")  # 0.1.21
help("cgdgarch-package")
vignette("cgdgarch-workflow", package = "cgdgarch")
```

If the archive is stored elsewhere, supply its full path. On Windows, use the version of Rtools that matches your R installation. The [archive bundled in this checkout](cgdgarch.tar.gz) contains version 0.1.14.

## Model and estimation

For the series $r_t = \mu + \varepsilon_t$, the package fits a constant mean $\mu$ and estimates the conditional variance by Gaussian quasi-likelihood.

$$
\sigma_t^2 = \omega + \sum_{i=1}^{q}\alpha_i\varepsilon_{t-i}^2
                     + \sum_{j=1}^{s}\beta_j\sigma_{t-j}^2.
$$

Here `q` and `s` specify the candidate ARCH and GARCH orders. The variance intercept $\omega$ is positive and unpenalized. The lag coefficients are nonnegative. Use `cgd_garch(y, q, s, penalty, lambda, ...)` for a single fit. Set `s = 0` for pure ARCH or `lambda = 0` for an unpenalized fit.

## Fit and inspect a regularization path

The example simulates a GARCH(3,1) process with an inactive second ARCH lag. It uses a logarithmic grid and selects the candidate with the lowest BIC.

```r
library(cgdgarch)
set.seed(123)

y <- simulate_garch(
  n = 1000, omega = 0.02,
  alpha = c(0.12, 0, 0.06), beta = 0.78
)

ic <- cgd_lambda_ic_path(
  y, q = 3, s = 1, penalty = penalty_mcp(gamma = 2.5),
  lambda_method = "log", nlambda = 40, lambda_min_ratio = 1e-4,
  max_iter = 200
)

head(ic$path)
ic$best
fit <- ic$fits[[ic$best$index]]
coef(fit)
summary(fit)

plot(ic)
plot(ic, type = "coefficients", include_intercept = FALSE)
```

`ic$path` records each candidate’s lambda, information criteria, active lag count, and convergence status. `ic$best` is the row with the lowest finite BIC. `ic$coefficients` holds the coefficient trajectories, which the second plot reuses. The coefficient plot marks the BIC-selected lambda by default. Pass `selected_lambda` to mark another value, or `selected_lambda = NULL` to omit the marker from the coefficient plot.

## Automatic and explicit lambda grids

Omit `lambda` to build a grid from the data and penalty. Dyadic grids repeatedly halve the upper endpoint and add midpoints between successive halvings. Logarithmic grids space candidates evenly on the log scale. The generated values and grid settings are stored in `ic$lambda_grid`.

| Argument | Default | Applies to | Behavior |
|---|---|---|---|
| `lambda` | `NULL` | Dyadic, Log, custom | `NULL` generates a grid. A nonempty vector of finite, nonnegative values supplies a custom grid. Values are deduplicated and fitted in descending order. |
| `lambda_method` | `"dyadic"` | Dyadic, Log | Selects the automatic grid. Use `"log"` for logarithmic spacing. |
| `grid_depth` | `NULL` | Dyadic | `NULL` derives the number of halvings from the endpoints. An explicit depth $K$ gives $2K + 1$ candidates, with a lower endpoint of $\lambda_{\max}/2^K$. |
| `nlambda` | `30L` | Log | Sets the number of candidates, including both endpoints. Supply an integer of at least 2. |
| `lambda_min_ratio` | `1e-4` | Dyadic, Log | Multiplies the upper endpoint to obtain the lower endpoint when `lambda_min` and any applicable `grid_depth` are `NULL`. The ratio must be strictly between 0 and 1. |
| `lambda_max` | `NULL` | Dyadic, Log | `NULL` computes a data- and penalty-dependent upper endpoint. A positive finite value sets it directly. |
| `lambda_min` | `NULL` | Dyadic, Log | `NULL` derives the lower endpoint from `lambda_min_ratio` or an explicit dyadic `grid_depth`. A supplied value must be positive and below the upper endpoint. Leave `grid_depth = NULL` when specifying a dyadic lower endpoint. |
| `fit_unpenalized` | `TRUE` | Dyadic, Log | For adaptive LASSO with automatic `lambda_max` and unspecified weights, `TRUE` estimates weights for the upper endpoint from an unpenalized pilot fit. `FALSE` uses unit weights for that calculation. |
| `warm_start` | `TRUE` | Dyadic, Log, custom | Starts each subsequent candidate from the preceding fit. Use `FALSE` to initialize each candidate independently. |

```r
ic_dyadic <- cgd_lambda_ic_path(
  y, q = 3, s = 1, penalty = penalty_mcp(gamma = 2.5),
  lambda_method = "dyadic", grid_depth = 8L, max_iter = 200
)
ic_dyadic$lambda_grid$lambda
plot(ic_dyadic)

ic_custom <- cgd_lambda_ic_path(
  y, q = 3, s = 1, penalty = penalty_mcp(gamma = 2.5),
  lambda = c(0.01, 0.001, 0), max_iter = 200
)
plot(ic_custom, x_axis = "lambda")
```

Use `x_axis = "lambda"` on either path plot when an explicit grid includes zero.

## Penalty families

| Penalty | Constructor with defaults |
|---|---|
| Adaptive LASSO | `penalty_alasso(weights = NULL, gamma = 2)` |
| SCAD | `penalty_scad(a = 3.7)` |
| MCP | `penalty_mcp(gamma = 3)` |
| Arctan | `penalty_arctan(scale = 0.1)` |
| Laplace | `penalty_laplace(scale = 0.5)` |
| Composite L1–Gaussian | `penalty_clg(alpha = 0.7, kappa = 2)` |

## Functions and workflows

| Task | Function |
|---|---|
| Fit a single model | `cgd_garch()` |
| Tune by information criteria and plot coefficient paths | `cgd_lambda_ic_path()` |
| Tune by rolling-origin cross-validation with an expanding window | `cv_cgd_garch()` |
| Simulate ARCH/GARCH returns | `simulate_garch()` |
| Summarize residual and model diagnostics | `cgd_diagnostic_summary()` |
| Examine ACF and PACF of squared standardized errors | `cgd_error_dependence()` |
| Compare fitted and filtered conditional variance | `cgd_variance_trace()` |
| Compare fixed-order fits across R packages | `cgd_compare_garch()` |
| Forecast and evaluate Gaussian conditional VaR | `cgd_var()`, `cgd_var_backtest()` |

Use standard R generics such as `coef()`, `fitted()`, `residuals()`, `predict()`, `summary()`, `plot()`, and `print()` where supported. The help page for each function documents the plot and print options for its result.

### Model diagnostics

```r
print(cgd_diagnostic_summary(fit))
dep <- cgd_error_dependence(fit, lag.max = 24)
plot(dep, type = "acf")
plot(dep, type = "pacf")
plot(cgd_variance_trace(fit))
```

### Empirical example and optional benchmarks

```r
dax <- 100 * diff(log(EuStockMarkets[, "DAX"]))
empirical <- cgd_lambda_ic_path(
  dax, q = 2, s = 2, penalty = penalty_arctan(),
  lambda_method = "log", nlambda = 30
)
coef(empirical$fits[[empirical$best$index]])

# Install rugarch and fGarch to include those comparison engines.
print(cgd_compare_garch(dax, q = 2, s = 2, strict = FALSE))
```

### Forecast pointwise Value-at-Risk

Use simple returns in decimal units for dollar VaR. For a long position worth \$100,000, loss VaR is the negative of the forecast lower-tail return quantile multiplied by \$100,000. `portfolio_value` accepts one positive finite number and defaults to `1`, which gives VaR in the same units as the return series. For example, a lower-tail return quantile of −0.02 gives a VaR of \$2,000 on that position.

```r
dax_prices <- EuStockMarkets[, "DAX"]
dax_decimal <- as.numeric(dax_prices[-1L] / head(dax_prices, -1L) - 1)
dax_fit <- cgd_garch(dax_decimal, q = 1, s = 1, lambda = 0)
v <- cgd_var(
  dax_fit, level = c(0.95, 0.99), n.ahead = 5,
  portfolio_value = 100000
)
print(v)
plot(v, ylab = "Loss VaR ($)")

bt <- cgd_var_backtest(dax_fit, level = 0.99)
print(bt)
plot(bt)
```

Each forecast horizon gives VaR for the return on that day. Passing a fit to `cgd_var_backtest()` evaluates in-sample calibration. To evaluate held-out data, supply the realized returns and the corresponding one-step-ahead volatility forecasts via `realized` and `sigma`. Use the forecast mean via `mu` if it is part of the VaR forecast.

## Interpretation

- The estimator uses Gaussian quasi-likelihood for univariate series. Check the Gaussian tail assumption separately before using Gaussian VaR.
- The optimizer constrains lag coefficients to be nonnegative. Check whether their sum is below one when covariance stationarity is required.
- For nonconvex penalties, inspect convergence and consider sensitivity to starting values. Treat diagnostic p-values as exploratory after model selection.

## Research background and citation

Nasir, M. J. M., Khan, R. N., Nair, G., & Nur, D. (2025). Coordinate gradient descent algorithm in adaptive LASSO for pure ARCH and pure GARCH models. *Computational Statistics*, **40**, 3527–3561. [DOI](https://doi.org/10.1007/s00180-025-01642-1)

Use `citation("cgdgarch")` for the package citation and `news(package = "cgdgarch")` for the release history.

## Maintainer and contributors

Muhammad Jaffri Mohd Nasir (maintainer), Gopalan Nair, Darfiana Nur, and Ahmad Hakiim Jamaluddin. [jaffri.mn@umk.edu.my](mailto:jaffri.mn@umk.edu.my)
