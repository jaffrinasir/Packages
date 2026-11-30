# Packages

A collection of open-source research and teaching packages in R, Python, and related computational tools.

## Featured R package — cgdgarch

`cgdgarch` fits sparse univariate ARCH and GARCH models by coordinate gradient descent. It supports six penalties, automatic regularization grids, rolling-origin cross-validation, model diagnostics, and Gaussian conditional Value-at-Risk forecasts and backtests.

**Latest local source release** `0.1.21` · **License** GPL-3 · **Requires** R 4.1.0 or later, Rcpp, and a C++17 toolchain for source installation.

[Read the cgdgarch guide and worked examples](R/cgdgarch/cgdgarch_README.md)

### What's changed since 0.1.14

- Use `cgd_lambda_ic_path()` to generate a dyadic or logarithmic grid, fit every candidate, and select a lambda by BIC. Plot information criteria and coefficients from the same fitted path.
- Use `cgd_garch(s = 0)` for pure ARCH models. Use `plot()` on diagnostic and VaR results.
- The R help index lists one package overview under `cgdgarch-package`. Plot and print methods are described on the help pages for the functions that create their objects.

### Installation

In the local project layout, `cgdgarch_0.1.21.tar.gz` sits beside the `Github` folder. From the root of the GitHub checkout, run the following in R.

```r
install.packages("Rcpp")  # if needed
install.packages("../cgdgarch_0.1.21.tar.gz", repos = NULL, type = "source")
library(cgdgarch)
packageVersion("cgdgarch")  # 0.1.21
```

If the 0.1.21 archive is stored elsewhere, pass its full path to `install.packages()`. The [archive bundled in this checkout](R/cgdgarch/cgdgarch.tar.gz) contains version 0.1.14.

## Maintainer

**Muhammad Jaffri Mohd Nasir** — Universiti Malaysia Kelantan  
[jaffri.mn@umk.edu.my](mailto:jaffri.mn@umk.edu.my)
