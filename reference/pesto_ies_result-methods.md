# Print and plot methods for PESTO ensemble-smoother results

[`print()`](https://rdrr.io/r/base/print.html) gives a one-screen
summary of a fitted iterative ensemble-smoother run (driver, problem
dimensions, the phi-convergence trace, the spread-ESS dispersion
diagnostic and the failure rate).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
objective-function (phi) convergence trace by delegating to
[`plot_phi()`](https://max578.github.io/PESTO/reference/plot_phi.md).
For posterior parameter distributions (prior vs posterior) use
[`plot_ensemble()`](https://max578.github.io/PESTO/reference/plot_ensemble.md).

## Usage

``` r
# S3 method for class 'pesto_ies_result'
print(x, ...)

# S3 method for class 'pesto_ies_result'
plot(x, ...)
```

## Arguments

- x:

  A `pesto_ies_result`, as returned by
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md),
  [`pesto_ies_filter()`](https://max578.github.io/PESTO/reference/pesto_ies_filter.md)
  or
  [`pesto_ies()`](https://max578.github.io/PESTO/reference/pesto_ies.md).

- ...:

  Further arguments. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) these are
  passed to
  [`plot_phi()`](https://max578.github.io/PESTO/reference/plot_phi.md)
  (e.g. `log_scale`, `title`);
  [`print()`](https://rdrr.io/r/base/print.html) ignores them.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` object.

## Examples

``` r
set.seed(1)
G <- matrix(rnorm(18L), 6L, 3L)
prior <- matrix(rnorm(150L), 50L, 3L, dimnames = list(NULL, paste0("p", 1:3)))
obs <- stats::setNames(as.numeric(G %*% c(1, -0.5, 2)) + rnorm(6L, sd = 0.05),
                       paste0("o", 1:6))
fit <- pesto_ies_callback(function(t) t %*% t(G), prior, obs,
                          obs_sd = 0.05, noptmax = 4L, verbose = FALSE)
print(fit)
#> <pesto_ies_result>  driver: callback (in-process)
#>   3 parameter(s), 6 observation(s), 50 realisation(s)
#>   4 iteration(s), 250 forward evaluation(s), 0.002s runtime
#>   mean phi: 2.027e+04 -> 7.864 over 4 step(s)
#>   final spread-ESS ratio: 0.649
#>   failure rate: 0.0%
p <- plot(fit)        # phi convergence (a ggplot2 object)
```
