# Print method for pesto_pst objects

Print method for pesto_pst objects

## Usage

``` r
# S3 method for class 'pesto_pst'
print(x, ...)
```

## Arguments

- x:

  A `pesto_pst` object.

- ...:

  Ignored.

## Value

Invisibly returns `x`. Called for the side effect of printing.

## Examples

``` r
pars <- data.table::data.table(
  parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
  parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
  parubnd = c(100, 50), pargp = "hydraulic"
)
obs <- data.table::data.table(
  obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
  weight = c(1.0, 1.0), obgnme = "head"
)
pst <- create_pest_scenario(pars, obs, model_command = "echo run")
print(pst)
#> PESTO PST Control File
#> ---------------------
#> Parameters:   2
#> Observations: 2
#> Par groups:   1
#> Obs groups:   1
#> PEST++ options: 0
#> Source: NA
```
