# Surrogate-Accelerated Ensemble Update

The compiled update behind
[`pesto_surrogate_ies()`](https://max578.github.io/PESTO/reference/pesto_surrogate_ies.md);
see that page for the steps. Experimental. It saves no model runs:
`obs_ensemble` must already hold the model output of every realisation.

## Usage

``` r
surrogate_ensemble_update(
  par_ensemble,
  obs_ensemble,
  obs_target,
  weights,
  parcov_inv,
  cur_lam = 1,
  uncertainty_threshold = 0.1,
  eigthresh = 1e-06
)
```

## Arguments

- par_ensemble:

  Matrix (nreal x npar). Current parameter ensemble.

- obs_ensemble:

  Matrix (nreal x nobs). Current observation ensemble (from model).

- obs_target:

  Numeric vector (nobs). Target observations.

- weights:

  Numeric vector (nobs). Observation weights.

- parcov_inv:

  Numeric vector (npar). Inverse parameter covariance diagonal.

- cur_lam:

  Numeric. Marquardt lambda.

- uncertainty_threshold:

  Numeric. Realisations whose GP uncertainty is above this fraction of
  the signal standard deviation keep their model output. Default 0.1.

- eigthresh:

  Numeric. SVD eigenvalue threshold.

## Value

A list with:

- upgrade:

  Matrix. Parameter upgrades, to be added to the ensemble.

- n_model_runs:

  Integer. Realisations whose model output was kept.

- n_surrogate_runs:

  Integer. Realisations whose output came from the GP.

- savings_pct:

  Numeric. The same as a percentage. No run is saved.

- gp_log_ml, gp_length_scale:

  Numeric. GP training diagnostics.

## Examples

``` r
# \donttest{
set.seed(1L)
npar  <- 5L
nreal <- 15L
nobs  <- 8L
par_ensemble <- matrix(rnorm(nreal * npar), nreal, npar)
obs_ensemble <- matrix(rnorm(nreal * nobs), nreal, nobs)
obs_target   <- rnorm(nobs)
weights      <- rep(1, nobs)
parcov_inv   <- rep(1, npar)
res <- surrogate_ensemble_update(
  par_ensemble = par_ensemble,
  obs_ensemble = obs_ensemble,
  obs_target   = obs_target,
  weights      = weights,
  parcov_inv   = parcov_inv,
  cur_lam      = 1.0
)
dim(res$upgrade)
#> [1] 15  5
res$savings_pct
#> [1] 100
# }
```
