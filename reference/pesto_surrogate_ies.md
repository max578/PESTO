# Surrogate-Accelerated IES Iteration

Computes one IES update from an ensemble in which a Gaussian process
(GP) replaces some of the model outputs. Experimental, and **it does not
yet save any model run**: `obs_ensemble` must already hold the model
output of every realisation, and the function never calls a model. It
reports how many of those runs the GP would have replaced. The GP is
evaluated at its own training points, where it is always most certain,
so this count is optimistic and can reach 100%.

## Usage

``` r
pesto_surrogate_ies(
  par_ensemble,
  obs_ensemble,
  obs_target,
  weights,
  parcov_inv,
  lambda = 1,
  uncertainty_threshold = 0.1,
  eigthresh = 1e-06
)
```

## Arguments

- par_ensemble:

  data.table or matrix. Current parameter ensemble (rows = realisations,
  columns = parameters).

- obs_ensemble:

  data.table or matrix. Current observation ensemble from model
  evaluations.

- obs_target:

  Named numeric vector. Target observation values.

- weights:

  Numeric vector. Observation weights.

- parcov_inv:

  Numeric vector. Diagonal of inverse parameter covariance.

- lambda:

  Numeric. Marquardt lambda (default 1.0).

- uncertainty_threshold:

  Numeric. Threshold for surrogate/model switching. Fraction of signal
  variance (default 0.1 = 10%).

- eigthresh:

  Numeric. SVD eigenvalue threshold.

## Value

A list containing:

- upgrade:

  Matrix of parameter upgrades, to be added to `par_ensemble`

- n_model_runs:

  Number of realisations whose model output was kept

- n_surrogate_runs:

  Number of realisations whose output came from the GP

- savings_pct:

  Percentage of realisations whose output came from the GP. No run is
  saved.

- mean_uncertainty, max_uncertainty, threshold_used:

  GP uncertainty and the threshold applied to it

- gp_log_ml, gp_length_scale:

  GP training diagnostics

or, when the training-point-to-parameter ratio falls below
[`check_surrogate_regime()`](https://max578.github.io/PESTO/reference/check_surrogate_regime.md)'s
favourable floor, a
[`pesto_abstention()`](https://max578.github.io/PESTO/reference/pesto_abstention.md)
with `reason = "surrogate_off_design"` – the surrogate is not trained
and no upgrade is computed.

## Details

**Steps:**

1.  Train a GP on the parameter-observation pairs

2.  Predict the outputs of every realisation with it

3.  Keep the model output where the GP is uncertain

4.  Shift the GP output elsewhere by the mean model-minus-GP difference

5.  Compute the IES update from the blended ensemble

## References

Rasmussen, C.E. & Williams, C.K.I. (2006). Gaussian Processes for
Machine Learning. MIT Press.

Liu, F. & Guillas, S. (2017). Dimension reduction for Gaussian process
emulation. *Statistics and Computing*, 27(3), 785-802.

## Examples

``` r
# \donttest{
set.seed(7L)
n_real <- 30L; n_par <- 5L; n_obs <- 8L   # n_real/n_par = 6, a favourable ratio
par_ens <- matrix(rnorm(n_real * n_par), n_real, n_par,
                  dimnames = list(NULL, paste0("k", 1:n_par)))
obs_ens <- matrix(rnorm(n_real * n_obs), n_real, n_obs,
                  dimnames = list(NULL, paste0("h", 1:n_obs)))
obs_target <- rnorm(n_obs)
weights    <- rep(1.0, n_obs)
parcov_inv <- rep(1.0, n_par)
res <- pesto_surrogate_ies(
  par_ensemble = par_ens,
  obs_ensemble = obs_ens,
  obs_target   = obs_target,
  weights      = weights,
  parcov_inv   = parcov_inv,
  lambda       = 1.0
)
res$savings_pct
#> [1] 100
# }
```
