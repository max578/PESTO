# Run IES with an In-Process R Callback Forward Model

Drives an Iterative Ensemble Smoother entirely in R, using a
user-supplied forward model callable instead of the PEST++ `.pst`-file
invocation cycle. Each iteration:

## Usage

``` r
pesto_ies_callback(
  forward_model,
  prior_ensemble,
  obs,
  obs_sd,
  noptmax = 4L,
  lambda = 1,
  fidelity_schedule = NULL,
  parcov = NULL,
  eigthresh = 1e-06,
  use_approx = TRUE,
  inflation = NULL,
  localisation = NULL,
  on_failure = c("na", "stop"),
  verbose = TRUE,
  phi_tol = NULL,
  obs_perturbation = c("mda", "none"),
  mda_alpha = NULL,
  seed = NULL,
  crossfit_folds = NULL,
  obs_cov = NULL
)
```

## Arguments

- forward_model:

  One of: a function with signature `function(theta) -> obs` (where
  `theta` is an `nreal x npar` numeric matrix and `obs` an
  `nreal x nobs` numeric matrix); a
  [`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
  (the typed contract object, e.g. one carrying a
  `parallel = "multicore"` evaluation strategy); or a
  [`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md)
  (then see `fidelity_schedule`). A bare function is auto-wrapped via
  [`as_forward_model()`](https://max578.github.io/PESTO/reference/as_forward_model.md)
  with this call's `on_failure`. Failed realisations may return rows of
  `NA`; the driver tolerates them (see `on_failure`). To run
  realisations in parallel, pass a `pesto_forward_model` built with
  `parallel = "multicore"` rather than a bare function.

- prior_ensemble:

  Matrix or data.table, `nreal x npar`. Columns are parameters; a
  `real_name` column is ignored, and the result numbers the realisations
  `real_1`, `real_2` and so on, in the same order. Column names supply
  parameter names. To add **new** observations to an earlier
  calibration, pass the parameter columns of its `par_ensemble` as the
  prior. Do not do this with the same observations: they would be
  counted twice, and the posterior would be too narrow.

- obs:

  Named numeric vector. Target observations. Missing or infinite values
  are refused; leave out an observation that was not made.

- obs_sd:

  Numeric scalar or vector of length `nobs`. Observation standard
  deviation(s); the IES weights are `1/obs_sd`. Leave it out when you
  give `obs_cov`.

- noptmax:

  Integer. Number of IES iterations (default 4).

- lambda:

  Numeric scalar or vector. Marquardt lambda per iteration. A scalar is
  recycled; a vector shorter than `noptmax` is right-padded with its
  last value (default 1.0). Under the default `obs_perturbation = "mda"`
  the Marquardt damping *is* the ES-MDA inflation
  (`alpha = lambda + 1`), so supplying `lambda` there fixes the
  inflation schedule and it must satisfy `sum(1 / (lambda + 1)) == 1`;
  if it does not, the call errors rather than returning a mis-calibrated
  posterior. Leave `lambda` alone and use `mda_alpha` to choose the
  schedule in its natural units.

- fidelity_schedule:

  Integer vector or `NULL`. Only consulted when `forward_model` is a
  [`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md):
  the fidelity level to evaluate at each iteration (recycled /
  right-padded to `noptmax`). `NULL` (default) uses the highest fidelity
  every iteration. Ignored otherwise.

- parcov:

  Deprecated: it changes nothing and gives a warning. The prior spread
  is that of `prior_ensemble`.

- eigthresh:

  Numeric. Singular values below this fraction of the largest are
  dropped (default 1e-6). Must be less than 1.

- use_approx:

  Deprecated: `FALSE` changes nothing and gives a warning.

- inflation:

  A
  [`pesto_inflation()`](https://max578.github.io/PESTO/reference/pesto_inflation.md)
  specification, or `NULL` (default) for no covariance inflation. Read
  *When to use it* in
  [`pesto_inflation()`](https://max578.github.io/PESTO/reference/pesto_inflation.md)
  first: with fewer parameters than realisations, inflation can make the
  posterior several times too wide.

- localisation:

  A
  [`pesto_localisation()`](https://max578.github.io/PESTO/reference/pesto_localisation.md)
  specification, or `NULL` (default) for no localisation. The same
  caution applies; see
  [`pesto_localisation()`](https://max578.github.io/PESTO/reference/pesto_localisation.md).

- on_failure:

  Character. `"na"` (default) leaves failed realisations out of the
  ensemble, lists them in `missed_update` and warns; `"stop"` aborts on
  any failure. A run fails when any of its outputs is missing or
  infinite.

- verbose:

  Logical. Print per-iteration phi summaries.

- phi_tol:

  Numeric scalar or `NULL`. Optional convergence tolerance: when
  non-`NULL`, iteration stops early once the relative reduction in the
  mean objective function (phi) between successive iterations falls
  below `phi_tol` – the phi-reduction stopping rule of White (2018). A
  rise in phi does not count as convergence, and the run continues.
  `NULL` (default) runs the full `noptmax` iterations, leaving the
  update byte-identical to the unchecked smoother. Use a smaller
  `phi_tol` to demand more iterations, a larger one to stop sooner. Note
  that stopping early truncates the ES-MDA schedule, so under
  `obs_perturbation = "mda"` less than one likelihood is assimilated and
  the posterior comes back too *wide*; the driver warns when this
  happens.

- obs_perturbation:

  Character, `"mda"` (default) or `"none"`. How the observations enter
  the update. See *Posterior spread and observation perturbation*.
  `"mda"` gives each realisation its own perturbed data vector under the
  ensemble-smoother-with-multiple-data-assimilation scheme, which is
  what makes the returned ensemble a posterior sample. `"none"`
  assimilates the same unperturbed vector into every realisation: the
  ensemble *mean* still converges to the maximum a posteriori fit, but
  the spread is not a posterior spread and must not be read as
  uncertainty.

- mda_alpha:

  Numeric vector or `NULL`. The ES-MDA inflation schedule \\\alpha_k\\,
  one entry per iteration (recycled / right-padded). `NULL` (default)
  uses the uniform schedule \\\alpha_k = \\`noptmax` of Emerick &
  Reynolds (2013). Any schedule must satisfy \\\sum_k 1/\alpha_k = 1\\;
  the Marquardt lambda schedule is then derived as \\\lambda_k =
  \alpha_k - 1\\. Only meaningful when `obs_perturbation = "mda"`.

- seed:

  Integer or `NULL`. When supplied, `set.seed(seed)` is called once
  before the run (so it advances the session stream exactly as a direct
  [`set.seed()`](https://rdrr.io/r/base/Random.html) would) and the
  value is recorded on the result, from where
  [`as_manifest()`](https://max578.github.io/PESTO/reference/as_manifest.md)
  carries it into the manifest's `seed` slot. `NULL` (default) draws the
  observation noise from the session stream and records `NA`;
  reproducibility is then the caller's own
  [`set.seed()`](https://rdrr.io/r/base/Random.html).

- crossfit_folds:

  Integer or `NULL`. The number of folds of the cross-fitted update, for
  example 5. `NULL` (default) uses the ordinary update. See *Small
  ensembles*.

- obs_cov:

  Covariance matrix of the observation errors (`nobs x nobs`), or `NULL`
  (default). Give it in place of `obs_sd` when errors are correlated.
  See *Correlated errors*.

## Value

A list of class `c("pesto_ies_callback_result", "pesto_ies_result")`
with components:

- phi:

  data.table of per-realisation phi by iteration, computed before that
  iteration's update. The phi of the returned ensemble is not in it.

- par_ensemble:

  Final parameter ensemble (data.table), without the realisations in
  `missed_update`. `real_name` keeps their numbers in `prior_ensemble`.

- obs_ensemble:

  Model output of `par_ensemble` (data.table). A run that fails at this
  last step is a row of `NA`.

- obs_perturbation:

  Assimilation-scheme provenance: `scheme` (`"mda"` or `"none"`), the
  realised ES-MDA inflation schedule `alpha`, the run `seed` (`NA` when
  none was supplied), and `obs_noise` – the `nobs x nreal` noise
  ensemble of the final assimilation step (`NULL` under `"none"`). It
  also has `crossfit_folds` when that was given, and `obs_cov` when it
  has correlations.

- iterations:

  List of per-iteration metadata: `lambda`, `mda_alpha`, `mean_phi`,
  `n_failures`, and the dispersion diagnostics `spread_ess` /
  `spread_ess_ratio`
  ([`ensemble_spread_ess()`](https://max578.github.io/PESTO/reference/ensemble_spread_ess.md)),
  plus `inflation_method` / `inflation_factor` / `retention` and
  `localisation` / `loc_threshold` / `loc_frac_active` when those
  countermeasures are active.

- runtime_seconds:

  Total wall-clock runtime.

- n_forward_evals:

  Total number of realisation-level forward evaluations across all
  iterations (including the final refresh).

- failure_rate:

  Fraction of forward evaluations that failed, that is returned a
  missing or infinite value.

- n_failures:

  Total number of realisation-level evaluations that failed, including
  the last run of the returned ensemble.

- missed_update:

  Rows of `prior_ensemble` whose model run failed before an update. They
  cannot become posterior draws, so they leave the ensemble at that
  point. When there are any, the call gives a warning of class
  `pesto_missed_update_warning`.

- converged:

  Logical: `TRUE` if the run stopped early on the `phi_tol` convergence
  criterion; `FALSE` when `phi_tol` is `NULL` or the full `noptmax` was
  reached.

- n_iterations:

  Number of IES iterations actually run (fewer than `noptmax` if the
  convergence checker stopped the run early).

- fidelity:

  For a
  [`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md)
  run, a provenance list
  `list(type, schedule, final_level, n_levels, costs)` recording the
  realised per-iteration fidelity schedule; `NULL` for a single-fidelity
  run. Consumed by
  [`as_manifest()`](https://max578.github.io/PESTO/reference/as_manifest.md)
  to populate the manifest contract.

## Details

1.  Evaluates `forward_model(par_ensemble)` to obtain simulated
    observations.

2.  Forms parameter / observation anomalies and residuals.

3.  Calls the C++ kernel
    [`ensemble_solution()`](https://max578.github.io/PESTO/reference/ensemble_solution.md)
    (GLM form, Chen & Oliver 2013) to compute an `nreal x npar` upgrade.

4.  Adds the upgrade to the current ensemble.

The classic `.pst`-file path remains available via
[`pesto_ies()`](https://max578.github.io/PESTO/reference/pesto_ies.md)
for full PEST++ compatibility. Use this callback driver when the forward
model is itself an R function (e.g. an `apsimx` wrapper from
[`apsim_callback()`](https://max578.github.io/PESTO/reference/apsim_callback.md),
a Python bridge, or a synthetic test problem) and the per-realisation
file-I/O overhead of the `.pst` path is the bottleneck.

Phase-1 behaviour: single lambda per iteration (or a user-supplied
schedule). A line-search over `ies_lambda_mults` matching `pestpp-ies`
is a planned Phase-2 enhancement; for the common case of a well-behaved
forward model with `lambda = 1`, the GLM update reduces phi reliably
(see vignette `apsim-callback`).

## Posterior spread and observation perturbation

An ensemble smoother that assimilates the same, unperturbed observation
vector into every realisation does not return a posterior sample. Every
member feels an identical data pull, so the between-member spread is
only the prior variance the update failed to remove, and it does not
shrink towards the right answer as the ensemble grows. PESTO's default
therefore gives realisation \\j\\ its own perturbed data, \$\$d_j = d +
\sqrt{\alpha_k}\\e_j, \qquad e_j \sim N(0, C_D),\$\$ and, because an
iterative smoother assimilates the *same* data at every step, inflates
the measurement covariance by \\\alpha_k\\ subject to \\\sum_k
1/\alpha_k = 1\\ so that exactly one likelihood is assimilated in total.
That is the ensemble smoother with multiple data assimilation (ES-MDA)
of Emerick & Reynolds (2013); the update step is \$\$m_j \leftarrow
m_j + C\_{MD}(C\_{DD} + \alpha_k C_D)^{-1} (d + \sqrt{\alpha_k}\\e_j -
g(m_j)).\$\$ PESTO's GLM kernel already computes that form: with \\C_D =
W^{-2}\\ the Marquardt damping and the MDA inflation are the same
number, \\\alpha_k = \lambda_k + 1\\, so the lambda schedule is derived
from `mda_alpha` rather than set independently.

On a linear-Gaussian problem the resulting ensemble covariance matches
the closed-form conjugate posterior when the ensemble is large (see
*Ensemble size*). The reported `phi` is unaffected: it is always
computed against the unperturbed observations, so it remains the fit to
the data the user supplied.

`obs_perturbation = "none"` restores the unperturbed update. It is the
right choice when a single best-fit parameter vector is wanted and the
spread will be discarded, and the wrong choice for anything that reads
the ensemble as uncertainty.

## Ensemble size

The posterior spread is reliable only when the ensemble is large for the
number of parameters. In linear tests with a known posterior and 20
parameters, 50 realisations gave intervals that were 16 to 20% too
narrow: nominal 90% intervals contained the true value 75 to 82% of the
time, against about 87% for 50 draws from the exact posterior. With 10
realisations per parameter the coverage was 3 percentage points below
that of exact draws. Below 10 the call gives a warning of class
`pesto_small_ensemble_warning`. With more parameters than realisations
the spread is not usable: 100 parameters and 50 realisations gave
coverage between 14 and 57%.

## Small ensembles

With few realisations the ordinary update makes the posterior too
narrow, because each realisation helps to estimate its own correction.
`crossfit_folds = 5` splits the realisations into five random folds at
each iteration, and corrects each fold with an estimate from the other
four (Houtekamer and Mitchell 1998; Buehner 2020). It needs no extra
model runs.

In 999 simulated crop seasons with 7 parameters and 25 realisations,
nominal 90% intervals contained the true value 84% of the time, against
65% without the option. For 25 draws from the exact posterior it was
also 84%, as so few draws cannot locate the ends of a 90% interval well.

Use it with about 2.5 to 7 realisations per parameter. In that range the
intervals were on average 12 to 20% wider than those of the exact
posterior. From 10 per parameter the ordinary update is enough. Below
2.5 the call gives a warning of class `pesto_small_ensemble_warning`,
and a parameter that the data do not inform can get an interval wider
than its prior. The option cannot be combined with `inflation`,
`localisation` or `obs_perturbation = "none"`.

## Correlated errors

`obs_sd` treats the observation errors as independent. Repeated
measurements of one plot often have correlated errors, and treating them
as independent makes the posterior too narrow. `obs_cov` takes the
covariance matrix of the errors instead, and `phi` is then computed with
it. PESTO does not estimate the matrix. A diagonal matrix gives the same
result as `obs_sd`. A matrix with correlations cannot be combined with
`localisation`.

In 400 simulated crop seasons with 50 realisations and the ordinary
update, each value was read five times with an error correlation of 0.8.
Nominal 90% intervals contained the true value 78% of the time with
`obs_cov`, and 59% when the correlation was ignored. With a single
independent reading of each value they did so 80% of the time. The small
loss with `obs_cov` (2 percentage points, standard error 1) may be
chance.

## Multi-fidelity

When `forward_model` is a
[`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md),
`fidelity_schedule` gives the level each iteration evaluates. The last
entry is repeated when there are fewer entries than iterations. By
default every iteration uses the highest level.

Mixing levels is experimental. Each iteration assimilates a share of the
data, so the bias of a cheap level stays in the posterior even when the
last iteration uses the highest level, and the spread does not show it.
A schedule that uses a lower level gives a warning of class
`pesto_low_fidelity_warning`. The returned `obs_ensemble` is always
computed at the highest level.

## Observation names

When `obs` and the columns of the model output carry the same names,
they are matched by name, whatever their order. When both are named and
the names differ, they are matched by position, with a warning of class
`pesto_obs_names_warning`. A named `obs_sd` follows the same rule.

## Refused inputs

A `prior_ensemble` with fewer than two realisations or with values that
are not finite, an `obs` with missing or infinite values, and an
`obs_sd` that is not positive or has the wrong length, stop the call
with an error of class `pesto_input_error`, which
[`tryCatch()`](https://rdrr.io/r/base/conditions.html) can handle by
name.

## References

Buehner, M. (2020). Local ensemble transform Kalman filter with cross
validation. *Monthly Weather Review*, 148(6), 2265–2282.

Chen, Y. & Oliver, D.S. (2013). Levenberg-Marquardt forms of the
iterative ensemble smoother for efficient history matching and
uncertainty quantification. *Computational Geosciences*, 17(4), 689–703.

Emerick, A.A. & Reynolds, A.C. (2013). Ensemble smoother with multiple
data assimilation. *Computers & Geosciences*, 55, 3–15.

Evensen, G. (2018). Analysis of iterative ensemble smoothers for solving
inverse problems. *Computational Geosciences*, 22(3), 885–908.

Houtekamer, P.L. & Mitchell, H.L. (1998). Data assimilation using an
ensemble Kalman filter technique. *Monthly Weather Review*, 126(3),
796–811.

White, J.T. (2018). A model-independent iterative ensemble smoother for
efficient history-matching and uncertainty quantification in very high
dimensions. *Environmental Modelling & Software*, 109, 191–201.

## See also

[`pesto_ies()`](https://max578.github.io/PESTO/reference/pesto_ies.md)
for the `.pst`-file path;
[`apsim_callback()`](https://max578.github.io/PESTO/reference/apsim_callback.md)
for the apsimx adapter.

## Examples

``` r
# Linear-Gaussian recovery toy
set.seed(1)
npar <- 3; nobs <- 6; nreal <- 80
G <- matrix(rnorm(nobs * npar), nobs, npar)
theta_true <- c(1.0, -0.5, 2.0)
y <- as.numeric(G %*% theta_true) + rnorm(nobs, sd = 0.05)
f <- function(theta) theta %*% t(G)
prior <- matrix(rnorm(nreal * npar), nreal, npar,
                dimnames = list(NULL, paste0("p", 1:npar)))
fit <- pesto_ies_callback(
  forward_model = f, prior_ensemble = prior,
  obs = setNames(y, paste0("o", 1:nobs)), obs_sd = 0.05,
  noptmax = 5, verbose = FALSE
)
colMeans(as.matrix(fit$par_ensemble[, -1]))  # should approach theta_true
#>         p1         p2         p3 
#>  1.0156788 -0.4975924  1.9837106 
```
