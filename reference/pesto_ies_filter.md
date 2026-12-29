# Run a Sequential (Filter-Mode) Iterative Ensemble Smoother

Assimilates observations in time-ordered **windows** against a static
parameter ensemble. Each window runs an IES Gauss-Levenberg-Marquardt
update using only that window's observation block; the updated ensemble
is carried forward as the prior for the next window. This is the
filtering analogue of
[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md):
instead of one batch assimilation of all observations, the posterior is
refined window by window and is available after each.

## Usage

``` r
pesto_ies_filter(
  forward_model,
  prior_ensemble,
  obs,
  obs_sd,
  windows,
  window_noptmax = 1L,
  lambda = 1,
  fidelity_schedule = NULL,
  parcov = NULL,
  eigthresh = 1e-06,
  use_approx = TRUE,
  inflation = NULL,
  localisation = NULL,
  on_failure = c("na", "stop"),
  verbose = TRUE,
  obs_perturbation = c("mda", "none"),
  mda_alpha = NULL,
  seed = NULL
)
```

## Arguments

- forward_model:

  A function `function(theta) -> obs`, a
  [`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md),
  or a
  [`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md)
  (then see `fidelity_schedule`). The model maps the full `nreal x npar`
  parameter matrix to the full `nreal x nobs` observation matrix;
  windows select columns of that output. A bare function is auto-wrapped
  via
  [`as_forward_model()`](https://max578.github.io/PESTO/reference/as_forward_model.md).
  See
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md)
  for the contract.

- prior_ensemble:

  Matrix or data.table, `nreal x npar`.

- obs:

  Named numeric vector of length `nobs`. The full set of target
  observations; `windows` indexes into it. Missing or infinite values
  are refused.

- obs_sd:

  Numeric scalar or length-`nobs` vector. Observation standard
  deviation(s); weights are `1 / obs_sd`.

- windows:

  A list of integer vectors. Each element gives the observation indices
  (into `obs`, `1`-based) assimilated at that window, in assimilation
  order. Windows must be **disjoint** (no observation assimilated twice)
  and need not cover all of `obs`.

- window_noptmax:

  Integer scalar or vector. IES iterations *within* each window (default
  `1L`, the pure filter; `> 1` gives an iterated filter per window). A
  scalar is recycled; a short vector is right-padded with its last
  value.

- lambda:

  Numeric scalar or per-window vector. Marquardt lambda (default `1.0`;
  recycled / right-padded across windows). Only available under
  `obs_perturbation = "none"`: under the default `"mda"` the damping is
  the ES-MDA inflation of the inner iterations (`alpha = lambda + 1`)
  and is set through `mda_alpha`, so supplying `lambda` there is an
  error rather than a silently ignored argument.

- fidelity_schedule:

  Integer vector or `NULL`. Per-window fidelity level for a
  [`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md)
  (see *Multi-fidelity*).

- parcov:

  Deprecated: it changes nothing and gives a warning. The prior spread
  is that of `prior_ensemble`.

- eigthresh:

  Numeric. Singular values below this fraction of the largest are
  dropped (default `1e-6`). Must be less than 1.

- use_approx:

  Deprecated: `FALSE` changes nothing and gives a warning.

- inflation:

  A
  [`pesto_inflation()`](https://max578.github.io/PESTO/reference/pesto_inflation.md)
  specification, or `NULL` (default), applied within each window's inner
  update. Read *When to use it* in
  [`pesto_inflation()`](https://max578.github.io/PESTO/reference/pesto_inflation.md)
  first.

- localisation:

  A
  [`pesto_localisation()`](https://max578.github.io/PESTO/reference/pesto_localisation.md)
  specification, or `NULL` (default), applied to the gain of each
  window. See
  [`pesto_localisation()`](https://max578.github.io/PESTO/reference/pesto_localisation.md)
  for when it helps. For `method = "distance"`, give the distances (or
  `obs_coords`) for all of `obs`; each window uses the columns of its
  own observations.

- on_failure:

  Character. `"na"` (default) leaves failed realisations out of the
  ensemble, lists them in `missed_update` and warns; `"stop"` aborts on
  any failure. A run fails when any of its outputs is missing or
  infinite.

- verbose:

  Logical. Print a per-window phi summary.

- obs_perturbation:

  Character, `"mda"` (default) or `"none"`. Whether each realisation
  assimilates its own perturbed observation block. See *Posterior spread
  and observation perturbation* in
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md);
  the scheme is identical, applied window by window.

- mda_alpha:

  Numeric vector or `NULL`. The ES-MDA inflation schedule used *within*
  each window, one entry per inner iteration (recycled / right-padded to
  `window_noptmax`). `NULL` (default) uses the uniform schedule
  \\\alpha_j = \\`window_noptmax`. Windows are disjoint, so each
  observation block is assimilated exactly once and the \\\sum_j
  1/\alpha_j = 1\\ budget is spent inside a window, not across windows.

- seed:

  Integer or `NULL`. As in
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md):
  when supplied, `set.seed(seed)` runs once before the filter and the
  value is recorded on the result for
  [`as_manifest()`](https://max578.github.io/PESTO/reference/as_manifest.md)
  to carry.

## Value

A list of class `c("pesto_ies_filter_result", "pesto_ies_result")` with
components:

- phi:

  data.table of per-realisation phi by window (on that window's
  observation block).

- par_ensemble:

  Final parameter ensemble (data.table), without the realisations in
  `missed_update`.

- obs_ensemble:

  Model output of `par_ensemble`, full `nobs` columns (data.table).

- windows:

  List of per-window metadata: assimilated indices, lambda, the window's
  ES-MDA inflation schedule `mda_alpha`, mean phi, per-parameter
  ensemble mean and standard deviation (the sd trace shows the posterior
  tightening), and failure count.

- runtime_seconds, n_forward_evals, failure_rate:

  Run totals.

- n_failures:

  Total number of realisation-level evaluations that failed, as in
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md).

- missed_update:

  Rows of `prior_ensemble` that left the ensemble because their model
  run failed, as in
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md).

- fidelity:

  Multi-fidelity provenance (or `NULL`), as in
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md).

- obs_perturbation:

  Assimilation-scheme provenance: `scheme`, the per-window ES-MDA
  inflation schedules `alpha`, the run `seed`, and `obs_noise` – the
  noise ensemble of the final inner update, whose rows are the *last
  window's* observation block.

## Filter vs smoother

[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md)
forms parameter residuals against the *original* prior mean and
assimilates every observation together. Here each window forms residuals
against the *current* (carried-forward) ensemble mean and assimilates
only its own block, so information accrues sequentially. The
carried-forward ensemble itself encodes the background covariance, so
the sequential behaviour comes from propagating the ensemble, not from
an explicit prior term.

## Ensemble size

The spread is reliable only when the ensemble is large for the number of
parameters. Below 10 realisations per parameter the call gives a warning
of class `pesto_small_ensemble_warning`; see
[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md).

## Multi-fidelity

When `forward_model` is a
[`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md),
`fidelity_schedule` selects the fidelity level evaluated at each
*window* (recycled / padded to the number of windows; default: highest
fidelity throughout). Mixing levels is experimental: the bias of a cheap
level stays in the posterior, and a schedule that uses one gives a
warning of class `pesto_low_fidelity_warning`.

## Observation names

When `obs` and the columns of the model output carry the same names,
they are matched by name, whatever their order. When both are named and
the names differ, they are matched by position, with a warning of class
`pesto_obs_names_warning`. A named `obs_sd` follows the same rule.

## Refused inputs

A `prior_ensemble` with fewer than two realisations or with values that
are not finite, an `obs` with missing or infinite values, an `obs_sd`
that is not positive or has the wrong length, and invalid `windows` stop
the call with an error of class `pesto_input_error`, which
[`tryCatch()`](https://rdrr.io/r/base/conditions.html) can handle by
name.

## References

Chen, Y. & Oliver, D.S. (2013). Levenberg-Marquardt forms of the
iterative ensemble smoother for efficient history matching and
uncertainty quantification. *Computational Geosciences*, 17(4), 689–703.

Emerick, A.A. & Reynolds, A.C. (2013). Ensemble smoother with multiple
data assimilation. *Computers & Geosciences*, 55, 3–15.

## See also

[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md)
for the batch smoother;
[`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md)
for fidelity stacks;
[`as_manifest()`](https://max578.github.io/PESTO/reference/as_manifest.md)
to wrap the result in the ensemble-manifest contract.

## Examples

``` r
# Linear-Gaussian recovery, assimilated in three observation windows.
set.seed(1)
npar <- 3; nobs <- 9; nreal <- 80
G <- matrix(rnorm(nobs * npar), nobs, npar)
theta_true <- c(1.0, -0.5, 2.0)
y <- as.numeric(G %*% theta_true) + rnorm(nobs, sd = 0.05)
f <- function(theta) theta %*% t(G)
prior <- matrix(rnorm(nreal * npar), nreal, npar,
                dimnames = list(NULL, paste0("p", 1:npar)))
fit <- pesto_ies_filter(
  forward_model  = f, prior_ensemble = prior,
  obs = setNames(y, paste0("o", 1:nobs)), obs_sd = 0.05,
  windows = list(1:3, 4:6, 7:9), verbose = FALSE
)
# Posterior sd should shrink window over window:
vapply(fit$windows, function(w) mean(w$par_sd), numeric(1))
#> [1] 0.14098877 0.02331351 0.02170929
```
