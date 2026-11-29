# Weather-Driven Leaf-Area and Biomass Forward Model

A two-state crop template driven by daily weather, beside the
single-state
[`crop_growth_forward_model()`](https://max578.github.io/PESTO/reference/crop_growth_forward_model.md).
Leaf area index \\L\\ and above-ground biomass \\W\\ follow
\$\$\frac{dL}{dt} = c_1 f_T L M - c_2 f_T L^2 - c_3 s(I) L,\$\$
\$\$\frac{dW}{dt} = d_1 R \left(1 - e^{-0.5 L}\right) M - d_2 q(T)
W,\$\$ where \\T\\ is the mean air temperature, \\R\\ the incident solar
radiation and \\M\\ a soil-moisture index between 0 and 1, all three
supplied as drivers, and \\I\\ is the temperature sum accumulated from
`times[1]`, \\dI/dt = g(T)\\. Leaves expand at a temperature- and
moisture-limited rate with a self-shading ceiling and senesce once the
temperature sum passes a threshold; biomass grows with the radiation
intercepted by the canopy (Beer's law with an extinction coefficient of
0.5) and loses a temperature-dependent maintenance fraction.

## Usage

``` r
crop_lai_biomass_forward_model(
  times,
  drivers,
  f_temp = NULL,
  s_switch = NULL,
  q_resp = NULL,
  g_rate = NULL,
  solver = c("rk4", "desolve"),
  n_steps = 10L,
  scale = c("natural", "log"),
  on_failure = c("stop", "na"),
  ...
)
```

## Arguments

- times:

  Numeric vector of strictly increasing observation times in days,
  length at least two. The first entry is the initial time.

- drivers:

  A data frame with a numeric `time` column (days) and the driver
  columns `temp` (mean air temperature, degrees C), `radn` (incident
  radiation, non-negative) and `moisture` (soil-moisture index between 0
  and 1). The `time` column must cover `times`. Other columns, of any
  type (a date, a site name), are ignored.

- f_temp, s_switch, q_resp, g_rate:

  Functions of one number, or `NULL` (default) for the default forms
  given in Details: the temperature response of leaf expansion, the
  senescence switch on the temperature sum, the temperature response of
  respiration and the thermal-time rate.

- solver:

  Character. `"rk4"` (default) or `"desolve"`, as in
  [`ode_forward_model()`](https://max578.github.io/PESTO/reference/ode_forward_model.md).

- n_steps:

  Integer. Fixed RK4 sub-steps between observation times (default
  `10L`).

- scale:

  Character. `"natural"` (the default) calibrates the parameters as they
  are, under the names `c1` to `w0`; `"log"` calibrates their
  logarithms, under the names `log_c1` to `log_w0`. See Details.

- on_failure:

  Character. `"stop"` (default) stops on the first realisation whose
  integration fails or that lies outside the domain; `"na"` records it
  as an `NA` row.

- ...:

  Further policy arguments forwarded to
  [`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
  via
  [`ode_forward_model()`](https://max578.github.io/PESTO/reference/ode_forward_model.md)
  (for example `parallel`, `fidelity`, `label`).

## Value

A
[`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
S7 object with `param_names`
`c("c1", "c2", "c3", "d1", "d2", "l0", "w0")` on the natural scale and
the same names with the prefix `log_` on the log scale, and
`n_obs = 2 * (length(times) - 1)`.

## Details

The calibration parameters are `c1` (leaf expansion rate, per day), `c2`
(self-shading, per day per unit leaf area), `c3` (senescence rate, per
day), `d1` (radiation-use efficiency, biomass per unit intercepted
radiation), `d2` (maintenance respiration rate, per day, at the
reference temperature of `q_resp`) and the starting values `l0` and
`w0`.

The four response functions each take one number and return one number.
Their defaults are:

- `f_temp`, the cardinal-temperature beta function of Yan & Hunt (1999)
  with minimum 0, optimum 25 and maximum 35 degrees C: \\f_T =
  \frac{35 - T}{10} \left(\frac{T}{25}\right)^{2.5}\\ on \\0 \< T \<
  35\\, and 0 outside. It lies between 0 and 1.

- `s_switch`, a logistic switch on the temperature sum, \\s(I) = 1 /
  (1 + e^{-(I - 1100) / 80})\\, so senescence starts near 1100
  degree-days.

- `q_resp`, a Q10 response, \\q(T) = 2^{(T - 20) / 10}\\.

- `g_rate`, the thermal-time rate above a base of 0 degrees C, \\g(T) =
  \max(T, 0)\\.

Supply a function to any of them to replace the default; it is called
with the driver value at the current time.

The forward map returns \\L\\ at every time after the first, followed by
\\W\\ at the same times, so `n_obs` is `2 * (length(times) - 1)`. Units
follow the drivers: with `radn` in MJ per square metre per day and `d1`
in grams per MJ, \\W\\ is in grams per square metre.

All seven parameters must be non-negative. On the natural scale
(`scale = "natural"`, the default) a realisation with a negative
parameter is refused with an error of class `pesto_domain_error` that
names the parameter; it is not integrated. The ensemble smoother does
not respect bounds, so an update can move a member below zero. With
`scale = "log"` the calibrated vector holds the logarithms of the seven
parameters, named `log_c1`, `log_c2`, `log_c3`, `log_d1`, `log_d2`,
`log_l0` and `log_w0`: the prior ensemble, the posterior ensemble and
any parameter matrix passed to
[`pesto_evaluate()`](https://max578.github.io/PESTO/reference/pesto_evaluate.md)
then hold logarithms under those names, and every member maps to a valid
parameter vector. Error messages show the values the calibration holds,
so on the log scale they show the logarithms under their `log_` names.
On the natural scale the names are `c1` to `w0`.

The starting values are weakly identified by leaf-area and biomass data
at the noise levels studied for this template (standard deviation 0.1
for leaf area index and 10 grams per square metre for biomass, 15
observations of each over a 150-day season). In 20 simulated data sets
on the natural scale, the median relative error of the posterior mean of
`w0` was 0.149, against 0.155 for the prior mean alone, so the data
added almost nothing; `l0` was recovered only loosely, with a median
relative error of 0.085 (0.118 on the log scale with a wide prior). The
five rates were recovered with median errors between 0.025 and 0.061.
Fix `l0` and `w0` at measured values where they are known, or give them
an informative prior.

A realisation whose integration fails, or that lies outside the domain,
stops the evaluation by default (`on_failure = "stop"`), with an error
that names the parameter vector. In a calibration this means that one
failing member ends the whole run. Set `on_failure = "na"` to record
such a realisation as an `NA` row instead, which the calibration drops
from the update and counts in `n_failures`.

## References

Yan, W. & Hunt, L. A. (1999). An equation for modelling the temperature
response of plants using only the cardinal temperatures. *Annals of
Botany*, 84(5), 607–614.
[doi:10.1006/anbo.1999.0955](https://doi.org/10.1006/anbo.1999.0955)

## See also

[`crop_growth_forward_model()`](https://max578.github.io/PESTO/reference/crop_growth_forward_model.md)
for the single-state logistic template;
[`ode_forward_model()`](https://max578.github.io/PESTO/reference/ode_forward_model.md)
for the generic builder and its `drivers`;
[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md)
for calibration.

## Examples

``` r
# A synthetic 150-day season: warming, brightening, moisture falling.
day <- 0:150
weather <- data.frame(
  time     = day,
  temp     = 10 + 10 * day / 150,
  radn     = 10 + 8 * day / 150,
  moisture = 0.9 - 0.4 * day / 150
)
fm <- crop_lai_biomass_forward_model(times = seq(0, 150, by = 15),
                                     drivers = weather)
truth <- matrix(c(0.25, 0.05, 0.08, 1.5, 0.01, 0.05, 5), nrow = 1L,
                dimnames = list(NULL, fm@param_names))
out <- pesto_evaluate(fm, truth)
round(matrix(out, ncol = 2L, dimnames = list(NULL, c("L", "W"))), 2)
#>          L      W
#>  [1,] 0.12  12.50
#>  [2,] 0.34  32.05
#>  [3,] 0.93  82.02
#>  [4,] 2.07 182.34
#>  [5,] 2.93 315.96
#>  [6,] 2.43 440.00
#>  [7,] 1.55 518.45
#>  [8,] 1.16 554.90
#>  [9,] 0.97 565.46
#> [10,] 0.84 558.44

# On the log scale the same trajectory comes from log(truth), under the
# names log_c1 to log_w0.
fm_log <- crop_lai_biomass_forward_model(times = seq(0, 150, by = 15),
                                         drivers = weather, scale = "log")
fm_log@param_names
#> [1] "log_c1" "log_c2" "log_c3" "log_d1" "log_d2" "log_l0" "log_w0"
log_truth <- log(truth)
colnames(log_truth) <- fm_log@param_names
all.equal(pesto_evaluate(fm_log, log_truth)[], out[])
#> [1] TRUE
```
