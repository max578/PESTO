# PESTO: Parameter Estimation Optimised, with APSIM Coupling

Calibrates simulation models and quantifies the uncertainty of their
parameters with iterative ensemble smoothers, in R and C++. A prior
ensemble of parameter values is updated against observations by the
ensemble smoother with multiple data assimilation of Emerick and
Reynolds (2013)
[doi:10.1016/j.cageo.2012.03.011](https://doi.org/10.1016/j.cageo.2012.03.011)
, using all observations at once or one time window at a time. Any R
function that maps parameters to outputs can be the model, and an
adapter runs the 'APSIM' agricultural-systems simulator through the
'apsimx' package. The number of realisations should be at least ten
times the number of parameters, or about 2.5 to 7 times with the
cross-fitted update for small ensembles. Also includes templates for
models written as ordinary differential equations, covariance inflation
and localisation, experimental surrogate and multi-fidelity tools,
functions to read and write 'PEST' control files, and wrappers that run
the 'PEST++' programs when they are installed.

## See also

Useful links:

- <https://github.com/max578/PESTO>

- <https://max578.github.io/PESTO/>

- Report bugs at <https://github.com/max578/PESTO/issues>

## Author

**Maintainer**: Max Moldovan <max.moldovan@adelaide.edu.au>
([ORCID](https://orcid.org/0000-0001-9680-8474)) \[copyright holder\]

Authors:

- Max Moldovan <max.moldovan@adelaide.edu.au>
  ([ORCID](https://orcid.org/0000-0001-9680-8474)) \[copyright holder\]
