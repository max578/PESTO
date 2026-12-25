# Numerical validation

`scenarios.yaml` lists 24 scenarios. Each compares numbers from PESTO with the
same numbers obtained without PESTO, and `results/<id>.csv` holds both columns.

| Oracle | Scenarios |
|---|---|
| Closed form | weighted phi, logistic growth, a matrix of known singular values, the Gaspari-Cohn taper as a convolution integral, the posterior of a linear Gaussian model, three changes of order or units |
| Dense linear algebra | the update kernels (standard, localised, MDA), an observation of weight zero, anomalies of condition number 1e10, the Gaussian process mean |
| Another package | base `svd()`, `lm()`, deSolve |
| Another program | pestpp-ies 5.2.16, posterior mean on a 20-parameter problem |
| Simulation | coverage of 95 per cent intervals in 1000 replicates |

To rebuild the results, install PESTO and run from the package root:

```sh
Rscript tools/validation_scenarios.R
```

Scenario ids after the script name run only those. deSolve is needed for the
SEIR scenario. The results here were computed with PESTO 0.12.0.9000 at commit
4227f1d, R 4.6 on arm64 macOS and the reference BLAS. Every seed is in the
script.

Two scenarios integrate with 100 steps between observation times. At the
default of 10 steps, the SEIR prevalence on a 10-day grid differs from the
reference by up to 2e-4 relative.

## Execution grid

`execution_grid/ledger.csv` records 226 runs, each in a fresh process: every
type of forward model with every inflation, localisation and driver (192), and
34 runs on awkward inputs. All 200 runs that should fit return a finite
posterior, and all 26 that should be refused are refused. In 13 of the 26 the
refusal is an ordinary error (`error_untyped`), which a caller can tell apart
only by its message.

```sh
Rscript tools/execution_grid.R
```
