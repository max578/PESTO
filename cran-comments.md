# cran-comments.md

PESTO has not been submitted to CRAN. This file records the state of the checks
at version 0.14.0.

## Test environments

- Local: macOS 26 (Apple silicon), R 4.6.1.

## R CMD check results

0 errors, 0 warnings, 1 note:

- "checking CRAN incoming feasibility": new submission.

## Notes for the reviewer

- The PEST++ programs and the APSIM simulator are not needed to install, check or
  use the package. Tests and examples that call them are skipped when they are
  absent.
- The package needs S7 (>= 1.0.0) for `S7::S7_on_build()`.

## Downstream dependencies

None on CRAN.
