# Verify the integrity of a manifest

Recomputes the two SHA-256 hashes of a manifest and compares them with
the stored ones. `data_hash` covers the numbers, and `manifest_hash` the
names, row labels and every other field. Use this after
[`read_manifest()`](https://max578.github.io/PESTO/reference/read_manifest.md)
to confirm that the files have not changed. A manifest without a
`manifest_hash`, such as one from PESTO 0.12 or earlier, is checked for
its numbers only, and `message` says so.

## Usage

``` r
verify_manifest(manifest, ...)
```

## Arguments

- manifest:

  A `pesto_ensemble_manifest`.

- ...:

  Reserved.

## Value

A list with `ok` (`TRUE`, `FALSE`, or `NA` – see Details), `stored` (the
recorded hash), `recomputed` (the hash computed now), and `message`
(`NULL` when everything was checked and agrees, otherwise an
explanation). The two hashes are the `data_hash` when the data differ,
and the `manifest_hash` otherwise.

## Details

When the manifest's `format` slot is `"csv"`, the on-disk data has been
round-tripped through
[`utils::read.csv()`](https://rdrr.io/r/utils/read.table.html) and IEEE
754 doubles have been truncated at the formatter's precision (~15-17
digits). That precision loss is enough to flip the SHA-256 hash, so
`verify_manifest()` returns `ok = NA` with an explanatory `message`
field rather than reporting a spurious `FALSE`.

## Examples

``` r
m <- as_manifest(
  pesto_ies_callback(
    function(t) t %*% t(matrix(1, 2L, 2L)),
    matrix(rnorm(20L), 10L, 2L, dimnames = list(NULL, c("a", "b"))),
    c(o1 = 0.1, o2 = -0.2), obs_sd = 0.1, noptmax = 2L, verbose = FALSE
  ),
  seed = 1L
)
#> Warning: With 10 realisations for 2 parameters, the posterior spread is likely to be too narrow. Use at least 20 (10 per parameter). See "Ensemble size" in ?pesto_ies_callback.
verify_manifest(m)$ok
#> [1] TRUE
```
