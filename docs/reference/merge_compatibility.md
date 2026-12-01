# Compare the SummarizedExperiments that `merge_SE()` would combine

[`merge_SE()`](https://gdrplatform.github.io/gDRstyle/reference/merge_SE.md)
stacks the assays of its inputs. This reports what the inputs have in
common and where they differ, before anything is stacked, so a merge
that would mix things up can be seen first.

## Usage

``` r
merge_compatibility(SElist)

# S3 method for class 'merge_compatibility'
print(x, ...)
```

## Arguments

- SElist:

  named list of `SummarizedExperiment`s, as for
  [`merge_SE()`](https://gdrplatform.github.io/gDRstyle/reference/merge_SE.md).

- x:

  a `merge_compatibility` object.

- ...:

  unused.

## Value

object of class `merge_compatibility`: a list of `data.table`s (see
Details).

## Details

The report has one table per topic, each with a `data_source` column
naming the input (the name in `SElist`):

- `identifiers`:

  the column each input uses for every identifier, and whether it
  differs from the first input's.
  [`merge_SE()`](https://gdrplatform.github.io/gDRstyle/reference/merge_SE.md)
  renames the columns of the other inputs to the first input's.

- `assays`:

  which assays each input has.

- `normalization_types`:

  the normalization types in each `Metrics` assay.

- `fit_recipes`:

  the fits recorded in each input's provenance: assay, `fit_source`,
  `fit_id`, function and solver.

- `fit_parameters`, `versions`:

  the fit parameters and the package versions each input was processed
  with.

- `issues`:

  what the others add up to, with a `severity`.

A `"contradiction"` is the same `fit_source` in the same assay produced
by different methods in different inputs: another fit function or
another solver. The merged rows would carry one label for two methods,
so
[`merge_SE()`](https://gdrplatform.github.io/gDRstyle/reference/merge_SE.md)
stops unless `allow_mismatch = TRUE`. The same method with other
settings (`fit_args`, e.g. the concentration range, which depends on the
data) or in another package version is reported as a `"difference"`,
since data processed with different settings or in different releases is
often merged on purpose. Everything else (other identifiers, missing
assays, other normalization types, other fit parameters or versions, an
input without provenance) is a `"difference"` too and does not stop the
merge.

## See also

[`merge_SE`](https://gdrplatform.github.io/gDRstyle/reference/merge_SE.md)

## Examples

``` r
se <- get_synthetic_data("finalMAE_small.qs2")[[1]]
merge_compatibility(list(a = se, b = se))
#> Merge compatibility of 2 inputs
#>   no differences
```
