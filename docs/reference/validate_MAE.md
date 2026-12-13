# Validate MultiAssayExperiment object

Function validates correctness of SE included in MAE by checking
multiple cases (each experiment against the assays of its type, see
[`validate_SE`](https://gdrplatform.github.io/gDRstyle/reference/validate_SE.md)):

- detection of duplicated rowData/colData,

- incompatibility of rownames/colnames,

- occurrence of necessary assays,

- detection of mismatch of CLIDs inside colData and colnames (different
  order),

- correctness of metadata names.

## Usage

``` r
validate_MAE(mae)
```

## Arguments

- mae:

  MultiAssayExperiment object produced by the gDR pipeline

## Value

`NULL` invisibly if the MultiAssayExperiment is valid. Throws an error
if the MultiAssayExperiment is not valid.

## Details

The experiments of `mae` must be named after types of the
experiment-type registry
([`get_supported_experiments()`](https://gdrplatform.github.io/gDRstyle/reference/get_supported_experiments.md)):
the built-in ones and the types registered in the session with
[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md).
A registered type is accepted exactly as a built-in one is, against the
assays its record requires; in a session that has not registered it, an
experiment of that name is refused. Because `validate_MAE()` accepts
every type of the registry (the time-course type too, since it is built
in), it says that the data are well formed, not that an application can
handle them: an application decides that with its own list of supported
types.

## Author

Bartosz Czech <czech.bartosz@external.gene.com>

## Examples

``` r
mae <- get_synthetic_data("finalMAE_small.qs2")
validate_MAE(mae)
```
