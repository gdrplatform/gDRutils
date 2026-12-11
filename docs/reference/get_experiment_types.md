# Get the registered experiment types

Returns the record of every experiment type known to the session: the
built-in types (single-agent, combination, co-dilution and time-course)
and the types added with
[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md).
A record declares a type once, for every function that needs to know it:
the name and short key, the group, the identifier roles that index the
rows inside each assay cell, the expected assays, the fit profiles and
whether the analysis report handles the type.

## Usage

``` r
get_experiment_types(status = NULL)
```

## Arguments

- status:

  `NULL` for all records, or `"live"` and/or `"legacy"` to keep the
  records of that status.

## Value

Named list of records, in the order of registration (built-ins first).
See
[`get_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/get_experiment_type.md)
for the fields of a record.

## Details

The built-in records are read from `inst/extdata/experiment_types.json`
the first time they are needed. Co-dilution is a *legacy* record: it
keeps old objects valid and
[`get_supported_experiments`](https://gdrplatform.github.io/gDRstyle/reference/get_supported_experiments.md)
returning its four names, and no step of the pipeline treats it as a
type of its own.

## See also

[`get_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/get_experiment_type.md),
[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md),
[`get_supported_experiments`](https://gdrplatform.github.io/gDRstyle/reference/get_supported_experiments.md)

## Examples

``` r
names(get_experiment_types())
#> [1] "single-agent" "combination"  "co-dilution"  "time-course" 
names(get_experiment_types(status = "live"))
#> [1] "single-agent" "combination"  "time-course" 
```
