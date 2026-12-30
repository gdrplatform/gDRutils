# Get the normalizations of an experiment type

Returns the ids of the normalizations that the record of an experiment
type declares (the `normalizations` field, see
[`get_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.md)):
the values that `normalization_type` takes in the assays of the type.
The built-in cell-growth types (single-agent, combination and
co-dilution) declare `"RV"` (relative viability) and `"GR"` (growth-rate
inhibition value); time-course declares the same two, each computed for
the time windows (periods) of the experiment. A type registered with
[`register_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.md)
declares its own, or the slicing values of its fit profiles when it
declares none.

## Usage

``` r
get_experiment_normalizations(name)
```

## Arguments

- name:

  string; the name (`"single-agent"`) or the key (`"sa"`) of the type.

## Value

A plain character vector with the ids in the order of the declaration,
empty (`character(0)`) when the type declares no normalization. Stops,
and lists the valid names, if the type does not exist.

## Details

gDRcore calls it for the normalizations a step works on, and gDRplots
for the normalizations a plot may draw.

## See also

[`get_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.md),
[`register_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.md)

## Examples

``` r
get_experiment_normalizations("single-agent")
#> [1] "RV" "GR"
get_experiment_normalizations("time-course")
#> [1] "RV" "GR"
```
