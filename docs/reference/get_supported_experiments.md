# get_supported_experiments

get supported experiments

## Usage

``` r
get_supported_experiments(type = NULL)
```

## Arguments

- type:

  String indicating the type of experiment: its key (for instance
  `"sa"`) or its name (`"single-agent"`).

## Value

charvec with supported experiment name(s)

## Details

The experiments are the types of the experiment-type registry (see
[`get_experiment_types`](https://gdrplatform.github.io/gDRstyle/reference/get_experiment_types.md)):
the four built-in names and the types registered with
[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md).

## Author

Arkadiusz Gladki <arkadiusz.gladki@contractors.roche.com>

## Examples

``` r
get_supported_experiments()
#> [1] "single-agent" "combination"  "co-dilution"  "time-course" 
get_supported_experiments("sa")
#> [1] "single-agent"
get_supported_experiments("single-agent")
#> [1] "single-agent"
```
