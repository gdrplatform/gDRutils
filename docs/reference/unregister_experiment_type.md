# Remove a registered experiment type

Removes a type that was added with
[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md)
from the registry of the session. The fit profiles of the type are left
alone. The built-in types cannot be removed.

## Usage

``` r
unregister_experiment_type(name)
```

## Arguments

- name:

  string; the name of a registered experiment type.

## Value

Invisibly, the record that was removed.

## See also

[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md),
[`with_experiment_types`](https://gdrplatform.github.io/gDRstyle/reference/local_experiment_types.md)

## Examples

``` r
with_experiment_types({
  register_fit_profile("biochemical", slicing_cols = "normalization_type",
                       input_assay = "Averaged")
  register_experiment_type("biochemical", "bio", "concentration",
                           list(averaged = "Averaged"), "biochemical")
  unregister_experiment_type("biochemical")
  get_supported_experiments()
})
#> [1] "single-agent" "combination"  "co-dilution"  "time-course" 
```
