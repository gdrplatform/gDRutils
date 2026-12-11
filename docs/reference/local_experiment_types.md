# Use a set of experiment types for the duration of a call

`local_experiment_types()` remembers the registered experiment types and
restores them when the calling function returns, on success or on error:
a type registered in between is gone, a type removed in between is back.
`with_experiment_types()` does the same around one expression. The
built-in types are not affected.

## Usage

``` r
local_experiment_types(.local_envir = parent.frame())

with_experiment_types(code)
```

## Arguments

- .local_envir:

  environment whose exit restores the registry.

- code:

  expression evaluated with the registry restored afterwards.

## Value

`local_experiment_types()`: the registered types before the call,
invisibly. `with_experiment_types()`: the value of `code`.

## Details

Use these for examples and tests, which must not leave a type behind:
every type that is registered is listed by
[`get_supported_experiments`](https://gdrplatform.github.io/gDRstyle/reference/get_supported_experiments.md)
for the rest of the session. The fit profiles registered for a type are
not part of what is restored. Called at the top level (the console),
there is no function to return from, so `local_experiment_types()` warns
and nothing is restored.

## See also

[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md),
[`unregister_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/unregister_experiment_type.md)

## Examples

``` r
with_experiment_types({
  register_fit_profile("biochemical", slicing_cols = "normalization_type",
                       input_assay = "Averaged")
  register_experiment_type("biochemical", "bio", "concentration",
                           list(averaged = "Averaged"), "biochemical")
  get_supported_experiments()
})
#> [1] "single-agent" "combination"  "co-dilution"  "time-course"  "biochemical" 
get_supported_experiments()
#> [1] "single-agent" "combination"  "co-dilution"  "time-course" 
```
