# Validate MAE against a schema.

Validate MAE object against a schema. The MAE level is validated against
the `mae` schema and each experiment against the `se` schema.

## Usage

``` r
validate_mae_with_schema(
  mae,
  schema_package = Sys.getenv("SCHEMA_PACKAGE", "gDRutils"),
  schema_dir_path = Sys.getenv("SCHEMA_DIR_PATH", "schemas"),
  schema = c(se = "se.json", mae = "mae.json")
)
```

## Arguments

- mae:

  MultiAssayExperiment object

- schema_package:

  string name of the package with JSON schema files

- schema_dir_path:

  path to the dir with JSON schema files

- schema:

  named charvec with filenames of schemas to validate against.

## Value

A named list of verdicts, always a list, also when everything is valid:
`mae` is the verdict of the MAE level and `experiment:<name>` the
verdict of each experiment. Each verdict is `TRUE` or `FALSE` and
carries the attributes of
[`validate_json`](https://gdrplatform.github.io/gDRutils/reference/validate_json.md).
The MAE and all its experiments are valid when every entry is `TRUE`,
which `all(vapply(res, isTRUE, logical(1)))` tells for a result `res`.
An input that is not a MAE, or a schema that cannot be read, is an
error.

## Details

The `experiment_names` enum of the `mae` schema is the list of the file.
An experiment type that is registered in the session (see
[`register_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.md))
is added to it at run time, so that the schema file and
[`validate_MAE`](https://gdrplatform.github.io/gDRutils/reference/validate_MAE.md)
accept the same experiment names; with nothing registered the file is
used as it is.

## Examples

``` r
mae <- get_synthetic_data("finalMAE_small.qs2")
res <- validate_mae_with_schema(mae)
res[["mae"]]
#> [1] TRUE
#> attr(,"exit_code")
#> [1] 0
all(vapply(res, isTRUE, logical(1)))
#> [1] FALSE
```
