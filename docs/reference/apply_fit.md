# apply_fit

Generic layer for applying a user-supplied fit function across all (row
x column x slicing_col) triplets in a
[`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
and persisting the results into a named output assay.

## Usage

``` r
apply_fit(
  se,
  fit_fn,
  data_type,
  slicing_cols = NULL,
  slicing_values = NULL,
  input_assay = NULL,
  output_assay,
  summary_fn = NULL,
  summary_assay = NULL,
  merge = "merge",
  on_error = "warn",
  fit_source,
  fit_args = list(),
  native = FALSE
)
```

## Arguments

- se:

  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)

- fit_fn:

  function(`data.table`) returning a named list or single-row
  data.frame. Receives data already filtered to one `slicing_cols`
  combination.

- data_type:

  one of `"single-agent"`, `"co-dilution"`, `"combination"`,
  `"time-course"`. Resolves profile defaults.

- slicing_cols:

  character vector of column name(s) used to split each BumpyMatrix cell
  into sub-experiments. `NULL` uses the profile default. With several
  columns, each combination of their values is one slice (see Details).

- slicing_values:

  character vector of values to iterate over in the *first* of
  `slicing_cols`. `NULL` iterates all unique values found in each cell.
  The other slicing columns always iterate over the values present in
  the data.

- input_assay:

  name of the source BumpyMatrix assay. `NULL` uses the profile default.

- output_assay:

  name of the assay to write fit results into. Required. Any assay name
  is accepted, including the native `"Metrics"` assay. With
  `merge = "merge"` (default), existing rows keyed by `fit_source` are
  replaced while all other rows are preserved — safe for co-existing
  alongside native gDR metrics. With `merge = "replace"`, the entire
  assay is overwritten, except the rows of `fit_source = "gDR"` when
  another `fit_source` is written.

- summary_fn:

  optional function(`data.table`) → named list called once per (row x
  column) cell on all rows returned by `fit_fn` for that cell. Requires
  `summary_assay`.

- summary_assay:

  name of the assay to write summary results into. Required when
  `summary_fn` is provided.

- merge:

  `"merge"` (idempotent upsert keyed by `fit_source`

  - `slicing_cols`) or `"replace"` (overwrite the whole assay, keeping
    the native gDR rows unless `fit_source` is `"gDR"`).

- on_error:

  `"warn"` (skip failed cells with a warning) or `"stop"` (propagate the
  error).

- fit_source:

  character string recorded in the `fit_source` column of every output
  row. Forms part of the upsert key. Every row also gets a `fit_id`,
  which names the recipe in the provenance that produced it (see
  [`get_fit_recipe`](https://gdrplatform.github.io/gDRutils/reference/fit_provenance.md)).
  `"gDR"` is reserved for the fits of the gDR pipeline and needs
  `native = TRUE`.

- fit_args:

  named list of extra arguments passed to `fit_fn` after the data, e.g.
  `list(pcutoff = 0.1)`. Recorded in the provenance.

- native:

  logical; `TRUE` only for gDR's own pipeline. Allows writing under
  `fit_source = "gDR"`.

## Value

updated `SummarizedExperiment` with `output_assay` (and optionally
`summary_assay`) added or updated, and the recipe of the fit in
`metadata(se)$provenance`.

## Details

The experiment type is declared via `data_type`, which resolves a
built-in slicing profile (default `slicing_cols`, `slicing_values`, and
`input_assay`). Any profile field can be overridden with the
corresponding argument.

### Slicing on several columns

Each (row x column) cell is split into slices and `fit_fn` is called
once per slice. `slicing_values` selects the values of the first column
of `slicing_cols` (all values found when `NULL`). Every other slicing
column present in the cell iterates over the values it holds within that
subset, `NA` included, so with
`slicing_cols = c("normalization_type", "period")` a cell that holds RV
and GR rows for several windows gives one fit per (`normalization_type`,
`period`). Slicing columns the data lack drop out, and the value of each
slicing column is written to the output rows unless `fit_fn` returns
that column itself. With one slicing column the behaviour is that of
earlier versions. Earlier versions sliced on the first column only and
silently pooled the data of the other columns into one fit.

An optional `summary_fn` may be provided. It is called once per (row x
column) cell and receives all rows that `fit_fn` produced for that cell,
returning a single summary row written to `summary_assay`. This is the
right place for aggregated metrics (e.g. mean synergy across
normalization types) that span multiple slices.

Use the pipe to apply several custom fits to the same SE:

      se |>
        apply_fit(bliss_fn, "combination",
                         output_assay = "custom_bliss", ...) |>
        apply_fit(musyc_fn,  "combination",
                         output_assay = "musyc_params",
                         summary_fn   = musyc_summary_fn,
                         summary_assay = "musyc_summary", ...)

Each call records the recipe of the fit in `metadata(se)$provenance`:
which function produced it (package and version, or its source code when
it does not come from a package), the arguments in `fit_args` and the
call settings. Pass settings through `fit_args` rather than wrapping the
function in a closure, so they are visible in the recipe. See
[`get_fit_provenance`](https://gdrplatform.github.io/gDRutils/reference/fit_provenance.md)
and
[`check_reproducibility`](https://gdrplatform.github.io/gDRutils/reference/check_reproducibility.md).

## Examples

``` r
mae <- get_synthetic_data("finalMAE_small.qs2")
se <- mae[["single-agent"]]
mean_fn <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
se_out <- apply_fit(
  se, mean_fn, "single-agent",
  output_assay = "custom_mean", fit_source = "demo"
)
```
