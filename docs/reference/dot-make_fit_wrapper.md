# Build a per-cell wrapper for apply_bumpy_function

Iterates over each slice of the cell (see
[`.cell_slices()`](https://gdrplatform.github.io/gDRstyle/reference/dot-cell_slices.md):
the values of the first slicing column, times the values present of the
others), calls fit_fn on the rows of the slice, stamps fit_source and
the slicing column values, and rbinds all results. Respects on_error
semantics.

## Usage

``` r
.make_fit_wrapper(
  fit_fn,
  slicing_cols,
  slicing_values,
  on_error,
  fit_source,
  fit_args = list()
)
```

## Arguments

- fit_fn:

  user-supplied fit function

- slicing_cols:

  character vector of column names to slice by

- slicing_values:

  character vector of values of the first slicing column to iterate, or
  NULL for all

- on_error:

  `"warn"` or `"stop"`

- fit_source:

  fit_source label

- fit_args:

  named list of extra arguments passed to `fit_fn`

## Value

function(DFrame) -\> data.table
