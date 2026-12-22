# Report values of the first slicing column that the fit profile does not declare

The fit iterates over the declared values only, so rows with any other
value are not fitted. Called when both the slicing columns and the
values come from the profile; a caller that passes `slicing_values`
picks a subset on purpose and is not warned.

## Usage

``` r
.check_undeclared_slicing_values(
  x,
  slice_col,
  declared,
  data_type,
  input_assay,
  on_error
)
```

## Arguments

- x:

  the input assay (a `BumpyMatrix`) or its rows as a `data.table`

- slice_col:

  name of the first slicing column

- declared:

  values declared by the profile; `NULL` declares every value

- data_type:

  name of the fit profile, for the message

- input_assay:

  name of the input assay, for the message

- on_error:

  `"warn"` or `"stop"`

## Value

`NULL`, invisibly
