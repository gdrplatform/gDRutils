# Coerce factor slicing columns to character

BumpyMatrix may store slicing columns as factors. Modifies `dt` by
reference.

## Usage

``` r
.slicing_cols_as_character(dt, slicing_cols)
```

## Arguments

- dt:

  data.table

- slicing_cols:

  character vector of slicing column names

## Value

`dt`, invisibly
