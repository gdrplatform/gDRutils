# Stamp the slicing values on a fit result

Adds the value of each slicing column the fit function did not return
itself (the caller's value always wins).

## Usage

``` r
.stamp_slice(res_dt, values)
```

## Arguments

- res_dt:

  data.table of the fit result

- values:

  named list of slicing values

## Value

`res_dt` with the missing slicing columns added
