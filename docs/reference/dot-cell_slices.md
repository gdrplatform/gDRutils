# Split one cell into the slices to fit

The first slicing column takes the values in `vals` (as given by the
caller): a non-NA value keeps the rows of the cell that equal it, an NA
value (or a cell without that column) keeps the whole cell. Every
further slicing column present in the cell iterates over the values it
holds within that subset, in order of first appearance, NA included:
each combination is one slice. Slicing columns absent from the cell drop
out. With one slicing column this is the single-column slicing of
earlier versions.

## Usage

``` r
.cell_slices(cell_dt, slicing_cols, vals)
```

## Arguments

- cell_dt:

  data.table of one (row x column) cell

- slicing_cols:

  character vector of slicing column names

- vals:

  values of the first slicing column to iterate

## Value

list of slices, each a list with `data` (the rows to fit), `values`
(named list of the slicing values to stamp on the result) and `label`
(for messages); slices without rows are left out
