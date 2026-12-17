# Columns that carry the concentration unit of each drug in a table

[`convert_se_assay_to_dt()`](https://gdrplatform.github.io/gDRutils/reference/convert_se_assay_to_dt.md)
and
[`convert_mae_assay_to_dt()`](https://gdrplatform.github.io/gDRutils/reference/convert_mae_assay_to_dt.md)
with `include_units = TRUE` state in every row the unit of the
concentrations of each drug and where the unit comes from, read from the
same object as the values. The columns are named after the concentration
column of the drug slot, with the suffixes `_unit` and `_unit_source`.
With the default identifiers they are

- `Concentration_unit` and `Concentration_unit_source` for the first
  drug (the identifier role `concentration`);

- `Concentration_2_unit` and `Concentration_2_unit_source` for the
  second drug (`concentration2`);

- `Concentration_3_unit` and `Concentration_3_unit_source` for the third
  drug (`concentration3`).

A table has the columns of the drug slots that its object has: a
single-agent table has the first pair, a combination table the first
two. The unit columns describe the concentration of the drug, whether or
not the table has the concentration column itself: the table of an assay
without one (for example the response metrics) states the unit of its
`xc50`.

## Usage

``` r
get_unit_columns(
  roles = c("concentration", "concentration2", "concentration3")
)
```

## Arguments

- roles:

  `character`, the identifier roles of the concentrations:
  `concentration`, `concentration2` and `concentration3`, by default all
  three.

## Value

A `list` of two named `character` vectors, `unit` and `unit_source`,
with one column name per role, named by the role.

## Details

The unit is the unit of the drug of the row as
[`get_drug_units`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md)
reads it from the object, and the source is one of `declared`, `read`,
`converted` and `assumed`. A drug without a recorded unit, and every
drug of an object stored before units were recorded, is the default unit
with the source `assumed`, with the warning that
[`get_drug_units()`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md)
gives once per R session. The unit and its source are `NA` in a row
whose drug slot holds an untreated tag (for example `vehicle`), a
missing value or an empty string: there is no drug and no concentration.

`get_unit_columns()` gives the names of the columns for the identifiers
that are active: those of the session, and inside
[`convert_se_assay_to_dt()`](https://gdrplatform.github.io/gDRutils/reference/convert_se_assay_to_dt.md)
those of the object.

## See also

[`convert_se_assay_to_dt`](https://gdrplatform.github.io/gDRutils/reference/convert_se_assay_to_dt.md),
[`get_drug_units`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md),
[`format_unit`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md)

## Examples

``` r
get_unit_columns()
#> $unit
#>          concentration         concentration2         concentration3 
#>   "Concentration_unit" "Concentration_2_unit" "Concentration_3_unit" 
#> 
#> $unit_source
#>                 concentration                concentration2 
#>   "Concentration_unit_source" "Concentration_2_unit_source" 
#>                concentration3 
#> "Concentration_3_unit_source" 
#> 
get_unit_columns("concentration2")$unit
#>         concentration2 
#> "Concentration_2_unit" 

mae <- get_synthetic_data("finalMAE_combo_matrix_small.qs2")
se <- mae[["combination"]]
rd <- SummarizedExperiment::rowData(se)
drugs <- unique(c(rd$Gnumber, rd$Gnumber_2))
se <- set_drug_units(se, stats::setNames(rep(c("nM", "uM"), length.out = length(drugs)), drugs))
dt <- convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
cols <- get_unit_columns(c("concentration", "concentration2"))
unique(dt[, unlist(cols), with = FALSE])
#>    Concentration_unit Concentration_2_unit Concentration_unit_source
#>                <char>               <char>                    <char>
#> 1:                 nM                   uM                  declared
#> 2:                 nM                   nM                  declared
#> 3:                 uM                   uM                  declared
#> 4:                 uM                   nM                  declared
#>    Concentration_2_unit_source
#>                         <char>
#> 1:                    declared
#> 2:                    declared
#> 3:                    declared
#> 4:                    declared
```
