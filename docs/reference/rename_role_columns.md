# Rename the role columns of a table, for tests with custom column names

Renames the columns that play the given roles (identifier keys such as
`drug_name` or `concentration`) and stores the resulting identifiers on
the table, in `attr(, "gdr_identifiers")`. It builds the custom-named
tables that tests of other column names need, from the default-named
tables of gDRtestData. The session identifiers are read, never changed.

## Usage

``` r
rename_role_columns(x, roles)
```

## Arguments

- x:

  a `data.table`.

- roles:

  named list; the names are identifier keys, the values the new column
  names (one character string each).

## Value

A renamed copy of `x`, with the complete identifiers in
`attr(, "gdr_identifiers")`. `x` is not modified.

## Details

The current column of a role is taken from the identifiers stored on the
table, or from the session's identifiers when the table stores none. A
role whose column is not in the table (for example `concentration` in a
Metrics table) is not renamed but is still recorded with its new name.
The roles of the second and third drug are keys of their own (`drug2`,
`concentration2`, ...): renaming `drug` leaves `Gnumber_2` as it is.

Nothing in gDR reads `attr(, "gdr_identifiers")` yet. To build an object
with custom column names, rename the columns of a raw table and run the
pipeline on it with the same names active, e.g.
`with_identifiers(roles, gDRcore::runDrugResponseProcessingPipeline(raw))`.

## Examples

``` r
dt <- data.table::data.table(DrugName = "drug_1", CellLineName = "line_1", Concentration = 1)
renamed <- rename_role_columns(dt, list(drug_name = "drug", concentration = "dose"))
names(renamed)
#> [1] "drug"         "CellLineName" "dose"        
attr(renamed, "gdr_identifiers")$concentration
#> [1] "dose"
```
