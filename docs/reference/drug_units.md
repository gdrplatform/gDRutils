# Store and read the concentration unit of each drug

The unit of the concentrations of a drug is stored per drug in
`metadata(se)$drug_units`, keyed by the value of the drug identifier
(for example the G-number) of any drug slot: `drug`, `drug2` and
`drug3`. The unit belongs to the drug, not to a slot or a column, so it
stays with the drug when a combination swaps the drugs between the
slots.

## Usage

``` r
get_drug_units(se, drugs = NULL)

set_drug_units(se, units, source = "declared", converted_from = NULL)
```

## Arguments

- se:

  a `SummarizedExperiment` object.

- drugs:

  `NULL` (all drugs of the object) or a `character` vector of drug
  identifiers; a drug that is not in the object is an error.

- units:

  a named `character` vector (names are drug identifiers, values are
  units), or a `data.table` with the columns `drug` and `unit`, and
  optionally `unit_source` and `converted_from` (as returned by
  `get_drug_units()`).

- source:

  `character`, one of `declared`, `read`, `converted`, `assumed`: length
  one, or one per drug in the order of `units`. Not to be given when
  `units` has a `unit_source` column.

- converted_from:

  `NULL`, or the unit the drug had before the conversion: length one, or
  one per drug. Required for the source `converted`, refused for the
  others.

## Value

`get_drug_units()`: a `data.table` with the `character` columns `drug`,
`unit`, `unit_source` and `converted_from` (`NA` when the unit was not
converted), one row per drug of the object. `set_drug_units()`: `se`
with the record updated.

## Details

The record is
`list(schema_version = 1L, units = list(<drug> = list(unit, source, converted_from)))`.
`source` says how the unit became known:

- `declared`:

  the user gave it (per well, per drug, per plate or by argument)

- `read`:

  a file states it

- `converted`:

  a conversion changed it; `converted_from` keeps the original

- `assumed`:

  nothing was given and the default unit was assumed

An assumed unit is never recorded as declared.

`get_drug_units()` lists the drugs that are present in the object: the
distinct values of the drug identifiers in the row data, without missing
values and without the untreated tags (for example `vehicle`).
Subsetting an object keeps the whole record, so the record can hold more
drugs than the object has; the getter returns only the drugs that are
left. A drug that is present but has no entry in the record, and every
drug of an object without a record (an object stored before units
existed), reads as the default unit
([`get_default_concentration_unit()`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md))
with the source `assumed`, and the getter warns once per R session
(condition classes `gDR_units_legacy_assumed` and `gDR_units_assumed`).
The warning is the visible trace of the assumption; the library does not
refuse a missing unit.

`set_drug_units()` validates every unit with
[`normalize_unit`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md)
and stores the canonical spelling. The units of the drugs that are not
named are kept; a named drug replaces its entry. A record with a
`schema_version` higher than this version of gDRutils reads is refused
(the message says to update gDRutils), and so is a write over it;
unknown fields of a record are ignored.

## Examples

``` r
mae <- get_synthetic_data("finalMAE_small.qs2")
se <- mae[[1]]
se <- set_drug_units(se, c(G00002 = "nM", G00003 = "uM"))
get_drug_units(se)
#> Warning: the concentration-unit record of the object has no entry for some of its drugs: the concentrations of 'G00004', 'G00005', 'G00006', 'G00007', 'G00008', 'G00009', 'G00010', 'G00011' are read as uM (assumed, not declared). Give the unit with set_drug_units() to record it. This warning is given once per R session.
#>       drug   unit unit_source converted_from
#>     <char> <char>      <char>         <char>
#>  1: G00002     nM    declared           <NA>
#>  2: G00003     uM    declared           <NA>
#>  3: G00004     uM     assumed           <NA>
#>  4: G00005     uM     assumed           <NA>
#>  5: G00006     uM     assumed           <NA>
#>  6: G00007     uM     assumed           <NA>
#>  7: G00008     uM     assumed           <NA>
#>  8: G00009     uM     assumed           <NA>
#>  9: G00010     uM     assumed           <NA>
#> 10: G00011     uM     assumed           <NA>
```
