# Compare the SummarizedExperiments that `merge_SE()` would combine

[`merge_SE()`](https://gdrplatform.github.io/gDRutils/reference/merge_SE.md)
stacks the assays of its inputs. This reports what the inputs have in
common and where they differ, before anything is stacked, so a merge
that would mix things up can be seen first.

## Usage

``` r
merge_compatibility(SElist)

# S3 method for class 'merge_compatibility'
print(x, ...)
```

## Arguments

- SElist:

  named list of `SummarizedExperiment`s, as for
  [`merge_SE()`](https://gdrplatform.github.io/gDRutils/reference/merge_SE.md).

- x:

  a `merge_compatibility` object.

- ...:

  unused.

## Value

object of class `merge_compatibility`: a list of `data.table`s (see
Details).

## Details

The report has one table per topic, each with a `data_source` column
naming the input (the name in `SElist`):

- `identifiers`:

  the column each input uses for every identifier, and whether it
  differs from the first input's.
  [`merge_SE()`](https://gdrplatform.github.io/gDRutils/reference/merge_SE.md)
  renames the columns of the other inputs to the first input's.

- `assays`:

  which assays each input has.

- `normalization_types`:

  the normalization types in each `Metrics` assay.

- `fit_recipes`:

  the fits recorded in each input's provenance: assay, `fit_source`,
  `fit_id`, function and solver.

- `units`:

  the concentration unit of each drug in each input, one row per input
  and drug: `unit` and `unit_source` (see
  [`get_drug_units`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md)).
  The drug is the drug as
  [`merge_SE()`](https://gdrplatform.github.io/gDRutils/reference/merge_SE.md)
  stacks it: the value in the drug column of the first input's
  identifiers, which an input with other drug columns is renamed to,
  with the batch part of the id removed
  ([`remove_drug_batch`](https://gdrplatform.github.io/gDRutils/reference/remove_drug_batch.md)),
  in whichever drug slot it stands; the unit is the one the input
  records for the id of that row in its own drug column. An input
  without a unit record, or a drug the record does not list, reads as
  the default unit
  ([`get_default_concentration_unit`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md)),
  assumed.

- `fit_parameters`, `versions`:

  the fit parameters and the package versions each input was processed
  with.

- `issues`:

  what the others add up to, with a `severity`.

A `"contradiction"` is the same `fit_source` in the same assay produced
by different methods in different inputs: another fit function or
another solver. The merged rows would carry one label for two methods,
so
[`merge_SE()`](https://gdrplatform.github.io/gDRutils/reference/merge_SE.md)
stops unless `allow_mismatch = TRUE`. The same method with other
settings (`fit_args`, e.g. the concentration range, which depends on the
data) or in another package version is reported as a `"difference"`,
since data processed with different settings or in different releases is
often merged on purpose. Everything else (other identifiers, missing
assays, other normalization types, other fit parameters or versions, an
input without provenance) is a `"difference"` too and does not stop the
merge.

The units are compared for each drug that is in two or more inputs; a
drug that is in one input never conflicts, unless the batches of the
drug in that input have different units (they are stacked as one drug).
Two different units for the same drug, whether declared, read or
converted, are a `"contradiction"`, and so is a unit that is assumed in
one input against a declared unit other than the default unit in another
(the stacked concentrations would be in two units under one label). Mass
concentrations count as units of their own: they agree only when they
are equal. The same unit, of which some inputs only assume that it is
the default unit (an input without a unit record, or a drug the record
does not list), is a `"difference"`: the merge goes on and the report
says that the unit is assumed. The drugs whose unit is assumed in every
input that has them are summarised in one line (their number and the
first few). Unlike the other contradictions, a unit contradiction is
never merged anyway: `allow_mismatch` does not apply to it, because the
stacked values would be in two units and no merged record could say
which. Values are not rescaled at merge. If a unit is wrong or only
assumed, record the right one with
[`set_drug_units`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md);
if the values really are in different units, convert the concentrations
of the input
([`convert_concentration`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md))
and import it again, as nothing converts an object that exists.

## See also

[`merge_SE`](https://gdrplatform.github.io/gDRutils/reference/merge_SE.md)

## Examples

``` r
se <- get_synthetic_data("finalMAE_small.qs2")[[1]]
merge_compatibility(list(a = se, b = se))
#> Merge compatibility of 2 inputs
#>   [difference] units: the concentration unit of 10 drugs ('G00002', 'G00003', 'G00004', 'G00005', 'G00006', 'G00007', 'G00008', 'G00009', 'G00010', 'G00011') is assumed to be uM in every input that has them (inputs: 'a', 'b'); record the unit with set_drug_units() to declare it
#>   units per input (number of drugs):
#>     a: uM (assumed) x 10
#>     b: uM (assumed) x 10
```
