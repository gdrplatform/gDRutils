# Merge multiple Summarized Experiments

Merge multiple Summarized Experiments

## Usage

``` r
merge_SE(
  SElist,
  additional_col_name = "data_source",
  discard_keys = c("normalization_type", "fit_source", "record_id", "isDay0", "swap_sa",
    "control_type", "iso_level", "conc_1", "conc_2"),
  allow_mismatch = FALSE
)
```

## Arguments

- SElist:

  named list of Summarized Experiments; an input without a name is named
  by its position

- additional_col_name:

  string with the name of the column that will be added to assay data
  for the distinction of possible duplicated metrics that can arise from
  multiple projects

- discard_keys:

  character vector of string that will be discarded during creating
  BumpyMatrix object

- allow_mismatch:

  logical; merge even when the inputs contradict each other, i.e. the
  same `fit_source` was produced by different fits in different inputs.
  A warning then lists the contradictions. See
  [`merge_compatibility`](https://gdrplatform.github.io/gDRutils/reference/merge_compatibility.md).
  It does not apply to concentration units: a drug that has different
  units in the inputs always stops the merge, because the stacked values
  would be in two units.

## Value

merged SummarizedExperiment object

## Details

The inputs are first compared with
[`merge_compatibility`](https://gdrplatform.github.io/gDRutils/reference/merge_compatibility.md);
the report is kept in `metadata(se)$merge_report`. Two inputs that give
the same drug different concentration units are not merged, with or
without `allow_mismatch`: the values are not rescaled. If a unit is
wrong or only assumed, record the right one with
[`set_drug_units`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md);
if the values really are in different units, convert the concentrations
of the input
([`convert_concentration`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md))
and import it again. The identifiers of the first input are the
identifiers of the result: a column another input names differently
(e.g. its `drug` column) is renamed to the first input's before the
inputs are stacked. The session identifiers are not changed. The
provenance of every input, with its identifiers, fit parameters and
package versions, is kept under `metadata(se)$provenance$sources`, named
as in `SElist`; an input without provenance is listed there with
`recorded = FALSE`.

The concentration unit of each drug
([`get_drug_units`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md))
is derived over all inputs: the unit the inputs share, with the source
`assumed` if any input only assumed it, otherwise the strongest of
`declared`, `read` and `converted` (in this order); a drug that is in
one input keeps its entry; a drug of an input without a record is the
default unit
([`get_default_concentration_unit`](https://gdrplatform.github.io/gDRutils/reference/concentration_units.md)),
assumed. The record of each input is kept under `provenance$sources`.

## Examples

``` r
se1 <- get_synthetic_data("finalMAE_small.qs2")[[1]]
merge_SE(list(se1 = se1, se2 = se1))
#> class: SummarizedExperiment 
#> dim: 10 10 
#> metadata(7): experiment_metadata Keys ... identifiers merge_report
#> assays(5): RawTreated Controls Normalized Averaged Metrics
#> rownames(10): G00002_drug_002_moa_A_72 G00003_drug_003_moa_A_72 ...
#>   G00010_drug_010_moa_A_72 G00011_drug_011_moa_B_72
#> rowData names(4): Gnumber DrugName drug_moa Duration
#> colnames(10): CL00011_cellline_BA_tissue_x_26
#>   CL00012_cellline_CA_tissue_x_30 ... CL00019_cellline_JB_tissue_z_58
#>   CL00020_cellline_KB_tissue_z_62
#> colData names(4): clid CellLineName Tissue ReferenceDivisionTime
```
