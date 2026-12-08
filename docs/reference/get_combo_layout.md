# Get the layout of the drug pairs of combination data

Labels each drug pair and cell line by the concentrations of the wells
that have both drugs:

- `"codilution"`: the wells lie on at most `max_ratios` dose ratios;

- `"cotreatment"`: one drug has at most `max_fixed` concentrations while
  the other is diluted;

- `"matrix"`: both drugs have more than `max_fixed` concentrations.

The co-dilution rule is checked first. A pair where both drugs have at
most `max_fixed` concentrations, such as a 3 x 3 grid, is a
co-treatment; its fixed drug is drug 2 unless drug 1 has fewer
concentrations.

## Usage

``` r
get_combo_layout(
  dt,
  max_ratios = 2L,
  max_fixed = 3L,
  additional_group_cols = NULL
)
```

## Arguments

- dt:

  data.table with the concentrations of both drugs, for example the
  `Averaged` assay of a combination experiment converted with
  [`convert_se_assay_to_dt`](https://gdrplatform.github.io/gDRstyle/reference/convert_se_assay_to_dt.md)

- max_ratios:

  integer, the largest number of dose ratios of a co-dilution

- max_fixed:

  integer, the largest number of concentrations of the fixed drug of a
  co-treatment; the default of 3 is one less than the 4 concentrations
  needed to fit a curve, so a drug with 3 or fewer concentrations has no
  curve of its own

- additional_group_cols:

  character vector with other columns that define a series, for example
  the duration

## Value

data.table with one row per drug pair and cell line (and
`additional_group_cols`) and the columns:

- `combo_layout`: `"matrix"`, `"cotreatment"` or `"codilution"`;

- `fixed_drug`: `"drug_1"` or `"drug_2"`, the drug at fixed
  concentrations of a co-treatment, `NA` otherwise;

- `n_conc_1`, `n_conc_2`: number of concentrations of each drug in the
  wells with both drugs;

- `n_ratios`: number of dose ratios;

- `grid_fill`: share of the `n_conc_1` x `n_conc_2` grid that has a
  well.

Drug pairs without a well with both drugs are not returned.

## Details

Pairs are told apart by the drug and cell line names and, where the
table has them, by their identifiers, so two drugs with the same name
are not pooled. Dose ratios are rounded as in the co-dilution fits
(`round_concentration(ratio, ndigit = 1)`), so near-equal ratios of one
design count as one.

## Examples

``` r
se <- get_synthetic_data("combo_matrix_small")[["combination"]]
get_combo_layout(convert_se_assay_to_dt(se, "Averaged"))
#>     DrugName DrugName_2 CellLineName Gnumber Gnumber_2    clid combo_layout
#>       <char>     <char>       <char>  <char>    <char>  <char>       <char>
#>  1: drug_004   drug_021  cellline_GB  G00004    G00021 CL00016       matrix
#>  2: drug_004   drug_026  cellline_GB  G00004    G00026 CL00016       matrix
#>  3: drug_005   drug_021  cellline_GB  G00005    G00021 CL00016       matrix
#>  4: drug_005   drug_026  cellline_GB  G00005    G00026 CL00016       matrix
#>  5: drug_006   drug_021  cellline_GB  G00006    G00021 CL00016       matrix
#>  6: drug_006   drug_026  cellline_GB  G00006    G00026 CL00016       matrix
#>  7: drug_004   drug_021  cellline_HB  G00004    G00021 CL00017       matrix
#>  8: drug_004   drug_026  cellline_HB  G00004    G00026 CL00017       matrix
#>  9: drug_005   drug_021  cellline_HB  G00005    G00021 CL00017       matrix
#> 10: drug_005   drug_026  cellline_HB  G00005    G00026 CL00017       matrix
#> 11: drug_006   drug_021  cellline_HB  G00006    G00021 CL00017       matrix
#> 12: drug_006   drug_026  cellline_HB  G00006    G00026 CL00017       matrix
#>     fixed_drug n_conc_1 n_conc_2 n_ratios grid_fill
#>         <char>    <int>    <int>    <int>     <num>
#>  1:       <NA>        8        8       15         1
#>  2:       <NA>        8        8       15         1
#>  3:       <NA>        8        8       15         1
#>  4:       <NA>        8        8       15         1
#>  5:       <NA>        8        8       15         1
#>  6:       <NA>        8        8       15         1
#>  7:       <NA>        8        8       15         1
#>  8:       <NA>        8        8       15         1
#>  9:       <NA>        8        8       15         1
#> 10:       <NA>        8        8       15         1
#> 11:       <NA>        8        8       15         1
#> 12:       <NA>        8        8       15         1
```
