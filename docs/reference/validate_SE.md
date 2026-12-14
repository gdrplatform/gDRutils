# Validate SummarizedExperiment object

Function validates correctness of SE by checking multiple cases:

- detection of duplicated rowData/colData,

- incompatibility of rownames/colnames,

- occurrence of necessary assays,

- detection of mismatch of CLIDs inside colData and colnames (different
  order),

- correctness of metadata names.

## Usage

``` r
validate_SE(se, expect_single_agent = FALSE, data_type = NULL)
```

## Arguments

- se:

  SummarizedExperiment object produced by the gDR pipeline

- expect_single_agent:

  Deprecated: use `data_type = "single-agent"`. A logical; if `TRUE` the
  rules of the single-agent record (see
  [`get_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/get_experiment_type.md))
  apply on top of those of `data_type`, or alone when `data_type` is
  `NULL`, and the call warns. `FALSE`, the default, adds nothing and
  does not warn; it does not switch off the single-agent record that
  `data_type = "single-agent"` applies.

- data_type:

  string or `NULL`; the experiment type of `se`, one of
  [`get_supported_experiments()`](https://gdrplatform.github.io/gDRstyle/reference/get_supported_experiments.md):
  a built-in type or a type registered in the session. It selects the
  record whose required assays and metadata the SE must carry. For
  instance a time-course SE needs `RawTreated`, `Controls` and
  `LogFoldChange`, a single-agent SE needs `Normalized`, `Averaged` and
  `Metrics`. For a type registered in the session, the record that `se`
  carries governs when it has one (see
  [`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md)).
  A time-course SE made by the standard pipeline also holds
  `Normalized`, `Averaged` and `Metrics`. They are *not* required yet,
  because stored time-course objects hold only the three assays above
  (none is known to have been regenerated); they become required once
  objects are regenerated. When one of them is present it is validated:
  its dimnames are those of the SE, its `normalization_type` values are
  among the normalizations of the `time-course` record
  ([`get_experiment_normalizations`](https://gdrplatform.github.io/gDRstyle/reference/get_experiment_normalizations.md):
  `RV` and `GR`), it has the column `period`, the name of the time
  window each value belongs to (they have no `Duration`: RV and GR are
  values of a window), and `Metrics` also has `fit_source`. A `Duration`
  column, or a row whose `period` is `NA`, is refused: the rows of
  several frames would be pooled into one curve by the fit.

## Value

`NULL` invisibly if the SummarizedExperiment is valid. Throws an error
if the SummarizedExperiment is not valid.

## Details

The assays and the metadata an SE must carry are those that the record
of its experiment type requires (`required_assays` and
`required_metadata` in
[`get_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/get_experiment_type.md)),
so a type registered with
[`register_experiment_type`](https://gdrplatform.github.io/gDRstyle/reference/register_experiment_type.md)
is validated against what it declares, and the error names the missing
assay. The same record sets two content checks. A record that has a
`Metrics` table among its required assays (single-agent) also requires
the columns `normalization_type` and `fit_source` (its `fixed_headers`)
in it. A record with `partner_drug_allowed = FALSE` (single-agent, or a
registered type that does not say otherwise) must not carry a partner
drug in its rows.

For the built-in types these are the checks that `validate_SE()` made
before, with one difference. `data_type = "single-agent"` applies the
single-agent record whether or not the deprecated flag
`expect_single_agent` is given, so a single-agent SE needs `Metrics`
(with `normalization_type` and `fit_source`) and must carry no partner
drug. Earlier versions applied these checks only when the flag was
`TRUE`.

Without `data_type` the SE is checked as an end-point experiment: it
needs the assays `Normalized` and `Averaged` and the metadata, and no
other check is made.

## Examples

``` r
mae <- get_synthetic_data("finalMAE_small.qs2")
se <- mae[[1]]
validate_SE(se)
validate_SE(se, data_type = "single-agent")
```
