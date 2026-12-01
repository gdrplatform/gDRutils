# Merge metadata

Merge metadata

## Usage

``` r
merge_metadata(SElist, metadata_fields)
```

## Arguments

- SElist:

  named list of `SummarizedExperiment`s

- metadata_fields:

  vector of metadata names that will be merged

## Value

list of merged metadata

## Examples

``` r
mae <- get_synthetic_data("finalMAE_small.qs2")
se <- mae[[1]]
listSE <- list(
  se,
  se
)
metadata_fields <- identify_unique_se_metadata_fields(listSE)
merge_metadata(listSE, metadata_fields)
#> $identifiers
#> NULL
#> 
#> $experiment_metadata
#> $experiment_metadata$sources
#> list()
#> 
#> 
#> $Keys
#> NULL
#> 
#> $provenance
#> $provenance$schema_version
#> [1] 2
#> 
#> $provenance$fits
#> list()
#> 
#> $provenance$steps
#> list()
#> 
#> $provenance$sources
#> $provenance$sources[[1]]
#> $provenance$sources[[1]]$schema_version
#> [1] 2
#> 
#> $provenance$sources[[1]]$fits
#> $provenance$sources[[1]]$fits$Metrics
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_id
#> [1] "7207b9e81092"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_source
#> [1] "gDR"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$called_by
#> [1] "apply_fit"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$name
#> [1] "fit_drug_response_metrics"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$package
#> [1] "gDRutils"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$version
#> [1] "1.13.4"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$hash
#> [1] "7e2e39e86553b082"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$dependencies
#>          BumpyMatrix            checkmate            codetools 
#>             "1.21.0"              "2.3.4"             "0.2.20" 
#>           data.table               digest                  drc 
#>           "1.18.6.1"             "0.6.39"              "4.0.0" 
#>             gDRutils             jsonlite         jsonvalidate 
#>             "1.13.4"              "2.0.0"              "1.5.0" 
#> MultiAssayExperiment                  qs2            S4Vectors 
#>             "1.39.1"              "0.4.0"            "0.51.10" 
#>              stringr SummarizedExperiment 
#>              "1.6.0"             "1.43.0" 
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$info
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$info$model
#> [1] "3-parameter log-logistic Hill, upper asymptote fixed at 1 (drc::LL.3u; the solver is recorded with the fit)"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$info$description
#> [1] "Hill curve of the response against concentration, fitted per normalization type. Falls back to a constant fit when fewer than n_point_cutoff concentrations are available or, unless force_fit = TRUE, when the F-test p-value is at least pcutoff."
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fn$info$reference
#> [1] "Ritz et al. 2015, PLOS ONE, doi:10.1371/journal.pone.0146021"
#> 
#> 
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args$capping_fold
#> [1] 5
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args$range_conc
#> [1] 0.005 5.000
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args$pcutoff
#> [1] 0.05
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args$n_point_cutoff
#> [1] 4
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args$force_fit
#> [1] FALSE
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$fit_args$cap
#> [1] 0.1
#> 
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$solver
#> [1] "drc"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$input_assay
#> [1] "Averaged"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$output_assay
#> [1] "Metrics"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$slicing_cols
#> [1] "normalization_type"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$slicing_values
#> [1] "GR" "RV"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$merge
#> [1] "replace"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$run
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$run$gDRutils
#> [1] "1.13.4"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$run$input_hash
#> [1] "ecc3baafc8249050"
#> 
#> $provenance$sources[[1]]$fits$Metrics$`7207b9e81092`$run$n_rows
#> [1] 200
#> 
#> 
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps
#> $provenance$sources[[1]]$steps$create
#> $provenance$sources[[1]]$steps$create$settings
#> $provenance$sources[[1]]$steps$create$settings$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[1]]$steps$create$settings$readout
#> [1] "ReadoutValue"
#> 
#> $provenance$sources[[1]]$steps$create$settings$nested_identifiers
#> [1] "Concentration"
#> 
#> $provenance$sources[[1]]$steps$create$settings$nested_confounders
#> [1] "Barcode"
#> 
#> $provenance$sources[[1]]$steps$create$settings$override_untrt_controls
#> NULL
#> 
#> $provenance$sources[[1]]$steps$create$settings$masked
#> $provenance$sources[[1]]$steps$create$settings$masked$n_wells
#> [1] 0
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps$create$run
#> $provenance$sources[[1]]$steps$create$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[1]]$steps$create$run$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps$normalize
#> $provenance$sources[[1]]$steps$normalize$functions
#> $provenance$sources[[1]]$steps$normalize$functions$control_mean_fxn
#> $provenance$sources[[1]]$steps$normalize$functions$control_mean_fxn$name
#> [1] "control_mean_fxn"
#> 
#> $provenance$sources[[1]]$steps$normalize$functions$control_mean_fxn$package
#> [1] "gDRcore"
#> 
#> $provenance$sources[[1]]$steps$normalize$functions$control_mean_fxn$version
#> [1] "1.13.6"
#> 
#> $provenance$sources[[1]]$steps$normalize$functions$control_mean_fxn$hash
#> [1] "33fb9ece036126b7"
#> 
#> $provenance$sources[[1]]$steps$normalize$functions$control_mean_fxn$source
#> [1] "function (x) \n{\n    mean(x, trim = 0.25)\n}"
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps$normalize$settings
#> $provenance$sources[[1]]$steps$normalize$settings$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$nested_identifiers
#> [1] "Concentration"
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$nested_confounders
#> [1] "Barcode"
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$ndigit_rounding
#> [1] 4
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$control_assay
#> [1] "Controls"
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$raw_treated_assay
#> [1] "RawTreated"
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$normalized_assay
#> [1] "Normalized"
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$gr
#> $provenance$sources[[1]]$steps$normalize$settings$gr$n_pairs
#>         day0 ref_div_time         none 
#>            0          100            0 
#> 
#> $provenance$sources[[1]]$steps$normalize$settings$gr$ref_div_time_cell_lines
#>  [1] "cellline_BA" "cellline_CA" "cellline_DA" "cellline_EA" "cellline_FA"
#>  [6] "cellline_GB" "cellline_HB" "cellline_IB" "cellline_JB" "cellline_KB"
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps$normalize$run
#> $provenance$sources[[1]]$steps$normalize$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[1]]$steps$normalize$run$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps$average
#> $provenance$sources[[1]]$steps$average$functions
#> $provenance$sources[[1]]$steps$average$functions$average_FUN
#> $provenance$sources[[1]]$steps$average$functions$average_FUN$name
#> [1] "average_FUN"
#> 
#> $provenance$sources[[1]]$steps$average$functions$average_FUN$package
#> [1] "gDRcore"
#> 
#> $provenance$sources[[1]]$steps$average$functions$average_FUN$version
#> [1] "1.13.6"
#> 
#> $provenance$sources[[1]]$steps$average$functions$average_FUN$hash
#> [1] "6f45617f8192fe7c"
#> 
#> $provenance$sources[[1]]$steps$average$functions$average_FUN$dependencies
#>         BiocParallel          BumpyMatrix            checkmate 
#>             "1.47.0"             "1.21.0"              "2.3.4" 
#>           data.table                  drc        futile.logger 
#>           "1.18.6.1"              "4.0.0"              "1.4.9" 
#>              gDRcore             gDRutils             jsonlite 
#>             "1.13.6"             "1.13.4"              "2.0.0" 
#> MultiAssayExperiment                purrr            S4Vectors 
#>             "1.39.1"              "1.2.2"            "0.51.10" 
#>              stringr SummarizedExperiment 
#>              "1.6.0"             "1.43.0" 
#> 
#> 
#> 
#> $provenance$sources[[1]]$steps$average$settings
#> $provenance$sources[[1]]$steps$average$settings$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[1]]$steps$average$settings$series_identifiers
#> [1] "Concentration"
#> 
#> $provenance$sources[[1]]$steps$average$settings$trt_keys
#> [1] "CellLineName" "clid"         "drug_moa"     "DrugName"     "Duration"    
#> [6] "Gnumber"      "Tissue"      
#> 
#> $provenance$sources[[1]]$steps$average$settings$normalized_assay
#> [1] "Normalized"
#> 
#> $provenance$sources[[1]]$steps$average$settings$averaged_assay
#> [1] "Averaged"
#> 
#> 
#> $provenance$sources[[1]]$steps$average$run
#> $provenance$sources[[1]]$steps$average$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[1]]$steps$average$run$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> 
#> $provenance$sources[[1]]$metadata
#> $provenance$sources[[1]]$metadata$identifiers
#> $provenance$sources[[1]]$metadata$identifiers$duration
#> [1] "Duration"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$cellline
#> [1] "clid"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$cellline_name
#> [1] "CellLineName"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$cellline_tissue
#> [1] "Tissue"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$cellline_ref_div_time
#> [1] "ReferenceDivisionTime"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$cellline_parental_identifier
#> [1] "parental_identifier"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$cellline_subtype
#> [1] "subtype"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug
#> [1] "Gnumber"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug_name
#> [1] "DrugName"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug_moa
#> [1] "drug_moa"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$untreated_tag
#> [1] "vehicle"   "untreated"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$masked_tag
#> [1] "masked"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$well_position
#> [1] "WellRow"    "WellColumn"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$concentration
#> [1] "Concentration"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$template
#> [1] "Template"  "Treatment"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$barcode
#> [1] "Barcode" "Plate"  
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug2
#> [1] "Gnumber_2"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug_name2
#> [1] "DrugName_2"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug_moa2
#> [1] "drug_moa_2"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$concentration2
#> [1] "Concentration_2"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug3
#> [1] "Gnumber_3"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug_name3
#> [1] "DrugName_3"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$drug_moa3
#> [1] "drug_moa_3"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$concentration3
#> [1] "Concentration_3"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$data_source
#> [1] "data_source"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$replicate
#> [1] "Replicate"
#> 
#> $provenance$sources[[1]]$metadata$identifiers$normalization_type
#> [1] "normalization_type"
#> 
#> 
#> $provenance$sources[[1]]$metadata$fit_parameters
#> $provenance$sources[[1]]$metadata$fit_parameters$n_point_cutoff
#> [1] 4
#> 
#> $provenance$sources[[1]]$metadata$fit_parameters$range_conc
#> [1] 0.005 5.000
#> 
#> $provenance$sources[[1]]$metadata$fit_parameters$force_fit
#> [1] FALSE
#> 
#> $provenance$sources[[1]]$metadata$fit_parameters$pcutoff
#> [1] 0.05
#> 
#> $provenance$sources[[1]]$metadata$fit_parameters$cap
#> [1] 0.1
#> 
#> 
#> $provenance$sources[[1]]$metadata$date_processed
#> [1] "2026-11-24"
#> 
#> $provenance$sources[[1]]$metadata$versions
#> $provenance$sources[[1]]$metadata$versions$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[1]]$metadata$versions$gDRcore
#> [1] "1.13.6"
#> 
#> $provenance$sources[[1]]$metadata$versions$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> 
#> $provenance$sources[[2]]
#> $provenance$sources[[2]]$schema_version
#> [1] 2
#> 
#> $provenance$sources[[2]]$fits
#> $provenance$sources[[2]]$fits$Metrics
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_id
#> [1] "7207b9e81092"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_source
#> [1] "gDR"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$called_by
#> [1] "apply_fit"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$name
#> [1] "fit_drug_response_metrics"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$package
#> [1] "gDRutils"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$version
#> [1] "1.13.4"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$hash
#> [1] "7e2e39e86553b082"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$dependencies
#>          BumpyMatrix            checkmate            codetools 
#>             "1.21.0"              "2.3.4"             "0.2.20" 
#>           data.table               digest                  drc 
#>           "1.18.6.1"             "0.6.39"              "4.0.0" 
#>             gDRutils             jsonlite         jsonvalidate 
#>             "1.13.4"              "2.0.0"              "1.5.0" 
#> MultiAssayExperiment                  qs2            S4Vectors 
#>             "1.39.1"              "0.4.0"            "0.51.10" 
#>              stringr SummarizedExperiment 
#>              "1.6.0"             "1.43.0" 
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$info
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$info$model
#> [1] "3-parameter log-logistic Hill, upper asymptote fixed at 1 (drc::LL.3u; the solver is recorded with the fit)"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$info$description
#> [1] "Hill curve of the response against concentration, fitted per normalization type. Falls back to a constant fit when fewer than n_point_cutoff concentrations are available or, unless force_fit = TRUE, when the F-test p-value is at least pcutoff."
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fn$info$reference
#> [1] "Ritz et al. 2015, PLOS ONE, doi:10.1371/journal.pone.0146021"
#> 
#> 
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args$capping_fold
#> [1] 5
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args$range_conc
#> [1] 0.005 5.000
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args$pcutoff
#> [1] 0.05
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args$n_point_cutoff
#> [1] 4
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args$force_fit
#> [1] FALSE
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$fit_args$cap
#> [1] 0.1
#> 
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$solver
#> [1] "drc"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$input_assay
#> [1] "Averaged"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$output_assay
#> [1] "Metrics"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$slicing_cols
#> [1] "normalization_type"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$slicing_values
#> [1] "GR" "RV"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$merge
#> [1] "replace"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$run
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$run$gDRutils
#> [1] "1.13.4"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$run$input_hash
#> [1] "ecc3baafc8249050"
#> 
#> $provenance$sources[[2]]$fits$Metrics$`7207b9e81092`$run$n_rows
#> [1] 200
#> 
#> 
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps
#> $provenance$sources[[2]]$steps$create
#> $provenance$sources[[2]]$steps$create$settings
#> $provenance$sources[[2]]$steps$create$settings$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[2]]$steps$create$settings$readout
#> [1] "ReadoutValue"
#> 
#> $provenance$sources[[2]]$steps$create$settings$nested_identifiers
#> [1] "Concentration"
#> 
#> $provenance$sources[[2]]$steps$create$settings$nested_confounders
#> [1] "Barcode"
#> 
#> $provenance$sources[[2]]$steps$create$settings$override_untrt_controls
#> NULL
#> 
#> $provenance$sources[[2]]$steps$create$settings$masked
#> $provenance$sources[[2]]$steps$create$settings$masked$n_wells
#> [1] 0
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps$create$run
#> $provenance$sources[[2]]$steps$create$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[2]]$steps$create$run$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps$normalize
#> $provenance$sources[[2]]$steps$normalize$functions
#> $provenance$sources[[2]]$steps$normalize$functions$control_mean_fxn
#> $provenance$sources[[2]]$steps$normalize$functions$control_mean_fxn$name
#> [1] "control_mean_fxn"
#> 
#> $provenance$sources[[2]]$steps$normalize$functions$control_mean_fxn$package
#> [1] "gDRcore"
#> 
#> $provenance$sources[[2]]$steps$normalize$functions$control_mean_fxn$version
#> [1] "1.13.6"
#> 
#> $provenance$sources[[2]]$steps$normalize$functions$control_mean_fxn$hash
#> [1] "33fb9ece036126b7"
#> 
#> $provenance$sources[[2]]$steps$normalize$functions$control_mean_fxn$source
#> [1] "function (x) \n{\n    mean(x, trim = 0.25)\n}"
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps$normalize$settings
#> $provenance$sources[[2]]$steps$normalize$settings$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$nested_identifiers
#> [1] "Concentration"
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$nested_confounders
#> [1] "Barcode"
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$ndigit_rounding
#> [1] 4
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$control_assay
#> [1] "Controls"
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$raw_treated_assay
#> [1] "RawTreated"
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$normalized_assay
#> [1] "Normalized"
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$gr
#> $provenance$sources[[2]]$steps$normalize$settings$gr$n_pairs
#>         day0 ref_div_time         none 
#>            0          100            0 
#> 
#> $provenance$sources[[2]]$steps$normalize$settings$gr$ref_div_time_cell_lines
#>  [1] "cellline_BA" "cellline_CA" "cellline_DA" "cellline_EA" "cellline_FA"
#>  [6] "cellline_GB" "cellline_HB" "cellline_IB" "cellline_JB" "cellline_KB"
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps$normalize$run
#> $provenance$sources[[2]]$steps$normalize$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[2]]$steps$normalize$run$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps$average
#> $provenance$sources[[2]]$steps$average$functions
#> $provenance$sources[[2]]$steps$average$functions$average_FUN
#> $provenance$sources[[2]]$steps$average$functions$average_FUN$name
#> [1] "average_FUN"
#> 
#> $provenance$sources[[2]]$steps$average$functions$average_FUN$package
#> [1] "gDRcore"
#> 
#> $provenance$sources[[2]]$steps$average$functions$average_FUN$version
#> [1] "1.13.6"
#> 
#> $provenance$sources[[2]]$steps$average$functions$average_FUN$hash
#> [1] "6f45617f8192fe7c"
#> 
#> $provenance$sources[[2]]$steps$average$functions$average_FUN$dependencies
#>         BiocParallel          BumpyMatrix            checkmate 
#>             "1.47.0"             "1.21.0"              "2.3.4" 
#>           data.table                  drc        futile.logger 
#>           "1.18.6.1"              "4.0.0"              "1.4.9" 
#>              gDRcore             gDRutils             jsonlite 
#>             "1.13.6"             "1.13.4"              "2.0.0" 
#> MultiAssayExperiment                purrr            S4Vectors 
#>             "1.39.1"              "1.2.2"            "0.51.10" 
#>              stringr SummarizedExperiment 
#>              "1.6.0"             "1.43.0" 
#> 
#> 
#> 
#> $provenance$sources[[2]]$steps$average$settings
#> $provenance$sources[[2]]$steps$average$settings$data_type
#> [1] "single-agent"
#> 
#> $provenance$sources[[2]]$steps$average$settings$series_identifiers
#> [1] "Concentration"
#> 
#> $provenance$sources[[2]]$steps$average$settings$trt_keys
#> [1] "CellLineName" "clid"         "drug_moa"     "DrugName"     "Duration"    
#> [6] "Gnumber"      "Tissue"      
#> 
#> $provenance$sources[[2]]$steps$average$settings$normalized_assay
#> [1] "Normalized"
#> 
#> $provenance$sources[[2]]$steps$average$settings$averaged_assay
#> [1] "Averaged"
#> 
#> 
#> $provenance$sources[[2]]$steps$average$run
#> $provenance$sources[[2]]$steps$average$run$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[2]]$steps$average$run$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> 
#> $provenance$sources[[2]]$metadata
#> $provenance$sources[[2]]$metadata$identifiers
#> $provenance$sources[[2]]$metadata$identifiers$duration
#> [1] "Duration"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$cellline
#> [1] "clid"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$cellline_name
#> [1] "CellLineName"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$cellline_tissue
#> [1] "Tissue"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$cellline_ref_div_time
#> [1] "ReferenceDivisionTime"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$cellline_parental_identifier
#> [1] "parental_identifier"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$cellline_subtype
#> [1] "subtype"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug
#> [1] "Gnumber"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug_name
#> [1] "DrugName"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug_moa
#> [1] "drug_moa"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$untreated_tag
#> [1] "vehicle"   "untreated"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$masked_tag
#> [1] "masked"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$well_position
#> [1] "WellRow"    "WellColumn"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$concentration
#> [1] "Concentration"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$template
#> [1] "Template"  "Treatment"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$barcode
#> [1] "Barcode" "Plate"  
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug2
#> [1] "Gnumber_2"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug_name2
#> [1] "DrugName_2"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug_moa2
#> [1] "drug_moa_2"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$concentration2
#> [1] "Concentration_2"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug3
#> [1] "Gnumber_3"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug_name3
#> [1] "DrugName_3"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$drug_moa3
#> [1] "drug_moa_3"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$concentration3
#> [1] "Concentration_3"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$data_source
#> [1] "data_source"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$replicate
#> [1] "Replicate"
#> 
#> $provenance$sources[[2]]$metadata$identifiers$normalization_type
#> [1] "normalization_type"
#> 
#> 
#> $provenance$sources[[2]]$metadata$fit_parameters
#> $provenance$sources[[2]]$metadata$fit_parameters$n_point_cutoff
#> [1] 4
#> 
#> $provenance$sources[[2]]$metadata$fit_parameters$range_conc
#> [1] 0.005 5.000
#> 
#> $provenance$sources[[2]]$metadata$fit_parameters$force_fit
#> [1] FALSE
#> 
#> $provenance$sources[[2]]$metadata$fit_parameters$pcutoff
#> [1] 0.05
#> 
#> $provenance$sources[[2]]$metadata$fit_parameters$cap
#> [1] 0.1
#> 
#> 
#> $provenance$sources[[2]]$metadata$date_processed
#> [1] "2026-11-24"
#> 
#> $provenance$sources[[2]]$metadata$versions
#> $provenance$sources[[2]]$metadata$versions$R
#> [1] "4.6.2"
#> 
#> $provenance$sources[[2]]$metadata$versions$gDRcore
#> [1] "1.13.6"
#> 
#> $provenance$sources[[2]]$metadata$versions$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
#> 
#> 
#> 
#> $fit_parameters
#> NULL
#> 
#> $.internal
#> $.internal$date_processed
#> [1] "2026-11-24"
#> 
#> $.internal$versions
#> $.internal$versions$R
#> [1] "4.6.2"
#> 
#> $.internal$versions$gDRcore
#> [1] "1.13.6"
#> 
#> $.internal$versions$gDRutils
#> [1] "1.13.4"
#> 
#> 
#> 
```
