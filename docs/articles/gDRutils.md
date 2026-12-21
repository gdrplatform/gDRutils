# gDRutils

``` r
library(gDRutils)
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'
suppressPackageStartupMessages(library(MultiAssayExperiment))
```

## Overview

`gDRutils` is part of the `gDR` suite. This package provides a bunch of
tools for, among others:

- data manipulation, especially output of the `gDRcore` package
  (`MultiAssayExperiments` and `SummarizedExperiment`),
- data extraction,
- managing identifiers used for creating `gDR` experiments,
- data validation.

## Use cases

### Data manipulation

The basic output of `gDRcore` package is the `MultiAssayExperiment`
object. Function `MAEpply` allows for the data manipulation of this
object, and can be used in a similar way as a basic function `lapply`.

``` r
mae <- get_synthetic_data("finalMAE_combo_matrix_small")
MAEpply(mae, dim)
#> $combination
#> [1] 6 2
#> 
#> $`single-agent`
#> [1] 5 2
```

``` r
MAEpply(mae, rowData)
#> $combination
#> DataFrame with 6 rows and 7 columns
#>                                                    Gnumber    DrugName
#>                                                <character> <character>
#> G00004_drug_004_moa_A_G00021_drug_021_moa_D_72      G00004    drug_004
#> G00004_drug_004_moa_A_G00026_drug_026_moa_E_72      G00004    drug_004
#> G00005_drug_005_moa_A_G00021_drug_021_moa_D_72      G00005    drug_005
#> G00005_drug_005_moa_A_G00026_drug_026_moa_E_72      G00005    drug_005
#> G00006_drug_006_moa_A_G00021_drug_021_moa_D_72      G00006    drug_006
#> G00006_drug_006_moa_A_G00026_drug_026_moa_E_72      G00006    drug_006
#>                                                   drug_moa   Gnumber_2
#>                                                <character> <character>
#> G00004_drug_004_moa_A_G00021_drug_021_moa_D_72       moa_A      G00021
#> G00004_drug_004_moa_A_G00026_drug_026_moa_E_72       moa_A      G00026
#> G00005_drug_005_moa_A_G00021_drug_021_moa_D_72       moa_A      G00021
#> G00005_drug_005_moa_A_G00026_drug_026_moa_E_72       moa_A      G00026
#> G00006_drug_006_moa_A_G00021_drug_021_moa_D_72       moa_A      G00021
#> G00006_drug_006_moa_A_G00026_drug_026_moa_E_72       moa_A      G00026
#>                                                 DrugName_2  drug_moa_2
#>                                                <character> <character>
#> G00004_drug_004_moa_A_G00021_drug_021_moa_D_72    drug_021       moa_D
#> G00004_drug_004_moa_A_G00026_drug_026_moa_E_72    drug_026       moa_E
#> G00005_drug_005_moa_A_G00021_drug_021_moa_D_72    drug_021       moa_D
#> G00005_drug_005_moa_A_G00026_drug_026_moa_E_72    drug_026       moa_E
#> G00006_drug_006_moa_A_G00021_drug_021_moa_D_72    drug_021       moa_D
#> G00006_drug_006_moa_A_G00026_drug_026_moa_E_72    drug_026       moa_E
#>                                                 Duration
#>                                                <numeric>
#> G00004_drug_004_moa_A_G00021_drug_021_moa_D_72        72
#> G00004_drug_004_moa_A_G00026_drug_026_moa_E_72        72
#> G00005_drug_005_moa_A_G00021_drug_021_moa_D_72        72
#> G00005_drug_005_moa_A_G00026_drug_026_moa_E_72        72
#> G00006_drug_006_moa_A_G00021_drug_021_moa_D_72        72
#> G00006_drug_006_moa_A_G00026_drug_026_moa_E_72        72
#> 
#> $`single-agent`
#> DataFrame with 5 rows and 4 columns
#>                              Gnumber    DrugName    drug_moa  Duration
#>                          <character> <character> <character> <numeric>
#> G00004_drug_004_moa_A_72      G00004    drug_004       moa_A        72
#> G00005_drug_005_moa_A_72      G00005    drug_005       moa_A        72
#> G00006_drug_006_moa_A_72      G00006    drug_006       moa_A        72
#> G00021_drug_021_moa_D_72      G00021    drug_021       moa_D        72
#> G00026_drug_026_moa_E_72      G00026    drug_026       moa_E        72
```

This function allows also for extraction of unified data across all the
`SummarizedExperiment`s inside `MultiAssayExperiment`, e.g.

``` r
MAEpply(mae, rowData, unify = TRUE)
#>     Gnumber DrugName drug_moa Gnumber_2 DrugName_2 drug_moa_2 Duration
#>      <char>   <char>   <char>    <char>     <char>     <char>    <num>
#>  1:  G00004 drug_004    moa_A    G00021   drug_021      moa_D       72
#>  2:  G00004 drug_004    moa_A    G00026   drug_026      moa_E       72
#>  3:  G00005 drug_005    moa_A    G00021   drug_021      moa_D       72
#>  4:  G00005 drug_005    moa_A    G00026   drug_026      moa_E       72
#>  5:  G00006 drug_006    moa_A    G00021   drug_021      moa_D       72
#>  6:  G00006 drug_006    moa_A    G00026   drug_026      moa_E       72
#>  7:  G00004 drug_004    moa_A      <NA>       <NA>       <NA>       72
#>  8:  G00005 drug_005    moa_A      <NA>       <NA>       <NA>       72
#>  9:  G00006 drug_006    moa_A      <NA>       <NA>       <NA>       72
#> 10:  G00021 drug_021    moa_D      <NA>       <NA>       <NA>       72
#> 11:  G00026 drug_026    moa_E      <NA>       <NA>       <NA>       72
```

### Data extraction

All the metrics data are stored inside `assays` of
`SummarizedExperiment`. For the downstream analyses we provide tools
allowing for the extraction of the data into user-friendly `data.table`
style.

There is a function working on the `MultiAssayExperiment` object as well
as a set of functions working on the `SummarizedExperiment` object:

- convert_mae_assay_to_dt
- convert_se_assay_to_dt
- convert_se_assay_to_custom_dt
- convert_combo_data_to_dt

``` r
mdt <- convert_mae_assay_to_dt(mae, "Metrics")
#> Loading required namespace: BumpyMatrix
head(mdt, 3)
#>                                               rId
#>                                            <char>
#> 1: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#> 2: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#> 3: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>                                cId normalization_type     x_mean    x_AOC
#>                             <char>             <char>      <num>    <num>
#> 1: CL00016_cellline_GB_tissue_y_46                 GR -0.3239721 1.323972
#> 2: CL00016_cellline_GB_tissue_y_46                 GR -0.3239951 1.323995
#> 3: CL00016_cellline_GB_tissue_y_46                 GR -0.3241008 1.324101
#>    x_AOC_range   x_max x_sd_avg N_conc maxlog10Concentration        ec50
#>          <num>   <num>    <num>  <int>                 <num>       <num>
#> 1:    1.560777 -0.6017        0      8             0.4996871 0.003897696
#> 2:    1.560803 -0.6017        0      8             0.4996871 0.003898184
#> 3:    1.560844 -0.6017        0      8             0.4996871 0.003897902
#>           xc50        h        r2          rss      p_value       x_0
#>          <num>    <num>     <num>        <num>        <num>     <num>
#> 1: 0.002860973 2.554927 0.9999899 2.573372e-05 1.030797e-15 0.9999985
#> 2: 0.002860950 2.554160 0.9999898 2.595716e-05 1.057882e-15 0.9999716
#> 3: 0.002859941 2.555144 0.9999901 2.527820e-05 9.787955e-16 0.9994611
#>         x_inf               fit_type fit_message fit_source cotrt_value ratio
#>         <num>                 <char>      <char>     <char>       <num> <num>
#> 1: -0.6017432 DRC3pHillFitModelFixS0                    gDR     0.00100    NA
#> 2: -0.6017978 DRC3pHillFitModelFixS0                    gDR     0.00316    NA
#> 3: -0.6017974 DRC3pHillFitModelFixS0                    gDR     0.01000    NA
#>    dilution_drug Gnumber DrugName drug_moa Gnumber_2 DrugName_2 drug_moa_2
#>           <char>  <char>   <char>   <char>    <char>     <char>     <char>
#> 1:        drug_1  G00004 drug_004    moa_A    G00021   drug_021      moa_D
#> 2:        drug_1  G00004 drug_004    moa_A    G00021   drug_021      moa_D
#> 3:        drug_1  G00004 drug_004    moa_A    G00021   drug_021      moa_D
#>    Duration    clid CellLineName   Tissue ReferenceDivisionTime fit_id
#>       <num>  <char>       <char>   <char>                 <num> <char>
#> 1:       72 CL00016  cellline_GB tissue_y                    46   <NA>
#> 2:       72 CL00016  cellline_GB tissue_y                    46   <NA>
#> 3:       72 CL00016  cellline_GB tissue_y                    46   <NA>
```

or alternatively for `SummarizedExperiment` object:

``` r
se <- mae[[1]]
sdt <- convert_se_assay_to_dt(se, "Metrics")
head(sdt, 3)
#>                                               rId
#>                                            <char>
#> 1: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#> 2: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#> 3: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>                                cId normalization_type     x_mean    x_AOC
#>                             <char>             <char>      <num>    <num>
#> 1: CL00016_cellline_GB_tissue_y_46                 GR -0.3239721 1.323972
#> 2: CL00016_cellline_GB_tissue_y_46                 GR -0.3239951 1.323995
#> 3: CL00016_cellline_GB_tissue_y_46                 GR -0.3241008 1.324101
#>    x_AOC_range   x_max x_sd_avg N_conc maxlog10Concentration        ec50
#>          <num>   <num>    <num>  <int>                 <num>       <num>
#> 1:    1.560777 -0.6017        0      8             0.4996871 0.003897696
#> 2:    1.560803 -0.6017        0      8             0.4996871 0.003898184
#> 3:    1.560844 -0.6017        0      8             0.4996871 0.003897902
#>           xc50        h        r2          rss      p_value       x_0
#>          <num>    <num>     <num>        <num>        <num>     <num>
#> 1: 0.002860973 2.554927 0.9999899 2.573372e-05 1.030797e-15 0.9999985
#> 2: 0.002860950 2.554160 0.9999898 2.595716e-05 1.057882e-15 0.9999716
#> 3: 0.002859941 2.555144 0.9999901 2.527820e-05 9.787955e-16 0.9994611
#>         x_inf               fit_type fit_message fit_source cotrt_value ratio
#>         <num>                 <char>      <char>     <char>       <num> <num>
#> 1: -0.6017432 DRC3pHillFitModelFixS0                    gDR     0.00100    NA
#> 2: -0.6017978 DRC3pHillFitModelFixS0                    gDR     0.00316    NA
#> 3: -0.6017974 DRC3pHillFitModelFixS0                    gDR     0.01000    NA
#>    dilution_drug Gnumber DrugName drug_moa Gnumber_2 DrugName_2 drug_moa_2
#>           <char>  <char>   <char>   <char>    <char>     <char>     <char>
#> 1:        drug_1  G00004 drug_004    moa_A    G00021   drug_021      moa_D
#> 2:        drug_1  G00004 drug_004    moa_A    G00021   drug_021      moa_D
#> 3:        drug_1  G00004 drug_004    moa_A    G00021   drug_021      moa_D
#>    Duration    clid CellLineName   Tissue ReferenceDivisionTime
#>       <num>  <char>       <char>   <char>                 <num>
#> 1:       72 CL00016  cellline_GB tissue_y                    46
#> 2:       72 CL00016  cellline_GB tissue_y                    46
#> 3:       72 CL00016  cellline_GB tissue_y                    46
```

### Managing gDR identifiers

#### Overview

In `gDR` we require standard identifiers that should be visible in the
input data, such as e.g. `Gnumber`, `CLID`, `Concentration`. However,
user can define their own custom identifiers.

To display gDR default identifier they can use `get_env_identifiers`
function:

``` r
get_env_identifiers()
#> $duration
#> [1] "Duration"
#> 
#> $cellline
#> [1] "clid"
#> 
#> $cellline_name
#> [1] "CellLineName"
#> 
#> $cellline_tissue
#> [1] "Tissue"
#> 
#> $cellline_ref_div_time
#> [1] "ReferenceDivisionTime"
#> 
#> $cellline_parental_identifier
#> [1] "parental_identifier"
#> 
#> $cellline_subtype
#> [1] "subtype"
#> 
#> $drug
#> [1] "Gnumber"
#> 
#> $drug_name
#> [1] "DrugName"
#> 
#> $drug_moa
#> [1] "drug_moa"
#> 
#> $untreated_tag
#> [1] "vehicle"   "untreated"
#> 
#> $masked_tag
#> [1] "masked"
#> 
#> $well_position
#> [1] "WellRow"    "WellColumn"
#> 
#> $concentration
#> [1] "Concentration"
#> 
#> $template
#> [1] "Template"  "Treatment"
#> 
#> $barcode
#> [1] "Barcode" "Plate"  
#> 
#> $drug2
#> [1] "Gnumber_2"
#> 
#> $drug_name2
#> [1] "DrugName_2"
#> 
#> $drug_moa2
#> [1] "drug_moa_2"
#> 
#> $concentration2
#> [1] "Concentration_2"
#> 
#> $drug3
#> [1] "Gnumber_3"
#> 
#> $drug_name3
#> [1] "DrugName_3"
#> 
#> $drug_moa3
#> [1] "drug_moa_3"
#> 
#> $concentration3
#> [1] "Concentration_3"
#> 
#> $data_source
#> [1] "data_source"
#> 
#> $replicate
#> [1] "Replicate"
#> 
#> $normalization_type
#> [1] "normalization_type"
```

To change any of these identifiers user can use `set_env_identifier`,
e.g.

``` r
set_env_identifier("concentration", "Dose")
```

and confirm, by displaying:

``` r
get_env_identifiers("concentration")
#> [1] "Dose"
```

To restore default identifiers user can use `reset_env_identifiers`.

``` r
reset_env_identifiers()
```

``` r
get_env_identifiers("concentration")
#> [1] "Concentration"
```

#### Validating identifiers

The `validate_identifiers` function checks if the specified identifier
values exist in the data and (if needed) tries to modify them to pass
validation.

``` r
# Example data.table
dt <- data.table::data.table(
  Barcode = c("A1", "A2", "A3"),
  Duration = c(24, 48, 72),
  Template = c("T1", "T2", "T3"),
  clid = c("C1", "C2", "C3")
)

# Validate identifiers
validated_identifiers <- validate_identifiers(
  dt,
  req_ids = c("barcode", "duration", "template", "cellline")
)

print(validated_identifiers)
#> $duration
#> [1] "Duration"
#> 
#> $cellline
#> [1] "clid"
#> 
#> $cellline_name
#> [1] "CellLineName"
#> 
#> $cellline_tissue
#> [1] "Tissue"
#> 
#> $cellline_ref_div_time
#> [1] "ReferenceDivisionTime"
#> 
#> $cellline_parental_identifier
#> [1] "parental_identifier"
#> 
#> $cellline_subtype
#> [1] "subtype"
#> 
#> $drug
#> [1] "Gnumber"
#> 
#> $drug_name
#> [1] "DrugName"
#> 
#> $drug_moa
#> [1] "drug_moa"
#> 
#> $untreated_tag
#> [1] "vehicle"   "untreated"
#> 
#> $masked_tag
#> [1] "masked"
#> 
#> $well_position
#> [1] "WellRow"    "WellColumn"
#> 
#> $concentration
#> [1] "Concentration"
#> 
#> $template
#> [1] "Template"
#> 
#> $barcode
#> [1] "Barcode"
#> 
#> $drug2
#> [1] "Gnumber_2"
#> 
#> $drug_name2
#> [1] "DrugName_2"
#> 
#> $drug_moa2
#> [1] "drug_moa_2"
#> 
#> $concentration2
#> [1] "Concentration_2"
#> 
#> $drug3
#> [1] "Gnumber_3"
#> 
#> $drug_name3
#> [1] "DrugName_3"
#> 
#> $drug_moa3
#> [1] "drug_moa_3"
#> 
#> $concentration3
#> [1] "Concentration_3"
#> 
#> $data_source
#> [1] "data_source"
#> 
#> $replicate
#> [1] "Replicate"
#> 
#> $normalization_type
#> [1] "normalization_type"
```

In detail, `validate_identifiers` wraps the following steps:

- modify identifier values to reflect the data, handling many-to-one
  mappings via the `.modify_polymapped_identifiers` function
- ensure that all required identifiers are present in the data via the
  `.check_required_identifiers` function
- check for polymapped identifiers in the data via the
  `.check_polymapped_identifiers` function

#### Prettifying identifiers

Prettifying identifiers means making them more user-friendly and
human-readable and is handled by the `prettify_flat_metrics` function.
Please see [the relevant section](#prettifying) for more details.

``` r
# Example of prettifying identifiers
x <- c("CellLineName", "Tissue", "Concentration_2")
prettified_names <- prettify_flat_metrics(x, human_readable = TRUE)
print(prettified_names)
#> [1] "Cell Line Name"  "Tissue"          "Concentration 2"
```

### Data validation

Applied custom changes in the gDR output can disrupt internal functions
operation. Custom changes can be validated using `validate_MAE`

``` r
validate_MAE(mae)
```

or `validate_SE`.

``` r
validate_SE(se)
```

``` r
assay(se, "Normalized") <- NULL
validate_SE(se)
#> Error:
#> ! The SE lacks the assay(s) 'Normalized' that an SE without a data_type requires. Its assays: 'RawTreated', 'Controls', 'Averaged', 'Metrics', 'excess', 'isobolograms', 'all_iso_points', 'scores'
```

There is also a group of functions to validate data used in the gDR
application:

- is_combo_data
- has_single_codrug_data
- has_valid_codrug_data
- get_additional_variables

### Prettifying

Prettifying involves transforming data into a more descriptive and
human-readable version. This is particularly useful for front-end
applications where user-friendly names are preferred over technical or
abbreviated terms.

In gdrplatform there are two entities that can be prettified:

- colnames of data.tables
- assay names

#### Colnames of data.table(s)

One can prettify the columns of the data.table(s) with a single function
called `prettify_flat_metrics`.

    dt <- get_testdata()[["raw_data"]]
    colnames(dt)
    prettify_flat_metrics(colnames(dt), human_readable = TRUE)

The `prettify_flat_metrics` function is in fact a wrapper for the
following actions:

- conversion of the normalization-specific metric names via the
  `.convert_norm_specific_metrics` function
- moving the GDS source info to the end of the column name via the
  `.prettify_GDS_columns`
- prettifying the metadata columns via the `.prettify_metadata_columns`
  function
- prettifying the metric columns via the `.prettify_metric_columns`
  function
- prettifying the co-treatment column names. via the
  `.prettify_cotreatment_columns`
- minor corrections (removal of ‘gDR’ and “\_” prefixes, removal of
  spaces at the end/beginning, other)

In case of data.table(s) with combo excess and score assays some of the
columns are prettified with the dedicated helper functions instead of
using `prettify_flat_metrics`:

- get_combo_excess_field_names()
- get_combo_score_field_names()

These helpers depend on the DATA_COMBO_INFO_TBL, (gDRutils) internal
data.table.

#### Assay names

The function `get_assay_names` is the primary solution for obtaining
prettified versions of the assay names. It wraps the
`get_env_assay_names` function, which reads a table that gDRutils builds
from the records of the experiment-type registry, so that the names are
those the pipeline writes.

There are some functions that wrap the `get_assay_names` function for
combo data:

- get_combo_assay_names
- get_combo_score_assay_names
- get_combo_base_assay_names

## SessionInfo

``` r
sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] MultiAssayExperiment_1.41.2 SummarizedExperiment_1.45.0
#>  [3] Biobase_2.75.1              GenomicRanges_1.67.0       
#>  [5] Seqinfo_1.5.0               IRanges_2.49.0             
#>  [7] S4Vectors_0.53.1            BiocGenerics_0.61.1        
#>  [9] generics_0.1.4              MatrixGenerics_1.27.0      
#> [11] matrixStats_1.6.0           gDRutils_1.13.40           
#> [13] BiocStyle_2.43.1           
#> 
#> loaded via a namespace (and not attached):
#>  [1] sass_0.5.0          SparseArray_1.15.0  stringi_1.8.9      
#>  [4] lattice_0.23-1      magrittr_2.0.5      digest_0.6.39      
#>  [7] evaluate_1.0.5      grid_4.6.2          bookdown_0.48      
#> [10] fastmap_1.2.0       qs2_0.5.0           jsonlite_2.0.0     
#> [13] Matrix_1.7-6        charport_0.3.0      backports_1.5.1    
#> [16] BiocManager_1.30.28 textshaping_1.1.0   jquerylib_0.1.4    
#> [19] abind_1.4-8         cli_3.6.6           rlang_1.3.0        
#> [22] XVector_0.55.0      cachem_1.1.0        DelayedArray_0.41.0
#> [25] yaml_2.3.12         otel_0.3.0          S4Arrays_1.15.5    
#> [28] tools_4.6.2         checkmate_2.3.4     vctrs_0.7.4        
#> [31] R6_2.6.1            lifecycle_1.0.5     stringr_1.6.0      
#> [34] fs_2.1.0            BumpyMatrix_1.23.0  ragg_1.6.0         
#> [37] desc_1.4.3          pillar_1.11.1       pkgdown_2.2.1      
#> [40] RcppParallel_6.2.2  bslib_0.12.0        glue_1.8.1         
#> [43] data.table_1.18.6.1 Rcpp_1.1.2          systemfonts_1.3.6  
#> [46] xfun_0.64           knitr_1.52          htmltools_0.5.9    
#> [49] rmarkdown_2.32      compiler_4.6.2
```
