# convert combo assays from SummarizedExperiments to the list of data.tables

convert combo assays from SummarizedExperiments to the list of
data.tables

## Usage

``` r
convert_combo_data_to_dt(
  se,
  c_assays = get_combo_assay_names(),
  normalization_type = get_experiment_normalizations("combination"),
  prettify = TRUE
)
```

## Arguments

- se:

  `SummarizedExperiment` object with dose-response data

- c_assays:

  charvec of combo assays to be used

- normalization_type:

  charvec of normalization_types expected in the data

- prettify:

  boolean flag indicating whether or not to prettify the colnames of the
  returned data

## Value

list of data.table(s) with combo data

## Author

Arkadiusz Gładki <arkadiusz.gladki@contractors.roche.com>

## Examples

``` r
mae <- get_synthetic_data("finalMAE_combo_matrix_small.qs2")
convert_combo_data_to_dt(mae[[1]])
#> $excess
#>                                                 r Id
#>                                               <char>
#>    1: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>    2: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>    3: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>    4: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>    5: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>   ---                                               
#> 1940: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 1941: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 1942: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 1943: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 1944: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#>                                  c Id Concentration Concentration 2    Smooth
#>                                <char>         <num>           <num>     <num>
#>    1: CL00016_cellline_GB_tissue_y_46          0.00         0.00000 1.0000000
#>    2: CL00016_cellline_GB_tissue_y_46          0.00         0.00100 0.9999985
#>    3: CL00016_cellline_GB_tissue_y_46          0.00         0.00316 0.9999716
#>    4: CL00016_cellline_GB_tissue_y_46          0.00         0.01000 0.9994611
#>    5: CL00016_cellline_GB_tissue_y_46          0.00         0.03160 0.9899997
#>   ---                                                                        
#> 1940: CL00017_cellline_HB_tissue_y_50          3.16         0.03160 0.3685866
#> 1941: CL00017_cellline_HB_tissue_y_50          3.16         0.10000 0.3576325
#> 1942: CL00017_cellline_HB_tissue_y_50          3.16         0.31600 0.3468336
#> 1943: CL00017_cellline_HB_tissue_y_50          3.16         1.00000 0.2592936
#> 1944: CL00017_cellline_HB_tissue_y_50          3.16         3.16000 0.1645535
#>       Normalization Type  HSA Excess  Bliss Excess Gnumber Drug Name Drug MOA
#>                   <char>       <num>         <num>  <char>    <char>   <char>
#>    1:                 GR          NA            NA  G00004  drug_004    moa_A
#>    2:                 GR          NA            NA  G00004  drug_004    moa_A
#>    3:                 GR          NA            NA  G00004  drug_004    moa_A
#>    4:                 GR          NA            NA  G00004  drug_004    moa_A
#>    5:                 GR          NA            NA  G00004  drug_004    moa_A
#>   ---                                                                        
#> 1940:                 RV 0.000376892  6.776887e-06  G00006  drug_006    moa_A
#> 1941:                 RV 0.011331000  8.037340e-03  G00006  drug_006    moa_A
#> 1942:                 RV 0.022129929 -4.690691e-03  G00006  drug_006    moa_A
#> 1943:                 RV 0.109669910 -2.179248e-02  G00006  drug_006    moa_A
#> 1944:                 RV 0.204410024 -2.755715e-02  G00006  drug_006    moa_A
#>       Gnumber 2 Drug Name 2 Drug MOA 2 Duration    Clid Cell Line Name   Tissue
#>          <char>      <char>     <char>    <num>  <char>         <char>   <char>
#>    1:    G00021    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>    2:    G00021    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>    3:    G00021    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>    4:    G00021    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>    5:    G00021    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>   ---                                                                          
#> 1940:    G00026    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 1941:    G00026    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 1942:    G00026    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 1943:    G00026    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 1944:    G00026    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#>       Reference Division Time
#>                         <num>
#>    1:                      46
#>    2:                      46
#>    3:                      46
#>    4:                      46
#>    5:                      46
#>   ---                        
#> 1940:                      50
#> 1941:                      50
#> 1942:                      50
#> 1943:                      50
#> 1944:                      50
#> 
#> $scores
#>                                               r Id
#>                                             <char>
#>  1: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>  2: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>  3: G00004_drug_004_moa_A_G00026_drug_026_moa_E_72
#>  4: G00004_drug_004_moa_A_G00026_drug_026_moa_E_72
#>  5: G00005_drug_005_moa_A_G00021_drug_021_moa_D_72
#>  6: G00005_drug_005_moa_A_G00021_drug_021_moa_D_72
#>  7: G00005_drug_005_moa_A_G00026_drug_026_moa_E_72
#>  8: G00005_drug_005_moa_A_G00026_drug_026_moa_E_72
#>  9: G00006_drug_006_moa_A_G00021_drug_021_moa_D_72
#> 10: G00006_drug_006_moa_A_G00021_drug_021_moa_D_72
#> 11: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 12: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 13: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#> 14: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#> 15: G00004_drug_004_moa_A_G00026_drug_026_moa_E_72
#> 16: G00004_drug_004_moa_A_G00026_drug_026_moa_E_72
#> 17: G00005_drug_005_moa_A_G00021_drug_021_moa_D_72
#> 18: G00005_drug_005_moa_A_G00021_drug_021_moa_D_72
#> 19: G00005_drug_005_moa_A_G00026_drug_026_moa_E_72
#> 20: G00005_drug_005_moa_A_G00026_drug_026_moa_E_72
#> 21: G00006_drug_006_moa_A_G00021_drug_021_moa_D_72
#> 22: G00006_drug_006_moa_A_G00021_drug_021_moa_D_72
#> 23: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 24: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#>                                               r Id
#>                                             <char>
#>                                c Id Normalization Type Fit Source Bliss Score
#>                              <char>             <char>     <char>       <num>
#>  1: CL00016_cellline_GB_tissue_y_46                 GR        gDR 0.141364063
#>  2: CL00016_cellline_GB_tissue_y_46                 RV        gDR 0.002934060
#>  3: CL00016_cellline_GB_tissue_y_46                 GR        gDR 0.146465706
#>  4: CL00016_cellline_GB_tissue_y_46                 RV        gDR 0.002776446
#>  5: CL00016_cellline_GB_tissue_y_46                 GR        gDR 0.154580123
#>  6: CL00016_cellline_GB_tissue_y_46                 RV        gDR 0.003363702
#>  7: CL00016_cellline_GB_tissue_y_46                 GR        gDR 0.152488088
#>  8: CL00016_cellline_GB_tissue_y_46                 RV        gDR 0.002963969
#>  9: CL00016_cellline_GB_tissue_y_46                 GR        gDR 0.119963241
#> 10: CL00016_cellline_GB_tissue_y_46                 RV        gDR 0.001752382
#> 11: CL00016_cellline_GB_tissue_y_46                 GR        gDR 0.105900071
#> 12: CL00016_cellline_GB_tissue_y_46                 RV        gDR 0.001428156
#> 13: CL00017_cellline_HB_tissue_y_50                 GR        gDR 0.188477163
#> 14: CL00017_cellline_HB_tissue_y_50                 RV        gDR 0.002995962
#> 15: CL00017_cellline_HB_tissue_y_50                 GR        gDR 0.208172945
#> 16: CL00017_cellline_HB_tissue_y_50                 RV        gDR 0.003623332
#> 17: CL00017_cellline_HB_tissue_y_50                 GR        gDR 0.216103309
#> 18: CL00017_cellline_HB_tissue_y_50                 RV        gDR 0.003830895
#> 19: CL00017_cellline_HB_tissue_y_50                 GR        gDR 0.230998492
#> 20: CL00017_cellline_HB_tissue_y_50                 RV        gDR 0.003430705
#> 21: CL00017_cellline_HB_tissue_y_50                 GR        gDR 0.328277830
#> 22: CL00017_cellline_HB_tissue_y_50                 RV        gDR 0.010009288
#> 23: CL00017_cellline_HB_tissue_y_50                 GR        gDR 0.415392479
#> 24: CL00017_cellline_HB_tissue_y_50                 RV        gDR 0.013797287
#>                                c Id Normalization Type Fit Source Bliss Score
#>                              <char>             <char>     <char>       <num>
#>      HSA Score   CIScore 50   CIScore 80 Gnumber Drug Name Drug MOA Gnumber 2
#>          <num>        <num>        <num>  <char>    <char>   <char>    <char>
#>  1: 0.22049422  0.004444225 -0.388592552  G00004  drug_004    moa_A    G00021
#>  2: 0.11699892 -0.383854617 -0.193288887  G00004  drug_004    moa_A    G00021
#>  3: 0.16964691  0.052313216  0.026602329  G00004  drug_004    moa_A    G00026
#>  4: 0.06843564  0.041984284  0.009093590  G00004  drug_004    moa_A    G00026
#>  5: 0.20834980 -0.094432812 -0.285988846  G00005  drug_005    moa_A    G00021
#>  6: 0.10378689 -0.470087489 -0.213041012  G00005  drug_005    moa_A    G00021
#>  7: 0.18208637 -0.055877498  0.073845658  G00005  drug_005    moa_A    G00026
#>  8: 0.07507622 -0.095884347 -0.005958687  G00005  drug_005    moa_A    G00026
#>  9: 0.19887617 -0.064160186 -0.270054413  G00006  drug_006    moa_A    G00021
#> 10: 0.10961622 -0.470365346 -0.173397320  G00006  drug_006    moa_A    G00021
#> 11: 0.13012208  0.037998872  0.035593829  G00006  drug_006    moa_A    G00026
#> 12: 0.05275206  0.035771324  0.023738583  G00006  drug_006    moa_A    G00026
#> 13: 0.26484821  0.071175879 -0.476495705  G00004  drug_004    moa_A    G00021
#> 14: 0.13247806 -0.511792239 -0.283118664  G00004  drug_004    moa_A    G00021
#> 15: 0.22603439  0.045003505  0.045164328  G00004  drug_004    moa_A    G00026
#> 16: 0.08984027  0.029379747 -0.188766955  G00004  drug_004    moa_A    G00026
#> 17: 0.23444592  0.077971553 -0.615999684  G00005  drug_005    moa_A    G00021
#> 18: 0.11078332 -0.685444042 -0.321130008  G00005  drug_005    moa_A    G00021
#> 19: 0.23580838  0.047023977  0.040848759  G00005  drug_005    moa_A    G00026
#> 20: 0.09653364  0.041826113 -0.228306972  G00005  drug_005    moa_A    G00026
#> 21: 0.33929671  0.085304432 -0.946510494  G00006  drug_006    moa_A    G00021
#> 22: 0.17164117 -0.929876465 -5.016060467  G00006  drug_006    moa_A    G00021
#> 23: 0.41884945  0.119358777  0.030468284  G00006  drug_006    moa_A    G00026
#> 24: 0.19917553  0.041374976 -2.677951559  G00006  drug_006    moa_A    G00026
#>      HSA Score   CIScore 50   CIScore 80 Gnumber Drug Name Drug MOA Gnumber 2
#>          <num>        <num>        <num>  <char>    <char>   <char>    <char>
#>     Drug Name 2 Drug MOA 2 Duration    Clid Cell Line Name   Tissue
#>          <char>     <char>    <num>  <char>         <char>   <char>
#>  1:    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>  2:    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>  3:    drug_026      moa_E       72 CL00016    cellline_GB tissue_y
#>  4:    drug_026      moa_E       72 CL00016    cellline_GB tissue_y
#>  5:    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>  6:    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#>  7:    drug_026      moa_E       72 CL00016    cellline_GB tissue_y
#>  8:    drug_026      moa_E       72 CL00016    cellline_GB tissue_y
#>  9:    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#> 10:    drug_021      moa_D       72 CL00016    cellline_GB tissue_y
#> 11:    drug_026      moa_E       72 CL00016    cellline_GB tissue_y
#> 12:    drug_026      moa_E       72 CL00016    cellline_GB tissue_y
#> 13:    drug_021      moa_D       72 CL00017    cellline_HB tissue_y
#> 14:    drug_021      moa_D       72 CL00017    cellline_HB tissue_y
#> 15:    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 16:    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 17:    drug_021      moa_D       72 CL00017    cellline_HB tissue_y
#> 18:    drug_021      moa_D       72 CL00017    cellline_HB tissue_y
#> 19:    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 20:    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 21:    drug_021      moa_D       72 CL00017    cellline_HB tissue_y
#> 22:    drug_021      moa_D       72 CL00017    cellline_HB tissue_y
#> 23:    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#> 24:    drug_026      moa_E       72 CL00017    cellline_HB tissue_y
#>     Drug Name 2 Drug MOA 2 Duration    Clid Cell Line Name   Tissue
#>          <char>     <char>    <num>  <char>         <char>   <char>
#>     Reference Division Time
#>                       <num>
#>  1:                      46
#>  2:                      46
#>  3:                      46
#>  4:                      46
#>  5:                      46
#>  6:                      46
#>  7:                      46
#>  8:                      46
#>  9:                      46
#> 10:                      46
#> 11:                      46
#> 12:                      46
#> 13:                      50
#> 14:                      50
#> 15:                      50
#> 16:                      50
#> 17:                      50
#> 18:                      50
#> 19:                      50
#> 20:                      50
#> 21:                      50
#> 22:                      50
#> 23:                      50
#> 24:                      50
#>     Reference Division Time
#>                       <num>
#> 
#> $isobolograms
#>                                                  r Id
#>                                                <char>
#>     1: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>     2: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>     3: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>     4: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>     5: G00004_drug_004_moa_A_G00021_drug_021_moa_D_72
#>    ---                                               
#> 13958: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 13959: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 13960: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 13961: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#> 13962: G00006_drug_006_moa_A_G00026_drug_026_moa_E_72
#>                                   c Id      Pos x     Pos y  Pos x Ref
#>                                 <char>      <num>     <num>      <num>
#>     1: CL00016_cellline_GB_tissue_y_46 -3.6757783 -2.193591 -3.6757783
#>     2: CL00016_cellline_GB_tissue_y_46 -3.1646669 -2.193632 -3.1646556
#>     3: CL00016_cellline_GB_tissue_y_46 -3.0232447 -2.193631 -3.0232457
#>     4: CL00016_cellline_GB_tissue_y_46 -2.8791669 -2.190975 -2.8818402
#>     5: CL00016_cellline_GB_tissue_y_46 -2.7347523 -2.187982 -2.7404408
#>    ---                                                                
#> 13958: CL00017_cellline_HB_tissue_y_50 -0.2300306 -2.783017 -0.2919400
#> 13959: CL00017_cellline_HB_tissue_y_50 -0.2252581 -2.919666 -0.2725713
#> 13960: CL00017_cellline_HB_tissue_y_50 -0.2217339 -3.057563 -0.2580284
#> 13961: CL00017_cellline_HB_tissue_y_50 -0.2194582 -3.196709 -0.2472161
#> 13962: CL00017_cellline_HB_tissue_y_50 -0.2177990 -3.675778 -0.2177990
#>        Pos y Ref Log10 Ratio Conc     Log2 CI Iso Level     CI 100x
#>            <num>            <num>       <num>    <char>       <num>
#>     1: -2.193591       -1.0480645 0.000000000     -0.25 -0.21355528
#>     2: -2.193621       -0.6866251 0.002211516     -0.25 -0.21355528
#>     3: -2.193632       -0.5866251 0.006935694     -0.25 -0.21355528
#>     4: -2.193648       -0.4866251 0.015248266     -0.25 -0.21355528
#>     5: -2.193670       -0.3866251 0.028658990     -0.25 -0.21355528
#>    ---                                                             
#> 13958: -2.844927        1.8052342 0.176862856       0.8  0.04942621
#> 13959: -2.966979        1.9052342 0.143901639       0.8  0.04942621
#> 13960: -3.093858        2.0052342 0.092487050       0.8  0.04942621
#> 13961: -3.224467        2.1052342 0.000000000       0.8  0.04942621
#> 13962: -3.675778        2.4451606 0.000000000       0.8  0.04942621
#>        Normalization Type Gnumber Drug Name Drug MOA Gnumber 2 Drug Name 2
#>                    <char>  <char>    <char>   <char>    <char>      <char>
#>     1:                 GR  G00004  drug_004    moa_A    G00021    drug_021
#>     2:                 GR  G00004  drug_004    moa_A    G00021    drug_021
#>     3:                 GR  G00004  drug_004    moa_A    G00021    drug_021
#>     4:                 GR  G00004  drug_004    moa_A    G00021    drug_021
#>     5:                 GR  G00004  drug_004    moa_A    G00021    drug_021
#>    ---                                                                    
#> 13958:                 RV  G00006  drug_006    moa_A    G00026    drug_026
#> 13959:                 RV  G00006  drug_006    moa_A    G00026    drug_026
#> 13960:                 RV  G00006  drug_006    moa_A    G00026    drug_026
#> 13961:                 RV  G00006  drug_006    moa_A    G00026    drug_026
#> 13962:                 RV  G00006  drug_006    moa_A    G00026    drug_026
#>        Drug MOA 2 Duration    Clid Cell Line Name   Tissue
#>            <char>    <num>  <char>         <char>   <char>
#>     1:      moa_D       72 CL00016    cellline_GB tissue_y
#>     2:      moa_D       72 CL00016    cellline_GB tissue_y
#>     3:      moa_D       72 CL00016    cellline_GB tissue_y
#>     4:      moa_D       72 CL00016    cellline_GB tissue_y
#>     5:      moa_D       72 CL00016    cellline_GB tissue_y
#>    ---                                                    
#> 13958:      moa_E       72 CL00017    cellline_HB tissue_y
#> 13959:      moa_E       72 CL00017    cellline_HB tissue_y
#> 13960:      moa_E       72 CL00017    cellline_HB tissue_y
#> 13961:      moa_E       72 CL00017    cellline_HB tissue_y
#> 13962:      moa_E       72 CL00017    cellline_HB tissue_y
#>        Reference Division Time
#>                          <num>
#>     1:                      46
#>     2:                      46
#>     3:                      46
#>     4:                      46
#>     5:                      46
#>    ---                        
#> 13958:                      50
#> 13959:                      50
#> 13960:                      50
#> 13961:                      50
#> 13962:                      50
#> 
```
