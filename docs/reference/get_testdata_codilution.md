# get_testdata_codilution

Function to obtain data from gDRtestData and prepare for unit tests

## Usage

``` r
get_testdata_codilution()
```

## Value

list with drugs, cell_lines, raw_data and assay_data

## Examples

``` r
get_testdata_codilution()
#> $drug_names
#> [1] "drug_002" "drug_003" "drug_004"
#> 
#> $cell_line_names
#> [1] "cellline_AA" "cellline_BA"
#> 
#> $dt
#>    Drug Name Cell Line Name                                            rId
#>       <char>         <char>                                         <char>
#> 1:  drug_002    cellline_AA G00002_drug_002_moa_A_G00001_drug_001_moa_A_72
#> 2:  drug_003    cellline_AA G00003_drug_003_moa_A_G00001_drug_001_moa_A_72
#> 3:  drug_004    cellline_AA G00004_drug_004_moa_A_G00001_drug_001_moa_A_72
#> 4:  drug_002    cellline_BA G00002_drug_002_moa_A_G00001_drug_001_moa_A_72
#> 5:  drug_003    cellline_BA G00003_drug_003_moa_A_G00001_drug_001_moa_A_72
#> 6:  drug_004    cellline_BA G00004_drug_004_moa_A_G00001_drug_001_moa_A_72
#>                                cId normalization_type      EC50     x_AOC
#>                             <char>             <char>     <num>     <num>
#> 1: CL00010_cellline_AA_tissue_x_22                 GR 0.5589720 0.4410280
#> 2: CL00010_cellline_AA_tissue_x_22                 GR 0.6031586 0.3968414
#> 3: CL00010_cellline_AA_tissue_x_22                 GR 0.6007663 0.3992337
#> 4: CL00011_cellline_BA_tissue_x_26                 GR 0.3935582 0.6064418
#> 5: CL00011_cellline_BA_tissue_x_26                 GR 0.3364989 0.6635011
#> 6: CL00011_cellline_BA_tissue_x_26                 GR 0.7053909 0.2946091
#>         h RV GR Max    E0 N_conc Concentration        ec50       GEC50     h GR
#>        <num>  <num> <num>  <int>         <num>       <num>       <num>    <num>
#> 1: 0.5118727 0.4422     0      9             1 0.006682771 0.023354056 1.704596
#> 2: 0.4587329 0.5167     0      9             1 0.004967305         Inf 2.025108
#> 3: 0.4593117 0.4846     0      9             1 0.007096764 0.104849055 1.384008
#> 4: 0.7143718 0.2176     0      9             1 0.007683981 0.009973114 2.194160
#> 5: 0.7853410 0.1261     0      9             1 0.008929961 0.010112626 2.341780
#> 6: 0.3452790 0.5872     0      9             1 0.013775405         Inf 1.609669
#>        E Inf          rss      p_value  GR 0    GR Inf               fit_type
#>        <num>        <num>        <num> <num>     <num>                 <char>
#> 1: 0.9997628 8.468969e-05 2.054589e-13     1 0.4407507 DRC3pHillFitModelFixS0
#> 2: 0.9999985 3.881333e-07 4.597991e-21     1 0.5165747 DRC3pHillFitModelFixS0
#> 3: 0.9965182 1.005590e-03 2.490598e-09     1 0.4879672 DRC3pHillFitModelFixS0
#> 4: 0.9999921 6.338641e-06 1.414273e-18     1 0.2178413 DRC3pHillFitModelFixS0
#> 5: 0.9999959 4.352311e-06 1.413049e-19     1 0.1263368 DRC3pHillFitModelFixS0
#> 6: 0.9982401 4.294098e-04 2.286508e-10     1 0.5863346 DRC3pHillFitModelFixS0
#>    fit_message fit_source cotrt_value ratio dilution_drug Gnumber Drug MOA
#>         <char>     <char>       <num> <num>        <char>  <char>   <char>
#> 1:                    gDR          NA     1    codilution  G00002    moa_A
#> 2:                    gDR          NA     1    codilution  G00003    moa_A
#> 3:                    gDR          NA     1    codilution  G00004    moa_A
#> 4:                    gDR          NA     1    codilution  G00002    moa_A
#> 5:                    gDR          NA     1    codilution  G00003    moa_A
#> 6:                    gDR          NA     1    codilution  G00004    moa_A
#>    Gnumber_2 Drug Name 2 Drug MOA2 Duration    clid   Tissue
#>       <char>      <char>    <char>    <num>  <char>   <char>
#> 1:    G00001    drug_001     moa_A       72 CL00010 tissue_x
#> 2:    G00001    drug_001     moa_A       72 CL00010 tissue_x
#> 3:    G00001    drug_001     moa_A       72 CL00010 tissue_x
#> 4:    G00001    drug_001     moa_A       72 CL00011 tissue_x
#> 5:    G00001    drug_001     moa_A       72 CL00011 tissue_x
#> 6:    G00001    drug_001     moa_A       72 CL00011 tissue_x
#>    ReferenceDivisionTime      GR50      IC50     E Max  GR value
#>                    <num>     <num>     <num>     <num>     <num>
#> 1:                    22 0.5589720 0.5589720 0.5589720 0.5589720
#> 2:                    22 0.6031586 0.6031586 0.6031586 0.6031586
#> 3:                    22 0.6007663 0.6007663 0.6007663 0.6007663
#> 4:                    26 0.3935582 0.3935582 0.3935582 0.3935582
#> 5:                    26 0.3364989 0.3364989 0.3364989 0.3364989
#> 6:                    26 0.7053909 0.7053909 0.7053909 0.7053909
#> 
#> $raw_data
#>                                                rId
#>                                             <char>
#>  1: G00002_drug_002_moa_A_G00001_drug_001_moa_A_72
#>  2: G00002_drug_002_moa_A_G00001_drug_001_moa_A_72
#>  3: G00003_drug_003_moa_A_G00001_drug_001_moa_A_72
#>  4: G00003_drug_003_moa_A_G00001_drug_001_moa_A_72
#>  5: G00004_drug_004_moa_A_G00001_drug_001_moa_A_72
#>  6: G00004_drug_004_moa_A_G00001_drug_001_moa_A_72
#>  7: G00002_drug_002_moa_A_G00001_drug_001_moa_A_72
#>  8: G00002_drug_002_moa_A_G00001_drug_001_moa_A_72
#>  9: G00003_drug_003_moa_A_G00001_drug_001_moa_A_72
#> 10: G00003_drug_003_moa_A_G00001_drug_001_moa_A_72
#> 11: G00004_drug_004_moa_A_G00001_drug_001_moa_A_72
#> 12: G00004_drug_004_moa_A_G00001_drug_001_moa_A_72
#>                                 cId normalization_type    x_mean     x_AOC
#>                              <char>             <char>     <num>     <num>
#>  1: CL00010_cellline_AA_tissue_x_22                 GR 0.5589720 0.4410280
#>  2: CL00010_cellline_AA_tissue_x_22                 RV 0.4662437 0.5337563
#>  3: CL00010_cellline_AA_tissue_x_22                 GR 0.6031586 0.3968414
#>  4: CL00010_cellline_AA_tissue_x_22                 RV 0.5015822 0.4984178
#>  5: CL00010_cellline_AA_tissue_x_22                 GR 0.6007663 0.3992337
#>  6: CL00010_cellline_AA_tissue_x_22                 RV 0.5022487 0.4977513
#>  7: CL00011_cellline_BA_tissue_x_26                 GR 0.3935582 0.6064418
#>  8: CL00011_cellline_BA_tissue_x_26                 RV 0.4056413 0.5943587
#>  9: CL00011_cellline_BA_tissue_x_26                 GR 0.3364989 0.6635011
#> 10: CL00011_cellline_BA_tissue_x_26                 RV 0.3778787 0.6221213
#> 11: CL00011_cellline_BA_tissue_x_26                 GR 0.7053909 0.2946091
#> 12: CL00011_cellline_BA_tissue_x_26                 RV 0.6565715 0.3434285
#>     x_AOC_range  x_max x_sd_avg N_conc maxlog10Concentration        ec50
#>           <num>  <num>    <num>  <int>                 <num>       <num>
#>  1:   0.5118727 0.4422        0      9                     1 0.006682771
#>  2:   0.6149048 0.3430        0      9                     1 0.005382664
#>  3:   0.4587329 0.5167        0      9                     1 0.004967305
#>  4:   0.5717731 0.4044        0      9                     1 0.004267737
#>  5:   0.4593117 0.4846        0      9                     1 0.007096764
#>  6:   0.5702450 0.3771        0      9                     1 0.005573370
#>  7:   0.7143718 0.2176        0      9                     1 0.007683981
#>  8:   0.6971707 0.2530        0      9                     1 0.006335677
#>  9:   0.7853410 0.1261        0      9                     1 0.008929961
#> 10:   0.7345329 0.2038        0      9                     1 0.007264124
#> 11:   0.3452790 0.5872        0      9                     1 0.013775405
#> 12:   0.4027071 0.5272        0      9                     1 0.012065953
#>            xc50        h        r2          rss      p_value   x_0     x_inf
#>           <num>    <num>     <num>        <num>        <num> <num>     <num>
#>  1: 0.023354056 1.704596 0.9997628 8.468969e-05 2.054589e-13     1 0.4407507
#>  2: 0.010485384 1.726642 0.9997931 9.452765e-05 1.274458e-13     1 0.3418910
#>  3:         Inf 2.025108 0.9999985 3.881333e-07 4.597991e-21     1 0.5165747
#>  4: 0.009568130 2.047713 0.9999965 1.248891e-06 8.188318e-20     1 0.4042847
#>  5: 0.104849055 1.384008 0.9965182 1.005590e-03 2.490598e-09     1 0.4879672
#>  6: 0.014655205 1.493233 0.9971033 1.138183e-03 1.308131e-09     1 0.3819678
#>  7: 0.009973114 2.194160 0.9999921 6.338641e-06 1.414273e-18     1 0.2178413
#>  8: 0.008664588 2.255957 0.9999950 3.465836e-06 2.874798e-19     1 0.2532475
#>  9: 0.010112626 2.341780 0.9999959 4.352311e-06 1.413049e-19     1 0.1263368
#> 10: 0.009020791 2.420544 0.9999982 1.474251e-06 7.354525e-21     1 0.2040008
#> 11:         Inf 1.609669 0.9982401 4.294098e-04 2.286508e-10     1 0.5863346
#> 12:         Inf 1.662606 0.9980973 5.955074e-04 3.004700e-10     1 0.5272132
#>                   fit_type fit_message fit_source cotrt_value ratio
#>                     <char>      <char>     <char>       <num> <num>
#>  1: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  2: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  3: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  4: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  5: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  6: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  7: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  8: DRC3pHillFitModelFixS0                    gDR          NA     1
#>  9: DRC3pHillFitModelFixS0                    gDR          NA     1
#> 10: DRC3pHillFitModelFixS0                    gDR          NA     1
#> 11: DRC3pHillFitModelFixS0                    gDR          NA     1
#> 12: DRC3pHillFitModelFixS0                    gDR          NA     1
#>     dilution_drug Gnumber DrugName drug_moa Gnumber_2 DrugName_2 drug_moa_2
#>            <char>  <char>   <char>   <char>    <char>     <char>     <char>
#>  1:    codilution  G00002 drug_002    moa_A    G00001   drug_001      moa_A
#>  2:    codilution  G00002 drug_002    moa_A    G00001   drug_001      moa_A
#>  3:    codilution  G00003 drug_003    moa_A    G00001   drug_001      moa_A
#>  4:    codilution  G00003 drug_003    moa_A    G00001   drug_001      moa_A
#>  5:    codilution  G00004 drug_004    moa_A    G00001   drug_001      moa_A
#>  6:    codilution  G00004 drug_004    moa_A    G00001   drug_001      moa_A
#>  7:    codilution  G00002 drug_002    moa_A    G00001   drug_001      moa_A
#>  8:    codilution  G00002 drug_002    moa_A    G00001   drug_001      moa_A
#>  9:    codilution  G00003 drug_003    moa_A    G00001   drug_001      moa_A
#> 10:    codilution  G00003 drug_003    moa_A    G00001   drug_001      moa_A
#> 11:    codilution  G00004 drug_004    moa_A    G00001   drug_001      moa_A
#> 12:    codilution  G00004 drug_004    moa_A    G00001   drug_001      moa_A
#>     Duration    clid CellLineName   Tissue ReferenceDivisionTime
#>        <num>  <char>       <char>   <char>                 <num>
#>  1:       72 CL00010  cellline_AA tissue_x                    22
#>  2:       72 CL00010  cellline_AA tissue_x                    22
#>  3:       72 CL00010  cellline_AA tissue_x                    22
#>  4:       72 CL00010  cellline_AA tissue_x                    22
#>  5:       72 CL00010  cellline_AA tissue_x                    22
#>  6:       72 CL00010  cellline_AA tissue_x                    22
#>  7:       72 CL00011  cellline_BA tissue_x                    26
#>  8:       72 CL00011  cellline_BA tissue_x                    26
#>  9:       72 CL00011  cellline_BA tissue_x                    26
#> 10:       72 CL00011  cellline_BA tissue_x                    26
#> 11:       72 CL00011  cellline_BA tissue_x                    26
#> 12:       72 CL00011  cellline_BA tissue_x                    26
#> 
```
