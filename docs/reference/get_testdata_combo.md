# get_testdata_combo

Function to obtain data from gDRtestData and prepare for unit tests

## Usage

``` r
get_testdata_combo()
```

## Value

list with drugs, cell_lines, raw_data and assay_data

## Examples

``` r
get_testdata_combo()
#> $drug_names
#> [1] "drug_001" "drug_002" "drug_011" "drug_021" "drug_026" "drug_031"
#> 
#> $cell_line_names
#> [1] "cellline_AA" "cellline_EA" "cellline_IB" "cellline_MC" "cellline_BC"
#> [6] "cellline_FD" "cellline_JE" "cellline_NE"
#> 
#> $dt
#>     Drug Name Cell Line Name                                            rId
#>        <char>         <char>                                         <char>
#>  1:  drug_001    cellline_AA G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>  2:  drug_002    cellline_AA G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#>  3:  drug_011    cellline_AA G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#>  4:  drug_001    cellline_EA G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>  5:  drug_002    cellline_EA G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#>  6:  drug_011    cellline_EA G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#>  7:  drug_001    cellline_IB G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>  8:  drug_002    cellline_IB G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#>  9:  drug_011    cellline_IB G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#> 10:  drug_001    cellline_MC G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#> 11:  drug_002    cellline_MC G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#> 12:  drug_011    cellline_MC G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#> 13:  drug_001    cellline_BC G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#> 14:  drug_002    cellline_BC G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#> 15:  drug_011    cellline_BC G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#> 16:  drug_001    cellline_FD G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#> 17:  drug_002    cellline_FD G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#> 18:  drug_011    cellline_FD G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#> 19:  drug_001    cellline_JE G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#> 20:  drug_002    cellline_JE G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#> 21:  drug_011    cellline_JE G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#> 22:  drug_001    cellline_NE G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#> 23:  drug_002    cellline_NE G00002_drug_002_moa_A_G00021_drug_021_moa_D_72
#> 24:  drug_011    cellline_NE G00011_drug_011_moa_B_G00021_drug_021_moa_D_72
#> 25:  drug_021    cellline_AA                       G00021_drug_021_moa_D_72
#> 26:  drug_026    cellline_AA                       G00026_drug_026_moa_E_72
#> 27:  drug_031    cellline_AA                       G00031_drug_031_moa_F_72
#> 28:  drug_021    cellline_EA                       G00021_drug_021_moa_D_72
#> 29:  drug_026    cellline_EA                       G00026_drug_026_moa_E_72
#> 30:  drug_031    cellline_EA                       G00031_drug_031_moa_F_72
#> 31:  drug_021    cellline_IB                       G00021_drug_021_moa_D_72
#> 32:  drug_026    cellline_IB                       G00026_drug_026_moa_E_72
#> 33:  drug_031    cellline_IB                       G00031_drug_031_moa_F_72
#> 34:  drug_021    cellline_MC                       G00021_drug_021_moa_D_72
#> 35:  drug_026    cellline_MC                       G00026_drug_026_moa_E_72
#> 36:  drug_031    cellline_MC                       G00031_drug_031_moa_F_72
#> 37:  drug_021    cellline_BC                       G00021_drug_021_moa_D_72
#> 38:  drug_026    cellline_BC                       G00026_drug_026_moa_E_72
#> 39:  drug_031    cellline_BC                       G00031_drug_031_moa_F_72
#> 40:  drug_021    cellline_FD                       G00021_drug_021_moa_D_72
#> 41:  drug_026    cellline_FD                       G00026_drug_026_moa_E_72
#> 42:  drug_031    cellline_FD                       G00031_drug_031_moa_F_72
#> 43:  drug_021    cellline_JE                       G00021_drug_021_moa_D_72
#> 44:  drug_026    cellline_JE                       G00026_drug_026_moa_E_72
#> 45:  drug_031    cellline_JE                       G00031_drug_031_moa_F_72
#> 46:  drug_021    cellline_NE                       G00021_drug_021_moa_D_72
#> 47:  drug_026    cellline_NE                       G00026_drug_026_moa_E_72
#> 48:  drug_031    cellline_NE                       G00031_drug_031_moa_F_72
#>     Drug Name Cell Line Name                                            rId
#>        <char>         <char>                                         <char>
#>                                 cId normalization_type        EC50       x_AOC
#>                              <char>             <char>       <num>       <num>
#>  1: CL00010_cellline_AA_tissue_x_22                 GR  0.64375103 0.356248967
#>  2: CL00010_cellline_AA_tissue_x_22                 GR  0.84384092 0.156159082
#>  3: CL00010_cellline_AA_tissue_x_22                 GR  0.64395449 0.356045512
#>  4: CL00014_cellline_EA_tissue_x_38                 GR  0.91513672 0.084863284
#>  5: CL00014_cellline_EA_tissue_x_38                 GR  0.86192454 0.138075459
#>  6: CL00014_cellline_EA_tissue_x_38                 GR  0.41340606 0.586593939
#>  7: CL00018_cellline_IB_tissue_y_54                 GR  0.04813562 0.951864375
#>  8: CL00018_cellline_IB_tissue_y_54                 GR -0.50114603 1.501146035
#>  9: CL00018_cellline_IB_tissue_y_54                 GR  0.26576417 0.734235832
#> 10: CL00022_cellline_MC_tissue_z_70                 GR  0.24890499 0.751095009
#> 11: CL00022_cellline_MC_tissue_z_70                 GR  0.19730213 0.802697870
#> 12: CL00022_cellline_MC_tissue_z_70                 GR  0.30022601 0.699773992
#> 13: CL00026_cellline_BC_tissue_w_26                 GR  0.51631581 0.483684189
#> 14: CL00026_cellline_BC_tissue_w_26                 GR  0.79977357 0.200226428
#> 15: CL00026_cellline_BC_tissue_w_26                 GR  0.79960329 0.200396712
#> 16: CL00030_cellline_FD_tissue_w_42                 GR  0.39315425 0.606845754
#> 17: CL00030_cellline_FD_tissue_w_42                 GR  0.47841465 0.521585352
#> 18: CL00030_cellline_FD_tissue_w_42                 GR  0.56018262 0.439817383
#> 19: CL00034_cellline_JE_tissue_w_58                 GR  0.56190243 0.438097569
#> 20: CL00034_cellline_JE_tissue_w_58                 GR  0.66755682 0.332443183
#> 21: CL00034_cellline_JE_tissue_w_58                 GR  0.70943118 0.290568818
#> 22: CL00038_cellline_NE_tissue_w_74                 GR  0.07417364 0.925826360
#> 23: CL00038_cellline_NE_tissue_w_74                 GR  0.42017279 0.579827206
#> 24: CL00038_cellline_NE_tissue_w_74                 GR  0.70049204 0.299507962
#> 25: CL00010_cellline_AA_tissue_x_22                 GR  0.86545836 0.134541643
#> 26: CL00010_cellline_AA_tissue_x_22                 GR  0.76087365 0.239126352
#> 27: CL00010_cellline_AA_tissue_x_22                 GR  0.99140375 0.008596245
#> 28: CL00014_cellline_EA_tissue_x_38                 GR  0.76135664 0.238643356
#> 29: CL00014_cellline_EA_tissue_x_38                 GR  0.94718887 0.052811132
#> 30: CL00014_cellline_EA_tissue_x_38                 GR  0.95113183 0.048868166
#> 31: CL00018_cellline_IB_tissue_y_54                 GR  0.63628689 0.363713109
#> 32: CL00018_cellline_IB_tissue_y_54                 GR  0.94612717 0.053872826
#> 33: CL00018_cellline_IB_tissue_y_54                 GR  0.95165156 0.048348436
#> 34: CL00022_cellline_MC_tissue_z_70                 GR  0.33761130 0.662388697
#> 35: CL00022_cellline_MC_tissue_z_70                 GR  0.88112281 0.118877194
#> 36: CL00022_cellline_MC_tissue_z_70                 GR  0.86461135 0.135388654
#> 37: CL00026_cellline_BC_tissue_w_26                 GR  0.73322932 0.266770682
#> 38: CL00026_cellline_BC_tissue_w_26                 GR  0.89320434 0.106795657
#> 39: CL00026_cellline_BC_tissue_w_26                 GR  0.97196218 0.028037818
#> 40: CL00030_cellline_FD_tissue_w_42                 GR  0.48952152 0.510478481
#> 41: CL00030_cellline_FD_tissue_w_42                 GR  0.90961540 0.090384597
#> 42: CL00030_cellline_FD_tissue_w_42                 GR  0.96167991 0.038320088
#> 43: CL00034_cellline_JE_tissue_w_58                 GR  0.49350303 0.506496973
#> 44: CL00034_cellline_JE_tissue_w_58                 GR  0.94330910 0.056690903
#> 45: CL00034_cellline_JE_tissue_w_58                 GR  0.98532481 0.014675186
#> 46: CL00038_cellline_NE_tissue_w_74                 GR  0.41765660 0.582343403
#> 47: CL00038_cellline_NE_tissue_w_74                 GR  0.87872128 0.121278723
#> 48: CL00038_cellline_NE_tissue_w_74                 GR  0.87984768 0.120152324
#>                                 cId normalization_type        EC50       x_AOC
#>                              <char>             <char>       <num>       <num>
#>            h RV      GR Max         E0 N_conc Concentration        ec50
#>           <num>       <num>      <num>  <int>         <num>       <num>
#>  1: 0.392192009  0.58583333 0.02193564      9             1 0.002361582
#>  2: 0.184075452  0.79360000 0.01618827      9             1 0.008041266
#>  3: 0.415203925  0.53476667 0.03362519      9             1 0.005012888
#>  4: 0.100733848  0.86663333 0.02593886      9             1 0.013738514
#>  5: 0.165454388  0.81310000 0.02999988      9             1 0.009111368
#>  6: 0.665035539 -0.19630000 0.03421091      9             1 0.092598864
#>  7: 1.127258144 -0.33993333 0.05554135      9             1 0.014973970
#>  8: 1.697800074 -0.78696667 0.06109036      9             1 0.003514735
#>  9: 0.860806135 -0.16390000 0.05011363      9             1 0.027800539
#> 10: 0.855744184 -0.43340000 0.05087479      9             1 0.082019938
#> 11: 0.948258434 -0.18030000 0.04204557      9             1 0.017478958
#> 12: 0.821898769 -0.09346667 0.04790107      9             1 0.026654368
#> 13: 0.543197460 -0.03030000 0.02351723      9             1 0.119290193
#> 14: 0.235565601  0.66236667 0.01788825      9             1 0.021152159
#> 15: 0.223050279  0.55970000 0.02152760      9             1 0.147053600
#> 16: 0.714290281  0.13133333 0.04553430      9             1 0.012470464
#> 17: 0.617989539  0.28653333 0.04628656      9             1 0.010719097
#> 18: 0.497755567  0.09976667 0.03629418      9             1 0.099041746
#> 19: 0.487959032  0.02923333 0.03993701      9             1 0.144876973
#> 20: 0.364923970  0.20660000 0.04973612      9             1 0.194280629
#> 21: 0.306810553  0.20636667 0.05129852      9             1 0.363564611
#> 22: 1.088161457 -0.41763333 0.05260857      9             1 0.022090996
#> 23: 0.675844371  0.02220000 0.04267447      9             1 0.037472417
#> 24: 0.327719202  0.27080000 0.05878962      9             1 0.206250791
#> 25: 0.154784764  0.75321667 0.01575561      9             1 0.061047454
#> 26: 0.259941107  0.41402222 0.01544308      9             1 0.231079610
#> 27: 0.009033274  0.98603333 0.01721397      9             1 7.068900833
#> 28: 0.280838366  0.63505000 0.02619191      9             1 0.024471902
#> 29: 0.041848282  0.70888889 0.02929546      9             1 2.035570646
#> 30: 0.054035824  0.88320000 0.02987545      9             1 0.168719401
#> 31: 0.377317427 -0.06478889 0.03588832      9             1 0.438582379
#> 32: 0.016964441  0.38704444 0.04309215      9             1 4.728531465
#> 33: 0.048940711  0.84594444 0.04371188      9             1 0.596130663
#> 34: 0.779631667 -0.00625000 0.03704666      9             1 0.022378877
#> 35: 0.081141431  0.18456667 0.05198975      9             1 2.944556211
#> 36: 0.148166713  0.67445556 0.05160638      9             1 0.205595515
#> 37: 0.295873531  0.40762778 0.01776239      9             1 0.158484467
#> 38: 0.081572063  0.37314444 0.01940448      9             1 2.299242919
#> 39: 0.028409053  0.90104444 0.02061911      9             1 0.567375953
#> 40: 0.587073223  0.07283333 0.02665405      9             1 0.061922729
#> 41: 0.033263552  0.05903889 0.03396809      9             1 4.354973635
#> 42: 0.038559733  0.87127778 0.03407390      9             1 0.592490288
#> 43: 0.533289322 -0.40872778 0.03396246      9             1 0.369763581
#> 44: 0.023086156  0.32629444 0.04489464      9             1 6.355532155
#> 45: 0.015752224  0.94748333 0.04541766      9             1 0.282094741
#> 46: 0.662824148 -0.12686111 0.04083676      9             1 0.083532641
#> 47: 0.094659023  0.31021667 0.05333913      9             1 2.191988989
#> 48: 0.124905808  0.65406667 0.05741907      9             1 0.438719939
#>            h RV      GR Max         E0 N_conc Concentration        ec50
#>           <num>       <num>      <num>  <int>         <num>       <num>
#>           GEC50      h GR     E Inf          rss      p_value      GR 0
#>           <num>     <num>     <num>        <num>        <num>     <num>
#>  1:         Inf 2.0271195 0.9898058 1.077326e-03 1.069620e-07 0.9999864
#>  2:         Inf 2.1795070 0.9921025 4.238641e-04 4.377448e-08 0.9999864
#>  3:         Inf 2.4973123 0.9932914 1.500753e-03 2.472964e-08 0.9999864
#>  4:         Inf 2.6606652 0.9058445 2.440214e-03 2.561294e-04 0.9998811
#>  5:         Inf 5.0000000 0.9712377 1.518585e-03 4.035346e-06 0.9998811
#>  6: 0.079139098 1.7110027 0.9971643 6.657292e-03 1.214226e-09 0.9998811
#>  7: 0.011950401 2.3628847 0.9982605 5.051379e-03 2.195050e-10 0.9999999
#>  8: 0.002175671 1.9182168 0.9975640 6.585961e-03 7.134351e-10 0.9999999
#>  9: 0.024519771 2.1090847 0.9990522 2.087090e-03 2.621358e-11 0.9999999
#> 10: 0.065485683 2.8133547 0.9980332 7.933378e-03 3.374276e-10 0.9987730
#> 11: 0.015366638 2.2579625 0.9940538 1.348913e-02 1.621193e-08 0.9987730
#> 12: 0.024937622 2.4999089 0.9960223 8.616172e-03 3.969172e-09 0.9987730
#> 13: 0.118580269 1.8263317 0.9931414 1.247780e-02 2.671888e-08 0.9999542
#> 14:         Inf 1.9892869 0.9775459 3.105536e-03 1.696429e-06 0.9999542
#> 15:         Inf 2.8895495 0.9984120 6.203096e-04 1.595857e-10 0.9999542
#> 16: 0.015422086 1.8285654 0.9973861 2.710387e-03 9.130829e-10 0.9999725
#> 17: 0.015763118 2.3125404 0.9976746 1.709700e-03 6.063701e-10 0.9999725
#> 18: 0.108704707 3.0100247 0.9977218 3.341034e-03 5.644000e-10 0.9999725
#> 19: 0.151406221 2.2858956 0.9972735 4.744452e-03 1.058342e-09 0.9999947
#> 20: 0.246687547 2.4937345 0.9970568 3.422034e-03 1.383180e-09 0.9999947
#> 21: 0.493175548 1.6344701 0.9994360 5.749956e-04 4.260249e-12 0.9999947
#> 22: 0.016336807 1.9423810 0.9992637 2.312022e-03 1.083075e-11 0.9996994
#> 23: 0.038927358 2.3223903 0.9970915 4.989698e-03 1.326874e-09 0.9996994
#> 24: 0.329108900 1.8657392 0.9951048 4.056734e-03 8.207169e-09 0.9996994
#> 25:         Inf 2.3822478 0.9994002 6.562049e-05 5.284792e-12 1.0000000
#> 26: 0.502160887 2.3092879 0.9998750 7.701489e-05 2.182174e-14 1.0000000
#> 27:         Inf 0.2752402 0.5950865 1.648205e-04 4.224428e-02 1.0000000
#> 28:         Inf 2.5115660 0.9995703 1.005267e-04 1.644707e-12 1.0000000
#> 29:         Inf 2.3387141 0.9991101 8.927215e-05 2.102341e-11 1.0000000
#> 30:         Inf 2.0752339 0.9771341 4.881454e-04 1.807842e-06 1.0000000
#> 31: 0.418550022 2.6649398 0.9998925 2.117956e-04 1.288206e-14 1.0000000
#> 32: 6.215187435 5.0000000 0.9973692 8.667260e-04 9.339271e-10 1.0000000
#> 33:         Inf 1.5939424 0.9761259 7.852728e-04 2.102526e-06 1.0000000
#> 34: 0.022331522 2.1563355 0.9995116 8.336885e-04 2.574598e-12 1.0000000
#> 35: 3.380918096 2.4042723 0.9986516 9.234419e-04 9.003670e-11 1.0000000
#> 36:         Inf 2.1070695 0.9969988 5.394488e-04 1.480865e-09 1.0000000
#> 37: 0.391893446 1.8681112 0.9996817 1.960249e-04 5.753073e-13 1.0000000
#> 38: 3.919656672 2.2657413 0.9997306 1.198120e-04 3.208769e-13 1.0000000
#> 39:         Inf 2.0043303 0.9598405 4.671744e-04 1.297949e-05 1.0000000
#> 40: 0.065998722 2.5279030 0.9999442 9.124636e-05 1.296784e-15 1.0000000
#> 41: 4.436530251 5.0000000 0.9998905 8.512755e-05 1.372450e-14 1.0000000
#> 42:         Inf 3.5619476 0.9885169 2.882602e-04 1.622579e-07 1.0000000
#> 43: 0.278607651 2.1117711 0.9997656 7.978756e-04 1.972066e-13 1.0000000
#> 44: 7.037479115 2.5539941 0.9979739 8.210686e-04 3.744034e-10 1.0000000
#> 45:         Inf 2.9242636 0.7479563 1.224228e-03 8.038327e-03 1.0000000
#> 46: 0.074320109 1.8590789 0.9989892 2.191980e-03 3.283399e-11 1.0000000
#> 47: 3.225487069 2.1881725 0.9960717 2.044917e-03 3.799547e-09 1.0000000
#> 48:         Inf 1.7477757 0.9928789 1.281747e-03 3.047271e-08 1.0000000
#>           GEC50      h GR     E Inf          rss      p_value      GR 0
#>           <num>     <num>     <num>        <num>        <num>     <num>
#>           GR Inf               fit_type fit_message fit_source cotrt_value
#>            <num>                 <char>      <char>     <char>       <num>
#>  1:  0.601882845 DRC3pHillFitModelFixS0                    gDR       0.001
#>  2:  0.797328457 DRC3pHillFitModelFixS0                    gDR       0.001
#>  3:  0.566373473 DRC3pHillFitModelFixS0                    gDR       0.001
#>  4:  0.881082961 DRC3pHillFitModelFixS0                    gDR       0.001
#>  5:  0.817767084 DRC3pHillFitModelFixS0                    gDR       0.001
#>  6: -0.154006470 DRC3pHillFitModelFixS0                    gDR       0.001
#>  7: -0.351971436 DRC3pHillFitModelFixS0                    gDR       0.001
#>  8: -0.754680942 DRC3pHillFitModelFixS0                    gDR       0.001
#>  9: -0.151617384 DRC3pHillFitModelFixS0                    gDR       0.001
#> 10: -0.439665435 DRC3pHillFitModelFixS0                    gDR       0.001
#> 11: -0.167122849 DRC3pHillFitModelFixS0                    gDR       0.001
#> 12: -0.089092690 DRC3pHillFitModelFixS0                    gDR       0.001
#> 13: -0.005434197 DRC3pHillFitModelFixS0                    gDR       0.001
#> 14:  0.699778448 DRC3pHillFitModelFixS0                    gDR       0.001
#> 15:  0.563027479 DRC3pHillFitModelFixS0                    gDR       0.001
#> 16:  0.160967231 DRC3pHillFitModelFixS0                    gDR       0.001
#> 17:  0.295057158 DRC3pHillFitModelFixS0                    gDR       0.001
#> 18:  0.122209864 DRC3pHillFitModelFixS0                    gDR       0.001
#> 19:  0.047932421 DRC3pHillFitModelFixS0                    gDR       0.001
#> 20:  0.224373544 DRC3pHillFitModelFixS0                    gDR       0.001
#> 21:  0.196241146 DRC3pHillFitModelFixS0                    gDR       0.001
#> 22: -0.397954256 DRC3pHillFitModelFixS0                    gDR       0.001
#> 23:  0.042607521 DRC3pHillFitModelFixS0                    gDR       0.001
#> 24:  0.291037549 DRC3pHillFitModelFixS0                    gDR       0.001
#> 25:  0.756728127 DRC3pHillFitModelFixS0                    gDR          NA
#> 26:  0.416717770 DRC3pHillFitModelFixS0                    gDR          NA
#> 27:  0.966956425 DRC3pHillFitModelFixS0                    gDR          NA
#> 28:  0.633593421 DRC3pHillFitModelFixS0                    gDR          NA
#> 29:  0.701720760 DRC3pHillFitModelFixS0                    gDR          NA
#> 30:  0.889881939 DRC3pHillFitModelFixS0                    gDR          NA
#> 31: -0.066341564 DRC3pHillFitModelFixS0                    gDR          NA
#> 32:  0.372552809 DRC3pHillFitModelFixS0                    gDR          NA
#> 33:  0.843419612 DRC3pHillFitModelFixS0                    gDR          NA
#> 34: -0.002289108 DRC3pHillFitModelFixS0                    gDR          NA
#> 35:  0.141344016 DRC3pHillFitModelFixS0                    gDR          NA
#> 36:  0.679579000 DRC3pHillFitModelFixS0                    gDR          NA
#> 37:  0.407856730 DRC3pHillFitModelFixS0                    gDR          NA
#> 38:  0.350692645 DRC3pHillFitModelFixS0                    gDR          NA
#> 39:  0.910580343 DRC3pHillFitModelFixS0                    gDR          NA
#> 40:  0.074417366 DRC3pHillFitModelFixS0                    gDR          NA
#> 41:  0.044298541 DRC3pHillFitModelFixS0                    gDR          NA
#> 42:  0.875883684 DRC3pHillFitModelFixS0                    gDR          NA
#> 43: -0.409017702 DRC3pHillFitModelFixS0                    gDR          NA
#> 44:  0.114595353 DRC3pHillFitModelFixS0                    gDR          NA
#> 45:  0.962227690 DRC3pHillFitModelFixS0                    gDR          NA
#> 46: -0.121323848 DRC3pHillFitModelFixS0                    gDR          NA
#> 47:  0.285271899 DRC3pHillFitModelFixS0                    gDR          NA
#> 48:  0.647937228 DRC3pHillFitModelFixS0                    gDR          NA
#>           GR Inf               fit_type fit_message fit_source cotrt_value
#>            <num>                 <char>      <char>     <char>       <num>
#>     ratio dilution_drug Gnumber Drug MOA Gnumber_2 Drug Name 2 Drug MOA2
#>     <num>        <char>  <char>   <char>    <char>      <char>    <char>
#>  1:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#>  2:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#>  3:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#>  4:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#>  5:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#>  6:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#>  7:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#>  8:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#>  9:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#> 10:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#> 11:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#> 12:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#> 13:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#> 14:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#> 15:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#> 16:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#> 17:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#> 18:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#> 19:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#> 20:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#> 21:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#> 22:    NA        drug_1  G00001    moa_A    G00021    drug_021     moa_D
#> 23:    NA        drug_1  G00002    moa_A    G00021    drug_021     moa_D
#> 24:    NA        drug_1  G00011    moa_B    G00021    drug_021     moa_D
#> 25:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 26:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 27:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 28:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 29:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 30:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 31:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 32:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 33:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 34:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 35:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 36:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 37:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 38:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 39:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 40:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 41:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 42:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 43:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 44:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 45:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#> 46:    NA          <NA>  G00021    moa_D      <NA>        <NA>      <NA>
#> 47:    NA          <NA>  G00026    moa_E      <NA>        <NA>      <NA>
#> 48:    NA          <NA>  G00031    moa_F      <NA>        <NA>      <NA>
#>     ratio dilution_drug Gnumber Drug MOA Gnumber_2 Drug Name 2 Drug MOA2
#>     <num>        <char>  <char>   <char>    <char>      <char>    <char>
#>     Duration    clid   Tissue ReferenceDivisionTime       fit_id        GR50
#>        <num>  <char>   <char>                 <num>       <char>       <num>
#>  1:       72 CL00010 tissue_x                    22         <NA>  0.64375103
#>  2:       72 CL00010 tissue_x                    22         <NA>  0.84384092
#>  3:       72 CL00010 tissue_x                    22         <NA>  0.64395449
#>  4:       72 CL00014 tissue_x                    38         <NA>  0.91513672
#>  5:       72 CL00014 tissue_x                    38         <NA>  0.86192454
#>  6:       72 CL00014 tissue_x                    38         <NA>  0.41340606
#>  7:       72 CL00018 tissue_y                    54         <NA>  0.04813562
#>  8:       72 CL00018 tissue_y                    54         <NA> -0.50114603
#>  9:       72 CL00018 tissue_y                    54         <NA>  0.26576417
#> 10:       72 CL00022 tissue_z                    70         <NA>  0.24890499
#> 11:       72 CL00022 tissue_z                    70         <NA>  0.19730213
#> 12:       72 CL00022 tissue_z                    70         <NA>  0.30022601
#> 13:       72 CL00026 tissue_w                    26         <NA>  0.51631581
#> 14:       72 CL00026 tissue_w                    26         <NA>  0.79977357
#> 15:       72 CL00026 tissue_w                    26         <NA>  0.79960329
#> 16:       72 CL00030 tissue_w                    42         <NA>  0.39315425
#> 17:       72 CL00030 tissue_w                    42         <NA>  0.47841465
#> 18:       72 CL00030 tissue_w                    42         <NA>  0.56018262
#> 19:       72 CL00034 tissue_w                    58         <NA>  0.56190243
#> 20:       72 CL00034 tissue_w                    58         <NA>  0.66755682
#> 21:       72 CL00034 tissue_w                    58         <NA>  0.70943118
#> 22:       72 CL00038 tissue_w                    74         <NA>  0.07417364
#> 23:       72 CL00038 tissue_w                    74         <NA>  0.42017279
#> 24:       72 CL00038 tissue_w                    74         <NA>  0.70049204
#> 25:       72 CL00010 tissue_x                    22 7207b9e81092  0.86545836
#> 26:       72 CL00010 tissue_x                    22 7207b9e81092  0.76087365
#> 27:       72 CL00010 tissue_x                    22 7207b9e81092  0.99140375
#> 28:       72 CL00014 tissue_x                    38 7207b9e81092  0.76135664
#> 29:       72 CL00014 tissue_x                    38 7207b9e81092  0.94718887
#> 30:       72 CL00014 tissue_x                    38 7207b9e81092  0.95113183
#> 31:       72 CL00018 tissue_y                    54 7207b9e81092  0.63628689
#> 32:       72 CL00018 tissue_y                    54 7207b9e81092  0.94612717
#> 33:       72 CL00018 tissue_y                    54 7207b9e81092  0.95165156
#> 34:       72 CL00022 tissue_z                    70 7207b9e81092  0.33761130
#> 35:       72 CL00022 tissue_z                    70 7207b9e81092  0.88112281
#> 36:       72 CL00022 tissue_z                    70 7207b9e81092  0.86461135
#> 37:       72 CL00026 tissue_w                    26 7207b9e81092  0.73322932
#> 38:       72 CL00026 tissue_w                    26 7207b9e81092  0.89320434
#> 39:       72 CL00026 tissue_w                    26 7207b9e81092  0.97196218
#> 40:       72 CL00030 tissue_w                    42 7207b9e81092  0.48952152
#> 41:       72 CL00030 tissue_w                    42 7207b9e81092  0.90961540
#> 42:       72 CL00030 tissue_w                    42 7207b9e81092  0.96167991
#> 43:       72 CL00034 tissue_w                    58 7207b9e81092  0.49350303
#> 44:       72 CL00034 tissue_w                    58 7207b9e81092  0.94330910
#> 45:       72 CL00034 tissue_w                    58 7207b9e81092  0.98532481
#> 46:       72 CL00038 tissue_w                    74 7207b9e81092  0.41765660
#> 47:       72 CL00038 tissue_w                    74 7207b9e81092  0.87872128
#> 48:       72 CL00038 tissue_w                    74 7207b9e81092  0.87984768
#>     Duration    clid   Tissue ReferenceDivisionTime       fit_id        GR50
#>        <num>  <char>   <char>                 <num>       <char>       <num>
#>            IC50       E Max    GR value
#>           <num>       <num>       <num>
#>  1:  0.64375103  0.64375103  0.64375103
#>  2:  0.84384092  0.84384092  0.84384092
#>  3:  0.64395449  0.64395449  0.64395449
#>  4:  0.91513672  0.91513672  0.91513672
#>  5:  0.86192454  0.86192454  0.86192454
#>  6:  0.41340606  0.41340606  0.41340606
#>  7:  0.04813562  0.04813562  0.04813562
#>  8: -0.50114603 -0.50114603 -0.50114603
#>  9:  0.26576417  0.26576417  0.26576417
#> 10:  0.24890499  0.24890499  0.24890499
#> 11:  0.19730213  0.19730213  0.19730213
#> 12:  0.30022601  0.30022601  0.30022601
#> 13:  0.51631581  0.51631581  0.51631581
#> 14:  0.79977357  0.79977357  0.79977357
#> 15:  0.79960329  0.79960329  0.79960329
#> 16:  0.39315425  0.39315425  0.39315425
#> 17:  0.47841465  0.47841465  0.47841465
#> 18:  0.56018262  0.56018262  0.56018262
#> 19:  0.56190243  0.56190243  0.56190243
#> 20:  0.66755682  0.66755682  0.66755682
#> 21:  0.70943118  0.70943118  0.70943118
#> 22:  0.07417364  0.07417364  0.07417364
#> 23:  0.42017279  0.42017279  0.42017279
#> 24:  0.70049204  0.70049204  0.70049204
#> 25:  0.86545836  0.86545836  0.86545836
#> 26:  0.76087365  0.76087365  0.76087365
#> 27:  0.99140375  0.99140375  0.99140375
#> 28:  0.76135664  0.76135664  0.76135664
#> 29:  0.94718887  0.94718887  0.94718887
#> 30:  0.95113183  0.95113183  0.95113183
#> 31:  0.63628689  0.63628689  0.63628689
#> 32:  0.94612717  0.94612717  0.94612717
#> 33:  0.95165156  0.95165156  0.95165156
#> 34:  0.33761130  0.33761130  0.33761130
#> 35:  0.88112281  0.88112281  0.88112281
#> 36:  0.86461135  0.86461135  0.86461135
#> 37:  0.73322932  0.73322932  0.73322932
#> 38:  0.89320434  0.89320434  0.89320434
#> 39:  0.97196218  0.97196218  0.97196218
#> 40:  0.48952152  0.48952152  0.48952152
#> 41:  0.90961540  0.90961540  0.90961540
#> 42:  0.96167991  0.96167991  0.96167991
#> 43:  0.49350303  0.49350303  0.49350303
#> 44:  0.94330910  0.94330910  0.94330910
#> 45:  0.98532481  0.98532481  0.98532481
#> 46:  0.41765660  0.41765660  0.41765660
#> 47:  0.87872128  0.87872128  0.87872128
#> 48:  0.87984768  0.87984768  0.87984768
#>            IC50       E Max    GR value
#>           <num>       <num>       <num>
#> 
#> $raw_data
#>                                                  rId
#>                                               <char>
#>    1: G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>    2: G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>    3: G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>    4: G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>    5: G00001_drug_001_moa_A_G00021_drug_021_moa_D_72
#>   ---                                               
#> 4268:                       G00021_drug_021_moa_D_72
#> 4269:                       G00026_drug_026_moa_E_72
#> 4270:                       G00026_drug_026_moa_E_72
#> 4271:                       G00031_drug_031_moa_F_72
#> 4272:                       G00031_drug_031_moa_F_72
#>                                   cId normalization_type    x_mean      x_AOC
#>                                <char>             <char>     <num>      <num>
#>    1: CL00010_cellline_AA_tissue_x_22                 GR 0.6437510 0.35624897
#>    2: CL00010_cellline_AA_tissue_x_22                 GR 0.6295745 0.37042549
#>    3: CL00010_cellline_AA_tissue_x_22                 GR 0.6388227 0.36117729
#>    4: CL00010_cellline_AA_tissue_x_22                 GR 0.6006057 0.39939426
#>    5: CL00010_cellline_AA_tissue_x_22                 GR 0.4912862 0.50871381
#>   ---                                                                        
#> 4268: CL00038_cellline_NE_tissue_w_74                 RV 0.7142931 0.28570688
#> 4269: CL00038_cellline_NE_tissue_w_74                 GR 0.8787213 0.12127872
#> 4270: CL00038_cellline_NE_tissue_w_74                 RV 0.9407670 0.05923297
#> 4271: CL00038_cellline_NE_tissue_w_74                 GR 0.8798477 0.12015232
#> 4272: CL00038_cellline_NE_tissue_w_74                 RV 0.9414212 0.05857878
#>       x_AOC_range     x_max   x_sd_avg N_conc maxlog10Concentration        ec50
#>             <num>     <num>      <num>  <int>                 <num>       <num>
#>    1:  0.39219201 0.5858333 0.02193564      9                     1 0.002361582
#>    2:  0.40804440 0.5878667 0.02004126      9                     1 0.002383037
#>    3:  0.39482294 0.5958333 0.02870764      9                     1 0.002233895
#>    4:  0.43487762 0.5418000 0.01807917      9                     1 0.002319366
#>    5:  0.54179982 0.4580000 0.03114017      9                     1 0.002445256
#>   ---                                                                          
#> 4268:  0.32512638 0.4464556 0.02002225      9                     1 0.084018706
#> 4269:  0.09465902 0.3102167 0.05333913      9                     1 2.191988989
#> 4270:  0.04619293 0.6626333 0.02599683      9                     1 2.197857338
#> 4271:  0.12490581 0.6540667 0.05741907      9                     1 0.438719939
#> 4272:  0.06088959 0.8312778 0.02798170      9                     1 0.439292851
#>              xc50        h        r2          rss      p_value       x_0
#>             <num>    <num>     <num>        <num>        <num>     <num>
#>    1:         Inf 2.027119 0.9898058 0.0010773261 1.069620e-07 0.9999864
#>    2:         Inf 2.020888 0.9850086 0.0017124178 4.125198e-07 0.9997890
#>    3:         Inf 1.624076 0.9915634 0.0008074240 5.515483e-08 0.9967638
#>    4:         Inf 2.008255 0.9874279 0.0013817950 2.228074e-07 0.9580014
#>    5: 0.006665407 1.857627 0.9883022 0.0010534783 1.731245e-07 0.8140940
#>   ---                                                                   
#> 4268: 0.287749540 1.857520 0.9990049 0.0005207608 3.107895e-11 1.0000000
#> 4269: 3.225487069 2.188173 0.9960717 0.0020449166 3.799547e-09 1.0000000
#> 4270:         Inf 2.187744 0.9961048 0.0004846482 3.688413e-09 1.0000000
#> 4271:         Inf 1.747776 0.9928789 0.0012817470 3.047271e-08 1.0000000
#> 4272:         Inf 1.747651 0.9928952 0.0003041638 3.022984e-08 1.0000000
#>           x_inf               fit_type fit_message fit_source cotrt_value ratio
#>           <num>                 <char>      <char>     <char>       <num> <num>
#>    1: 0.6018828 DRC3pHillFitModelFixS0                    gDR     0.00100    NA
#>    2: 0.5856447 DRC3pHillFitModelFixS0                    gDR     0.00316    NA
#>    3: 0.5962954 DRC3pHillFitModelFixS0                    gDR     0.01000    NA
#>    4: 0.5592535 DRC3pHillFitModelFixS0                    gDR     0.03160    NA
#>    5: 0.4512406 DRC3pHillFitModelFixS0                    gDR     0.10000    NA
#>   ---                                                                          
#> 4268: 0.4491995 DRC3pHillFitModelFixS0                    gDR          NA    NA
#> 4269: 0.2852719 DRC3pHillFitModelFixS0                    gDR          NA    NA
#> 4270: 0.6503535 DRC3pHillFitModelFixS0                    gDR          NA    NA
#> 4271: 0.6479372 DRC3pHillFitModelFixS0                    gDR          NA    NA
#> 4272: 0.8282859 DRC3pHillFitModelFixS0                    gDR          NA    NA
#>       dilution_drug Gnumber DrugName drug_moa Gnumber_2 DrugName_2 drug_moa_2
#>              <char>  <char>   <char>   <char>    <char>     <char>     <char>
#>    1:        drug_1  G00001 drug_001    moa_A    G00021   drug_021      moa_D
#>    2:        drug_1  G00001 drug_001    moa_A    G00021   drug_021      moa_D
#>    3:        drug_1  G00001 drug_001    moa_A    G00021   drug_021      moa_D
#>    4:        drug_1  G00001 drug_001    moa_A    G00021   drug_021      moa_D
#>    5:        drug_1  G00001 drug_001    moa_A    G00021   drug_021      moa_D
#>   ---                                                                        
#> 4268:          <NA>  G00021 drug_021    moa_D      <NA>       <NA>       <NA>
#> 4269:          <NA>  G00026 drug_026    moa_E      <NA>       <NA>       <NA>
#> 4270:          <NA>  G00026 drug_026    moa_E      <NA>       <NA>       <NA>
#> 4271:          <NA>  G00031 drug_031    moa_F      <NA>       <NA>       <NA>
#> 4272:          <NA>  G00031 drug_031    moa_F      <NA>       <NA>       <NA>
#>       Duration    clid CellLineName   Tissue ReferenceDivisionTime       fit_id
#>          <num>  <char>       <char>   <char>                 <num>       <char>
#>    1:       72 CL00010  cellline_AA tissue_x                    22         <NA>
#>    2:       72 CL00010  cellline_AA tissue_x                    22         <NA>
#>    3:       72 CL00010  cellline_AA tissue_x                    22         <NA>
#>    4:       72 CL00010  cellline_AA tissue_x                    22         <NA>
#>    5:       72 CL00010  cellline_AA tissue_x                    22         <NA>
#>   ---                                                                          
#> 4268:       72 CL00038  cellline_NE tissue_w                    74 7207b9e81092
#> 4269:       72 CL00038  cellline_NE tissue_w                    74 7207b9e81092
#> 4270:       72 CL00038  cellline_NE tissue_w                    74 7207b9e81092
#> 4271:       72 CL00038  cellline_NE tissue_w                    74 7207b9e81092
#> 4272:       72 CL00038  cellline_NE tissue_w                    74 7207b9e81092
#> 
```
