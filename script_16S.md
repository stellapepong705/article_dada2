Script 16S: tutoriel DADA2 de l’article Characterization of vaginal
prokaryotes and eukaryotes microbiota and its link to sexually
transmitted infections
================

``` r
library(dada2); packageVersion("dada2") # package du tutoriel : débruitage des lectures et création des ASV
```

    ## Loading required package: Rcpp

    ## [1] '1.40.0'

``` r
path16S <- "/home/rstudio/article_dada2/data/fastq_16S" # dossier des fastq 16S
list.files(path16S) # list.files() : liste le contenu du dossier, pour vérifier
```

    ##  [1] "filtered"               "SRR32120319_1.fastq.gz" "SRR32120319_2.fastq.gz"
    ##  [4] "SRR32120320_1.fastq.gz" "SRR32120320_2.fastq.gz" "SRR32120321_1.fastq.gz"
    ##  [7] "SRR32120321_2.fastq.gz" "SRR32120322_1.fastq.gz" "SRR32120322_2.fastq.gz"
    ## [10] "SRR32120323_1.fastq.gz" "SRR32120323_2.fastq.gz" "SRR32120324_1.fastq.gz"
    ## [13] "SRR32120324_2.fastq.gz" "SRR32120325_1.fastq.gz" "SRR32120325_2.fastq.gz"
    ## [16] "SRR32120326_1.fastq.gz" "SRR32120326_2.fastq.gz" "SRR32120327_1.fastq.gz"
    ## [19] "SRR32120327_2.fastq.gz" "SRR32120328_1.fastq.gz" "SRR32120328_2.fastq.gz"
    ## [22] "SRR32120329_1.fastq.gz" "SRR32120329_2.fastq.gz" "SRR32120330_1.fastq.gz"
    ## [25] "SRR32120330_2.fastq.gz" "SRR32120331_1.fastq.gz" "SRR32120331_2.fastq.gz"
    ## [28] "SRR32120332_1.fastq.gz" "SRR32120332_2.fastq.gz" "SRR32120333_1.fastq.gz"
    ## [31] "SRR32120333_2.fastq.gz" "SRR32120334_1.fastq.gz" "SRR32120334_2.fastq.gz"
    ## [34] "SRR32120335_1.fastq.gz" "SRR32120335_2.fastq.gz" "SRR32120336_1.fastq.gz"
    ## [37] "SRR32120336_2.fastq.gz" "SRR32120337_1.fastq.gz" "SRR32120337_2.fastq.gz"
    ## [40] "SRR32120338_1.fastq.gz" "SRR32120338_2.fastq.gz" "SRR32120339_1.fastq.gz"
    ## [43] "SRR32120339_2.fastq.gz" "SRR32120340_1.fastq.gz" "SRR32120340_2.fastq.gz"
    ## [46] "SRR32120341_1.fastq.gz" "SRR32120341_2.fastq.gz" "SRR32120342_1.fastq.gz"
    ## [49] "SRR32120342_2.fastq.gz" "SRR32120343_1.fastq.gz" "SRR32120343_2.fastq.gz"
    ## [52] "SRR32120344_1.fastq.gz" "SRR32120344_2.fastq.gz" "SRR32120345_1.fastq.gz"
    ## [55] "SRR32120345_2.fastq.gz" "SRR32120346_1.fastq.gz" "SRR32120346_2.fastq.gz"
    ## [58] "SRR32120347_1.fastq.gz" "SRR32120347_2.fastq.gz" "SRR32120348_1.fastq.gz"
    ## [61] "SRR32120348_2.fastq.gz" "SRR32120349_1.fastq.gz" "SRR32120349_2.fastq.gz"
    ## [64] "SRR32120350_1.fastq.gz" "SRR32120350_2.fastq.gz" "SRR32120351_1.fastq.gz"
    ## [67] "SRR32120351_2.fastq.gz" "SRR32120352_1.fastq.gz" "SRR32120352_2.fastq.gz"
    ## [70] "SRR32120353_1.fastq.gz" "SRR32120353_2.fastq.gz" "SRR32120354_1.fastq.gz"
    ## [73] "SRR32120354_2.fastq.gz" "SRR32120355_1.fastq.gz" "SRR32120355_2.fastq.gz"
    ## [76] "SRR32120356_1.fastq.gz" "SRR32120356_2.fastq.gz" "SRR32120357_1.fastq.gz"
    ## [79] "SRR32120357_2.fastq.gz" "SRR32120358_1.fastq.gz" "SRR32120358_2.fastq.gz"
    ## [82] "SRR32120359_1.fastq.gz" "SRR32120359_2.fastq.gz" "SRR32120360_1.fastq.gz"
    ## [85] "SRR32120360_2.fastq.gz" "SRR32120361_1.fastq.gz" "SRR32120361_2.fastq.gz"
    ## [88] "SRR32120362_1.fastq.gz" "SRR32120362_2.fastq.gz" "SRR32120363_1.fastq.gz"
    ## [91] "SRR32120363_2.fastq.gz" "SRR32120364_1.fastq.gz" "SRR32120364_2.fastq.gz"
    ## [94] "SRR32120365_1.fastq.gz" "SRR32120365_2.fastq.gz" "SRR32120366_1.fastq.gz"
    ## [97] "SRR32120366_2.fastq.gz"

``` r
# Forward and reverse fastq filenames have format: SAMPLENAME_1.fastq.gz and SAMPLENAME_2.fastq.gz
fnFs16S <- sort(list.files(path16S, pattern="_1.fastq.gz", full.names = TRUE)) # sort() : tri alphabétique, pour que forward et reverse restent dans le même ordre
fnRs16S <- sort(list.files(path16S, pattern="_2.fastq.gz", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names16S <- sapply(strsplit(basename(fnFs16S), "_"), `[`, 1)
```

``` r
 # Qualité des lectures
# But : voir où la qualité baisse, pour justifier les longueurs de coupe
plotQualityProfile(fnFs16S[1:2]) # qualité de chaque base le long des lectures forward
```

![](script_16S_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
plotQualityProfile(fnRs16S[1:2]) # qualité de chaque base le long des lectures reverse
```

![](script_16S_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
# Place filtered files in filtered/ subdirectory
#Filtrage et troncature
# But : couper les lectures et éliminer celles de mauvaise qualité.
filtFs16S <- file.path(path16S, "filtered", paste0(sample.names16S, "_F_filt.fastq.gz"))
filtRs16S <- file.path(path16S, "filtered", paste0(sample.names16S, "_R_filt.fastq.gz"))
names(filtFs16S) <- sample.names16S
names(filtRs16S) <- sample.names16S

#file.path() : fabrique un chemin de fichier
```

``` r
out16S <- filterAndTrim(fnFs16S, filtFs16S, fnRs16S, filtRs16S, truncLen=c(300,240),
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread= FALSE) 
head(out16S)
```

    ##                        reads.in reads.out
    ## SRR32120319_1.fastq.gz    61092     40318
    ## SRR32120320_1.fastq.gz    67391     43924
    ## SRR32120321_1.fastq.gz    47357     33134
    ## SRR32120322_1.fastq.gz    46686     36014
    ## SRR32120323_1.fastq.gz    85601     64934
    ## SRR32120324_1.fastq.gz    77769     27940

``` r
# filterAndTrim() : truncLen = longueurs de coupe (valeurs de l'article pour le 16S) ; maxN = 0 : aucune base N ;
# maxEE = 2 : max 2 erreurs attendues par lecture ; truncQ = 2 : coupe à la 1re base de mauvaise qualité ;
# rm.phix : retire le PhiX (contrôle de séquençage)
```

the error rates

``` r
# . Taux d'erreur
# But : apprendre les erreurs du séquenceur
errF16S <- learnErrors(filtFs16S, multithread=TRUE) # learnErrors() : estime la probabilité d'erreur de chaque substitution
```

    ## 105201600 total bases in 350672 reads from 9 samples will be used for learning the error rates.

``` r
errR16S <- learnErrors(filtRs16S, multithread=TRUE)
```

    ## 102251040 total bases in 426046 reads from 11 samples will be used for learning the error rates.

``` r
plotErrors(errF16S, nominalQ=TRUE) # points = erreurs observées, ligne noire = modèle : doit décroître avec la qualité
```

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](script_16S_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

sample inference

``` r
# But : séparer les vraies séquences des erreurs de séquençage
dadaFs16S <- dada(filtFs16S, err=errF16S, multithread=TRUE)  # dada() : algorithme principal de débruitage
```

    ## Sample 1 - 40318 reads in 11857 unique sequences.
    ## Sample 2 - 43924 reads in 16981 unique sequences.
    ## Sample 3 - 33134 reads in 16242 unique sequences.
    ## Sample 4 - 36014 reads in 17289 unique sequences.
    ## Sample 5 - 64934 reads in 30683 unique sequences.
    ## Sample 6 - 27940 reads in 22651 unique sequences.
    ## Sample 7 - 35880 reads in 13685 unique sequences.
    ## Sample 8 - 29259 reads in 16290 unique sequences.
    ## Sample 9 - 39269 reads in 14051 unique sequences.
    ## Sample 10 - 32683 reads in 12791 unique sequences.
    ## Sample 11 - 42691 reads in 17100 unique sequences.
    ## Sample 12 - 25965 reads in 10720 unique sequences.
    ## Sample 13 - 41737 reads in 24088 unique sequences.
    ## Sample 14 - 58407 reads in 23457 unique sequences.
    ## Sample 15 - 43201 reads in 17165 unique sequences.
    ## Sample 16 - 43529 reads in 20502 unique sequences.
    ## Sample 17 - 54080 reads in 26871 unique sequences.
    ## Sample 18 - 61533 reads in 47218 unique sequences.
    ## Sample 19 - 39838 reads in 18544 unique sequences.
    ## Sample 20 - 49052 reads in 20722 unique sequences.
    ## Sample 21 - 50236 reads in 23361 unique sequences.
    ## Sample 22 - 45647 reads in 24815 unique sequences.
    ## Sample 23 - 39505 reads in 19691 unique sequences.
    ## Sample 24 - 50639 reads in 21336 unique sequences.
    ## Sample 25 - 51039 reads in 15982 unique sequences.
    ## Sample 26 - 32776 reads in 22215 unique sequences.
    ## Sample 27 - 30947 reads in 14928 unique sequences.
    ## Sample 28 - 41685 reads in 20187 unique sequences.
    ## Sample 29 - 45183 reads in 21570 unique sequences.
    ## Sample 30 - 47359 reads in 38514 unique sequences.
    ## Sample 31 - 60055 reads in 40055 unique sequences.
    ## Sample 32 - 40150 reads in 12266 unique sequences.
    ## Sample 33 - 32969 reads in 17122 unique sequences.
    ## Sample 34 - 46090 reads in 22187 unique sequences.
    ## Sample 35 - 48851 reads in 9745 unique sequences.
    ## Sample 36 - 30466 reads in 26374 unique sequences.
    ## Sample 37 - 35811 reads in 16791 unique sequences.
    ## Sample 38 - 55905 reads in 26544 unique sequences.
    ## Sample 39 - 33715 reads in 13281 unique sequences.
    ## Sample 40 - 37810 reads in 20787 unique sequences.
    ## Sample 41 - 13996 reads in 4746 unique sequences.
    ## Sample 42 - 40062 reads in 18971 unique sequences.
    ## Sample 43 - 54859 reads in 17975 unique sequences.
    ## Sample 44 - 40444 reads in 18680 unique sequences.
    ## Sample 45 - 18882 reads in 11571 unique sequences.
    ## Sample 46 - 35056 reads in 13521 unique sequences.
    ## Sample 47 - 50679 reads in 21342 unique sequences.
    ## Sample 48 - 58281 reads in 49182 unique sequences.

``` r
dadaRs16S <- dada(filtRs16S, err=errR16S, multithread=TRUE)
```

    ## Sample 1 - 40318 reads in 11020 unique sequences.
    ## Sample 2 - 43924 reads in 15620 unique sequences.
    ## Sample 3 - 33134 reads in 15405 unique sequences.
    ## Sample 4 - 36014 reads in 16240 unique sequences.
    ## Sample 5 - 64934 reads in 29391 unique sequences.
    ## Sample 6 - 27940 reads in 9906 unique sequences.
    ## Sample 7 - 35880 reads in 12858 unique sequences.
    ## Sample 8 - 29259 reads in 10671 unique sequences.
    ## Sample 9 - 39269 reads in 10700 unique sequences.
    ## Sample 10 - 32683 reads in 12323 unique sequences.
    ## Sample 11 - 42691 reads in 13736 unique sequences.
    ## Sample 12 - 25965 reads in 8450 unique sequences.
    ## Sample 13 - 41737 reads in 16040 unique sequences.
    ## Sample 14 - 58407 reads in 19203 unique sequences.
    ## Sample 15 - 43201 reads in 14541 unique sequences.
    ## Sample 16 - 43529 reads in 19363 unique sequences.
    ## Sample 17 - 54080 reads in 24868 unique sequences.
    ## Sample 18 - 61533 reads in 42208 unique sequences.
    ## Sample 19 - 39838 reads in 15941 unique sequences.
    ## Sample 20 - 49052 reads in 20271 unique sequences.
    ## Sample 21 - 50236 reads in 21751 unique sequences.
    ## Sample 22 - 45647 reads in 17255 unique sequences.
    ## Sample 23 - 39505 reads in 19709 unique sequences.
    ## Sample 24 - 50639 reads in 19407 unique sequences.
    ## Sample 25 - 51039 reads in 14405 unique sequences.
    ## Sample 26 - 32776 reads in 18643 unique sequences.
    ## Sample 27 - 30947 reads in 11864 unique sequences.
    ## Sample 28 - 41685 reads in 18919 unique sequences.
    ## Sample 29 - 45183 reads in 19292 unique sequences.
    ## Sample 30 - 47359 reads in 35056 unique sequences.
    ## Sample 31 - 60055 reads in 37791 unique sequences.
    ## Sample 32 - 40150 reads in 11946 unique sequences.
    ## Sample 33 - 32969 reads in 14738 unique sequences.
    ## Sample 34 - 46090 reads in 19240 unique sequences.
    ## Sample 35 - 48851 reads in 5481 unique sequences.
    ## Sample 36 - 30466 reads in 10473 unique sequences.
    ## Sample 37 - 35811 reads in 16587 unique sequences.
    ## Sample 38 - 55905 reads in 21392 unique sequences.
    ## Sample 39 - 33715 reads in 10754 unique sequences.
    ## Sample 40 - 37810 reads in 14984 unique sequences.
    ## Sample 41 - 13996 reads in 3943 unique sequences.
    ## Sample 42 - 40062 reads in 16183 unique sequences.
    ## Sample 43 - 54859 reads in 17381 unique sequences.
    ## Sample 44 - 40444 reads in 15609 unique sequences.
    ## Sample 45 - 18882 reads in 10334 unique sequences.
    ## Sample 46 - 35056 reads in 11138 unique sequences.
    ## Sample 47 - 50679 reads in 17123 unique sequences.
    ## Sample 48 - 58281 reads in 47724 unique sequences.

``` r
dadaFs16S[[1]]  # résumé du 1er échantillon : nombre de variantes trouvées
```

    ## dada-class: object describing DADA2 denoising results
    ## 119 sequence variants were inferred from 11857 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

merges and paired reads

``` r
# Fusion des lectures forward et reverse
# But : réunir chaque paire grâce à leur zone de chevauchement.
mergers16S <- mergePairs(dadaFs16S, filtFs16S, dadaRs16S, filtRs16S, verbose=TRUE)
```

    ## 34954 paired-reads (in 74 unique pairings) successfully merged out of 37338 (in 363 pairings) input.

    ## 38096 paired-reads (in 291 unique pairings) successfully merged out of 42546 (in 714 pairings) input.

    ## 28346 paired-reads (in 241 unique pairings) successfully merged out of 31892 (in 771 pairings) input.

    ## 25148 paired-reads (in 324 unique pairings) successfully merged out of 33798 (in 1047 pairings) input.

    ## 51659 paired-reads (in 736 unique pairings) successfully merged out of 61368 (in 2011 pairings) input.

    ## 8595 paired-reads (in 113 unique pairings) successfully merged out of 26276 (in 275 pairings) input.

    ## 29242 paired-reads (in 137 unique pairings) successfully merged out of 32590 (in 573 pairings) input.

    ## 18185 paired-reads (in 80 unique pairings) successfully merged out of 27082 (in 305 pairings) input.

    ## 31338 paired-reads (in 62 unique pairings) successfully merged out of 37615 (in 382 pairings) input.

    ## 26194 paired-reads (in 133 unique pairings) successfully merged out of 30770 (in 669 pairings) input.

    ## 33067 paired-reads (in 114 unique pairings) successfully merged out of 40773 (in 494 pairings) input.

    ## 20449 paired-reads (in 54 unique pairings) successfully merged out of 24408 (in 289 pairings) input.

    ## 26637 paired-reads (in 188 unique pairings) successfully merged out of 39689 (in 628 pairings) input.

    ## 45616 paired-reads (in 259 unique pairings) successfully merged out of 56179 (in 1095 pairings) input.

    ## 33643 paired-reads (in 196 unique pairings) successfully merged out of 41276 (in 875 pairings) input.

    ## 35625 paired-reads (in 507 unique pairings) successfully merged out of 41281 (in 1215 pairings) input.

    ## 43013 paired-reads (in 469 unique pairings) successfully merged out of 49962 (in 1267 pairings) input.

    ## 22517 paired-reads (in 391 unique pairings) successfully merged out of 48179 (in 1420 pairings) input.

    ## 28667 paired-reads (in 163 unique pairings) successfully merged out of 35521 (in 518 pairings) input.

    ## 42284 paired-reads (in 481 unique pairings) successfully merged out of 47602 (in 1087 pairings) input.

    ## 43447 paired-reads (in 414 unique pairings) successfully merged out of 48139 (in 1366 pairings) input.

    ## 30090 paired-reads (in 185 unique pairings) successfully merged out of 42869 (in 743 pairings) input.

    ## 27604 paired-reads (in 442 unique pairings) successfully merged out of 37230 (in 1087 pairings) input.

    ## 41169 paired-reads (in 271 unique pairings) successfully merged out of 49139 (in 1117 pairings) input.

    ## 41717 paired-reads (in 147 unique pairings) successfully merged out of 49349 (in 798 pairings) input.

    ## 16458 paired-reads (in 256 unique pairings) successfully merged out of 27675 (in 864 pairings) input.

    ## 22416 paired-reads (in 142 unique pairings) successfully merged out of 29263 (in 577 pairings) input.

    ## 29827 paired-reads (in 361 unique pairings) successfully merged out of 39518 (in 1312 pairings) input.

    ## 36888 paired-reads (in 418 unique pairings) successfully merged out of 43037 (in 983 pairings) input.

    ## 12292 paired-reads (in 401 unique pairings) successfully merged out of 33805 (in 1420 pairings) input.

    ## 30215 paired-reads (in 497 unique pairings) successfully merged out of 47884 (in 1705 pairings) input.

    ## 37349 paired-reads (in 178 unique pairings) successfully merged out of 39501 (in 539 pairings) input.

    ## 22812 paired-reads (in 175 unique pairings) successfully merged out of 30373 (in 588 pairings) input.

    ## 36496 paired-reads (in 259 unique pairings) successfully merged out of 42439 (in 1029 pairings) input.

    ## 47178 paired-reads (in 73 unique pairings) successfully merged out of 48362 (in 263 pairings) input.

    ## 5503 paired-reads (in 70 unique pairings) successfully merged out of 28464 (in 307 pairings) input.

    ## 28348 paired-reads (in 347 unique pairings) successfully merged out of 34196 (in 746 pairings) input.

    ## 39312 paired-reads (in 174 unique pairings) successfully merged out of 51726 (in 720 pairings) input.

    ## 26426 paired-reads (in 85 unique pairings) successfully merged out of 32067 (in 369 pairings) input.

    ## 24766 paired-reads (in 156 unique pairings) successfully merged out of 36092 (in 639 pairings) input.

    ## 12310 paired-reads (in 40 unique pairings) successfully merged out of 13590 (in 164 pairings) input.

    ## 27851 paired-reads (in 216 unique pairings) successfully merged out of 37622 (in 1185 pairings) input.

    ## 46846 paired-reads (in 227 unique pairings) successfully merged out of 52792 (in 1041 pairings) input.

    ## 29630 paired-reads (in 152 unique pairings) successfully merged out of 37361 (in 603 pairings) input.

    ## 10902 paired-reads (in 119 unique pairings) successfully merged out of 17098 (in 531 pairings) input.

    ## 27072 paired-reads (in 67 unique pairings) successfully merged out of 33366 (in 311 pairings) input.

    ## 36495 paired-reads (in 170 unique pairings) successfully merged out of 46214 (in 575 pairings) input.

    ## 15244 paired-reads (in 364 unique pairings) successfully merged out of 40333 (in 1455 pairings) input.

``` r
# Inspect the merger data.frame from the first sample
head(mergers16S[[1]])
```

    ##                                                                                                                                                                                                                                                                                                       sequence
    ## 1 GTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGAAGAATAAGTCTGATGTGAAAGCCCTCGGCTTAACCGAGGAACTGCATCGGAAACTGTTTTTCTTGAGTGCAGAAGAGGAGAGTGGAACTCCATGTGTAGCGGTGGAATGCGTAGATATATGGAAGAACACCAGTGGCGAAGGCGGCTCTCTGGTCTGCAACTGACGCTGAGGCTCGAAAGCATGGGTAGCGAACAGGATTAGAAACCCCGGTAGTCCCTGTCTCT
    ## 2 GTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGAAGAATAAGTCTGATGTGAAAGCCCTCGGCTTAACCGAGGAACTGCATCGGAAACTGTTTTTCTTGAGTGCAGAAGAGGAGAGTGGAACTCCATGTGTAGCGGTGGAATGCGTAGATATATGGAAGAACACCAGTGGCGAAGGCGGCTCTCTGGTCTGCAACTGACGCTGAGGCTCGAAAGCATGGGTAGCGAACAGGATTAGATACCCCGGTAGTCCCTGTCTCT
    ## 3 GTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGAAGAATAAGTCTGATGTGAAAGCCCTCGGCTTAACCGAGGAACTGCATCGGAAACTGTTTTTCTTGAGTGCAGAAGAGGAGAGTGGAACTCCATGTGTAGCGGTGGAATGCGTAGATATATGGAAGAACACCAGTGGCGAAGGCGGCTCTCTGGTCTGCAACTGACGCTGAGGCTCGAAAGCATGGGTAGCGAACAGGATTAGATACCCCTGTAGTCCCTGTCTCT
    ## 4 GTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGAAGAATAAGTCTGATGTGAAAGCCCTCGGCTTAACCGAGGAACTGCATCGGAAACTGTTTTTCTTGAGTGCAGAAGAGGAGAGTGGAACTCCATGTGTAGCGGTGGAATGCGTAGATATATGGAAGAACACCAGTGGCGAAGGCGGCTCTCTGGTCTGCAACTGACGCTGAGGCTCGAAAGCATGGGTAGCGAACAGGATTAGAAACCCTGGTAGTCCCTGTCTCT
    ## 5 GTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGAAGAATAAGTCTGATGTGAAAGCCCTCGGCTTAACCGAGGAACTGCATCGGAAACTGTTTTTCTTGAGTGCAGAAGAGGAGAGTGGAACTCCATGTGTAGCGGTGGAATGCGTAGATATATGGAAGAACACCAGTGGCGAAGGCGGCTCTCTGGTCTGCAACTGACGCTGAGGCTCGAAAGCATGGGTAGCGAACAGGATTAGATACCCTTGTAGTCCCTGTCTCT
    ## 6 GTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGAAGAATAAGTCTGATGTGAAAGCCCTCGGCTTAACCGAGGAACTGCATCGGAAACTGTTTTTCTTGAGTGCAGAAGAGGAGAGTGGAACTCCATGTGTAGCGGTGGAATGCGTAGATATATGGAAGAACACCAGTGGCGAAGGCGGCTCTCTGGTCTGCAACTGACGCTGAGGCTCGAAAGCATGGGTAGCGAACAGGATTAGAAACCCTAGTAGTCCCTGTCTCT
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1      1289       1       1    240         0      0      2   TRUE
    ## 2      1230       2       2    240         0      0      2   TRUE
    ## 3      1176       7       5    240         0      0      2   TRUE
    ## 4      1155       3       3    240         0      0      2   TRUE
    ## 5      1137       9      11    240         0      0      2   TRUE
    ## 6      1133       5       4    240         0      0      2   TRUE

``` r
# mergePairs() : fusionne les paires
```

construct sequence table

``` r
#  Table des séquences
# But : construire le tableau échantillons x ASV.
seqtab16S <- makeSequenceTable(mergers16S)   # makeSequenceTable() : nombre de lectures de chaque ASV dans chaque échantillon
dim(seqtab16S) # dim() : nombre d'échantillons et d'ASV
```

    ## [1]   48 5804

``` r
# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab16S))) # longueurs des ASV 
```

    ## 
    ##  300  301  302  303  304  305  306  307  308  309  310  311  312  315  316  317 
    ## 5060    5    9    2    9    4   13    2   30   17   39    3    1    4    4    3 
    ##  318  319  320  321  322  323  324  325  326  327  329  331  332  333  334  335 
    ##   20    9    7    1   14    1    2    2   12    6    1    4   37    4   36    1 
    ##  336  337  339  341  342  343  345  346  347  348  349  350  351  352  353  354 
    ##    1    1    1    1   13    2    2    2   12    1    5   11    6    2    1  120 
    ##  356  357  358  359  360  363  364  365  368  369  372  374  375  377  378  379 
    ##    8    3   40    2    2    2    9    3    1    1    1    2    1    2    1    2 
    ##  382  385  389  392  397  398  399  400  401  404  407  410  412  414  415  416 
    ##    1    2    1    1    2    4    3    1    1    1    8    1    4    1   20    1 
    ##  417  421  426  427  428  429  431  432  434  435  436  437  438  439  440  441 
    ##    1    2    5    1    1    2    2    2    1    2    1    1    2    3   18    1 
    ##  442  446  447  448  449  451  452  459  461  462  464  466  478  479  481  482 
    ##    1    3    1    1    2    5    5    1    4    4   12    1    1    1    3    1 
    ##  484  488  489  493  494  495  504  505  509  515  516  519  525 
    ##    1    6    4    9    1    1    5    1    4    1    3    1    1

remove chimeras

``` r
#  Suppression des chimères
# But : retirer les séquences artificielles formées pendant la PCR
seqtab.nochim16S <- removeBimeraDenovo(seqtab16S, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 1291 bimeras out of 5804 input sequences.

``` r
dim(seqtab.nochim16S)
```

    ## [1]   48 4513

``` r
sum(seqtab.nochim16S)/sum(seqtab16S)
```

    ## [1] 0.9341482

Track reads through the pipeline

``` r
#  Suivi des lectures
# But : voir combien de lectures restent après chaque étape.
getN16S <- function(x) sum(getUniques(x)) # getN18S() : fonction qui compte le nombre total de lectures
track16S <- cbind(out16S, sapply(dadaFs16S, getN16S), sapply(dadaRs16S, getN16S), sapply(mergers16S, getN16S), rowSums(seqtab.nochim16S))

# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)

colnames(track16S) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track16S) <- sample.names16S
head(track16S)
```

    ##             input filtered denoisedF denoisedR merged nonchim
    ## SRR32120319 61092    40318     37911     38966  34954   34928
    ## SRR32120320 67391    43924     42764     43033  38096   36684
    ## SRR32120321 47357    33134     32140     32377  28346   27631
    ## SRR32120322 46686    36014     34351     35024  25148   20531
    ## SRR32120323 85601    64934     62450     62865  51659   41774
    ## SRR32120324 77769    27940     26418     27469   8595    7170

Assign taxonomy

``` r
#  Taxonomie 
# assignTaxonomy() avec SILVA, 
taxa16S <- assignTaxonomy(seqtab.nochim16S, "/home/rstudio/tutoriel_dada2/silva_nr99_v138.2_toGenus_trainset.fa.gz?download=1", multithread=TRUE)
```

``` r
taxa.print16S <- taxa16S # Removing sequence rownames for display only
rownames(taxa.print16S) <- NULL
head(taxa.print16S)
```

    ##      Kingdom    Phylum      Class     Order             Family            
    ## [1,] "Bacteria" "Bacillota" "Bacilli" "Lactobacillales" "Lactobacillaceae"
    ## [2,] "Bacteria" "Bacillota" "Bacilli" "Lactobacillales" "Lactobacillaceae"
    ## [3,] "Bacteria" "Bacillota" "Bacilli" "Lactobacillales" "Lactobacillaceae"
    ## [4,] "Bacteria" "Bacillota" "Bacilli" "Lactobacillales" "Lactobacillaceae"
    ## [5,] "Bacteria" "Bacillota" "Bacilli" "Lactobacillales" "Lactobacillaceae"
    ## [6,] "Bacteria" "Bacillota" "Bacilli" "Lactobacillales" "Lactobacillaceae"
    ##      Genus          
    ## [1,] "Lactobacillus"
    ## [2,] "Lactobacillus"
    ## [3,] "Lactobacillus"
    ## [4,] "Lactobacillus"
    ## [5,] "Lactobacillus"
    ## [6,] "Lactobacillus"

``` r
#  Phyloseq (comme dans le tutoriel)
# But : réunir table d'ASV, données des échantillons et taxonomie dans un seul objet.
library(phyloseq)    # regroupe table d'ASV, taxonomie et données des échantillons
library(Biostrings)  # manipuler des séquences ADN
```

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

``` r
library(ggplot2)     # graphiques
library(readxl)      # lire les fichiers Excel
library(vegan)       # indices de diversité
```

    ## Loading required package: permute

``` r
theme_set(theme_bw())   # fond blanc pour les graphiques
dir.create("figures", showWarnings = FALSE)


# 1. Données des échantillons (groupes CC / DC / PC)

sra  <- read.csv("SraRunTable (1).csv", check.names = FALSE, stringsAsFactors = FALSE)   # read.csv() : lit un fichier csv
clin <- read_excel("41598_2025_14573_MOESM1_ESM.xlsx", sheet = "Participants", skip = 2, n_max = 48)  # skip = lignes de titre à sauter
clin <- as.data.frame(clin)
names(clin) <- trimws(names(clin))                    # trimws() : enlève les espaces parasites
clin[["Library Name"]] <- paste0("GM1926-", clin$ID)  # le "Library Name" du SRA (GM1926-10) correspond à l'ID 10 de l'article

meta <- merge(sra, clin, by = "Library Name")         # merge() : relie les deux tableaux par la colonne commune
rownames(meta) <- meta$Run                            # les noms de lignes = numéros SRR, comme dans seqtab
meta$Subgroup <- factor(meta$Subgroup, levels = c("CC", "DC", "PC"))   # CC = témoins, DC = dysbiose, PC = pathogènes

stopifnot(all(rownames(seqtab.nochim16S) %in% rownames(meta)))   # stopifnot() : s'arrête si un échantillon n'a pas ses données
table(meta[rownames(seqtab.nochim16S), "Subgroup"])              # attendu : 16 / 16 / 16 comme dans larticle
```

    ## 
    ## CC DC PC 
    ## 16 16 16

``` r
# 2. Phyloseq (comme dans le tutoriel DADA2)

samdf <- meta[rownames(seqtab.nochim16S), ]   # données des échantillons, dans le même ordre que la table d'ASV

# phyloseq() : réunit table d'ASV, données des échantillons et taxonomie dans un seul objet
ps <- phyloseq(otu_table(seqtab.nochim16S, taxa_are_rows = FALSE), sample_data(samdf), tax_table(taxa16S))

dna <- Biostrings::DNAStringSet(taxa_names(ps))   # séquences ADN des ASV, gardées à part
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))   # ASV1, ASV2...
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 4513 taxa and 48 samples ]
    ## sample_data() Sample Data:       [ 48 samples by 53 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 4513 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 4513 reference sequences ]

``` r
# Diversité alpha par groupe (Shannon et Simpson)
plot_richness(ps, x = "Subgroup", measures = c("Shannon", "Simpson"), color = "Subgroup")
```

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](script_16S_files/figure-gfm/unnamed-chunk-23-1.png)<!-- -->

``` r
# Abondances relatives, puis ordination NMDS (distance de Bray-Curtis)
ps.prop <- transform_sample_counts(ps, function(otu) otu / sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method = "NMDS", distance = "bray")
```

    ## Run 0 stress 0.1578923 
    ## Run 1 stress 0.161002 
    ## Run 2 stress 0.1649734 
    ## Run 3 stress 0.1646848 
    ## Run 4 stress 0.1647075 
    ## Run 5 stress 0.1637343 
    ## Run 6 stress 0.162982 
    ## Run 7 stress 0.1628652 
    ## Run 8 stress 0.1627597 
    ## Run 9 stress 0.1590951 
    ## Run 10 stress 0.1682976 
    ## Run 11 stress 0.1622317 
    ## Run 12 stress 0.1529863 
    ## ... New best solution
    ## ... Procrustes: rmse 0.07591402  max resid 0.3780621 
    ## Run 13 stress 0.1626854 
    ## Run 14 stress 0.1672269 
    ## Run 15 stress 0.1605127 
    ## Run 16 stress 0.1571155 
    ## Run 17 stress 0.1590896 
    ## Run 18 stress 0.1590825 
    ## Run 19 stress 0.1658903 
    ## Run 20 stress 0.1649733 
    ## *** Best solution was not repeated -- monoMDS stopping criteria:
    ##      1: no. of iterations >= maxit
    ##     18: stress ratio > sratmax
    ##      1: scale factor of the gradient < sfgrmin

``` r
plot_ordination(ps.prop, ord.nmds.bray, color = "Subgroup", title = "Bray NMDS")
```

![](script_16S_files/figure-gfm/unnamed-chunk-23-2.png)<!-- -->

``` r
# Les 20 ASV les plus abondantes, par famille
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU / sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)
plot_bar(ps.top20, x = "ID", fill = "Family") + facet_wrap(~Subgroup, scales = "free_x")
```

![](script_16S_files/figure-gfm/unnamed-chunk-23-3.png)<!-- -->
