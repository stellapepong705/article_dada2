Script 18S: tutoriel DADA2 de l’article Characterization of vaginal
prokaryotes and eukaryotes microbiota and its link to sexually
transmitted infections
================

``` r
# 1. Préparation
# But : charger les packages et repérer les fichiers fastq 18S.
library(dada2)      # package du tutoriel : débruitage des lectures et création des ASV
```

    ## Loading required package: Rcpp

``` r
library(ggplot2)    # graphiques
library(readxl)     # lire les fichiers Excel de l'article

path18S <- "/home/rstudio/article_dada2/data/fastq_18S"   # dossier des fastq 18S
list.files(path18S)                                        # list.files() : liste le contenu du dossier, pour vérifier
```

    ##  [1] "filtered"               "SRR32164470_1.fastq.gz" "SRR32164470_2.fastq.gz"
    ##  [4] "SRR32164471_1.fastq.gz" "SRR32164471_2.fastq.gz" "SRR32164472_1.fastq.gz"
    ##  [7] "SRR32164472_2.fastq.gz" "SRR32164473_1.fastq.gz" "SRR32164473_2.fastq.gz"
    ## [10] "SRR32164474_1.fastq.gz" "SRR32164474_2.fastq.gz" "SRR32164475_1.fastq.gz"
    ## [13] "SRR32164475_2.fastq.gz" "SRR32164476_1.fastq.gz" "SRR32164476_2.fastq.gz"
    ## [16] "SRR32164477_1.fastq.gz" "SRR32164477_2.fastq.gz" "SRR32164478_1.fastq.gz"
    ## [19] "SRR32164478_2.fastq.gz" "SRR32164479_1.fastq.gz" "SRR32164479_2.fastq.gz"
    ## [22] "SRR32164480_1.fastq.gz" "SRR32164480_2.fastq.gz" "SRR32164481_1.fastq.gz"
    ## [25] "SRR32164481_2.fastq.gz" "SRR32164482_1.fastq.gz" "SRR32164482_2.fastq.gz"
    ## [28] "SRR32164483_1.fastq.gz" "SRR32164483_2.fastq.gz" "SRR32164484_1.fastq.gz"
    ## [31] "SRR32164484_2.fastq.gz" "SRR32164485_1.fastq.gz" "SRR32164485_2.fastq.gz"
    ## [34] "SRR32164486_1.fastq.gz" "SRR32164486_2.fastq.gz" "SRR32164487_1.fastq.gz"
    ## [37] "SRR32164487_2.fastq.gz" "SRR32164488_1.fastq.gz" "SRR32164488_2.fastq.gz"
    ## [40] "SRR32164489_1.fastq.gz" "SRR32164489_2.fastq.gz" "SRR32164490_1.fastq.gz"
    ## [43] "SRR32164490_2.fastq.gz" "SRR32164491_1.fastq.gz" "SRR32164491_2.fastq.gz"
    ## [46] "SRR32164492_1.fastq.gz" "SRR32164492_2.fastq.gz" "SRR32164493_1.fastq.gz"
    ## [49] "SRR32164493_2.fastq.gz" "SRR32164494_1.fastq.gz" "SRR32164494_2.fastq.gz"
    ## [52] "SRR32164495_1.fastq.gz" "SRR32164495_2.fastq.gz" "SRR32164496_1.fastq.gz"
    ## [55] "SRR32164496_2.fastq.gz" "SRR32164497_1.fastq.gz" "SRR32164497_2.fastq.gz"
    ## [58] "SRR32164498_1.fastq.gz" "SRR32164498_2.fastq.gz" "SRR32164499_1.fastq.gz"
    ## [61] "SRR32164499_2.fastq.gz" "SRR32164500_1.fastq.gz" "SRR32164500_2.fastq.gz"
    ## [64] "SRR32164501_1.fastq.gz" "SRR32164501_2.fastq.gz" "SRR32164502_1.fastq.gz"
    ## [67] "SRR32164502_2.fastq.gz" "SRR32164503_1.fastq.gz" "SRR32164503_2.fastq.gz"
    ## [70] "SRR32164504_1.fastq.gz" "SRR32164504_2.fastq.gz" "SRR32164505_1.fastq.gz"
    ## [73] "SRR32164505_2.fastq.gz" "SRR32164506_1.fastq.gz" "SRR32164506_2.fastq.gz"
    ## [76] "SRR32164507_1.fastq.gz" "SRR32164507_2.fastq.gz" "SRR32164508_1.fastq.gz"
    ## [79] "SRR32164508_2.fastq.gz" "SRR32164509_1.fastq.gz" "SRR32164509_2.fastq.gz"
    ## [82] "SRR32164510_1.fastq.gz" "SRR32164510_2.fastq.gz" "SRR32164511_1.fastq.gz"
    ## [85] "SRR32164511_2.fastq.gz" "SRR32164512_1.fastq.gz" "SRR32164512_2.fastq.gz"
    ## [88] "SRR32164513_1.fastq.gz" "SRR32164513_2.fastq.gz" "SRR32164514_1.fastq.gz"
    ## [91] "SRR32164514_2.fastq.gz" "SRR32164515_1.fastq.gz" "SRR32164515_2.fastq.gz"
    ## [94] "SRR32164516_1.fastq.gz" "SRR32164516_2.fastq.gz" "SRR32164517_1.fastq.gz"
    ## [97] "SRR32164517_2.fastq.gz"

``` r
# sort() : tri alphabétique, pour que forward et reverse restent dans le même ordre
fnFs18S <- sort(list.files(path18S, pattern = "_1.fastq.gz", full.names = TRUE))
fnRs18S <- sort(list.files(path18S, pattern = "_2.fastq.gz", full.names = TRUE))
# basename() : nom du fichier sans le dossier ; strsplit() : coupe le nom au "_" ; on garde le 1er morceau (le SRR)
sample.names18S <- sapply(strsplit(basename(fnFs18S), "_"), `[`, 1)
length(fnFs18S)   # doit afficher 48
```

    ## [1] 48

``` r
# 2. Qualité des lectures
# But : voir où la qualité baisse, pour justifier les longueurs de coupe.
plotQualityProfile(fnFs18S[1:2])   # qualité de chaque base le long des lectures forward
```

![](script_18S_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
plotQualityProfile(fnRs18S[1:2])   # idem pour les reverse
```

![](script_18S_files/figure-gfm/unnamed-chunk-2-2.png)<!-- -->

``` r
# 3. Filtrage et troncature
# But : couper les lectures et éliminer celles de mauvaise qualité.
filtFs18S <- file.path(path18S, "filtered", paste0(sample.names18S, "_F_filt.fastq.gz"))   # file.path() : fabrique un chemin de fichier
filtRs18S <- file.path(path18S, "filtered", paste0(sample.names18S, "_R_filt.fastq.gz"))
names(filtFs18S) <- sample.names18S
names(filtRs18S) <- sample.names18S

# filterAndTrim() : truncLen = longueurs de coupe (valeurs de l'article pour le 18S) ; maxN = 0 : aucune base N ;
# maxEE = 2 : max 2 erreurs attendues par lecture ; truncQ = 2 : coupe à la 1re base de mauvaise qualité ;
# rm.phix : retire le PhiX (contrôle de séquençage)

out18S <- filterAndTrim(fnFs18S, filtFs18S, fnRs18S, filtRs18S, truncLen = c(210, 190),
                        maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE,
                        compress = TRUE, multithread = FALSE)
head(out18S)
```

    ##                        reads.in reads.out
    ## SRR32164470_1.fastq.gz    22386     17026
    ## SRR32164471_1.fastq.gz   118449    103164
    ## SRR32164472_1.fastq.gz    84607     71992
    ## SRR32164473_1.fastq.gz   114919     98798
    ## SRR32164474_1.fastq.gz   121303    104627
    ## SRR32164475_1.fastq.gz    35685     31019

``` r
# 4. Taux d'erreur
# But : apprendre les erreurs du séquenceur 
errF18S <- learnErrors(filtFs18S, multithread = TRUE)   # learnErrors() : estime la probabilité d'erreur de chaque substitution
```

    ## 105400890 total bases in 501909 reads from 7 samples will be used for learning the error rates.

``` r
errR18S <- learnErrors(filtRs18S, multithread = TRUE)
```

    ## 109698970 total bases in 577363 reads from 8 samples will be used for learning the error rates.

``` r
saveRDS(errF18S, "errF18S.rds"); saveRDS(errR18S, "errR18S.rds")   # saveRDS() : sauvegarde l'objet dans un fichier
plotErrors(errF18S, nominalQ = TRUE)   # points = erreurs observées, ligne noire = modèle : doit décroître avec la qualité
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](script_18S_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
# 5. Inférence des ASV
# But : séparer les vraies séquences des erreurs de séquençage .
dadaFs18S <- dada(filtFs18S, err = errF18S, multithread = TRUE)   # dada() : algorithme principal de débruitage
```

    ## Sample 1 - 17026 reads in 4711 unique sequences.
    ## Sample 2 - 103164 reads in 11809 unique sequences.
    ## Sample 3 - 71992 reads in 8715 unique sequences.
    ## Sample 4 - 98798 reads in 13462 unique sequences.
    ## Sample 5 - 104627 reads in 14009 unique sequences.
    ## Sample 6 - 31019 reads in 3005 unique sequences.
    ## Sample 7 - 75283 reads in 9335 unique sequences.
    ## Sample 8 - 75454 reads in 6652 unique sequences.
    ## Sample 9 - 83148 reads in 10101 unique sequences.
    ## Sample 10 - 64088 reads in 6270 unique sequences.
    ## Sample 11 - 104517 reads in 11400 unique sequences.
    ## Sample 12 - 90171 reads in 12109 unique sequences.
    ## Sample 13 - 44071 reads in 4055 unique sequences.
    ## Sample 14 - 65438 reads in 8913 unique sequences.
    ## Sample 15 - 82881 reads in 9964 unique sequences.
    ## Sample 16 - 92545 reads in 8275 unique sequences.
    ## Sample 17 - 99041 reads in 9910 unique sequences.
    ## Sample 18 - 21486 reads in 2637 unique sequences.
    ## Sample 19 - 86415 reads in 10566 unique sequences.
    ## Sample 20 - 83224 reads in 9911 unique sequences.
    ## Sample 21 - 75485 reads in 10152 unique sequences.
    ## Sample 22 - 67457 reads in 8752 unique sequences.
    ## Sample 23 - 72420 reads in 8566 unique sequences.
    ## Sample 24 - 105714 reads in 10178 unique sequences.
    ## Sample 25 - 85672 reads in 10691 unique sequences.
    ## Sample 26 - 94885 reads in 13049 unique sequences.
    ## Sample 27 - 72958 reads in 9660 unique sequences.
    ## Sample 28 - 105911 reads in 12702 unique sequences.
    ## Sample 29 - 39426 reads in 3226 unique sequences.
    ## Sample 30 - 76994 reads in 9090 unique sequences.
    ## Sample 31 - 89433 reads in 9088 unique sequences.
    ## Sample 32 - 35625 reads in 3428 unique sequences.
    ## Sample 33 - 66241 reads in 8851 unique sequences.
    ## Sample 34 - 66506 reads in 6540 unique sequences.
    ## Sample 35 - 86197 reads in 9648 unique sequences.
    ## Sample 36 - 43315 reads in 3699 unique sequences.
    ## Sample 37 - 54118 reads in 5681 unique sequences.
    ## Sample 38 - 68944 reads in 9821 unique sequences.
    ## Sample 39 - 77139 reads in 11279 unique sequences.
    ## Sample 40 - 39667 reads in 3514 unique sequences.
    ## Sample 41 - 45618 reads in 8304 unique sequences.
    ## Sample 42 - 73971 reads in 12043 unique sequences.
    ## Sample 43 - 66189 reads in 6657 unique sequences.
    ## Sample 44 - 87359 reads in 9948 unique sequences.
    ## Sample 45 - 27727 reads in 5732 unique sequences.
    ## Sample 46 - 54638 reads in 4692 unique sequences.
    ## Sample 47 - 85701 reads in 9729 unique sequences.
    ## Sample 48 - 41460 reads in 5137 unique sequences.

``` r
dadaRs18S <- dada(filtRs18S, err = errR18S, multithread = TRUE)
```

    ## Sample 1 - 17026 reads in 4079 unique sequences.
    ## Sample 2 - 103164 reads in 18577 unique sequences.
    ## Sample 3 - 71992 reads in 15489 unique sequences.
    ## Sample 4 - 98798 reads in 20238 unique sequences.
    ## Sample 5 - 104627 reads in 21728 unique sequences.
    ## Sample 6 - 31019 reads in 3759 unique sequences.
    ## Sample 7 - 75283 reads in 12726 unique sequences.
    ## Sample 8 - 75454 reads in 8731 unique sequences.
    ## Sample 9 - 83148 reads in 12679 unique sequences.
    ## Sample 10 - 64088 reads in 9309 unique sequences.
    ## Sample 11 - 104517 reads in 15046 unique sequences.
    ## Sample 12 - 90171 reads in 15489 unique sequences.
    ## Sample 13 - 44071 reads in 5518 unique sequences.
    ## Sample 14 - 65438 reads in 14141 unique sequences.
    ## Sample 15 - 82881 reads in 12444 unique sequences.
    ## Sample 16 - 92545 reads in 11185 unique sequences.
    ## Sample 17 - 99041 reads in 13555 unique sequences.
    ## Sample 18 - 21486 reads in 3319 unique sequences.
    ## Sample 19 - 86415 reads in 13628 unique sequences.
    ## Sample 20 - 83224 reads in 14026 unique sequences.
    ## Sample 21 - 75485 reads in 13924 unique sequences.
    ## Sample 22 - 67457 reads in 10720 unique sequences.
    ## Sample 23 - 72420 reads in 13197 unique sequences.
    ## Sample 24 - 105714 reads in 14052 unique sequences.
    ## Sample 25 - 85672 reads in 16551 unique sequences.
    ## Sample 26 - 94885 reads in 15900 unique sequences.
    ## Sample 27 - 72958 reads in 12168 unique sequences.
    ## Sample 28 - 105911 reads in 17613 unique sequences.
    ## Sample 29 - 39426 reads in 3982 unique sequences.
    ## Sample 30 - 76994 reads in 11477 unique sequences.
    ## Sample 31 - 89433 reads in 13205 unique sequences.
    ## Sample 32 - 35625 reads in 3447 unique sequences.
    ## Sample 33 - 66241 reads in 11499 unique sequences.
    ## Sample 34 - 66506 reads in 8901 unique sequences.
    ## Sample 35 - 86197 reads in 12614 unique sequences.
    ## Sample 36 - 43315 reads in 4693 unique sequences.
    ## Sample 37 - 54118 reads in 15369 unique sequences.
    ## Sample 38 - 68944 reads in 9781 unique sequences.
    ## Sample 39 - 77139 reads in 11640 unique sequences.
    ## Sample 40 - 39667 reads in 4961 unique sequences.
    ## Sample 41 - 45618 reads in 12290 unique sequences.
    ## Sample 42 - 73971 reads in 14851 unique sequences.
    ## Sample 43 - 66189 reads in 12832 unique sequences.
    ## Sample 44 - 87359 reads in 13914 unique sequences.
    ## Sample 45 - 27727 reads in 3930 unique sequences.
    ## Sample 46 - 54638 reads in 6699 unique sequences.
    ## Sample 47 - 85701 reads in 15169 unique sequences.
    ## Sample 48 - 41460 reads in 11166 unique sequences.

``` r
saveRDS(dadaFs18S, "dadaFs18S.rds"); saveRDS(dadaRs18S, "dadaRs18S.rds")
dadaFs18S[[1]]   # résumé du 1er échantillon : nombre de variantes trouvées
```

    ## dada-class: object describing DADA2 denoising results
    ## 36 sequence variants were inferred from 4711 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

``` r
# 6. Fusion des lectures forward et reverse
# But : réunir chaque paire grâce à leur zone de chevauchement.
mergers18S <- mergePairs(dadaFs18S, filtFs18S, dadaRs18S, filtRs18S, verbose = TRUE)   # mergePairs() : fusionne les paires
```

    ## 16760 paired-reads (in 30 unique pairings) successfully merged out of 16927 (in 68 pairings) input.

    ## 98910 paired-reads (in 90 unique pairings) successfully merged out of 102693 (in 201 pairings) input.

    ## 68796 paired-reads (in 80 unique pairings) successfully merged out of 71601 (in 135 pairings) input.

    ## 94699 paired-reads (in 93 unique pairings) successfully merged out of 98231 (in 249 pairings) input.

    ## 100956 paired-reads (in 96 unique pairings) successfully merged out of 104191 (in 207 pairings) input.

    ## 29187 paired-reads (in 43 unique pairings) successfully merged out of 30865 (in 71 pairings) input.

    ## 72298 paired-reads (in 71 unique pairings) successfully merged out of 74870 (in 132 pairings) input.

    ## 71014 paired-reads (in 79 unique pairings) successfully merged out of 74957 (in 123 pairings) input.

    ## 79050 paired-reads (in 87 unique pairings) successfully merged out of 82288 (in 164 pairings) input.

    ## 61225 paired-reads (in 68 unique pairings) successfully merged out of 63831 (in 118 pairings) input.

    ## 99186 paired-reads (in 111 unique pairings) successfully merged out of 103974 (in 251 pairings) input.

    ## 84483 paired-reads (in 124 unique pairings) successfully merged out of 89028 (in 255 pairings) input.

    ## 40763 paired-reads (in 63 unique pairings) successfully merged out of 43796 (in 107 pairings) input.

    ## 62514 paired-reads (in 90 unique pairings) successfully merged out of 65027 (in 177 pairings) input.

    ## 78472 paired-reads (in 119 unique pairings) successfully merged out of 82295 (in 201 pairings) input.

    ## 88736 paired-reads (in 76 unique pairings) successfully merged out of 92227 (in 132 pairings) input.

    ## 94294 paired-reads (in 110 unique pairings) successfully merged out of 98478 (in 182 pairings) input.

    ## 20144 paired-reads (in 46 unique pairings) successfully merged out of 21306 (in 62 pairings) input.

    ## 82712 paired-reads (in 86 unique pairings) successfully merged out of 85968 (in 188 pairings) input.

    ## 79855 paired-reads (in 70 unique pairings) successfully merged out of 82812 (in 154 pairings) input.

    ## 71969 paired-reads (in 71 unique pairings) successfully merged out of 75002 (in 155 pairings) input.

    ## 63663 paired-reads (in 102 unique pairings) successfully merged out of 66746 (in 184 pairings) input.

    ## 69762 paired-reads (in 54 unique pairings) successfully merged out of 72144 (in 103 pairings) input.

    ## 101065 paired-reads (in 85 unique pairings) successfully merged out of 105294 (in 165 pairings) input.

    ## 82362 paired-reads (in 76 unique pairings) successfully merged out of 85364 (in 161 pairings) input.

    ## 89089 paired-reads (in 169 unique pairings) successfully merged out of 93969 (in 313 pairings) input.

    ## 67744 paired-reads (in 142 unique pairings) successfully merged out of 72029 (in 271 pairings) input.

    ## 102168 paired-reads (in 90 unique pairings) successfully merged out of 105626 (in 185 pairings) input.

    ## 37344 paired-reads (in 42 unique pairings) successfully merged out of 39311 (in 67 pairings) input.

    ## 72313 paired-reads (in 116 unique pairings) successfully merged out of 76311 (in 230 pairings) input.

    ## 84962 paired-reads (in 87 unique pairings) successfully merged out of 89004 (in 157 pairings) input.

    ## 33935 paired-reads (in 25 unique pairings) successfully merged out of 35525 (in 40 pairings) input.

    ## 63403 paired-reads (in 76 unique pairings) successfully merged out of 65900 (in 145 pairings) input.

    ## 62800 paired-reads (in 87 unique pairings) successfully merged out of 66013 (in 163 pairings) input.

    ## 82545 paired-reads (in 82 unique pairings) successfully merged out of 85753 (in 143 pairings) input.

    ## 41059 paired-reads (in 37 unique pairings) successfully merged out of 43164 (in 60 pairings) input.

    ## 53111 paired-reads (in 64 unique pairings) successfully merged out of 53752 (in 136 pairings) input.

    ## 65994 paired-reads (in 81 unique pairings) successfully merged out of 68456 (in 156 pairings) input.

    ## 73922 paired-reads (in 79 unique pairings) successfully merged out of 76744 (in 194 pairings) input.

    ## 37517 paired-reads (in 43 unique pairings) successfully merged out of 39515 (in 65 pairings) input.

    ## 44710 paired-reads (in 51 unique pairings) successfully merged out of 45354 (in 128 pairings) input.

    ## 71661 paired-reads (in 88 unique pairings) successfully merged out of 73604 (in 187 pairings) input.

    ## 64479 paired-reads (in 53 unique pairings) successfully merged out of 65988 (in 100 pairings) input.

    ## 83208 paired-reads (in 112 unique pairings) successfully merged out of 86687 (in 225 pairings) input.

    ## 26758 paired-reads (in 46 unique pairings) successfully merged out of 26915 (in 81 pairings) input.

    ## 51858 paired-reads (in 49 unique pairings) successfully merged out of 54478 (in 89 pairings) input.

    ## 81925 paired-reads (in 95 unique pairings) successfully merged out of 85111 (in 177 pairings) input.

    ## 40091 paired-reads (in 51 unique pairings) successfully merged out of 41269 (in 101 pairings) input.

``` r
head(mergers18S[[1]])
```

    ##                                                                                                                                                                                                                                                            sequence
    ## 1                                TGTGTATAAGAGACAGGTACACACCGCCCGTCGCTACTACCGATTGGATGGTTTAGTGAGGCCCTCGGATCGGCCCCGCCGGGGTCGGCCCACGGCCCTGGCGGAGCGCTGAGAAGACGGTCGAACTTGACTATCTAGAGGAAGTAAAAGTCGTAACAAGGTTTCCGTAGGTGAACCTGCAGAAGGATCACTGTCTCTTATACACATCTCCGAGCCCACGAGACTC
    ## 2 CTACACACGAGTCCTCGTCGGCAGCGTCAGATGTGTATAAGAGACAGGTACACACCGCCCGTCACACCATGGGAGTCTGCAATGCCCAAAGCCGGTGGCCTAACCTTCGGGAAGGAGCCGTCTAAGGCAGGGCAGATGACTGGGGTGAAGTCGTAACAAGGTAGCCGTAGGTGAACCTGCAGAAGGATCACTGTCTCTTATACACATCTCCGAGCCCACGAGACTCGTTAGAATCTCGTATGCCGTCTTCTGCTTGA
    ## 3                               ATGTGTATAAGAGACAGGTACACACCGCCCGTCGCTACTACTGATAGGATGGTTTAGTGAGGCCCTTGGATGGGCCCCGCCAGGTCAGCCCACTGCCCTGGCAGAGCACTGAGAAGACAGGCGAACTTGACTATCTAGAGGAAGTAAAAGTCCTAACAAAGTTTCGGTAGGTGAACCTGCAGAAGGATCACTGTCTCTTATACACATCTCCGAGCCCACGAGACTCG
    ## 4                               ATGTGTATAAGAGACAGGTACACACCGCCCGTCGCTACTACTGATAGGATGGTTTAGTGAGGCCCTCGGATGGGCCCCGCCAGGTCAGCCCACTACCCTGGCAGAGCGCTGAGAAGACAGGTGAACTTGACTATCTAGAGGAAGTAAAAGTCCTAACAAAGTTTCGGTAGGTGAACCTGCAGAAGGATCACTGTCTCTTATACACATCTCCGAGCCCACGAGACTCG
    ## 5                               ATGTGTATAAGAGACAGGTACACACCGCCCGTCTCTACTACTGATAGGATGGTTTAGTGAGGTCCTCGGATCGGCCCCGCCGGGTCAGCCCACTGCCCTGGTGGAGCGCTGAGAAGACAGTCAAACTTGACTATCTAGAGGAAGTAAAAGTCGTAACAAAGTTTCAGTAGGTGAACCTGCAGAAGGATCACTGTCTCTTATACACATCTCCGAGCCCACGAGACTCG
    ## 6                               ATGTGTATAAGAGACAGGTACACACCGCCCGTCGCTACTACTGATAGGATGGTTTAGTGAGGCCCTTGGATGGGCCCCGCCAGGTCAGCCCACTGCCCTGGCAGAGCACTGAGAAGACAGGCGAACTTGACTATATAGAGGAAGTAAAAGTCCTAACAAAGTTTCGGTAGGTGAACCTGCAGAAGGATCACTGTCTCTTATACACATCTCCGAGCCCACGAGACTCG
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1     10904       1       1    174         0      0      2   TRUE
    ## 2      2195       2       3    143         0      0      1   TRUE
    ## 3      1056       3       2    173         0      0      2   TRUE
    ## 4       573       4       4    173         0      0      2   TRUE
    ## 5       466       5       5    173         0      0      2   TRUE
    ## 6       343       6       6    173         0      0      2   TRUE

``` r
# Contrôle (hors tutoriel) : part des lectures débruitées qui ont été fusionnées. Si < 0,5, le V9 est plus court que les lectures.
summary(sapply(mergers18S, function(x) sum(getUniques(x))) / sapply(dadaFs18S, function(x) sum(getUniques(x))))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.9289  0.9506  0.9592  0.9583  0.9629  0.9896

``` r
# 7. Table des séquences
# But : construire le tableau échantillons x ASV.
seqtab18S <- makeSequenceTable(mergers18S)   # makeSequenceTable() : nombre de lectures de chaque ASV dans chaque échantillon
dim(seqtab18S)                                # dim() : nombre d'échantillons et d'ASV
```

    ## [1]   48 1865

``` r
table(nchar(getSequences(seqtab18S)))        # longueurs des ASV : pour le V9, on attend des séquences courtes
```

    ## 
    ## 210 211 212 213 214 215 216 217 218 219 220 221 222 223 224 225 226 227 228 229 
    ##  38   5   1   3   3   3   5   5   6   2   6   5   4   1   1   1 200 533   4  42 
    ## 230 231 232 233 234 235 237 238 239 240 241 242 244 245 246 247 248 249 250 251 
    ##   3  74  30   2   4   1   2   2   7   1   4   2   2  25  12   7  16   3   7   2 
    ## 252 253 254 255 256 257 258 259 260 261 262 263 264 265 266 267 268 269 270 271 
    ##   1   9   4  21   7 440  32   8   7   6   4  27   2   8   3   3  55   1   7   3 
    ## 273 275 276 277 278 280 281 282 283 284 287 288 290 291 293 296 298 299 301 302 
    ##   1   4   2   3   1   2   1   1   1   2   2   1   1   2   7   3   2   3   1   1 
    ## 305 306 308 310 312 313 314 316 317 318 319 320 323 324 325 327 328 329 331 332 
    ##   2   5   1   1   1   1   2   2   2   7   1   1   2   5   6   2   2   2   1   2 
    ## 333 335 336 338 339 346 348 349 352 354 362 364 366 367 368 370 371 372 373 374 
    ##   1   3   1   1   1   4   4   3   1   1   1   7   3   1   2   1   1   1   4   1 
    ## 376 378 381 382 383 384 385 387 
    ##   1   1   1   1   4   1   2   1

``` r
# 8. Suppression des chimères
# But : retirer les séquences artificielles formées pendant la PCR.
# (l'article a utilisé minFoldParentOverAbundance = 4 ; on garde le réglage par défaut du tutoriel)
seqtab.nochim18S <- removeBimeraDenovo(seqtab18S, method = "consensus", multithread = TRUE, verbose = TRUE)
```

    ## Identified 583 bimeras out of 1865 input sequences.

``` r
dim(seqtab.nochim18S)
```

    ## [1]   48 1282

``` r
sum(seqtab.nochim18S) / sum(seqtab18S)   # part des lectures conservées
```

    ## [1] 0.9624945

``` r
# 9. Suivi des lectures
# But : voir combien de lectures restent après chaque étape.
getN18S <- function(x) sum(getUniques(x))   # getN18S() : fonction qui compte le nombre total de lectures
track18S <- cbind(out18S, sapply(dadaFs18S, getN18S), sapply(dadaRs18S, getN18S), sapply(mergers18S, getN18S), rowSums(seqtab.nochim18S))
colnames(track18S) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track18S) <- sample.names18S
head(track18S)
```

    ##              input filtered denoisedF denoisedR merged nonchim
    ## SRR32164470  22386    17026     16936     16961  16760   16288
    ## SRR32164471 118449   103164    102818    102884  98910   95152
    ## SRR32164472  84607    71992     71691     71733  68796   66180
    ## SRR32164473 114919    98798     98499     98365  94699   88359
    ## SRR32164474 121303   104627    104340    104359 100956   95862
    ## SRR32164475  35685    31019     30927     30905  29187   28601

``` r
# 10. Taxonomie 
# assignTaxonomy() avec SILVA, comme pour le 16S ( avec PR2 jai eu un soucis de RAM)
taxa18S_silva <- assignTaxonomy(seqtab.nochim18S, "/home/rstudio/tutoriel_dada2/silva_nr99_v138.2_toGenus_trainset.fa.gz?download=1", multithread = TRUE)
table(taxa18S_silva[, "Kingdom"], useNA = "ifany")   # attendu : surtout "Eukaryota"
```

    ## 
    ##  Bacteria Eukaryota      <NA> 
    ##       245       952        85

``` r
# % des lectures par règne
round(100 * tapply(colSums(seqtab.nochim18S), taxa18S_silva[, "Kingdom"], sum) / sum(seqtab.nochim18S), 1)
```

    ##  Bacteria Eukaryota 
    ##      20.7      78.0

``` r
# Phylums des ASV classées "Bacteria" dans le 18S : si ce sont surtout des Firmicutes, ce sont des bactéries vaginales amplifiées par erreur
head(sort(table(taxa18S_silva[taxa18S_silva[, "Kingdom"] %in% "Bacteria", "Phylum"]), decreasing = TRUE), 3)
```

    ## 
    ##      Bacillota Pseudomonadota 
    ##             54             53

``` r
taxa18S <- taxa18S_silva
saveRDS(taxa18S, "taxa18S_silva.rds")   # saveRDS() : sauvegarde l'objet dans un fichier
```

``` r
# 11. Contrôle des lectures (hors tutoriel)
# But : regarder le début des lectures (amorce ?) et la présence de l'adaptateur Illumina.
library(ShortRead)                                              # lire les fichiers fastq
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

    ## Loading required package: BiocParallel

    ## Loading required package: Biostrings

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

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

    ## Loading required package: Rsamtools

    ## Loading required package: GenomicRanges

    ## Loading required package: GenomicAlignments

    ## Loading required package: SummarizedExperiment

    ## Loading required package: MatrixGenerics

    ## Loading required package: matrixStats

    ## 
    ## Attaching package: 'MatrixGenerics'

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
    ##     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
    ##     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
    ##     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
    ##     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
    ##     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
    ##     colWeightedMeans, colWeightedMedians, colWeightedSds,
    ##     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
    ##     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
    ##     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
    ##     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
    ##     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
    ##     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
    ##     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
    ##     rowWeightedSds, rowWeightedVars

    ## Loading required package: Biobase

    ## Welcome to Bioconductor
    ## 
    ##     Vignettes contain introductory material; view with
    ##     'browseVignettes()'. To cite Bioconductor, see
    ##     'citation("Biobase")', and for packages 'citation("pkgname")'.

    ## 
    ## Attaching package: 'Biobase'

    ## The following object is masked from 'package:MatrixGenerics':
    ## 
    ##     rowMedians

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     anyMissing, rowMedians

``` r
lect_F <- as.character(sread(readFastq(fnFs18S[1])))           # readFastq() lit le fichier ; sread() extrait les séquences
head(sort(table(substr(lect_F, 1, 20)), decreasing = TRUE), 5)  # débuts de lecture les plus fréquents
```

    ## 
    ## GTACACACCGCCCGTCGCTA GTACACACCGCCCGTCACAC GTACACACCGCCCGTCTCTA 
    ##                16814                 2998                  859 
    ## GTAACACCGCCCGTCGCTAC GTACACACCGCCCGTCGCTC 
    ##                  113                   95

``` r
mean(grepl("CTGTCTCTTATACACATCT", lect_F, fixed = TRUE))       # part des lectures qui contiennent l'adaptateur Nextera
```

    ## [1] 0.8016618

``` r
meta <- readRDS("meta.rds")
```

``` r
# 12. Phyloseq (comme dans le tutoriel)
# But : réunir table d'ASV, données des échantillons et taxonomie dans un seul objet.
library(phyloseq)
```

    ## 
    ## Attaching package: 'phyloseq'

    ## The following object is masked from 'package:SummarizedExperiment':
    ## 
    ##     distance

    ## The following object is masked from 'package:Biobase':
    ## 
    ##     sampleNames

    ## The following object is masked from 'package:GenomicRanges':
    ## 
    ##     distance

    ## The following object is masked from 'package:IRanges':
    ## 
    ##     distance

``` r
library(Biostrings)
theme_set(theme_bw())

if (!exists("meta")) stop("Lancer d'abord la section 1 du script 16S (fabrication de 'meta' : SRA + groupes)")
metadata <- meta                                        # données des échantillons (groupes CC / DC / PC...)
metadata_18s <- metadata[rownames(seqtab.nochim18S), ]  # même ordre que les échantillons de la table

# phyloseq() : réunit les trois tableaux
ps_18s <- phyloseq(otu_table(seqtab.nochim18S, taxa_are_rows = FALSE), sample_data(metadata_18s), tax_table(taxa18S))
dna18S <- Biostrings::DNAStringSet(taxa_names(ps_18s))   # séquences ADN des ASV, gardées à part
names(dna18S) <- taxa_names(ps_18s)
ps_18s <- merge_phyloseq(ps_18s, dna18S)
taxa_names(ps_18s) <- paste0("ASV18_", seq(ntaxa(ps_18s)))   # ASV18_1, ASV18_2...
ps_18s
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 1282 taxa and 48 samples ]
    ## sample_data() Sample Data:       [ 48 samples by 53 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 1282 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 1282 reference sequences ]

``` r
plot_richness(ps_18s, x = "Subgroup", measures = c("Shannon", "Simpson"), color = "Subgroup")   # diversité alpha par groupe
```

    ## Warning in estimate_richness(physeq, split = TRUE, measures = measures): The data you have provided does not have
    ## any singletons. This is highly suspicious. Results of richness
    ## estimates (for example) are probably unreliable, or wrong, if you have already
    ## trimmed low-abundance taxa from the data.
    ## 
    ## We recommended that you find the un-trimmed data and retry.

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](script_18S_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

``` r
ps.prop18 <- transform_sample_counts(ps_18s, function(otu) otu / sum(otu))   # abondances relatives
ord.nmds.bray18 <- ordinate(ps.prop18, method = "NMDS", distance = "bray")     # ordination NMDS (Bray-Curtis)
```

    ## Run 0 stress 0.2152231 
    ## Run 1 stress 0.2220994 
    ## Run 2 stress 0.2214479 
    ## Run 3 stress 0.214623 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1171125  max resid 0.4627403 
    ## Run 4 stress 0.226541 
    ## Run 5 stress 0.2136381 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1289006  max resid 0.3486801 
    ## Run 6 stress 0.2178114 
    ## Run 7 stress 0.2250904 
    ## Run 8 stress 0.2139384 
    ## ... Procrustes: rmse 0.08809827  max resid 0.2620751 
    ## Run 9 stress 0.2145637 
    ## Run 10 stress 0.223351 
    ## Run 11 stress 0.2222136 
    ## Run 12 stress 0.2130068 
    ## ... New best solution
    ## ... Procrustes: rmse 0.06997702  max resid 0.2287509 
    ## Run 13 stress 0.2227214 
    ## Run 14 stress 0.2170026 
    ## Run 15 stress 0.2137392 
    ## Run 16 stress 0.2186134 
    ## Run 17 stress 0.2183057 
    ## Run 18 stress 0.2206023 
    ## Run 19 stress 0.2197761 
    ## Run 20 stress 0.2252875 
    ## *** Best solution was not repeated -- monoMDS stopping criteria:
    ##      1: no. of iterations >= maxit
    ##     19: stress ratio > sratmax

``` r
plot_ordination(ps.prop18, ord.nmds.bray18, color = "Subgroup", title = "Bray NMDS 18S")
```

![](script_18S_files/figure-gfm/unnamed-chunk-15-2.png)<!-- -->

``` r
# Les 20 ASV les plus abondantes ; plot_bar() supprime les rangs entièrement vides, donc on prend
# le rang le plus précis nommé pour au moins 10 ASV sur 20
top20_18 <- names(sort(taxa_sums(ps_18s), decreasing = TRUE))[1:20]
ps.top20_18 <- prune_taxa(top20_18, transform_sample_counts(ps_18s, function(OTU) OTU / sum(OTU)))
n_nommes <- colSums(!is.na(tax_table(ps.top20_18)))          # colSums() : nombre d'ASV nommées à chaque rang
rang_plot <- tail(names(n_nommes)[n_nommes >= 10], 1)
if (length(rang_plot) == 0) rang_plot <- names(n_nommes)[n_nommes > 0][1]
rang_plot
```

    ## [1] "Kingdom"

``` r
plot_bar(ps.top20_18, x = "ID", fill = rang_plot) + facet_wrap(~Subgroup, scales = "free_x")
```

![](script_18S_files/figure-gfm/unnamed-chunk-15-3.png)<!-- --> SILVA
classe 78,0 % des lectures 18S comme Eukaryota, contre 11,7 % avec PR2 +
IdTaxa. C’est bien plus proche de l’article (environ 93 % de lectures
classées au moins « Eukaryota » dans leur jeu 18S). IdTaxa avec PR2 ne
convenait donc pas à mes séquences V9 courtes en plus ca me causait des
soucis de RAM.

Les bactéries (243 ASV, 20,7 % des lectures) sont très probablement de
l’amplification non spécifique : les amorces du 18S s’accrochent à des
régions conservées de l’ARN ribosomique, et elles ont aussi amplifié le
gène 16S de bactéries. Dans un échantillon vaginal, ce seraient surtout
des Lactobacillus
