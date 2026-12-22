Script 1 - Préparation des données
================

``` bash
# ETAPE 1 : Séparer les fichiers FASTQ selon leur séquençage (16S ou 18S).

mkdir -p fastq_16S fastq_18S

mv SRR32120*_[12].fastq.gz fastq_16S/
mv SRR32164*_[12].fastq.gz fastq_18S/

ls fastq_16S | wc -l
ls fastq_18S | wc -l
```

    ## mv: cannot stat 'SRR32120*_[12].fastq.gz': No such file or directory
    ## mv: cannot stat 'SRR32164*_[12].fastq.gz': No such file or directory
    ## 0
    ## 0

``` r
# ETAPE 2 : Définir les dossiers contenant les FASTQ de chaque séquençage.

path16S <- "/home/rstudio/article_dada2/data/fastq_16S"
path18S <- "/home/rstudio/article_dada2/data/fastq_18S"


# ETAPE 3 : Inventorier les fichiers FASTQ disponibles.

files16S <- list.files(path16S, pattern = "\\.fastq\\.gz$")
files18S <- list.files(path18S, pattern = "\\.fastq\\.gz$")

cat("FASTQ 16S :", length(files16S), "\n")
```

    ## FASTQ 16S : 96

``` r
cat("FASTQ 18S :", length(files18S), "\n")
```

    ## FASTQ 18S : 96

``` r
# ETAPE 4 : Charger les métadonnées et vérifier les identifiants SRA.

metadata <- read.csv("SraRunTable (1).csv", stringsAsFactors = FALSE)

id16S <- sub("_1.fastq.gz$", "", list.files(path16S, pattern = "_1.fastq.gz$"))
id18S <- sub("_1.fastq.gz$", "", list.files(path18S, pattern = "_1.fastq.gz$"))

cat("Runs 16S absents du CSV :\n")
```

    ## Runs 16S absents du CSV :

``` r
print(setdiff(id16S, metadata$Run))
```

    ## character(0)

``` r
cat("Runs 18S absents du CSV :\n")
```

    ## Runs 18S absents du CSV :

``` r
print(setdiff(id18S, metadata$Run))
```

    ## character(0)

``` r
# ETAPE 5 : Vérifier la présence des deux fichiers de chaque run.

id16_R2 <- sub("_2.fastq.gz$", "", list.files(path16S, pattern = "_2.fastq.gz$"))
id18_R2 <- sub("_2.fastq.gz$", "", list.files(path18S, pattern = "_2.fastq.gz$"))

cat("R1 sans R2 en 16S :\n")
```

    ## R1 sans R2 en 16S :

``` r
print(setdiff(id16S, id16_R2))
```

    ## character(0)

``` r
cat("R1 sans R2 en 18S :\n")
```

    ## R1 sans R2 en 18S :

``` r
print(setdiff(id18S, id18_R2))
```

    ## character(0)

``` r
# ETAPE 6 : Identifier les participants associés aux séquençages.

metadata$Type <- ifelse(metadata$Run %in% id16S, "16S",
                 ifelse(metadata$Run %in% id18S, "18S", "Absent"))

cat("Répartition des runs :\n")
```

    ## Répartition des runs :

``` r
print(table(metadata$Type))
```

    ## 
    ## 16S 18S 
    ##  48  48

``` r
cat("Nombre de participants :\n")
```

    ## Nombre de participants :

``` r
print(length(unique(metadata$individual_id)))
```

    ## [1] 48
