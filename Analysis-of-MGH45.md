analysis-of-MGH45
================

Read the data form gitgub
-------------------------

### Input Data

The input ofscTHI is a matrix of count data (or normalized counts) from a single cell RNA-seq experiment, rows are genes presented with Hugo Symbols and columns are cells. Here we will use the scRNA-seq data available on the Gene Expression Omnibus under accession GSE89567: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89567> \[1\]. The dataset provides 6341 profiles from 10 IDH-mutant astrocytoma patients by single cell RNA-seq. Our goal is to classify cells in the tumor microenvironment (TME) and identify significant ligand-receptor interactions that are established between cancer and non-malignant cells surrounding the tumor. To recover the expression lost due to the drop-out effect, the data has been imputed with an Markov Affinity-based graph approach \[2\]. Then, to discriminate tumor cells from non-malignant cells, we analyzed the chromosomal aberrations in each individual cell. Copy Number (CN) alterations were inferred by averaging expression over 100-gene stretches on the respective chromosomes (inferCNV R package) \[3\]. Chromosomal landscape of inferred CN allows us to identify untransformed cells, i.e. cells that didn’t harbor the typical chromosomal alterations observed in glioma \[4\]. Processed data of the MGH45 patient can be loaded as follows:

``` r
library(scTHI)
readGz <- function(file_url) {
  con <- gzcon(url(file_url))
  txt <- readLines(con)
  return(read.csv(textConnection(txt),row.names = 1,as.is=TRUE))
}

MGH45 <- readGz("https://github.com/miccec/scTHI.datasets/raw/master/MGH45data.csv.gz")
MGH45.annotation <- read.csv(url("https://github.com/miccec/scTHI.datasets/raw/master/MGH45annotation.csv"))
```

MGH45annotation includes the annotation of each cell, so as to distinguish the tumor and non-malignant cells in MGH45 patient:

``` r
table(MGH45.annotation$type)
```

    ## 
    ## nonTumor    tumor 
    ##      165      443

Classify the non tumor cells
----------------------------

### Tumor microenvironment classification

The first goal is to classify all cells of the tumor microenvironment. Generally, tools for single cell data analysis are based on the use of marker genes to classify different cell types identified by clustering approaches. This strategy is not always the most accurate, so we propose a different approach to the classification of TME based on gene signature enrichment analysis. The `TME.classification` implements the Mann-Whitney-Wilcoxon Gene Set Test (MWW-GST) algorithm \[5\] and tests for each cell the enrichment of a collection of signatures of different cell types, with greater interest for the Immune System and the Central Nervous System cells. Thus, each cell is associated with a specific phenotype based on the more significant enriched gene set. Let's try to classify the TME cells of the MGH45 patient, excluding malignant cells from the dataset.

``` r
Malignant <- MGH45.annotation$cell[MGH45.annotation$type == "tumor"]
Immune <- MGH45.annotation$cell[MGH45.annotation$type == "nonTumor"]
MGH45.tme <- MGH45[, Immune] 
```

The `TME.classification` function identifies several populations of non-cancerous cells residing in the tumor microenvironment, in particular cells belonging to the myeloid compartment (i.e. Macrophages and Microglia), Oligodendrocytes and others immune cells. Note that `TME.classification` function can require several minutes if the number of cells to test is large.

``` r
Class <- TME.classification(expMat = MGH45.tme, ncore = 24, pvalFilter = FALSE, fdrFilter = TRUE, pvalCutoff = 0.01, nesCutoff = 1, minLenGeneSet = 15, nNES = 1) 
```

    ## Class
    ##        Microglia      Macrophages Oligodendrocytes              CD4 
    ##               62               46               21               17 
    ##             MDSC        Monocytes 
    ##               17                2

### Run scTHI.score

We now run `scTHI.score` to detect significant ligand-receptor interactions occurring between cancer cells and myeloid cells. The function uses a curated dataset of 248 of ligand-receptor pairs to identify those which are significantly enriched between pairs clusters of your dataset. A score is computed for each interaction pair. This score indicates the percentage of cells that express the interaction pair at the top of the ordered gene list. Furthermore, it consider a gene expressed in a cell, only if it is in the top 10% of the ranked gene list, as set in `topRank` argument. Important to consider is that interactions are not symmetric, so partnerA expression is considered on the first cluster (in the example the Malignant cells), and partnerB expression is considered on the second cluster (i.e. Myeloid cells).

``` r
Myeloid <- names(Class$Class)[Class$Class == "Macrophages" | Class$Class == "Microglia"]
MGH45.result <- scTHI.score(expMat = MGH45, cellCusterA = Malignant, cellCusterB = Myeloid, 
                             cellCusterAName = "Tumor", cellCusterBName = "Myeloid", 
                             topRank = 10, PValue = TRUE, pvalueCutoff = 0.05, nPermu = 100, 
                             ncore = 24)
```

    ## [1] "Computed 2323 ranked values for partner A"
    ## [1] "Computed 2323 ranked values for partner B"
    ##  [1] "RPS19_C5AR1"      "HLA-A_APLP2"      "CALR_LRP1"       
    ##  [4] "PSAP_LRP1"        "APP_CD74"         "THY1_ITGAX:ITGB2"
    ##  [7] "THY1_ITGB2:ITGAM" "B2M_LILRB1"       "APP_LRP1"        
    ## [10] "HLA-A_LILRB1"     "JAM3_ITGB2:ITGAM" "MIF_TNFRSF14"    
    ## [13] "PTN_PLXNB2"       "ADAM17_ITGB1"     "LGALS3BP_ITGB1"  
    ## [16] "SERPINE2_LRP1"    "MIF_TNFRSF10D"    "APP_NCSTN"       
    ## [19] "ADAM9_ITGB1"      "HLA-B_CANX"       "B2M_HLA-F"       
    ## [22] "HLA-B_LILRB1"

As result are shown only significant interaction pairs, for which partner A and partner B are expressed in at least 50% of the cells of the respective clusters, as set in `filterCutoff` argument. P-value computation is optional and is estimated by permuting the mates of interaction pairs. Result also includes two columns with the average expression values of each partner in the respective clusters.

``` r
head(MGH45.result$result)
```

    ##                    interationPair interactionType partnerA    partnerB
    ## RPS19_C5AR1           RPS19_C5AR1          simple    RPS19       C5AR1
    ## HLA-A_APLP2           HLA-A_APLP2          simple    HLA-A       APLP2
    ## CALR_LRP1               CALR_LRP1          simple     CALR        LRP1
    ## PSAP_LRP1               PSAP_LRP1          simple     PSAP        LRP1
    ## APP_CD74                 APP_CD74          simple      APP        CD74
    ## THY1_ITGAX:ITGB2 THY1_ITGAX:ITGB2         complex     THY1 ITGAX:ITGB2
    ##                  rnkPartnerA_Tumor expValueA_Tumor rnkPartnerB_Myeloid
    ## RPS19_C5AR1                   1.00            7.88                0.99
    ## HLA-A_APLP2                   0.98            5.48                1.00
    ## CALR_LRP1                     1.00            5.03                0.97
    ## PSAP_LRP1                     1.00            6.18                0.97
    ## APP_CD74                      0.95            4.94                1.00
    ## THY1_ITGAX:ITGB2              0.94            4.59                1.00
    ##                  expValueB_Myeloid SCORE pValue FDR
    ## RPS19_C5AR1                    5.7 0.995      0   0
    ## HLA-A_APLP2                   5.74 0.990      0   0
    ## CALR_LRP1                     4.49 0.985      0   0
    ## PSAP_LRP1                     4.49 0.985      0   0
    ## APP_CD74                     10.55 0.975      0   0
    ## THY1_ITGAX:ITGB2       5.36 # 6.67 0.970      0   0

An easier way to view results is to use the function `scTHI.plotResult`. Setting the argument `plotType` as "score" it is possible to display the score of each pair through barplots. The number of asterisks indicates significance. Otherwise, setting the argument `plotType` as "pair", for each pair are shown bar plots displaying the percentage of cells in each cluster expressing partner A and partner B, respectively.

``` r
scTHI.plotResult(scTHIresult = MGH45.result, cexNames = 0.7, plotType = "score")
```

<img src="Analysis-of-MGH45_files/figure-markdown_github/unnamed-chunk-8-1.png" style="display: block; margin: auto;" />

``` r
scTHI.plotResult(scTHIresult = MGH45.result, cexNames = 0.7, plotType = "pair")
```

<img src="Analysis-of-MGH45_files/figure-markdown_github/unnamed-chunk-9-1.png" style="display: block; margin: auto;" />

Another useful way to explore results is the visualization of the entire data set through the t-SNE plot. The *scTHI* package allows the user to compute the non linear dimensionality reduction of data using the `scTHI.runTsne` function based on the Rtsne R package \[3\].

``` r
MGH45.result <- scTHI.runTsne(scTHIresult = MGH45.result)
```

Users can decide to display on the tsne the two input clusters, i.e. Malignant and Myeloid cells, or to observe the intensity of the expression of an intresting interaction pair in the whole dataset. The `scTHI.plotCluster` function differently labels cells on t-SNE if they belong to ClusterA or ClusterB.

``` r
scTHI.plotCluster(scTHIresult = MGH45.result, cexPoint = 0.8, legendPos = "bottomleft")
```

<img src="Analysis-of-MGH45_files/figure-markdown_github/unnamed-chunk-11-1.png" style="display: block; margin: auto;" />

On the other hand the `scTHI.plotPairs` function colors the cells on the t-SNE based on the expression levels of a user-defined interaction pair. For example, let's try plotting the expression of the interaction pair consisting of THY1\_ITGB2:ITGAM.

``` r
scTHI.plotPairs(scTHIresult = MGH45.result, cexPoint = 0.8, interactionToplot = "THY1_ITGB2:ITGAM")
```

<img src="Analysis-of-MGH45_files/figure-markdown_github/fig1-1.png" style="display: block; margin: auto;" />

The THY1 gene appears uniformly expressed in tumor cluster (94% of cells) at the top 10% of the ranked gene list of each cell. On the other hand the ITGAX-ITGB2 complex is highly specific of the Myeloid cluster, where it is expressed by 100% of the cells at the top 10% of the ranked gene list of each cell.

Finally, using the previously calculated t-SNE or a set of user-defined coordinates, you can view the classification of the TME.

``` r
TME.plot(tsneData = MGH45.result$tsneData, Class,cexPoint = 0.8)
```

<img src="Analysis-of-MGH45_files/figure-markdown_github/unnamed-chunk-12-1.png" style="display: block; margin: auto;" />

##### References

1.  Venteicher AS, Tirosh I, Hebert C, Yizhak K et al. Decoupling genetics, lineages, and microenvironment in IDH-mutant gliomas by single-cell RNA-seq. Science 2017 Mar 31;355(6332).

2.  Van Dijk, D., Nainys, J., Sharma, R., Kathail, P., Carr, A. J., Moon, K. R., ... & Pe'er, D. (2017). MAGIC: A diffusion-based imputation method reveals gene-gene interactions in single-cell RNA-sequencing data. BioRxiv, 111591.

3.  Timothy Tickle, Itay Tirosh and Brian Haas (2017). infercnv: Infer Copy Number Variation from Single-Cell RNA-Seq Data. R package version 0.1.

4.  A.P. Patel, I. Tirosh, J.J. Trombetta, A.K. Shalek, S.M. Gillespie, H. Wakimoto, D.P. Cahill, B.V. Nahed, W.T. Curry, R.L.Martuza, D.N. Louis, O. Rozenblatt-Rosen, M.L. Suvà, A. Regev, B.E. Bernstein. Single-cell RNA-seq highlights intratumoral heterogeneity in primary glioblastoma. Science, 344(6190):1396-401, 2014.

5.  Frattini, V., Pagnotta, S. M., Fan, J. J., Russo, M. V., Lee, S. B., Garofano, L., ... & Frederick, V. (2018). A metabolic function of FGFR3-TACC3 gene fusions in cancer. Nature, 553(7687), 222.

6.  Vento-Tormo, R., Efremova, M., Botting, R. A., Turco, M. Y., Vento-Tormo, M., Meyer, K. B., ... & Gardner, L. (2018). Single-cell reconstruction of the early maternal–fetal interface in humans. Nature, 563(7731), 347.
