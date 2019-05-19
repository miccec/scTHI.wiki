
### Introduction
The detection of tumor-host interaction is a major challange in cancer understanding. More recent advances in single cell next generation sequencing have provided new insights in unveiling tumor microenvironment (TME) cells comunications.
The scTHI package provides some useful functions to identify and visualize the cell types making up the TME, and a rank-based approach to discover interesting ligand-receptor interactions establishing among malignant and non tumor cells.
### Quick start
```{r,message=FALSE,warning=FALSE, eval=FALSE, echo=TRUE}
library(devtools)
install_github("miccec/yaGST")
install_github("miccec/scTHI")
library(scTHI)
```

### Input Data
As input, the scTHI package expects a matrix of count data (or normalized counts) obtained from single cell RNA-seq experiment, where rows are genes presented with Hugo Symbols and columns are cells. For a practical demonstration, let's use the scRNA-seq data available on the Broad Institute Single-Cell Portal (https://portals.broadinstitute.org/single_cell/study/single-cell-analysis-in-pediatric-midline-gliomas-withhistone-h3k27m-mutation) [1]. The dataset provides 3,321 scRNA-seq profiles from six primary Glioma (H3K27M-glioma), and includes both malignant cells and several tumor microenvironment cell types, as immune cells and oligodendrocytes. Our goal is to identify the significant ligand-receptor interactions that are established between cancer and immune cells present in the tumor microenvironment. For this reason, after downloading H3K27M-glioma data we preprocessed them, selecting only one sample of interest (i.e. BCH836), removing zero genes, trasforming data in TMP e log2, and appling quantile normalization. Processed data can be loaded as follows:

```
library(scTHI)
load(system.file("extdata", "H3K27_PatientBCH836.RData", package = "scTHI", mustWork = TRUE))
```
H3K27.meta includes the annotation of each cell, so as to identify the tumor cells and the immune cells in BCH836 patient:

```
table(H3K27.meta$Type)
 ## 
 ##          Filter     Immune cell       Malignant Oligodendrocyte 
 ##               2              53             438              34
```
We will use the cells annotated as maligname and Immune
```
Malignant <- rownames(H3K27.meta)[H3K27.meta$Type == "Malignant"]
Immune <- rownames(H3K27.meta)[H3K27.meta$Type == "Immune cell"]
```
### Run scTHI.score
Let's run `scTHI.score` in order to detect significant ligand-receptor interactions occurring between cancer and immune cells. The function implements an R version of CellPhoneDB tool [2], and includes a set of filters to make more stringent and efficient the analysis. In particular, a score is computed for each interaction pair. This score does not simply reflect the average expression of the two partners in the interaction pair, but indicates the percentage of cells that express the interaction pair at the top of the ordered gene list. Furthermore, it consider a gene expressed in a cell, only if it is in the top 10% of the ranked gene list, as set in `topRank` argument. 
Important to consider is that interactions are not symmetric, so partnerA expression is considered on the first cluster (in the example the Malignant cells), and partnerB expression is considered on the second cluster (i.e. Immune cells). 

```
BCH836.result <- scTHI.score(expMat = H3K27, cellCusterA = Malignant, cellCusterB = Immune, 
                             cellCusterAName = "Malignant", cellCusterBName = "Immune", 
                             topRank = 10, PValue = TRUE, pvalueCutoff = 0.05, nPermu = 100, 
                             ncore = 48)
## [1] "Computed 1031 ranked values for partner A"
## [1] "Computed 1031 ranked values for partner B"
## [1] "THY1_ITGAX:ITGB2" "PTN_PLXNB2"       "KLRC2_HLA-E"     
## [4] "THY1_ITGB2:ITGAM"
```
As result are shown only significant interaction pairs, for which partner A and partner B are expressed in at least 50% of the cells of the respective clusters, as set in `filterCutoff` argument. P-value computation is optional and is estimated by permuting the mates of interaction pairs. Result also includes two columns with the average expression values of each partner in the respective clusters.
```
head(BCH836.result$result)
##                    interationPair interactionType partnerA    partnerB
## THY1_ITGAX:ITGB2 THY1_ITGAX:ITGB2         complex     THY1 ITGAX:ITGB2
## PTN_PLXNB2             PTN_PLXNB2          simple      PTN      PLXNB2
## KLRC2_HLA-E           KLRC2_HLA-E          simple    KLRC2       HLA-E
## THY1_ITGB2:ITGAM THY1_ITGB2:ITGAM         complex     THY1 ITGB2:ITGAM
##                  rnkPartnerA_Malignant expValueA_Malignant
## THY1_ITGAX:ITGB2                  0.76                6.94
## PTN_PLXNB2                        0.98                9.64
## KLRC2_HLA-E                       0.50                4.98
## THY1_ITGB2:ITGAM                  0.76                6.94
##                  rnkPartnerB_Immune expValueB_Immune SCORE SCOREpValue
## THY1_ITGAX:ITGB2               0.92      8.08 # 9.18  0.84        0.01
## PTN_PLXNB2                     0.62             6.23  0.80        0.01
## KLRC2_HLA-E                    1.00            10.49  0.75        0.02
## THY1_ITGB2:ITGAM               0.62      9.18 # 6.85  0.69        0.02
```
An easier way to view results is to use the function `scTHI.plotResult`. Setting the argument `plotType` as "score" it is possible to display the score of each pair through barplots. The number of asterisks indicates significance. Otherwise, setting the argument `plotType` as "pair", for each pair are shown bar plots displaying the percentage of cells in each cluster expressing partner A and partner B, respectively.
```
scTHI.plotResult(scTHIresult = BCH836.result, cexNames = 0.7, plotType = "score")
```
[[images/plotScore1.png]]

````
scTHI.plotResult(scTHIresult = BCH836.result, cexNames = 0.7, plotType = "pair", legendPos = "topright")
````
[[images/plotScore2.png]]