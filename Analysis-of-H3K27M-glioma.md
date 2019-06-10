
### Input Data
The scTHI package requires a matrix of count data (or normalized counts) from single cell RNA-seq experiments, where rows are genes presented with Hugo Symbols and columns are cells. For a practical demonstration, we will use the scRNA-seq data available on the Broad Institute Single-Cell Portal (https://portals.broadinstitute.org/single_cell/study/single-cell-analysis-in-pediatric-midline-gliomas-withhistone-h3k27m-mutation) [1]. The dataset provides 3,321 scRNA-seq profiles from six primary Glioma (H3K27M-glioma), and includes both malignant cells and several tumor microenvironment cell types, as immune cells and oligodendrocytes. Our goal is to identify the significant ligand-receptor interactions that are established between cancer and immune cells present in the tumor microenvironment. For this reason, after downloading H3K27M-glioma data we preprocessed them, selecting only one sample of interest (i.e. BCH836), removing not-expresse genes, transforming data in log TPM , and applying quantile normalization. Processed are included in the package and can be loaded as follows:

```{r}
library(scTHI)
load(url("https://github.com/miccec/scTHI.datasets/raw/master/H3K27_PatientBCH836.RData"))
```
NOTE: the file `H3K27_PatientBCH836.RData` is quite big (80 Mb) so the load can take a while.

H3K27.meta includes the annotation of each cell, so as to identify the tumor cells and the immune cells in BCH836 patient:

```
table(H3K27.meta$Type)
 ## 
 ##          Filter     Immune cell       Malignant Oligodendrocyte 
 ##               2              53             438              34
```
We will use the cells annotated as Malignant and Immune
```
Malignant <- rownames(H3K27.meta)[H3K27.meta$Type == "Malignant"]
Immune <- rownames(H3K27.meta)[H3K27.meta$Type == "Immune cell"]
```
### Run scTHI.score
The function `scTHI.score` can be used  to detect significant ligand-receptor interactions occurring between cancer and immune cells. The function uses a dataset of 1044 ligand-receptor pairs to identify those which are significantly enriched between pairs clusters of your dataset. A score is computed for each interaction pair. This score does not simply reflect the average expression of the two partners in the interaction pair, it is rather based on the percentage of cells that express the interaction pair at the top of the ordered gene list. It considers a gene expressed in a cell, only if it is in the top 10% of the ranked gene list, as set in `topRank` argument.  
Interactions are not symmetric, so partnerA expression is considered on the first cluster (in the example the Malignant cells), and partnerB expression is considered on the second cluster (i.e. Immune cells). 
A p-value for each pair is computed, based on a null model from random permutations of data, and  and only significant interaction pairs are reported.

```
BCH836.result <- scTHI.score(expMat = H3K27, cellCusterA = Malignant, cellCusterB = Immune, 
                             cellCusterAName = "Malignant", cellCusterBName = "Immune", 
                             topRank = 10, PValue = TRUE, pvalueCutoff = 0.05, nPermu = 100, 
                             ncore = 8)
[1] "Computed 2409 ranked values for partner A"
[1] "Computed 2409 ranked values for partner B"
## [1] "RPS19_C5AR1"      "THY1_ITGAX:ITGB2" "B2M_HLA-F"        "PTN_PLXNB2"       "SERPINE2_LRP1"    "B2M_LILRB1"       "PSAP_LRP1"        "KLRC2_HLA-E" 
## [9] "VCAN_ITGB1"       "THY1_ITGB2:ITGAM" "VCAN_TLR2"        "HLA-A_APLP2"      "CALR_LRP1"        "HLA-A_LILRB1"     "MDK_LRP1"
```
For which partner A and partner B are expressed in at least 50% of the cells of the respective clusters, as set in `filterCutoff` argument. P-value computation is optional and is estimated by permuting the mates of interaction pairs. Result also includes two columns with the average expression values of each partner in the respective clusters.
```
head(BCH836.result$result)
##                   interationPair interactionType partnerA    partnerB rnkPartnerA_Malignant expValueA_Malignant rnkPartnerB_Immune expValueB_Immune SCORE
## RPS19_C5AR1           RPS19_C5AR1          simple    RPS19       C5AR1                  0.97                9.37               0.89             7.82 0.930
## THY1_ITGAX:ITGB2 THY1_ITGAX:ITGB2         complex     THY1 ITGAX:ITGB2                  0.76                6.94               0.92      8.08 # 9.18 0.840
## B2M_HLA-F               B2M_HLA-F          simple      B2M       HLA-F                  0.95                 9.4               0.66             6.34 0.805
## PTN_PLXNB2             PTN_PLXNB2          simple      PTN      PLXNB2                  0.98                9.64               0.62             6.23 0.800
## SERPINE2_LRP1       SERPINE2_LRP1          simple SERPINE2        LRP1                  0.97                9.77               0.60              6.3 0.785
## B2M_LILRB1             B2M_LILRB1          simple      B2M      LILRB1                  0.95                 9.4               0.60             5.91 0.775
                 pValue FDR
## RPS19_C5AR1           0   0
## THY1_ITGAX:ITGB2      0   0
## B2M_HLA-F             0   0
## PTN_PLXNB2            0   0
## SERPINE2_LRP1         0   0
##  B2M_LILRB1            0   0

```
The function `scTHI.plotResult` with argument `plotType` as "score" displays the score of each significant  pair through barplots. The number of asterisks indicates significance. Otherwise, setting the argument `plotType` as "pair", for each pair are shown bar plots displaying the percentage of cells in each cluster expressing partner A and partner B, respectively.
```
scTHI.plotResult(scTHIresult = BCH836.result, cexNames = 0.7, plotType = "score")
```
[[images/plotScore1.png]]

````
scTHI.plotResult(scTHIresult = BCH836.result, cexNames = 0.7, plotType = "pair")
````
[[images/plotScore2.png]]

Another useful way to explore results is the visualization of the entire data set through the t-SNE plot. scTHI allows the user to compute the non-linear dimensionality reduction of data using the scTHI.runTsne function based on the Rtsne R package [3].
````
BCH836.result <- scTHI.runTsne(scTHIresult = BCH836.result)
````
Users can decide to display on the tsne the two input clusters, i.e. Maglignant and Immune cells, or to observe the intensity of the expression of an intresting interaction pair in the whole dataset. The scTHI.plotCluster function differently labels cells on t-SNE if they belong to ClusterA or ClusterB.

````
scTHI.plotCluster(scTHIresult = BCH836.result, cexPoint = 0.8, legendPos = "bottomleft")
````
[[images/plotCluster.png]]

On the other hand the scTHI.plotPairs function colors the cells on the t-SNE based on the expression levels of a user-defined interaction pair. For example, let’s try plotting the expression of the interaction pair consisting of THY1, which should be expressed by the cancer cells and the ITGAX-ITGB2 complex, instead expressed by the immune cells.
````
scTHI.plotPairs(scTHIresult = BCH836.result, cexPoint = 0.8, interactionToplot = "RPS19_C5AR1")
````
[[images/plotPairs.png]]
The THY1 gene appears uniformly expressed in tumor cells, and in according to results table, it was expressed in 76% of malignant cells at the top 10% of the ranked gene list of each cell. On the other hand the ITGAX-ITGB2 complex is highly specific of the Immune cluster, where it is expressed by 92% of the cells at the top 10% of the ranked gene list of each cell.

### Tumor microenvironment classification
Another important problem in study tumor-host interaction is the classification of all cell types that make up the tumor microenvironment. Generally, tools for single cell data analysis are based on the use of marker genes to classify different cell types identified by clustering approaches. This strategy is not always the most accurate, our approach uses a different method for the classification of TME based on gene signature enrichment analysis. The `TME.classification` implements the Mann-Whitney-Wilcoxon Gene Set Test (MWW-GST) algorithm [4] and tests for each cell the enrichment of a collection of signatures of different cell types, with greater interest for the Immune System and the Central Nervous System cells. Thus, each cell is associated with a specific phenotype based on the more significant enriched gene set. 
Let's try to classify the TME cells of the BCH836 patient, excluding malignant cells from the dataset.
````
Tme.cells <- rownames(H3K27.meta)[which(H3K27.meta$Type != "Malignant")]
H3K27.tme <- H3K27[, Tme.cells] 
````
Note that `TME.classification` function can take a long time if the number of cells to test is large.
````
Class <- TME.classification(expMat = H3K27.tme, ncore = 48) 
## Class
## Oligodendrocytes        Microglia        Monocytes      Macrophages 
##               34               24               19                4 
##       Adipocytes           Bcells      Eosinophils    MacrophagesM2 
##                1                1                1                1 
##    NaturalKiller               nc      Neutrophils            Tregs 
##                1                1                1                1
````
The H3K27M dataset annotation table suggests that non-tumor cells from BCH836 patient are composed by 54 Immune and 34 Oligodendrocyte cells, respectively. The TME.classification function identifies a similar number of Oligodendrocytes and Immune cells, distinguishing the latter mainly in Microglia, Monocytes and Macrophages and fewer other Immune cells.
````
table(Class$Class[Tme.cells], H3K27.meta[Tme.cells, "Type"])
##                   
##                    Filter Immune cell Oligodendrocyte
##   Adipocytes            0           0               1
##   Bcells                0           1               0
##   Eosinophils           0           1               0
##   Macrophages           0           4               0
##   MacrophagesM2         0           1               0
##   Microglia             0          24               0
##   Monocytes             0          19               0
##   NaturalKiller         0           1               0
##   nc                    0           0               1
##   Neutrophils           0           1               0
##   Oligodendrocytes      2           0              32
##   Tregs                 0           1               0
````
Finally, using the previously calculated t-SNE or a set of user-defined coordinates, you can view the new classification of the TME.
````
TME.plot(tsneData = BCH836.result$tsneData, Class,cexPoint = 0.8)
````
[[images/plotTME.png]]

##### References
1. Filbin, M. G., Tirosh, I., Hovestadt, V., Shaw, M. L., Escalante, L. E., Mathewson, N. D., ... & Haberler, C. (2018). Developmental and oncogenic programs in H3K27M gliomas dissected by single-cell RNA-seq. Science, 360(6386), 331-335.

2. Vento-Tormo, R., Efremova, M., Botting, R. A., Turco, M. Y., Vento-Tormo, M., Meyer, K. B., ... & Gardner, L. (2018). Single-cell reconstruction of the early maternal???fetal interface in humans. Nature, 563(7731), 347.

3. Maaten, L. V. D., & Hinton, G. (2008). Visualizing data using t-SNE. Journal of machine learning research, 9(Nov), 2579-2605.

4. Frattini, V., Pagnotta, S. M., Fan, J. J., Russo, M. V., Lee, S. B., Garofano, L., ... & Frederick, V. (2018). A metabolic function of FGFR3-TACC3 gene fusions in cancer. Nature, 553(7687), 222.
