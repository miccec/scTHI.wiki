# scTHI examples
### Introduction
The detection of tumor-host interaction is a major challange in cancer understanding. More recent advances in single cell next generation sequencing have provided new insights in unveiling tumor microenvironment (TME) cells comunications.
The scTHI package provides some useful functions to identify and visualize the cell types making up the TME, and a rank-based approach to discover interesting ligand-receptor interactions establishing among malignant and non tumor cells.
### Quick start
```{r,message=FALSE,warning=FALSE, eval=FALSE, echo=TRUE}
library(devtools)
install_github("miccec/yaGST")
install_github("miccec/scTHI")
library(yaGST)
library(scTHI)
```
Here some guided examples of the use of scTHI:

* [Analysis of H3K27M glioma from Fibin et al. Science 2018](https://github.com/miccec/scTHI/wiki/Analysis-of-H3K27M-glioma)
* [Analysis of MGH45 from Venteicher et al. Science 2017 ](https://github.com/miccec/scTHI/wiki/Analysis-of-MGH45)


