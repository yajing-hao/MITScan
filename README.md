# MITScan: Score-Based Genome-Wide Association Analysis of the Microbiome and Host Transcriptome

![Schematic Representation of MITScan Workflow](./images/MITScan.png)

## Overview

Imbalances in microbial composition, potentially regulated by host gene expression, have been associated with various diseases.
MITScan performs score-based genome-wide association analysis of the microbiome and host transcriptome using zero-inflated negative binomial models to uncover the mechanisms underlying human health and disease. 

MITScan is a general method.
It can test associations between any zero-inflated count outcomes (`Ymat`, e.g. OTU abundances)
and any continuous features (`A`, e.g. host gene expression, proteins, or metabolites),
adjusting for covariates in the count (`X`) and zero (`Z`) components.


## Installation

```R
install.packages("devtools")
devtools::install_github("yajing-hao/MITScan")
```

## Vignettes

For illustration, we load paired microbiome and host transcriptome data from the inflammatory bowel disease multi-omics data (IBDMDB), consisting of 64 subjects, 181 OTUs, and 500 host genes.

```R
library(MITScan)
OTU = IBD_OTU
hostgene = IBD_hostgene
cvrt = IBD_cvrt
```

We conduct score-based genome-wide association analysis across all OTU abundances and host genes using zero-inflated negative binomial models.

```R
zinb1 = MITScan_ZINB(Ymat=OTU, X=cvrt, Z=NULL, A=hostgene, perm=2, no_cores=8, seed=1)
```

The ($i,j$) element of the returned matrix represents the score test statistic for the $i$-th feature in `A` and the $j$-th count outcome in `Ymat` (here, the $i$-th host gene and the $j$-th OTU). The last row contains the mean of permuted score test statistics for each column of `Ymat`. Note that `perm=2` is for illustration only; in real analyses, a larger number of permutations (e.g. `perm=5` or more) is recommended for a stable genomic control factor.

We calculate $p$-values with genomic control and adjust for multiple testing (default "BH").

```R
zinb1p = MITScan_pvalue(zinb1)
head(zinb1p[order(zinb1p$padj), ])
```
The returned data frame has one row per host gene and OTU pair, with columns `X` (host gene), `Y` (OTU), `score`, `pvalue`, `padj`, and `GC`.

## Author
Yajing Hao, Fei Zou

## Maintainer
Yajing Hao <yajingh at live.unc.edu>, Yiran Song <yrsong at email.unc.edu>
