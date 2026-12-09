# MITScan: Score-Based Genome-Wide Association Analysis of the Microbiome and Host Transcriptome

![Schematic Representation of MITScan Workflow](./images/MITScan.png)

## Overview

Imbalances in microbial composition, potentially regulated by host gene expression, have been associated with various diseases.
MITScan performs score-based genome-wide association analysis of the microbiome and host transcriptome using zero-inflated negative binomial models.
For each OTU, the null model is fitted once, and score tests for all host genes are computed with matrix operations.
Permutation-based genomic control keeps the type I error under control in studies with small sample sizes.

## Installation

```R
install.packages("devtools")
devtools::install_github("yrsong001/MITScan")
```

## Example

We load paired microbiome and host transcriptome data from the inflammatory bowel disease multi-omics database (IBDMDB), consisting of 64 subjects, 181 OTUs, and 500 host genes.

```R
library(MITScan)
OTU = IBD_OTU
hostgene = IBD_hostgene
cvrt = IBD_cvrt
```

We compute score test statistics across all OTUs and host genes using zero-inflated negative binomial models, with 20 permutations for genomic control.

```R
zinb1 = MITScan_ZINB(Ymat=OTU, X=cvrt, Z=NULL, A=hostgene, perm=20, no_cores=4, seed=1, r0=0.95)
```

The $(i, j)$ element of the returned matrix is the score test statistic for the $i$-th host gene and the $j$-th OTU.
The last row (`GC`) contains the mean of the permuted score test statistics for each OTU.
Host gene–OTU pairs whose statistics are numerically unstable, with $r \geq$ `r0`, are set to `NA`, where $r$ is the proportion of the information for the host gene effect attributable to the estimation of the null-model parameters.
If the null model of an OTU fails to fit (an error or a warning), all of its statistics are `NA`.

P-values and Benjamini–Hochberg adjusted p-values are then obtained with

```R
zinb1_pvalue = MITScan_pvalue(zinb1, padj_method="BH")
head(zinb1_pvalue[order(zinb1_pvalue$pvalue), ])
```

`MITScan_pvalue()` divides each score test statistic by the genomic control factor $\lambda = \max(\mathrm{GC}, 1)$ of its OTU, computes p-values from the $\chi^2_1$ distribution, and adjusts them over all non-missing pairs.
It returns one row per host gene–OTU pair with columns `X` (host gene), `Y` (OTU), `score`, `pvalue`, `padj`, and `GC`.

`MITScan_ZIP()` fits zero-inflated Poisson models with the same interface.

## Reproducing the paper

The code that reproduces the analyses in the paper from the IBDMDB data is at <https://github.com/yrsong001/MITScan_analysis>.

## Authors
Yajing Hao, Yiran Song, Fei Zou

## Maintainer
Yiran Song <yrsong001@gmail.com>
