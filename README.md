# Mechanobiology and Alternative Splicing Analysis

## Overview

This repository contains the R scripts and associated input datasets used to investigate mechanosensitive alternative splicing and splicing factor expression in the context of cancer mechanobiology.

The analyses aim to characterize alternative splicing events associated with matrix stiffness, investigate the expression of splicing factors, and explore RNA-binding protein (RBP) motif enrichment patterns, with a specific focus on QKI.

## Repository contents

### Main script

- `Code_MechanoSplicing.R`: Main R script containing the analyses described below.

### Analysis workflow

The script is organized into four main sections:

**1. Stiffness-responsive alternative splicing events**
- Categorization of stiffness-responsive alternative splicing events.
- Ranking and quantification of mechanosensitive events.
- Principal component analysis (PCA).
- PSI volcano plots.
- Analysis of alternative splicing event types.
- Permutation analysis and replicate consistency assessment.

**2. Splicing factor expression analysis**
- Expression analysis of splicing factors.
- Expression threshold determination and filtering.
- Expression normalization and regression analysis.
- Comparison of splicing factor expression in TCGA datasets according to YAP-related scores.
- Comparison of control and BAPN-treated single-cell datasets.
- Integration and cross-cancer comparison of datasets.

**3. Motif enrichment analysis**
- Relationship between splicing factor expression changes and RBP binding scores.
- Motif enrichment analysis across splicing factors.
- RBP ranking based on motif enrichment scores.
- Comparison of motif counts between positive and negative alternative splicing events.

**4. QKI-specific motif analysis**
- Analysis of QKI-associated motifs across alternative splicing event types.
- Comparison of positive and negative event orientations.

## Input data

The analyses require the input files listed below.

### Main alternative splicing analysis
- `PSI_MDA_Symbol.csv`
- `PSI_MDA_mechano.csv`

### Splicing factor expression analysis
- `SF_list_restreinte.csv`
- `Expression_DeSeq2_20kPa.csv`

### TCGA and single-cell analyses
- `BRCA_Final.csv`
- `singlecell_BAPN_data.csv`
- `singlecell_CTRL_data.csv`
- `result_TCGA_PRAD.csv`
- `result_TCGA_OV.csv`
- `result_TCGA_BRCA.csv`
- `result_TCGA_LUAD.csv`
- `result_TCGA_PAAD.csv`

### Motif enrichment analyses
- `data_normalied_SF.csv`
- `data_normalied_SF_DeSeq2_logFoldchange.csv`
- `MoSEA_v4/`
- `MoSEA_Results/`

The `MoSEA_v4/` directory contains motif enrichment results and RBP-related files, including the `RBPs/` and `RBPs/QKI/` subdirectories.

The `MoSEA_Results/` directory contains enrichment result files used for the integration of motif enrichment data.

All input files should retain their expected filenames and relative directory structure.

## Software requirements

The analyses were performed in R.

The following R packages are required:

- `dplyr`
- `tidyverse`
- `AnnotationDbi`
- `ggplot2`
- `factoextra`
- `FactoMineR`
- `plotly`
- `ggrepel`
- `org.Hs.eg.db`
- `igraph`
- `RColorBrewer`
- `gplots`
- `ggpubr`
- `cluster`
- `uwot`
- `viridis`
- `ComplexUpset`
- `survival`
- `survminer`
- `readxl`
- `stringr`
- `ggbreak`
- `DESeq2`
- `preprocessCore`
- `pheatmap`
- `reshape2`

Install the required packages using Bioconductor or CRAN, as appropriate.

## Citation

The specific version of the source code used in the associated manuscript is archived on Zenodo.

https://doi.org/10.5281/zenodo.24542973

## Contact

For questions regarding the code or analyses, please contact the corresponding author of the associated study.
