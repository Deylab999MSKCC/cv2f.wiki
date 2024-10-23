## A consensus variant-to-function score to functionally prioritize variants for disease

This repository contains a workflow for the cV2F method.


## Table of Contents

- [Installation](#installation)
- [Configuration](#configuration)
- [Usage](#usage)
  - [Data](#Data)
  - [cV2F metric](#cV2F metric)
  - [cV2F comparisons metric](#cV2F comparisons metric)
  - [cV2F score](#cV2F score)

## Installation

Ensure you have Conda installed. If not, you can install it from [here](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html).

Create and activate a Conda environment with the necessary dependencies:

```
conda create -n cv2f -c bioconda -c conda-forge snakemake r-base=4.2.0
conda activate cv2f
conda install conda-forge::r-devtools r-matrix r-ggplot2 r-ggforce r-ggExtra r-ggpubr
```

Ensure the following R packages are installed in your environment:

```
install.packages(c("data.table", "xgboost", "pROC", "PRROC", "optparse", "R.utils", "lightgbm", "zoo"))
BiocManager::install(c("ensembldb", "EnsDb.Hsapiens.v86"))
devtools::install_github(c("liuyanguu/SHAPforxgboost", "myles-lewis/locuszoomr"))
```


## Usage

### Data

Ensure that all data is in the `cv2f/data/` directory prior to running the workflow. Download from https://mskcc.box.com/s/9gn1h0etn8efo8hlnven3qz1qufupm6m

### cV2F metric

The cV2F metric generates metric for the cV2F model. This metric can be generated independently of all other parts of the workflow. The workflow generates one output file with the suffix .metrics. The output file will contain the following columns:

1-AUROC.mean: Mean Area Under the Receiver Operating Characteristic curve. This metric evaluates the ability of the model to discriminate between positive and negative classes. 

2-AUROC.sd: Standard deviation of the AUROC.

3-AUPRC.mean: Mean Area Under the Precision-Recall Curve. This metric is useful for imbalanced datasets and measures the trade-off between precision and recall. 

4-AUPRC.sd: Standard deviation of the AUPRC.

Example output file header:
`AUROC.mean	AUROC.sd	AUPRC.mean	AUPRC.sd`

To run:

Within the Conda environment go under `cv2f/metric`. Run the script as:
```
Rscript run_cv2f_MAF5LDmatch_metrics.R
``` 

This will generate metrics with the mwe provided in the data. In order to use adjust the parameters for your own data make adjustments to the following as necessary:
```
positive_set="../data/positive_set.txt" # rsIDs of SNPs in the positive set (celltype relevant trait)
negative_set="../data/negative_set.txt" # rsIDs of SNPs in the negative set (non-celltype relevant traits)
feature_file="../data/feature_tables/baseline." # Data frame of feature tables related to a cell type"
bimpath="../data/1000G_BIMS_hg38/1000G.EUR.QC." # Path and prefix of the bimfile of the BIMFILE
mafpath="../data/MAF_features_Aug032022.txt" # Path and prefix of the frequency file for all SNPs
ldblockspath="../data/LAVA_LDblocks_published.txt" # Path and prefix of the LD blocks file
output_metrics="../results/metric/mwe_baseline.metrics" # Path of the output AUROC/AUPRC metrics file

Rscript run_cv2f_MAF5LDmatch_metrics.R --positive_set $positive_set --negative_set $negative_set --feature_file $feature_file \
--bimpath $bimpath --mafpath $mafpath --ldblockspath $ldblockspath --output_metrics $output_metrics
```

### cV2f comparisons metric

The cV2F comparisons metric determines the validation of a set of SNPs that is (potentially) different to the set of SNPs trained by the cV2F model. This training and validation is done chromosome wise. This metric can be generated independently of all other parts of the workflow. The workflow generates one output file with the suffix .metrics. The output file will contain the following columns:

1-AUROC.mean: Mean Area Under the Receiver Operating Characteristic curve. This metric evaluates the ability of the model to discriminate between positive and negative classes. 

2-AUROC.sd: Standard deviation of the AUROC.

3-AUPRC.mean: Mean Area Under the Precision-Recall Curve. This metric is useful for imbalanced datasets and measures the trade-off between precision and recall. 

4-AUPRC.sd: Standard deviation of the AUPRC.

Example output file header:
`AUROC.mean	AUROC.sd	AUPRC.mean	AUPRC.sd`

To run:

Within the Conda environment go under `cv2f/metric_comparisons`. Run the script as:
```
Rscript run_cv2f_MAF5LDmatch_metrics_comparisons.R
``` 

This will generate metrics with the mwe provided in the data. In order to use adjust the parameters for your own data make adjustments to the following as necessary:
```
positive_set_train="../data/positive_set.txt" # rsIDs of SNPs in the positive set for training (celltype relevant trait)
negative_set_train="../data/negative_set.txt" # rsIDs of SNPs in the negative set for training (non-celltype relevant traits)
positive_set_test="../data/positive_set.txt" # rsIDs of SNPs in the positive set for validation (celltype relevant trait)
negative_set_test="../data/negative_set.txt" # rsIDs of SNPs in the negative set for validation (non-celltype relevant traits)
feature_file="../data/feature_tables/baseline." # Data frame of feature tables related to a cell type"
bimpath="../data/1000G_BIMS_hg38/1000G.EUR.QC." # Path and prefix of the bimfile of the BIMFILE
mafpath="../data/MAF_features_Aug032022.txt" # Path and prefix of the frequency file for all SNPs
ldblockspath="../data/LAVA_LDblocks_published.txt" # Path and prefix of the LD blocks file
output_metrics="../results/metric/mwe_baseline.metrics" # Path of the output AUROC/AUPRC metrics file

Rscript run_cv2f_MAF5LDmatch_metrics.R --positive_set_train $positive_set_train --negative_set_train $negative_set_train \
--positive_set_test $positive_set_test --negative_set_test $negative_set_test \
--feature_file $feature_file --bimpath $bimpath --mafpath $mafpath --ldblockspath $ldblockspath --output_metrics $output_metrics
```

### cV2F score

Each cV2F score file contains the scores for all variants within the 1000G for a particular chromosome. This score can be generated independently of all other parts of the workflow. The workflow generates one output file per chromosome with the suffix .cv2f.txt. Each output file will contain the following columns:

1-CHR: Chromosome number

2-BP: Base pair position

3-SNP: SNP identifier

4-CM: Centimorgan distance

5-cV2F: cV2F score

Example output file header:
`CHR BP SNP CM cV2F`


To run:

Within the Conda environment go under `cv2f/score`. Run the script as:
```
Rscript run_cv2f_MAF5LDmatch_cv2f_scores.R
``` 

This will generate scores with the mwe provided in the data. In order to use adjust the parameters for your own data make adjustments to the following as necessary:
```
positive_set="../data/positive_set.txt" # rsIDs of SNPs in the positive set (celltype relevant trait)
negative_set="../data/negative_set.txt" # rsIDs of SNPs in the negative set (non-celltype relevant traits)
feature_file="../data/feature_tables/baseline." # Data frame of feature tables related to a cell type"
bimpath="../data/1000G_BIMS_hg38/1000G.EUR.QC." # Path and prefix of the bimfile of the BIMFILE
mafpath="../data/MAF_features_Aug032022.txt" # Path and prefix of the frequency file for all SNPs
ldblockspath="../data/LAVA_LDblocks_published.txt" # Path and prefix of the LD blocks file
output_metrics="../results/score/mwe_baseline.22.cv2f" # Path of the output AUROC/AUPRC metrics file
chrm=22

Rscript run_cv2f_MAF5LDmatch_metrics.R --positive_set $positive_set --negative_set $negative_set --feature_file $feature_file \
--bimpath $bimpath --mafpath $mafpath --ldblockspath $ldblockspath --output_metrics $output_metrics --chrm $chrm
```


