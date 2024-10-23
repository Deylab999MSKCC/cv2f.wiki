## A consensus variant-to-function score to functionally prioritize variants for disease

This repository contains a workflow for the cV2F method.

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


### Generate cV2F Score

Each cV2F score file contains the scores for all 9,991,229 variants that have minor allele count >= 5 in the 1000G Europeans. The workflow generates one output file per chromosome with the suffix .cv2f.txt. Each output file will contain the following columns:

1-CHR: Chromosome number

2-BP: Base pair position (HG38)

3-SNP: SNP identifier

4-CM: Centimorgan distance

5-cV2F: cV2F score

Example output file header:
`CHR BP SNP CM cV2F`


To run:

Within the Conda environment go under `cv2f/score`. Run the script as (~30 to 45 minute runtime on 1 standard CPU):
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

Rscript run_cv2f_MAF5LDmatch_cv2f_scores.R --positive_set $positive_set --negative_set $negative_set --feature_file $feature_file \
--bimpath $bimpath --mafpath $mafpath --ldblockspath $ldblockspath --output_metrics $output_metrics --chrm $chrm
```

The model can be adjusted to be trait-specific or trait-agnostic depending on the set of features provided.


### Calculate Performance Metrics

This step generates performance metrics for the cV2F model. The workflow generates one output file with the suffix .metrics. The output file will contain the following columns:

1-AUROC.mean: Mean Area Under the Receiver Operating Characteristic curve. This metric evaluates the ability of the model to discriminate between positive and negative classes. 

2-AUROC.sd: Standard deviation of the AUROC.

3-AUPRC.mean: Mean Area Under the Precision-Recall Curve. This metric is useful for imbalanced datasets and measures the trade-off between precision and recall. **This is the preferred metric in the cV2F analysis.**

4-AUPRC.sd: Standard deviation of the AUPRC.

Example output file header:
`AUROC.mean	AUROC.sd	AUPRC.mean	AUPRC.sd`

To run:

Within the Conda environment go under `cv2f/metric`. Run the script as (~15 to 20 minute runtime on 1 standard CPU):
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

The model can be adjusted to be trait-specific or trait-agnostic depending on the set of features provided.


### cV2F Comparisons Metric

The cV2F comparisons metric determines the validation of a set of SNPs that is (potentially) different to the set of SNPs trained by the cV2F model. This training and validation is done chromosome wise. The workflow generates one output file with the suffix .metrics. The output file will contain the following columns:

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

Rscript run_cv2f_MAF5LDmatch_metrics_comparisons.R --positive_set_train $positive_set_train --negative_set_train $negative_set_train \
--positive_set_test $positive_set_test --negative_set_test $negative_set_test \
--feature_file $feature_file --bimpath $bimpath --mafpath $mafpath --ldblockspath $ldblockspath --output_metrics $output_metrics
```

The model can be adjusted to be trait-specific or trait-agnostic depending on the set of features provided.


### Performing cV2F Integrative Fine-mapping

We perform post-hoc functional fine-mapping of 110 UK Biobank diseases/traits using the cV2F score following a similar strategy as the Expression Modifier Score (EMS) (Wang et al 2021 Nat. Commun.) paper. Baseline credible sets for this integrative functional fine-mapping were obtained from Hilary Finucane Lab shared data (Kanai et al 2021 medRxiv) (`gs://finucane-requester-pays/ukbb-finemapping/`). Each file outputted corresponds to the fine-mapped variants for a single disease/trait. 

To run:

Ensure that scores have been generated across all 22 autosomes for the model being used. Within the Conda environment go under `cv2f/SuSIE_finemap`. Run the script as:
```
Rscript cV2F_func_finemap_EMS.R
``` 

This will fine-map variants with the mwe provided in the data. In order to use adjust the parameters for your own data make adjustments to the following as necessary:
```
trait="UKBB.FEV1FVC.SuSiE" # Biosample names.
finemappath="../data/ukbb-finemapping" # Path to directory of finemapped traits
bimpath="../data/1000G_BIMS_hg38/1000G.EUR.QC." # Path and prefix of the bimfile of the BIMFILE
cv2fpath="../results/score/mwe_baseline." # Path and prefix of cv2f scores files
output_finemap="../results/SuSIE_finemap/EMS_all_cV2F" # Output path to directory of results

Rscript cV2F_func_finemap_EMS.R --trait $trait --finemappath $finemappath --bimpath $bimpath --cv2fpath $cv2fpath --output_finemap $output_finemap
```

The model can be adjusted to be trait-specific or trait-agnostic depending on the model used to generate the scores. The biosample can be chosen from any of those provided in the data/biosamples.txt with the current mwe data.


### Visualization of cV2F Fine-mapping

We can plot the fine-mapped results centered around a specific variant within a specific disease/trait.

To run:

Ensure that SuSIE fine-mapping has been run for the disease/trait. If observing fine-mapping using a tissue-specific model ensure that fine-mapping has also been done for the tissue-agnostic model. Within the Conda environment go under `cv2f/finemapped_variant_plotting`. Run the script as:
```
Rscript cv2f_plot.R
``` 

This will generate a plot with the mwe provided in the data. In order to use adjust the parameters for your own data make adjustments to the following as necessary:
```
tissue="ALL" # Whether we are using tissue/tissue-agnostic finemapped results. Currently only supports ALL, BLOOD, and LIVER
trait="FEV1FVC" # The complex trait from summary statistic
rsid="rs17168118" # The rsid of the variant to center
outputcell="../results/plots" # Output folder for the plot
cv2f_dir="../results/SuSIE_finemap/EMS_all_cV2F" # Directory of variants finemapped with cV2F scores
trait_cv2f_dir="../results/SuSIE_finemap/EMS_all_Liver_cV2F" # Directory of variants finemapped with trait specific cV2F score. Only required if not tissue-agnostic
sumstats_dir="../data/sumstats/sumstats_Dey" # Directory of GWAS summary stats
bimpath="Path and prefix of the bimfile of the BIMFILE" # Path and prefix of the bimfile of the BIMFILE

Rscript cv2f_plot.R --tissue $tissue --trait $trait --rsid $rsid --outputcell $outputcell --cv2f_dir $cv2f_dir \
--trait_cv2f_dir $trait_cv2f_dir --sumstats_dir $sumstats_dir --bimpath $bimpath
```
