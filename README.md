# Naïve Bayes Classification of Skin Diseases Using Cytokine-Response Gene Signatures

A machine learning pipeline for multi-class disease classification using keratinocyte cytokine-response gene signatures derived from RNA sequencing data.

**Keywords:** Naïve Bayes | Gene Signatures | RNA-seq | Disease Classification | Leave-One-Out Cross-Validation

## Overview

This repository implements a Naïve Bayes classifier trained on cytokine-response gene signatures to discriminate between skin diseases. The approach uses gene expression profiles from primary human keratinocytes stimulated with various inflammatory cytokines to build a multi-class disease predictor with performance assessed by leave-one-out cross-validation within the dataset.


**Using your own data:** the scripts are not specific to our dataset. `MA.classification.loo()` works with any normalized expression matrix, any class labels and any gene list, and `cross_platform_test()` works with any two datasets that share genes and class labels.

## Data & Methods (data needs to processed according to the steps below)

### Gene Signature Derivation
e.g. use up-regulated genes from cytokine induced keratinocytes

1. **Differential expression analysis:** DESeq2 to compute summary statistics
2. **Selection criteria:** log2 fold-change ≥ 1
3. **Feature selection:** Top gene signatures induced by cytokines



### Naïve Bayes Classifier

**Model assumptions:**
- Conditional independence of gene expression given disease class
- Normal (Gaussian) distribution of gene expression within each class
- Uniform class priors: P(disease) = 1 / (number of diseases)

**Training:**
- For each disease and each gene: calculate mean and variance from training samples
- Exclude genes with zero variance in any disease class (prevents numerical errors)

**Prediction:**
- Compute posterior probability: P(disease | gene expression) using Bayes' theorem
- Use log-space calculations for numerical stability
- Normalize posterior probabilities to sum to 1

### Leave-One-Out Cross-Validation (LOOCV)

- Withhold one sample at a time during testing
- Retrain classifier on remaining n-1 samples
- Predict held-out sample's disease probability
- Repeat for all n samples
- Estimates performance within this dataset; see "Cross-platform testing" for performance on a second platform

### Sample Filtering

- Only diseases with ≥5 samples included in analysis
- Rationale: Avoids estimating gene means and variances from very few samples



## Repository contents

| File | Purpose |
|---|---|
| `Classifier.R` | Naïve Bayes leave-one-out function |
| `run_classifier.R` | Runs the classifier on the skin atlas |
| `cross_platform_transfer.R` | Trains on one platform, tests on another, compares with housekeeping genes |
| `results/` | Summary results of the cross-platform, housekeeping-gene and cell-composition analyses |
| `example/` | Synthetic data and a test script (run from inside `example/`) |

### Preprocessing and batch correction

**Classifier input.** Gene count matrix, and groups with at least 5 samples were kept. Counts were TMM-normalised (edgeR) and voom-transformed (limma), and each gene was inverse-normal transformed across samples. No separate batch correction was applied for the classifier; sequencing batch and sex were covariates in the differential expression analyses.

**Batch correction with healthy controls** (used only where stated under "Cross-platform testing"). For each gene, the shift of each sequencing batch was estimated from its healthy controls (5 per batch) relative to the average of all batches' controls, on the voom log2 scale. This shift was subtracted from all samples in that batch.

## Usage

### Core Function: `MA.classification.loo()`

Located in `Classifier.R`

```r
res.naivebayes <- MA.classification.loo(
  tempinput.pheno,  # 2-column phenotype (sample names, disease labels)
  tempinput.exp,    # Expression matrix (genes × samples)
  tempinput.genes   # Character vector of signature genes
)
```

**Arguments:**
- `tempinput.pheno`: Data frame with 2 columns
  - Column 1: Sample names (character)
  - Column 2: Disease labels (character/factor)
- `tempinput.exp`: Numeric matrix
  - Rows: Gene names (should match `tempinput.genes`)
  - Columns: Sample names
  - Values: Log-normalized expression values
- `tempinput.genes`: Character vector of gene names to use as features

**Returns:**
- Numeric matrix of posterior probabilities
  - Rows: Sample names
  - Columns: Disease names
  - Values: Posterior probability (0–1) of each sample belonging to each disease


### Data Structure

Your data should be organized as follows:

**`site.anno`** - List of phenotype annotations (one element per tissue type)
```r
site.anno[[tissue_name]]  # e.g., site.anno[["skin"]]
# Should be a data frame with columns:
# - Sample_ID (or equivalent)
# - Disease (disease/phenotype labels)
# - Any other clinical/metadata columns
```

**`site.DGEList_scale_voom_invnorm`** - List of expression matrices (one per tissue type)
```r
site.DGEList_scale_voom_invnorm[[tissue_name]]  # e.g., site.DGEList_scale_voom_invnorm[["skin"]]
# Should be a numeric matrix with:
# - Rows: Gene names
# - Columns: Sample names (matching site.anno[[tissue_name]])
# - Values: Log-normalized expression (voom-transformed, inverse normal transformed)
```

**`cytokineinduced`** - List of differential expression results (one per cytokine)
```r
cytokineinduced[["IL-4"]]   # Example for one cytokine
cytokineinduced[["IL-13"]]
cytokineinduced[["IL-17A"]]
# ... and so on for all 10 cytokines
# Each element should be a matrix or data frame with columns:
# - baseMean (or equivalent expression level)
# - lfcMLE (log2 fold-change)
# - pvalue (p-value)
# - padj (adjusted p-value)
# - Rownames: Gene names
```

### Complete Example Workflow

```r
# ========================================================================
# Load required libraries
# ========================================================================
library(tidyverse)
library(pROC)

# ========================================================================
# Source the classifier function
# ========================================================================
source("Classifier.R")

# ========================================================================
# Define data objects (you must load/create these before proceeding)
# ========================================================================
# site.anno: List of phenotype annotations per tissue
#   structure: site.anno[["tissue_name"]]$Disease contains disease labels
# site.DGEList_scale_voom_invnorm: List of expression matrices per tissue
#   structure: site.DGEList_scale_voom_invnorm[["tissue_name"]] is genes × samples matrix
# cytokineinduced: List of differential expression results per cytokine
#   structure: cytokineinduced[[cytokine_name]] with columns: baseMean, lfcMLE, pvalue, padj
#   rownames: Gene names

# Example of data loading (modify paths/objects to match your setup):
# load("path/to/site.anno.RData")
# load("path/to/site.DGEList_scale_voom_invnorm.RData")
# load("path/to/cytokineinduced.RData")

# ========================================================================
# Step 1: Select tissue type
# ========================================================================
tissue <- "skin"  # Change to "oral", "joint", etc. as needed

# ========================================================================
# Step 2: Filter for diseases with ≥5 samples
# ========================================================================
disease_counts <- table(site.anno[[tissue]]$Disease)
diseases_filtered <- names(disease_counts)[disease_counts >= 5]

cat("Number of diseases with ≥5 samples:", length(diseases_filtered), "\n")
cat("Diseases included:", paste(diseases_filtered, collapse = ", "), "\n")

# ========================================================================
# Step 3: Extract filtered expression and phenotype data
# ========================================================================
# Get column indices matching filtered diseases
sample_indices <- site.anno[[tissue]]$Disease %in% diseases_filtered

# Extract expression matrix and phenotype for filtered samples
temp.data <- site.DGEList_scale_voom_invnorm[[tissue]][, sample_indices]
temp.pheno <- cbind(
  colnames(temp.data),
  as.character(site.anno[[tissue]]$Disease[sample_indices])
)
colnames(temp.pheno) <- c("Sample_ID", "Disease")

cat("Expression matrix dimensions:", nrow(temp.data), "genes ×", 
    ncol(temp.data), "samples\n")

# ========================================================================
# Step 4: Select signature genes - top 15 per cytokine
# ========================================================================
# Reorganize cytokine DEG results into a single tibble
tempcyt <- lapply(names(cytokineinduced), function(cytokine_name) {
  deg_matrix <- cytokineinduced[[cytokine_name]]
  data.frame(deg_matrix) %>%
    mutate(
      cytokine = cytokine_name,
      gene = rownames(deg_matrix)
    )
})

# Filter and select genes
temp.cyt.upgenes <- tibble(as.data.frame(do.call(rbind, tempcyt))) %>%
  filter(lfcMLE >= 1) %>%           # log2 fold-change ≥ 1
  arrange(pvalue) %>%               # rank by p-value (most significant first)
  group_by(cytokine) %>%
  slice(1:15)                        # top 15 per cytokine

# Get unique gene names that are present in expression matrix
signature_genes <- intersect(
  rownames(temp.data),
  unique(temp.cyt.upgenes$gene)
)

cat("Number of signature genes:", length(signature_genes), "\n")
cat("Genes per cytokine (target: 15):\n")
print(table(temp.cyt.upgenes$cytokine))

# ========================================================================
# Step 5: Run leave-one-out cross-validation classification
# ========================================================================
res.naivebayes <- MA.classification.loo(
  temp.pheno,
  temp.data,
  signature_genes
)

cat("Classification complete. Results dimensions:", 
    nrow(res.naivebayes), "samples ×", 
    ncol(res.naivebayes), "diseases\n")

# ========================================================================
# Step 6: Calculate disease rankings for each sample
# ========================================================================
# For each sample, rank diseases by posterior probability (1 = highest)
res.naivebayes.rank <- t(apply(res.naivebayes, 1, function(x) rank(-x)))

# Get the rank of the true disease for each sample
res.naivebayes.rank.truepheno <- character(nrow(temp.pheno))
for (i in 1:nrow(temp.pheno)) {
  true_disease <- temp.pheno[i, 2]
  res.naivebayes.rank.truepheno[i] <- res.naivebayes.rank[i, true_disease]
}

# Summary statistics
cat("\nClassification performance summary:\n")
cat("Samples with true disease ranked #1:",
    sum(res.naivebayes.rank.truepheno == 1), "/", nrow(temp.pheno), "\n")
cat("Mean rank of true disease:",
    round(mean(as.numeric(res.naivebayes.rank.truepheno)), 2), "\n")

# ========================================================================
# Step 7: Generate ROC curves for each disease
# ========================================================================
pdf("roc_curves_skin.pdf", width = 11, height = 11)
par(mfrow = c(5, 5))

for (disease in colnames(res.naivebayes)) {
  # Create binary labels: 1 = this disease, 0 = all other diseases
  true_labels <- as.numeric(temp.pheno[, 2] == disease)
  
  # Get predicted probabilities for this disease
  predictions <- res.naivebayes[, disease]
  
  # Plot ROC curve
  roc_obj <- plot.roc(true_labels, predictions,
    percent = TRUE,
    main = disease,
    print.auc = TRUE
  )
}
dev.off()

cat("ROC curves saved to: roc_curves_skin.pdf\n")

# ========================================================================
# Step 8: Save results
# ========================================================================
# Save posterior probabilities
write.csv(res.naivebayes, "classifier_predictions.csv")

# Save disease rankings
write.csv(res.naivebayes.rank, "disease_rankings.csv")

# Save true disease ranks
results_summary <- data.frame(
  Sample = rownames(res.naivebayes),
  True_Disease = temp.pheno[, 2],
  True_Disease_Rank = as.numeric(res.naivebayes.rank.truepheno)
)
write.csv(results_summary, "classification_summary.csv", row.names = FALSE)

cat("Results saved successfully!\n")
```

### Output Interpretation

**`res.naivebayes`** - Posterior Probabilities Matrix
```
                   Disease_A Disease_B Disease_C
Sample_001_disease_A  0.85      0.10      0.05
Sample_002_disease_B  0.15      0.75      0.10
Sample_003_disease_C  0.30      0.20      0.50
```
Each row represents a test sample; posterior probabilities sum to 1 across diseases.

**`res.naivebayes.rank`** - Disease Rankings Matrix
```
                   Disease_A Disease_B Disease_C
Sample_001_disease_A        1         2         3
Sample_002_disease_B        2         1         3
Sample_003_disease_C        3         2         1
```
Rank 1 = highest posterior probability for that sample.

**`res.naivebayes.rank.truepheno`** - True Disease Rank
```
Sample_001_disease_A: 1  (correctly ranked first)
Sample_002_disease_B: 1  (correctly ranked first)
Sample_003_disease_C: 1  (correctly ranked first)
```
Values of 1 indicate correct top-ranked classification.

## Technical Implementation Details

### Dynamic Gene Selection in LOOCV

During each cross-validation iteration:

1. **Calculate per-gene parameters** (mean, variance) for each disease using training samples only (n-1 samples)
2. **Identify problematic genes:** Genes with zero variance in any disease class
3. **Exclude problematic genes** from likelihood calculation (prevents division by zero and numerical instability)
4. **Predict held-out sample** using only the remaining genes with valid variance estimates

This adaptive approach ensures robustness across different training subsets.

### Numerical Stability

All posterior probability calculations are performed in log space to prevent numerical underflow:

```
log(posterior) = log(likelihood) + log(prior)
log_posterior = log_posterior - max(log_posterior)
posterior = exp(log_posterior) / sum(exp(log_posterior))
```

This approach maintains numerical precision even with small probabilities across many genes and diseases.

## Example application: skin disease atlas

The results below come from applying the classifier to our skin disease atlas with cytokine-response genes, which were selected from the keratinocyte stimulation experiments and not from the patient samples.

- **Performance (leave-one-out, within the atlas, 24 groups):** mean one-vs-rest AUC 0.94 (95% bootstrap interval 0.93–0.95). The top-ranked group was correct for 61% of samples (51% when averaged over groups; about 4% expected by chance).
- **Checks:** with shuffled disease labels the mean AUC was 0.48 (50 repeats), and with all expression values replaced by random numbers it was 0.46 (100 repeats). Learning the inverse-normal transformation from the training samples only did not change the mean AUC (0.94).

## Cross-platform testing

In the RNA-seq atlas, each disease was sequenced in a single batch, so batch and disease effects cannot be fully separated within it. In addition to the analyses in the paper, we therefore trained the classifier on one platform and tested it on the other, for the 11 diseases present in both the RNA-seq atlas (n = 348) and a separate microarray compendium (n = 326). We compared the 89 cytokine-response genes with housekeeping gene sets of the same size.

| Question | Train → test | Batch correction | Cytokine-response genes | Housekeeping genes | Random numbers |
|---|---|---|---:|---:|---:|
| **Which disease does a sample have?** (11 diseases) | Atlas → microarray | Before | **0.80** | 0.60 | 0.50 |
|  |  | After | **0.79** | 0.63 | 0.50 |
|  | Microarray → atlas | Before | **0.82** | 0.66 | 0.50 |
|  |  | After | **0.83** | 0.65 | 0.50 |
|  | Atlas → atlas | Before | 0.94 | 0.93 | 0.47 |
|  |  | After (not interpretable, see below) | 0.94 | 0.91 | **0.89** |
| **Which batch did a healthy control come from?** (0.50 = no batch effect detected) | Atlas → atlas | Before | 0.76 | 0.86 | – |
|  |  | After | 0.51 | 0.51 | – |

Values are mean AUCs (0.50 = chance); for housekeeping genes, the mean of 500 gene sets. **Random numbers:** every expression value was replaced by a random number, keeping the real diagnoses and batches, and the whole analysis was repeated 100 times; 0.50 is expected if the analysis itself creates no signal. This test is a negative control. It is separate from the synthetic example in `example/`, which only shows that the code runs. No random or synthetic values were used in any reported result for real data.

- **Across platforms**, the cytokine-response genes outperformed all 500 housekeeping gene sets in both directions, before and after batch correction (P = 0.002, the smallest possible with 500 sets). A second classifier, based on the nearest average disease profile, gave the same conclusion.
- **Within the atlas**, housekeeping genes also classify disease well, although slightly less well than the cytokine-response genes (P = 0.002). Within-atlas accuracy alone therefore does not separate disease biology from technical effects.
- **Healthy controls:** before correction, both gene sets identified the sequencing batch of a healthy control (P = 0.005). After correction, neither did better than chance (P = 0.43 and 0.49). In this test each control was corrected with an estimate made from other controls, separately from the profile it was compared with. It therefore checks that the average batch shift is removed, not that the fully corrected dataset is free of batch information. With 25 controls (5 per batch), a small remaining batch effect cannot be excluded, and healthy controls cannot reveal technical differences between diseases processed within the same batch.
- **Performance varies by disease** and is lowest, in places close to chance, for the cutaneous lupus subtypes SCLE and DLE; see `results/cross_platform_per_disease.tsv`. (AD, atopic dermatitis; PP, plaque psoriasis; HS, hidradenitis suppurativa; LP, lichen planus; PRP, pityriasis rubra pilaris; ROS, rosacea; SSc, systemic sclerosis; DLE/SCLE/ACLE, discoid/subacute/acute cutaneous lupus; DM, dermatomyositis.)

### Why within-atlas accuracy after batch correction should not be interpreted

With random numbers in place of expression, the within-atlas AUC was 0.47 without batch correction but 0.89 with it (0.78 when whole expression profiles were shuffled between samples instead). The correction itself therefore creates apparent accuracy within the atlas. Each batch's shift is estimated from only 5 healthy controls, and the same estimate, including its random error, is subtracted from every sample in the batch. This leaves a shared mark on the batch, and because each disease was sequenced in one batch, that mark helps to predict disease. **The within-atlas AUCs after correction (0.94 and 0.91) are not evidence of disease biology.**

- **The paper's classifier is not affected,** because it used no batch correction (random numbers: 0.46 for the paper's 24 groups).
- **The cross-platform results are not affected,** because a mark on the atlas batches carries no information about the microarray samples (random numbers: 0.50 in both directions, before and after correction).
- **Within-atlas accuracy without correction can still include technical effects.** Knowing only the sequencing batch of a sample gives a mean AUC of 0.83 for the 11 diseases and 0.81 for the 24 groups. Within a batch, samples of the same disease also tended to have consecutive library numbers, so processing order and disease cannot be fully separated.

The cross-platform test is therefore the main evidence that the cytokine-response genes carry disease signal.

### Random genes

Randomly chosen genes are not a neutral comparison in this setting. Skin diseases differ in a large part of the transcriptome, including through tissue-level changes in cell-type composition, so most random gene sets contain many genes that differ between diseases. Housekeeping genes are a better, though still imperfect, reference.

We also tested 500 random gene sets of the same size, matched for expression level. Within the atlas, they classified disease as well as the cytokine-response genes (AUC 0.94 without batch correction; P = 0.21 for the difference). Across platforms, the cytokine-response genes outperformed all 500 random sets (P = 0.002): 0.80 vs 0.62 before and 0.79 vs 0.65 after correction (atlas → microarray), and 0.82 vs 0.71 and 0.83 vs 0.71 (microarray → atlas).

### Adjusting for cell-type composition

We adjusted both platforms for marker scores of 13 skin and immune cell types and repeated the test (atlas batch-corrected).

| Train → test | Cytokine-response genes: before → after | Housekeeping genes: before → after |
|---|---:|---:|
| Atlas → microarray | 0.79 → 0.75 | 0.63 → 0.58 |
| Microarray → atlas | 0.83 → 0.80 | 0.65 → 0.58 |

Part of the housekeeping signal reflects cell-type composition; random gene sets behaved similarly (0.65 → 0.58 and 0.71 → 0.62). The cytokine-response signal is not explained by the measured composition alone. Marker scores only approximate true cell composition.

### Method

- **AUC:** each disease was compared with all others (one-vs-rest), as in the paper, and averaged over the 11 diseases (0.50 = chance).
- **Classifier:** Gaussian naïve Bayes with inverse-normal transformed expression, as used for the paper's classifier. Atlas → atlas is leave-one-out. Controls were not used as a class. The control-batch question used the nearest batch profile: in each batch one control was tested, two estimated its correction, one formed the batch profile and one corrected that profile, rotating over all controls (200 repeats).
- **Batch correction** used the healthy controls and was applied to the atlas only (see "Preprocessing and batch correction").
- **Housekeeping genes** were drawn from more than 800 genes present in two published lists (Eisenberg & Levanon 2013; HRT Atlas, Hounkpe et al. 2021).
- **Cell-type adjustment** was estimated within disease groups, so that differences between diseases were not used to fit it.
- **Code:** `cross_platform_transfer.R`.

**Intended use.** The model parameters reported here were learned from research datasets and have not yet been validated for clinical use.

## Requirements

- R ≥ 4.0
- tidyverse
- pROC (for ROC curve visualization)
- limma and edgeR (for preprocessing)

### Installation

```r
install.packages(c("tidyverse", "pROC"))
```

For preprocessing, batch correction and signature derivation:
```r
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("limma", "edgeR", "DESeq2"))
```


### Disclaimer
While we applied normalization and leave-one-out cross-validation, we acknowledge there can be bias caused by confounding factors including batch effect, biopsy sampling, and the nature of bulk RNA-seq. 
