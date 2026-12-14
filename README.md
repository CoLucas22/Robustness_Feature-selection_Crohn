# Robustness of feature selection methods on a Crohn's disease microbiota dataset

Code accompanying the article:

> C. Lucas, S. Buffet-Bataillon, M. Bontonou, G. Bouguen, Y. Le Cunff, E. Becker.
> *Robustness evaluation of different feature selection methods on a Crohn's disease dataset.*

This is a reformatted version of the original analysis scripts: the analysis
itself (methods, parameters, inputs of each method) is unchanged.

The analysis compares five feature selection methods commonly used on microbiome
data (DESeq2, ANCOM-BC2, MaAsLin3, Kruskal-Wallis + linear discriminant analysis,
ALDEx2) to predict Crohn's disease activity (active vs. remission, defined by
fecal calprotectin) from 16S rRNA gene sequencing data:

1. each method is applied to 10 subsamples (80%) of the training set;
2. intra-method stability is measured with the Nogueira index, and agreement
   between methods with Fleiss' kappa;
3. the selections are aggregated into three consensus signatures (majority vote,
   weighted majority vote, average selection frequency);
4. each signature is evaluated on the test set with a logistic regression;
5. the metabolic pathways that the OTUs of the signature can perform (inferred
   with EsMeCaTa) are tested for enrichment.

## Repository structure

```
config.R                    paths and analysis parameters
install.R                   installation of the R packages
run_all.sh                  runs the whole analysis
R/
  utils.R                   shared helpers (I/O, CLR transform, ROC plots, ...)
  selection_methods.R       the five selection methods and the random baseline
scripts/
  01_prepare_data.R         train/test matrices, OTU filtering, subsamples
  02_run_selection.R        selection methods on each subsample and on the full training set
  03_stability_consensus.R  selectiveness, stability, agreement, consensus signatures
  04_classification.R       logistic regression and ROC curves of each signature
  05_table1_cohort.R        characteristics of the analysed samples
  06_signature_taxonomy.R   taxonomy and direction of association of the signature
  07_pathway_enrichment.R   enrichment of EsMeCaTa pathways in the signature
data/README.md              description of the expected input files
```

## Installation

R 4.4 and Bioconductor 3.20 were used for the article.

```bash
Rscript install.R
```

## Input data

The clinical and microbiome data of the cohort are not distributed with this
repository. The expected input files are described in [`data/README.md`](data/README.md);
their location can be changed in `config.R`.

## Running the analysis

From the repository root:

```bash
bash run_all.sh
```

or step by step (`Rscript scripts/01_prepare_data.R`, etc.). The selection step
can be restricted to some methods or runs, for instance:

```bash
Rscript scripts/02_run_selection.R --methods DESeq2,ANCOMBC2 --runs run_01,run_02,full_train
```

| Step | Main outputs | Article |
|---|---|---|
| `01_prepare_data.R` | `data/processed/` | Section 2.3 |
| `02_run_selection.R` | `results/selection/<run>/<method>/selected_features.csv` | Section 2.2 |
| `03_stability_consensus.R` | `results/stability/selectiveness.csv`, `stability.csv`, `fleiss_kappa.csv`; `results/consensus/consensus_signatures.json`; heatmaps, stability plot, UpSet plot | Tables 2-3, Figures 2-4, S1 |
| `04_classification.R` | `results/classification/auc_consensus.csv`, `auc_single_methods.csv`; ROC curves, Venn diagram | Figures 5-6 |
| `05_table1_cohort.R` | `results/tables/table1.csv`, `table1.tex` | Table 1 |
| `06_signature_taxonomy.R` | `results/tables/table4_signature.csv`, `.tex` | Table 4 |
| `07_pathway_enrichment.R` | `results/tables/table5_pathway_enrichment.csv` | Table 5 |

Figures are written to `results/figures/` (PDF and EPS). The package versions
used by each step are written to `results/session_info/`.

## Implementation notes

- DESeq2, ANCOM-BC2 and ALDEx2 are applied to counts; MaAsLin3 and the
  Kruskal-Wallis + LDA selection to CLR values (MaAsLin3 normalization and
  transform set to `NONE`).
- The CLR transform of the training samples uses the OTUs retained by the
  prevalence filter; the test samples are transformed over all the OTUs of
  the table.
- ROC curves of the consensus signatures use pROC's default orientation;
  those of the single-method signatures use the orientation
  `Active < Remission`.
- Pathway enrichment compares the OTUs of the signature with all the OTUs of
  the dataset.

## Main parameters

All parameters are set in `config.R`: prevalence filter (20% of the training
samples), number of most variable OTUs kept (200), correlation threshold (0.8),
number and size of the subsamples (10 x 80%), significance threshold (0.05),
consensus threshold (0.5). Random steps (subsampling, ALDEx2 Monte Carlo
sampling, MaAsLin3 median comparison, random baseline) are seeded.
