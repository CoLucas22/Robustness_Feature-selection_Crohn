# Robustness of feature selection methods on a Crohn's disease microbiota dataset

Code accompanying the article to be submitted:

> C. Lucas, S. Buffet-Bataillon, M. Bontonou, G. Bouguen, Y. Le Cunff, E. Becker.
> *Robustness evaluation of different feature selection methods on a Crohn's disease dataset.*

This is a reformatted version of the original analysis scripts. The analysis
(methods, parameters, inputs of each method) is unchanged, and the scripts read
and write the same files, with the same names and formats, as the original ones.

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

## Files

The repository root is the working directory of the analysis. Raw data are read
from `../data/`, the other inputs from `data_more/`:

```
../data/
├── taxon_abundance_383patients_567ech_rms.tsv   OTU table (OTUs x samples)
├── Metadata_Crohn_567_TOUTES_VARIABLES.xlsx     clinical metadata (optional)
└── TAXONOMY.csv                                 taxonomy of the OTUs
<repository root>/
├── data_more/
│   ├── metadata_train_with_new_labels.csv      training samples and labels
│   ├── metadata_test_with_new_labels.csv       test samples and labels
│   ├── pathway_occurrence.tsv                  EsMeCaTa: OTU x pathway completion
│   ├── pathways.tsv                            EsMeCaTa pathway table (optional)
│   └── biopax-level3.owl                       MetaCyc BioPAX export (optional)
├── config.R, install.R, run_all.sh
├── R/                                          shared functions
└── scripts/                                    analysis steps
```

All paths are set in `config.R`. The data are not distributed with this
repository; a simulated dataset with the same files and formats is provided in
[`simulated_data/`](simulated_data/README.md).

Expected formats:

- **OTU table**: tab-separated, one row per OTU, one column per sample, first
  column = OTU id (`OTU_1`, ...), counts only.
- **`TAXONOMY.csv`**: columns `observation_name` (OTU id) and `NCBI_taxonomy`
  (`Kingdom;Phylum;Class;Order;Family;Genus`).
- **Metadata files**: CSV, sample ids as first column, activity label in
  `Categorie_3GROUPES` (`Active` / `Remission`), fecal calprotectin in
  `Fecal_calprotectin`, clinical variables used in Table 1. Sample ids are
  those of the OTU table after R's `make.names()` (e.g. `X300732573_S51`).
- **`pathway_occurrence.tsv`**: tab-separated, one row per OTU, one column per
  MetaCyc pathway, values = proportion of the reactions of the pathway that the
  OTU can perform.

## Installation

R 4.4 and Bioconductor 3.20 were used for the article.

```bash
Rscript install.R
```

## Running the analysis

From the repository root:

```bash
bash run_all.sh
```

or step by step (`Rscript scripts/01_prepare_data.R`, etc.). To run the
analysis on the simulated dataset (outputs written in `simulated_data/`):

```bash
ANALYSIS_ROOT=simulated_data bash run_all.sh
```

Steps 03 to 07 only
read the files listed below, so they can also be run on results produced by the
original scripts.

| Step | Writes | Article |
|---|---|---|
| `01_prepare_data.R` | `data_more/otu_data_preprocessed_{train,test}[_CLR]_Remission.csv`, `data_more/metadata_preprocessed_{train,test}_Remission.csv`, `data_more/subsampled_data_run_<i>/otu_data_reduced[_CLR].csv` | Section 2.3 |
| `02_run_selection.R` | `results_more_Remission_calpro/subsampled_data_run_<i>/Results_<method>/`, `results_Remission_complete_train/Results_<method>/` | Section 2.2 |
| `03_stability_consensus.R` | `consensus_OTUs_Remission_calpro.json`; `tables/selectiveness.csv`, `stability.csv`, `fleiss_kappa.csv`; heatmaps, stability plot, UpSet plot | Tables 2-3, Figures 2-4, S1 |
| `04_classification.R` | `tables/auc_consensus.csv`, `auc_single_methods.csv`; `figures/ROC_Curves`, `VennDiagram_OTUs_methods` | Figures 5-6 |
| `05_table1_cohort.R` | `tables/table1_baseline_characteristics.csv`, `table1_landscape.tex` | Table 1 |
| `06_signature_taxonomy.R` | `tables/table4_taxonomy_majority_vote.csv`, `.tex` | Table 4 |
| `07_pathway_enrichment.R` | `tables/pathway_enrichment.csv`, `pathway_comments.csv` | Table 5 |

The selection step can be restricted to some methods or runs:

```bash
Rscript scripts/02_run_selection.R --methods DESeq2,ANCOMBC2 --runs 1,2,full_train
```

One method can also be run on any pair of files, with the arguments of the
original per-method scripts:

```bash
Rscript scripts/run_method.R LDA data_more/subsampled_data_run_1/otu_data_reduced_CLR.csv \
  data_more/metadata_train_with_new_labels.csv Categorie_3GROUPES results_test
```

Figures are written as PDF and EPS. The package versions used by each step are
written to `session_info/`.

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
