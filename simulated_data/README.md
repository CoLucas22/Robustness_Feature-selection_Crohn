# Simulated dataset

Simulated data with the same files, names and formats as the data of the
article, to test the pipeline without access to the patient data. The values
are random: the results obtained on this dataset have no biological meaning.

```
simulated_data/
├── simulate_data.R                                script that generates the files below
├── data/                                          raw data (../data/ for the real dataset)
│   ├── taxon_abundance_383patients_567ech_rms.tsv   260 samples x 400 OTUs
│   ├── Metadata_Crohn_567_TOUTES_VARIABLES.xlsx
│   └── TAXONOMY.csv
└── data_more/                                     inputs (data_more/ for the real dataset)
    ├── metadata_train_with_new_labels.csv
    ├── metadata_test_with_new_labels.csv
    ├── pathway_occurrence.tsv                     45 pathways
    ├── pathways.tsv
    └── biopax-level3.owl                          two pathways only
```

The dataset includes 20 OTUs with a 3-fold abundance difference between active
and remission samples, three pairs of strongly correlated OTUs, two samples
without label, one metadata row without microbiome profile, and one sample id
starting with a digit (`300732573_S51`, i.e. `X300732573_S51` in the metadata).

## Running the pipeline on the simulated data

From the repository root:

```bash
ANALYSIS_ROOT=simulated_data bash run_all.sh
```

All the outputs (working files in `simulated_data/data_more/`, selection
results, figures, tables) are then written in `simulated_data/`; they are not
versioned.

## Regenerating the data

```bash
Rscript simulated_data/simulate_data.R
```

The script uses a fixed seed. The Excel file is only written if the `writexl`
package is installed.
