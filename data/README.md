# Input data

The clinical and microbiome data of the cohort are not distributed with this
repository. The scripts expect the following files in `data/raw/` (paths can be
changed in `config.R`):

| File | Content |
|---|---|
| `taxon_abundance_383patients_567ech_rms.tsv` | OTU abundance table (FROGS): one row per OTU, one column per sample, first column = OTU id (`OTU_1`, ...) |
| `TAXONOMY.csv` | Taxonomic affiliation of the OTUs: columns `observation_name` (OTU id) and `NCBI_taxonomy` (`Kingdom;Phylum;Class;Order;Family;Genus`) |
| `metadata_train_with_new_labels.csv`, `metadata_test_with_new_labels.csv` | Clinical metadata of the training and test samples (sample ids as row names). Column `Categorie_3GROUPES` holds the activity label (`Active` / `Remission`, from fecal calprotectin, threshold 250 µg/g) |
| `pathway_occurrence.tsv` | EsMeCaTa output: one row per OTU, one column per MetaCyc pathway, value = proportion of the reactions of the pathway that the OTU can perform |
| `biopax-level3.owl` | Optional: MetaCyc BioPAX export, used to print the names and descriptions of the enriched pathways |

Sample ids of the OTU table go through R's `make.names()` when the table is read
(for instance `300732573_S51` becomes `X300732573_S51`); the row names of the
metadata files must follow the same convention.

`data/processed/` is created by `scripts/01_prepare_data.R`.
