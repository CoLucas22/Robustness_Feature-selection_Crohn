# =============================================================================
# config.R - Paths and analysis parameters shared by every script.
#
# All paths are relative to the repository root: run the scripts from there
# (e.g. `Rscript scripts/01_prepare_data.R`).
# =============================================================================

PATHS <- list(
  # ---- Input files (not distributed with the repository) --------------------
  # OTU abundance table: OTUs in rows, samples in columns, first column = OTU id
  otu_table          = "data/raw/taxon_abundance_383patients_567ech_rms.tsv",
  # Taxonomy: columns `observation_name` and `NCBI_taxonomy`
  # ("Kingdom;Phylum;Class;Order;Family;Genus")
  taxonomy           = "data/raw/TAXONOMY.csv",
  # Sample metadata of the train and test sets (sample ids as row names).
  # The activity label (column PARAMS$label_column) is "Active" / "Remission".
  metadata_train     = "data/raw/metadata_train_with_new_labels.csv",
  metadata_test      = "data/raw/metadata_test_with_new_labels.csv",
  # EsMeCaTa output: OTUs in rows, MetaCyc pathways in columns, values = ratio
  # of the reactions of the pathway that the OTU can perform (0-1)
  pathway_occurrence = "data/raw/pathway_occurrence.tsv",
  # MetaCyc BioPAX export, only used to print pathway names/comments (optional)
  metacyc_owl        = "data/raw/biopax-level3.owl",

  # ---- Outputs ---------------------------------------------------------------
  processed          = "data/processed",
  results            = "results",
  # Selections obtained on a permuted dataset (negative control, optional).
  # Summarised by 03_stability_consensus.R when this folder exists.
  results_shuffled   = "results/selection_shuffled"
)

PARAMS <- list(
  label_column          = "Categorie_3GROUPES",
  label_levels          = c("Active", "Remission"),  # 2nd level = positive class
  calprotectin_column   = "Fecal_calprotectin",

  # Pre-processing (computed on the training set only)
  prevalence_threshold  = 0.20,   # OTUs present in < 20% of train samples are removed
  variance_top_fraction = 0.40,   # keep round(0.4 x number of OTUs) = 200 most variable OTUs
  correlation_threshold = 0.80,   # Pearson correlation defining redundant OTUs
  clr_pseudocount       = 1e-6,   # added to relative abundances before the CLR

  # Repeated subsampling
  n_subsamples          = 10,
  subsample_fraction    = 0.80,
  seed                  = 123,

  # Feature selection methods
  methods               = c("DESeq2", "ANCOMBC2", "LDA", "MaAsLin3", "ALDEx2"),
  alpha                 = 0.05,   # significance threshold (adjusted p-values, raw p for LDA)
  deseq2_min_abs_lfc    = 1,      # |log2 fold change| threshold used with padj
  deseq2_min_count      = 10,     # OTUs with fewer total counts are removed by DESeq2
  lda_max_features      = 30,     # LDA keeps at most the 30 top-ranked OTUs
  aldex2_mc_samples     = 128,
  random_fraction       = 0.05,   # random selection baseline (Figure 3)
  n_cores               = 6,      # ANCOM-BC2 parallel workers

  # Inter-method agreement is also computed without these methods (Table 3),
  # which selected almost no OTU in the article
  kappa_excluded_methods = c("MaAsLin3", "ALDEx2"),

  # Consensus
  consensus_threshold   = 0.5,
  signature_of_interest = "Majority_Vote",   # signature described in Tables 4 and 5

  # Pathway enrichment (EsMeCaTa)
  pathway_presence_threshold = 0.5,
  pathway_report_pvalue      = 0.1,

  # Venn diagram of Figure 6
  venn_methods          = c("LDA", "ANCOMBC2", "DESeq2")
)
