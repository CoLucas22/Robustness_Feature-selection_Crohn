# =============================================================================
# config.R - Paths and analysis parameters shared by every script.
#
# The scripts are run from the repository root, which plays the role of the
# working directory of the original analysis: raw data in ../data/, working
# files in data_more/, selection results in results_*/ (same file names and
# formats as the original scripts).
# =============================================================================

PATHS <- list(
  # ---- Raw data -----------------------------------------------------------------
  otu_table          = "../data/taxon_abundance_383patients_567ech_rms.tsv",
  metadata_excel     = "../data/Metadata_Crohn_567_TOUTES_VARIABLES.xlsx",
  taxonomy           = "../data/TAXONOMY.csv",

  # ---- Working directory (data_more) ------------------------------------------------
  # Train/test split and activity labels (inputs)
  metadata_train     = "data_more/metadata_train_with_new_labels.csv",
  metadata_test      = "data_more/metadata_test_with_new_labels.csv",
  # EsMeCaTa outputs (inputs) and MetaCyc BioPAX export (optional)
  pathway_occurrence = "data_more/pathway_occurrence.tsv",
  pathways_table     = "data_more/pathways.tsv",
  metacyc_owl        = "data_more/biopax-level3.owl",
  # Written by scripts/01_prepare_data.R
  counts_train       = "data_more/otu_data_preprocessed_train_Remission.csv",
  clr_train          = "data_more/otu_data_preprocessed_train_CLR_Remission.csv",
  counts_test        = "data_more/otu_data_preprocessed_test_Remission.csv",
  clr_test           = "data_more/otu_data_preprocessed_test_CLR_Remission.csv",
  metadata_preprocessed_train = "data_more/metadata_preprocessed_train_Remission.csv",
  metadata_preprocessed_test  = "data_more/metadata_preprocessed_test_Remission.csv",
  subsamples         = "data_more",   # data_more/subsampled_data_run_<i>/otu_data_reduced(_CLR).csv

  # ---- Selection results ---------------------------------------------------------------
  results_subsamples = "results_more_Remission_calpro",      # <run>/Results_<method>/
  results_full_train = "results_Remission_complete_train",   # Results_<method>/
  results_shuffled   = "results_shuffled_Remission_calpro",  # negative control (optional)
  consensus          = "consensus_OTUs_Remission_calpro.json",

  # ---- Figures and tables ----------------------------------------------------------------
  figures            = "figures",
  tables             = "tables",
  session_info       = "session_info"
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

  # Inter-method agreement is also computed without these methods (Table 3)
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
