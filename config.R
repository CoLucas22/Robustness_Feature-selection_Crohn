# =============================================================================
# config.R - Paths and analysis parameters shared by every script.
#
# The scripts are run from the repository root, which plays the role of the
# working directory of the original analysis: raw data in ../data/, working
# files in data_more/, selection results in results_*/ (same file names and
# formats as the original scripts).
#
# To run the analysis on another dataset organised the same way (raw data in
# <root>/data/, inputs in <root>/data_more/), set the environment variable
# ANALYSIS_ROOT; all the outputs are then written in <root>/. For the
# simulated dataset of the repository:
#   ANALYSIS_ROOT=simulated_data bash run_all.sh
# =============================================================================

ANALYSIS_ROOT <- Sys.getenv("ANALYSIS_ROOT", unset = "")
if (nzchar(ANALYSIS_ROOT)) {
  RAW_DIR <- file.path(ANALYSIS_ROOT, "data")
  OUT_DIR <- ANALYSIS_ROOT
} else {
  RAW_DIR <- "./simulated_data/data"
  OUT_DIR <- "."
}
WORK_DIR <- file.path(OUT_DIR, "working_data")

PATHS <- list(
  # ---- Raw data -----------------------------------------------------------------
  otu_table          = file.path(RAW_DIR, "taxon_abundance_383patients_567ech_rms.tsv"),
  metadata_excel     = file.path(RAW_DIR, "Metadata_Crohn_567_TOUTES_VARIABLES.xlsx"),
  taxonomy           = file.path(RAW_DIR, "TAXONOMY.csv"),

  # ---- Working directory (data_more) ------------------------------------------------
  # Train/test split and activity labels (inputs)
  metadata_train     = file.path(RAW_DIR, "metadata_train_with_new_labels.csv"),
  metadata_test      = file.path(RAW_DIR, "metadata_test_with_new_labels.csv"),
  # EsMeCaTa outputs (inputs) and MetaCyc BioPAX export (optional)
  pathway_occurrence = file.path(RAW_DIR, "pathway_occurrence.tsv"),
  pathways_table     = file.path(RAW_DIR, "pathways.tsv"),
  metacyc_owl        = file.path(RAW_DIR, "biopax-level3.owl"),
  # Written by scripts/01_prepare_data.R
  counts_train       = file.path(WORK_DIR, "otu_data_preprocessed_train_Remission.csv"),
  clr_train          = file.path(WORK_DIR, "otu_data_preprocessed_train_CLR_Remission.csv"),
  counts_test        = file.path(WORK_DIR, "otu_data_preprocessed_test_Remission.csv"),
  clr_test           = file.path(WORK_DIR, "otu_data_preprocessed_test_CLR_Remission.csv"),
  metadata_preprocessed_train = file.path(RAW_DIR, "metadata_preprocessed_train_Remission.csv"),
  metadata_preprocessed_test  = file.path(RAW_DIR, "metadata_preprocessed_test_Remission.csv"),
  subsamples         = WORK_DIR,   # data_more/subsampled_data_run_<i>/otu_data_reduced(_CLR).csv

  # ---- Selection results ---------------------------------------------------------------
  results_subsamples = file.path(OUT_DIR, "results_more_Remission_calpro"),     # <run>/Results_<method>/
  results_full_train = file.path(OUT_DIR, "results_Remission_complete_train"),  # Results_<method>/
  results_shuffled   = file.path(OUT_DIR, "results_shuffled_Remission_calpro"), # negative control (optional)
  consensus          = file.path(OUT_DIR, "consensus_OTUs_Remission_calpro.json"),

  # ---- Figures and tables ----------------------------------------------------------------
  figures            = file.path(OUT_DIR, "figures"),
  tables             = file.path(OUT_DIR, "tables"),
  session_info       = file.path(OUT_DIR, "session_info")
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
