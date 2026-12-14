# dépendances
library(dplyr)
library(tidyr)
library(metafor)
library(purrr)

# --- 1) lecteur simple pour chaque méthode (exemples) ---
# adapte paths/noms selon ton arborescence, run = réplication (1..10)
read_aldex <- function(path, method="ALDEx2", run=NA){
  df <- read.csv(path, stringsAsFactors = FALSE, header = TRUE)
  # expects columns: effect, we.eBH, we.ep, ...
  df2 <- df %>%
    transmute(OTU = OTU,
              method = method,
              run = run,
              p_adj = ifelse(!is.null(df$we.eBH), we.eBH, we.ep),
              effect = effect,
              se = NA_real_)
  return(df2)
}

read_ancombc <- function(path, method="ANCOMBC2", run=NA){
  df <- read.csv(path, stringsAsFactors = FALSE, header = TRUE)
  df2 <- df %>%
    transmute(OTU = taxon,
              method = method,
              run = run,
              p_adj = q_Categorie_3GROUPESRemission,
              effect = lfc_Categorie_3GROUPESRemission %||% diff_Categorie_3GROUPESRemission,
              se = se_Categorie_3GROUPESRemission)
  return(df2)
}

read_deseq2 <- function(path, method="DESeq2", run=NA){
  df <- read.csv(path, stringsAsFactors = FALSE, header = TRUE)
  df2 <- df %>%
    transmute(OTU = gene,
              method = method,
              run = run,
              p_adj = padj,
              effect = log2FoldChange,
              se = lfcSE)
  return(df2)
}

read_maaslin3 <- function(path, method="MaAslin3", run=NA){
  df <- read.csv(path, stringsAsFactors = FALSE, header = TRUE, sep = "\t")
  df2 <- df %>%
    transmute(OTU = feature,
              method = method,
              run = run,
              p_adj = qval_individual %||% qval_joint,
              effect = coef,
              se = stderr)
  #print(head(df2))
  return(df2)
}

read_lda <- function(path, method="LDA", run=NA, lda_thr=0.1){
  df <- read.csv(path, stringsAsFactors = FALSE, header = TRUE)
  df2 <- df %>%
    mutate(LDA_score = as.numeric(LDA_score)) %>%
    transmute(OTU = OTU,
              method = method,
              run = run,
              p_adj = ifelse(LDA_score >= lda_thr, 0.001, NA_real_), # pseudo p for significant
              effect = ifelse(Group_enriched == "Remission", abs(LDA_score), -abs(LDA_score)),
              se = NA_real_)
  return(df2)
}

# ---------- 2) charger toutes les tables en une table longue ----------
# Exemple: tu dois ajuster les chemins et la liste des fichiers
all_tables <- list()

# ex: boucle sur runs 1..10 et méthodes, push read_* outputs
runs_prefix <- "results_more_Remission_calpro/subsampled_data_run_"
aldex2_path <- "Results_ALDEx2"
ANCOMBC_path <- "Results_ANCOMBC"
DESeq2_path <- "Results_DESeq2"
MaAslin3_path <- "Results_Maaslin3"
LDA_path <- "Results_LDA"

all_tables <- list()
missing_files <- list()
nrun = 10
for (run in 1:nrun) {
    cat("\n======= RUN", run, "=======\n")
    run_prefix <- paste0(runs_prefix, run, "/")

    # structure de contrôle
    file_list <- list(
        ALDEx2  = paste0(run_prefix, aldex2_path,  "/ALDEx2_all_results.csv"),
        ANCOMBC = paste0(run_prefix, ANCOMBC_path, "/ancombc2_results_significant.csv"),
        DESeq2  = paste0(run_prefix, DESeq2_path,  "/significant_genes.csv"),
        Maaslin3 = paste0(run_prefix, MaAslin3_path, "/all_results.tsv"),
        LDA      = paste0(run_prefix, LDA_path,    "/LDA_results.csv")
    )

    # parcours des 5 fichiers
    for (method in names(file_list)) {

        file_path <- file_list[[method]]

        if (!file.exists(file_path)) {
            cat(method, ": ❌ fichier manquant →", file_path, "\n")
            missing_files[[length(missing_files) + 1]] <- 
                data.frame(run = run, method = method, file = file_path)
            next
        }

        cat(method, ": ✔️ fichier trouvé\n")

        # lecture selon la méthode
        tbl <- switch(method,
            "ALDEx2"  = read_aldex(file_path,  run=run),
            "ANCOMBC" = read_ancombc(file_path, run=run),
            "DESeq2"  = read_deseq2(file_path, run=run),
            "Maaslin3" = read_maaslin3(file_path, run=run),
            "LDA"     = read_lda(file_path, run=run, lda_thr=0.1)
        )

        # Ajout si dataframe non vide
        if (is.data.frame(tbl) && nrow(tbl) > 0) {
            all_tables[[length(all_tables)+1]] <- tbl
        } else {
            cat(" ⚠️", method, "fichier lu mais tableau vide !\n")
        }
    }
}


cat("\n========== RÉSUMÉ ==========\n")
cat("Nombre total de tables dans all_tables :", length(all_tables), "\n")

if (length(missing_files) > 0) {
    cat("\nFichiers manquants :\n")
    print(do.call(rbind, missing_files))
} else {
    cat("Aucun fichier manquant ✅\n")
}

df_long <- bind_rows(all_tables)


# ---------- 3) nettoyage / marqueurs ----------
df_long <- df_long %>%
  mutate(
    p_adj = as.numeric(p_adj),
    effect = as.numeric(effect),
    se = as.numeric(se),
    is_signif = TRUE,
    is_LDA = (method == "LDA"),
    vote_LDA = case_when(
      is_LDA & !is.na(effect) & abs(effect) >= 2 ~ 1,
      is_LDA ~ 0,
      TRUE ~ NA_real_
    ),
    sign = ifelse(is.na(effect), NA_integer_, sign(effect)),
    z_abs = ifelse(!is.na(p_adj) & p_adj > 0, qnorm(p_adj/2, lower.tail = FALSE), NA_real_),
    signed_z = ifelse(!is.na(z_abs) & !is.na(sign), sign * z_abs, NA_real_)
  )


# ---------- 4) per-OTU aggregates ----------
agg <- df_long %>%
  group_by(OTU) %>%
  summarise(
    n_total = n(),                     # identique à ton code
    n_sig = sum(is_signif & !is_LDA, na.rm = TRUE),  # LDA exclu
    freq_sig = n_sig / n_total,
    n_pos = sum(is_signif & !is_LDA & sign > 0, na.rm=TRUE),
    n_neg = sum(is_signif & !is_LDA & sign < 0, na.rm=TRUE),
    consistency = ifelse(n_sig==0, 0, pmax(n_pos, n_neg)/n_sig),

    signed_z_mean = ifelse(all(is.na(signed_z)), NA_real_, mean(signed_z, na.rm=TRUE)),
    mean_abs_effect = mean(abs(effect), na.rm=TRUE),

    # ----- LDA vote conditionnel -----
    vote_LDA_total = sum(vote_LDA, na.rm=TRUE)
  )


# ---------- 5) Stouffer signed combination per OTU (across all rows with z) ----------
combine_stouffer_signed <- function(zs, w=NULL){
  if(length(zs[!is.na(zs)])==0) return(NA_real_)
  if(is.null(w)) w <- rep(1, length(zs))
  zsum <- sum(w * zs, na.rm=TRUE) / sqrt(sum(w^2, na.rm=TRUE))
  pval <- 2 * pnorm(-abs(zsum))
  return(list(z = zsum, p = pval))
}

stouffer_res <- df_long %>%
  filter(!is.na(signed_z)) %>%
  group_by(OTU) %>%
  summarise(stouffer_z = combine_stouffer_signed(signed_z)$z,
            stouffer_p = combine_stouffer_signed(signed_z)$p)

print(unique(final$OTU))


final <- left_join(agg, stouffer_res, by="OTU")


print(unique(final$OTU))


poids_LDA = 0.2
# ---------- 6) scoring ----------
# Example score = freq_sig * consistency * (|stouffer_z| / (1 + |stouffer_z|))
final <- final %>%
  mutate(stouffer_z_abs = abs(stouffer_z),
         score_base = freq_sig * consistency * (stouffer_z_abs / (1 + stouffer_z_abs)),
         score = score_base + poids_LDA * vote_LDA_total)

# ---------- 8) classification rules ----------
final <- final %>%
  mutate(class = case_when(
    # Robustes vers la rémission (effet > 0)
    freq_sig >= 0.7 & consistency >= 0.8 &
      stouffer_p < 0.05 &
      (signed_z_mean > 0 | stouffer_z > 0) ~ "robust_remission",

    # Robustes vers l'activité (effet < 0)
    freq_sig >= 0.7 & consistency >= 0.8 &
      stouffer_p < 0.05 &
      (signed_z_mean < 0 | stouffer_z < 0) ~ "robust_active",

    # Contradictoires = signaux incohérents
    n_sig > 0 & (abs(n_pos - n_neg) <= 2) ~ "contradictory",

    # Peu d’évidence
    freq_sig < 0.3 ~ "weak_evidence",

    # Intermédiaire
    TRUE ~ "intermediate"
  ))
# export
write.csv(final, "OTU_robustness_summary.csv", row.names = FALSE)

otu_correspondance <- read.csv("../data/esmecata_results.tsv", sep="\t", header=TRUE)

for (otu in final$OTU) {
  if (final[final$OTU == otu, "class"] == "robust_remission"){
    cat("OTU robust_remission:", otu, otu_correspondance[otu_correspondance$observation_name == otu,"taxonomic_affiliation"], "\n")
  } else if (final[final$OTU == otu, "class"] == "robust_active"){
    cat("OTU robust_active:", otu, otu_correspondance[otu_correspondance$observation_name == otu,"taxonomic_affiliation"], "\n")
  }
}

check_otu_name <- function(otu_name) {
  taxo <- otu_correspondance[otu_correspondance$observation_name == otu_name, "taxonomic_affiliation"]
  if (length(taxo) == 0) {
    return(NA)
  } else {
    return(taxo)
  }
}

check_otu_name("OTU_207")
