#!/usr/bin/env Rscript
# ============================================================================
# scripts/01_load_and_clean.R
# ── Phase 1: Load curatedMetagenomicData + merge supplementary metadata
# ── Creates cleaned abundance table, merged metadata, subject-level summary
# ── Saves to data/ directory as RDS + CSV for downstream use
# ============================================================================

suppressPackageStartupMessages({
  library(curatedMetagenomicData)
  library(phyloseq)
  library(TreeSummarizedExperiment)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

# ── Configuration ────────────────────────────────────────────────────────────
# Project root = working directory when running from project root
PROJECT_ROOT <- normalizePath(getwd())
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_PREFIX   <- file.path(DATA_DIR, "TettAJ_ps_arthritis")
dir.create(OUT_PREFIX, showWarnings = FALSE, recursive = TRUE)

CATS       <- 6   # Keep taxa present in at least CATS samples
MEAN_MIN   <- 0.01 # Mean relative abundance threshold (%)

OUT_PREFIX <- file.path(DATA_DIR, "TettAJ_ps_arthritis")

cat("\n============================================================\n")
cat(" PHASE 1 — Load and Clean\n")
cat(" Project root:", PROJECT_ROOT, "\n")
cat("============================================================\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1. Load TettAJ_2016 from curatedMetagenomicData
# ══════════════════════════════════════════════════════════════════════════════
cat("── Step 1: Loading TettAJ_2016 from curatedMetagenomicData ──\n\n")

tett_list <- curatedMetagenomicData(
  "2021-03-31.TettAJ_2016.relative_abundance",
  dryrun = FALSE, counts = FALSE
)

se <- tett_list[[1]]
abund <- assay(se)        # rows = taxa, cols = samples
abund_names <- colnames(abund)
if (is.null(abund_names)) stop("Abundance matrix has no column names")

meta  <- as.data.frame(colData(se))
rownames(meta) <- abund_names  # align meta with sample columns

cat(sprintf("Abundance matrix: %d taxa x %d samples\n", nrow(abund), ncol(abund)))
cat(sprintf("Metadata columns: %s\n\n", paste(names(meta), collapse=", ")))

for (col in c("disease", "study_condition", "body_site", "body_subsite",
              "subject_id", "age", "gender", "PMID")) {
  if (col %in% names(meta)) {
    vals <- unique(meta[[col]])
    cat(sprintf("  %-20s  nunique=%3d  first 5: ", col, length(vals)))
    cat(paste(sQuote(head(vals, 5)), collapse=", "), "\n")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# 2. Correct known mislabelled sample
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 2: Correcting mislabelled sample ──\n\n")

error_idx <- which(meta$disease == "arthritis" & meta$subject_id == "TettAJ_20164")
if (length(error_idx) > 0) {
  old_val  <- meta$disease[error_idx]
  meta$disease[error_idx] <- "arthritis;psoriasis"
  cat(sprintf("  Fixed %d sample(s): '%s' -> 'arthritis;psoriasis'\n",
              length(error_idx), paste(old_val, collapse=", ")))
} else {
  cat("  No mislabelled samples found.\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# 3. Merge Supplementary Table S2 (MOESM1_ESM.xlsx)
# Linking: CMS Patient_ID = sub("^TettAJ_2016", "", subject_id) as string
#          Excel bodysite (titlecase) -> body_subsite (lowercase_underscore)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 3: Merging supplementary metadata ──\n\n")

excel_path <- file.path(PROJECT_ROOT, "41522_2017_22_MOESM1_ESM.xlsx")

if (file.exists(excel_path)) {
  meta_excel <- read.xlsx(excel_path, sheet = 1)
  cat(sprintf("  Supp metadata: %d rows, %d cols\n", nrow(meta_excel), ncol(meta_excel)))
  
  # Extract patient number from CMS subject_id by stripping "TettAJ_2016" prefix
  meta$pnum_cms <- sub("^TettAJ_2016", "", meta$subject_id)
  
  # Map Excel bodysite (titlecase e.g. "Left_Elbow") to CMS body_subsite (lowercase_underscore e.g. "left_elbow")
  bodysite_map <- c("Left_Elbow" = "left_elbow",
                    "Right_Elbow"  = "right_elbow",
                    "Left_Ear"     = "left_ear",
                    "Right_Ear"    = "right_ear")
  meta_excel$subsite_mapped <- bodysite_map[meta_excel$bodysite]
  
  # Build composite keys to avoid reorder from merge()
  cms_key    <- paste(meta$pnum_cms, meta$body_subsite, sep="|")
  excel_key  <- paste(meta_excel$Patient_ID, meta_excel$subsite_mapped, sep="|")
  
  # Lookup columns we want
  lookup_keys <- setdiff(names(meta_excel), c("Sample_ID", "Post_quality_control_read_number",
                                               "Patient_recruited_from", "Psoriasis_type"))
  
  # Create a compact lookup table keyed by composite key
  lookup_df <- unique(meta_excel[, c("Patient_ID", "subsite_mapped", lookup_keys)])
  lookup_df$key_lkp <- paste(lookup_df$Patient_ID, lookup_df$subsite_mapped, sep="|")
  
  # Match CMS keys to Excel keys (preserves order)
  matched_idx <- match(cms_key, lookup_df$key_lkp)
  
  # Add matched columns to meta in original row order, preserving types
  for (col in lookup_keys) {
    source_col <- lookup_df[[col]]
    if (is.numeric(source_col)) {
      meta[[col]] <- ifelse(is.na(matched_idx), NA_real_,
                            source_col[matched_idx])
    } else if (is.integer(source_col)) {
      meta[[col]] <- ifelse(is.na(matched_idx), NA_integer_,
                            source_col[matched_idx])
    } else {
      meta[[col]] <- ifelse(is.na(matched_idx), NA_character_,
                            as.character(source_col[matched_idx]))
    }
  }
  
  cat(sprintf("  Matched %d/%d samples with arthritis status\n",
              sum(!is.na(meta$Arthritis)), nrow(meta)))
  
  matched_count <- sum(!is.na(meta$Arthritis))
  cat(sprintf("  Matched %d/%d samples with arthritis status\n", matched_count, nrow(meta)))
  
  if (matched_count == 0) {
    cat("  ERROR: No matches found! Debugging...\n")
    stop("Merge produced 0 matches. Check bodysite mapping.")
  }
  
  cat("  Arthritis info incorporated successfully.\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# 4. Derive grouping variables
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 4: Deriving grouping variables ──\n\n")

# --- Disease group (from supplement or CMS fallback) ---
# Use supplement Arthritis when available; fall back to CMS disease column
meta$arthritis_ind <- NA_character_
suppl_rows <- !is.na(meta$Arthritis)
meta$arthritis_ind[suppl_rows] <- ifelse(tolower(meta$Arthritis[suppl_rows]) == "yes",
                                         "Pso_Arthritis", "Pso_only")
# Fallback for patients without supplement data (101-108)
fallback <- is.na(meta$arthritis_ind)
if (any(fallback)) {
  meta$arthritis_ind[fallback] <- ifelse(grepl("arthritis", meta$disease[fallback], ignore.case = TRUE),
                                         "Pso_Arthritis", "Pso_only")
  cat(sprintf("  %d subjects used CMS disease column as fallback.\n", sum(fallback)))
}

meta$disease_group <- meta$arthritis_ind

# Subject-level assignment (majority vote across samples)
subj_majority <- tapply(meta$arthritis_ind, meta$subject_id, function(x) {
  tbl <- table(x)
  return(names(tbl)[which.max(tbl)])
})
meta$subject_disease <- subj_majority[match(meta$subject_id, names(subj_majority))]

cat("  Disease groups:\n")
print(table(meta$disease_group, useNA="ifany"))
cat(sprintf("  Subjects: Pso_only=%d, Pso_Arthritis=%d\n",
            length(unique(meta$subject_id[meta$disease_group=="Pso_only"])),
            length(unique(meta$subject_id[meta$disease_group=="Pso_Arthritis"]))))

# --- Lesion status ---
meta$lesion_status <- ifelse(
  meta$study_condition == "psoriasis", "lesional",
  ifelse(meta$study_condition == "control", "non-lesional", NA_character_)
)
n_les <- sum(meta$lesion_status == "lesional", na.rm = TRUE)
n_non <- sum(meta$lesion_status == "non-lesional", na.rm = TRUE)
cat(sprintf("  Lesion: lesional=%d, non-lesional=%d\n", n_les, n_non))

# --- Body site ---
meta$body_site_short <- ifelse(
  grepl("elbow", meta$body_subsite, ignore.case = TRUE), "elbow",
  ifelse(grepl("ear", meta$body_subsite, ignore.case = TRUE), "ear", NA_character_)
)
n_elb <- sum(meta$body_site_short == "elbow", na.rm = TRUE)
n_eat <- sum(meta$body_site_short == "ear", na.rm = TRUE)
cat(sprintf("  Body site: elbow=%d, ear=%d\n", n_elb, n_eat))

# ══════════════════════════════════════════════════════════════════════════════
# 5. Filter low-abundance / rare taxa
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 5: Filtering rare taxa ──\n\n")

total_row_sum <- rowSums(abund)
n_samples_above <- rowSums(abund >= 0.01)
mean_abund <- total_row_sum / ncol(abund)

filter_mask <- (n_samples_above >= CATS) & (mean_abund >= MEAN_MIN)
filtered_abund <- abund[filter_mask, , drop = FALSE]

keep_zero <- rowSums(filtered_abund) > 0
filtered_abund <- filtered_abund[keep_zero, , drop = FALSE]

cat(sprintf("  Before: %d taxa | After: %d taxa (removed %d)\n",
            nrow(abund), nrow(filtered_abund), nrow(abund) - nrow(filtered_abund)))

# ══════════════════════════════════════════════════════════════════════════════
# 6. Create phyloseq object
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 6: Building phyloseq object ──\n\n")

# Get taxonomy for the FILTERED taxa (align with filtered_abund row order)
rdf_all <- rowData(se)
cols_tax <- intersect(c("superkingdom","phylum","class","order","family","genus","species"), names(rdf_all))
tax_full <- rdf_all[, cols_tax, drop = FALSE]
# Reorder + subset to match filtered_abund exactly
rownames(tax_full) <- rownames(abund)  # align with original
tax_filterd <- tax_full[rownames(filtered_abund), , drop = FALSE]

phylo_tree <- NULL
if (inherits(se, "TreeSummarizedExperiment")) {
  tryCatch({
    tr <- downTree(se, type="phylo")
    if (hasTopology(tr)) {
      phylo_tree <- tr
      cat(sprintf("  Phylogenetic tree: %d tips\n", length(phylo_tree$tip.label)))
    }
  }, error = function(e) cat("  No phylogenetic tree extracted.\n"))
}

ps <- phyloseq(
  otu_table(filtered_abund, taxa_are_rows = TRUE),
  tax_table(as.matrix(tax_filterd)),
  sample_data(meta)
)

cat(sprintf("  Phyloseq: %d taxa, %d samples\n", ntaxa(ps), nsamples(ps)))

# ══════════════════════════════════════════════════════════════════════════════
# 7. Subject-level aggregation
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 7: Aggregating to subject level ──\n\n")

subjects <- unique(meta$subject_id)
subj_samps <- table(factor(subjects, levels=subjects))

cat(sprintf("  Subjects: %d, Samples per subj: %d-%d (median=%.1f)\n",
            length(subjects), min(subj_samps), max(subj_samps), median(subj_samps)))

# Average abundance per taxon within each subject
# Build subject-aggregated abundance matrix
# Ensure rownames align with aggregated rows
idx_by_subj <- split(seq_len(ncol(filtered_abund)), meta$subject_id[seq_len(ncol(filtered_abund))])
# Aggregate by computing mean across samples for each taxon
all_subjects <- sort(unique(meta$subject_id))
subj_agg_matrix <- matrix(NA_real_, nrow = length(all_subjects), ncol = nrow(filtered_abund))
rownames(subj_agg_matrix) <- all_subjects
colnames(subj_agg_matrix) <- rownames(filtered_abund)
for (i in seq_along(all_subjects)) {
  subj <- all_subjects[i]
  idx <- which(meta$subject_id == subj)
  if (length(idx) > 0) {
    subj_agg_matrix[i, ] <- rowMeans(filtered_abund[, idx, drop = FALSE], na.rm = TRUE)
  }
}

cat(sprintf("  Subject-aggregated: %d subjects x %d taxa\n",
            nrow(subj_agg_matrix), ncol(subj_agg_matrix)))

# Subject-level metadata summary
subj_meta <- meta %>%
  group_by(subject_id) %>%
  summarize(
    disease_group   = first(arthritis_ind),
    n_samples       = n(),
    age             = median(age, na.rm = TRUE),
    gender          = first(gender),
    country         = first(na.omit(country)),
    PMID            = first(na.omit(PMID)),
    PASI            = mean(PASI, na.rm = TRUE),
    BSA             = mean(BSA, na.rm = TRUE),
    arth_suppl      = first(na.omit(Arthritis)),
    antibiotic_exc  = any(tolower(Antibiotic_usage) == "yes"),
    .groups = "drop"
  )

# ══════════════════════════════════════════════════════════════════════════════
# 8. Save outputs
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Step 8: Saving outputs ──\n\n")

saveRDS(ps,                file.path(OUT_PREFIX, "_phyloseq.rds"))
saveRDS(subj_agg_matrix,   file.path(OUT_PREFIX, "_subj_abund.rds"))
saveRDS(subj_meta,         file.path(OUT_PREFIX, "_subj_metadata.rds"))

write.csv(as.data.frame(subj_meta), 
          file = file.path(OUT_PREFIX, "_subj_metadata.csv"), row.names = FALSE)
write.csv(filtered_abund, 
          file = file.path(OUT_PREFIX, "_filtered_abundance.csv"), row.names = TRUE)
write.csv(meta, 
          file = file.path(OUT_PREFIX, "_metadata_all.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 9. Summary
# ══════════════════════════════════════════════════════════════════════════════
cat("\n============================================================\n")
cat(" PHASE 1 COMPLETE\n")
cat("============================================================\n\n")

cat("INPUTS:\n")
cat("  curatedMetagenomicData: TettAJ_2016.relative_abundance\n")
cat("  Supplementary metadata:", excel_path, "\n")

cat("\nOUTPUTS:\n")
for (f in list.files(DATA_DIR, pattern="^TettAJ_", full.names=TRUE)) {
  sz <- format(file.info(f)$size, unit="auto", digits=2)
  cat(sprintf("  %-45s %s\n", basename(f), sz))
}

cat("\nKEY STATS:\n")
cat(sprintf("  Taxa (after filter):    %d\n", ntaxa(ps)))
cat(sprintf("  Samples:                %d\n", nsamples(ps)))
cat(sprintf("  Subjects:               %d\n", length(subjects)))
cat(sprintf("  \n  Groups:\n"))
gr <- table(subj_meta$disease_group)
for (g in names(gr)) {
  cat(sprintf("    %-20s n_subjects=%2d n_samples=%2d\n", g, gr[g],
              sum(subj_meta$n_samples[subj_meta$disease_group==g])))
}
cat(sprintf("  Lesional:   %d (%d subjects)\n", n_les, length(unique(meta$subject_id[meta$lesion_status=="lesional"]))))
cat(sprintf("  Non-lesional:%d (%d subjects)\n", n_non, length(unique(meta$subject_id[meta$lesion_status=="non-lesional"]))))
cat(sprintf("  Ear:        %d\n", n_eat))
cat(sprintf("  Elbow:      %d\n", n_elb))

cat("\nNext step: Run scripts/02_alpha_beta_diversity.R\n")
cat("============================================================\n\n")
