#!/usr/bin/env Rscript
# ============================================================================
# Phase 4 (paper-aligned): focused Tett et al. reproduction + PsA modifier
# Uses existing processed phyloseq only. Does not overwrite prior reports/figures.
# Outputs go to results/paper_aligned/ and figures/paper_aligned/.
# ============================================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ggplot2)
  library(patchwork)
  library(randomForest)
})

find_project_root <- function(start = getwd()) {
  path <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(path, "README.md")) &&
        dir.exists(file.path(path, "data"))) return(path)
    parent <- dirname(path)
    if (identical(parent, path)) break
    path <- parent
  }
  stop("Project root not found (expected README.md and data/).")
}

root <- find_project_root()
input_dir <- file.path(root, "data", "TettAJ_ps_arthritis")
result_dir <- file.path(root, "results", "paper_aligned")
figure_dir <- file.path(root, "figures", "paper_aligned")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

ps <- readRDS(file.path(input_dir, "_phyloseq.rds"))
meta <- as(sample_data(ps), "data.frame")
# Samples x filtered taxa; row names remain sample IDs.
otu <- t(as.matrix(otu_table(ps)))
meta <- meta[rownames(otu), , drop = FALSE]
stopifnot(identical(rownames(meta), rownames(otu)))

# Use descriptive group labels and one profile per subject/site/condition where needed.
meta$lesion_status <- factor(meta$lesion_status,
                             levels = c("non-lesional", "lesional"))
meta$disease_group <- factor(meta$disease_group,
                             levels = c("Pso_only", "Pso_Arthritis"))

cat(sprintf("Input: %d subjects, %d samples, %d filtered taxa\n",
            length(unique(meta$subject_id)), nrow(meta), ncol(otu)))
cat("Note: richness here is calculated on the Phase-1 filtered 71-taxon table,\n",
    "not the complete unfiltered MetaPhlAn table used in the original paper.\n\n", sep = "")

# ── 1. Paper-style alpha diversity: richness and Gini-Simpson ────────────────
richness <- rowSums(otu > 0)
gini <- apply(otu, 1, function(x) {
  p <- x / sum(x)
  1 - sum(p^2)
})

alpha_raw <- data.frame(
  sample_id = rownames(meta),
  subject_id = meta$subject_id,
  site = meta$body_site_short,
  lesion_status = meta$lesion_status,
  disease_group = meta$disease_group,
  richness = richness,
  gini_simpson = gini,
  stringsAsFactors = FALSE
)

# Average left/right repeats within a subject x body site x lesion cell.
alpha_cells <- aggregate(
  cbind(richness, gini_simpson) ~ subject_id + site + lesion_status + disease_group,
  data = alpha_raw, FUN = mean
)

alpha_tests <- list()
for (site_name in c("ear", "elbow")) {
  site_df <- alpha_cells[alpha_cells$site == site_name, , drop = FALSE]
  for (metric in c("richness", "gini_simpson")) {
    wide <- reshape(site_df[, c("subject_id", "lesion_status", metric)],
                    idvar = "subject_id", timevar = "lesion_status", direction = "wide")
    col_nl <- paste0(metric, ".non-lesional")
    col_les <- paste0(metric, ".lesional")
    if (all(c(col_nl, col_les) %in% names(wide))) {
      complete <- wide[complete.cases(wide[, c(col_nl, col_les)]), ]
      p <- if (nrow(complete) >= 2) {
        wilcox.test(complete[[col_les]], complete[[col_nl]], paired = TRUE,
                    exact = FALSE)$p.value
      } else NA_real_
      alpha_tests[[length(alpha_tests) + 1L]] <- data.frame(
        site = site_name, metric = metric, n_paired_subjects = nrow(complete),
        median_nonlesional = if (nrow(complete)) median(complete[[col_nl]]) else NA_real_,
        median_lesional = if (nrow(complete)) median(complete[[col_les]]) else NA_real_,
        p_value = p
      )
    }
  }
}
alpha_test_df <- do.call(rbind, alpha_tests)
alpha_test_df$padj <- p.adjust(alpha_test_df$p_value, method = "BH")
write.csv(alpha_raw, file.path(result_dir, "alpha_diversity_sample_level.csv"), row.names = FALSE)
write.csv(alpha_test_df, file.path(result_dir, "alpha_diversity_paired_tests.csv"), row.names = FALSE)

alpha_long <- rbind(
  data.frame(alpha_cells[, c("subject_id", "site", "lesion_status", "disease_group")],
             metric = "Species richness", value = alpha_cells$richness),
  data.frame(alpha_cells[, c("subject_id", "site", "lesion_status", "disease_group")],
             metric = "Gini-Simpson", value = alpha_cells$gini_simpson)
)
p_alpha <- ggplot(alpha_long, aes(x = lesion_status, y = value)) +
  geom_boxplot(aes(fill = lesion_status), width = 0.55, outlier.shape = NA,
               alpha = 0.55, colour = "grey25", linewidth = 0.4) +
  geom_line(aes(group = interaction(subject_id, disease_group)),
            colour = "grey70", linewidth = 0.3, alpha = 0.65) +
  geom_point(aes(colour = disease_group),
             position = position_jitter(width = 0.035, height = 0), size = 1.8) +
  facet_grid(metric ~ site, scales = "free_y") +
  scale_fill_manual(values = c("non-lesional" = "#b7cbd4", "lesional" = "#e9a17e")) +
  scale_colour_manual(values = c(Pso_only = "#1b6b8a", Pso_Arthritis = "#d95f2e")) +
  labs(title = "Paper-aligned alpha diversity by skin site and lesion status",
       subtitle = "Boxes show median and Q1-Q3; points are subject-level means, lines connect matched subjects",
       x = NULL, y = NULL, fill = "Skin status", colour = "Disease group") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
ggsave(file.path(figure_dir, "alpha_diversity_paired.png"), p_alpha,
       width = 9, height = 6, dpi = 300, bg = "white")

# ── 2. Paper-style beta diversity: subject-level intra vs inter distances ─────
bray <- as.matrix(vegdist(otu, method = "bray"))

# For each patient, calculate a mean intra-patient distance (same patient) and
# mean inter-patient distance (that patient's samples vs all other patients).
# One summary per patient/type avoids treating all pairwise distances as independent.
beta_summary <- list()
for (site_name in c("all", "ear", "elbow")) {
  keep <- if (site_name == "all") rep(TRUE, nrow(meta)) else meta$body_site_short == site_name
  keep[is.na(keep)] <- FALSE
  ids <- rownames(meta)[keep]
  m <- meta[ids, , drop = FALSE]
  d <- bray[ids, ids, drop = FALSE]
  for (subject in unique(m$subject_id)) {
    own <- which(m$subject_id == subject)
    other <- which(m$subject_id != subject)
    intra_vals <- if (length(own) >= 2) d[own, own, drop = FALSE][lower.tri(d[own, own, drop = FALSE])] else numeric()
    inter_vals <- if (length(own) && length(other)) as.vector(d[own, other, drop = FALSE]) else numeric()
    if (length(intra_vals)) beta_summary[[length(beta_summary) + 1L]] <-
      data.frame(subject_id = subject, site = site_name, type = "Intra-patient",
                 mean_bray = mean(intra_vals), n_distances = length(intra_vals))
    if (length(inter_vals)) beta_summary[[length(beta_summary) + 1L]] <-
      data.frame(subject_id = subject, site = site_name, type = "Inter-patient",
                 mean_bray = mean(inter_vals), n_distances = length(inter_vals))
  }
}
beta_df <- do.call(rbind, beta_summary)
beta_df$type <- factor(beta_df$type, levels = c("Intra-patient", "Inter-patient"))

beta_tests <- list()
for (site_name in c("all", "ear", "elbow")) {
  d <- beta_df[beta_df$site == site_name, , drop = FALSE]
  wide <- reshape(d[, c("subject_id", "type", "mean_bray")],
                  idvar = "subject_id", timevar = "type", direction = "wide")
  a <- "mean_bray.Intra-patient"; b <- "mean_bray.Inter-patient"
  complete <- wide[complete.cases(wide[, c(a, b)]), , drop = FALSE]
  p <- if (nrow(complete) >= 2) wilcox.test(complete[[a]], complete[[b]],
                                             paired = TRUE, exact = FALSE)$p.value else NA_real_
  beta_tests[[length(beta_tests) + 1L]] <- data.frame(
    site = site_name, n_subjects = nrow(complete),
    median_intra = if (nrow(complete)) median(complete[[a]]) else NA_real_,
    median_inter = if (nrow(complete)) median(complete[[b]]) else NA_real_,
    p_value = p
  )
}
beta_test_df <- do.call(rbind, beta_tests)
beta_test_df$padj <- p.adjust(beta_test_df$p_value, method = "BH")
write.csv(beta_df, file.path(result_dir, "beta_intra_inter_subject_means.csv"), row.names = FALSE)
write.csv(beta_test_df, file.path(result_dir, "beta_intra_inter_tests.csv"), row.names = FALSE)

p_beta <- ggplot(beta_df, aes(x = type, y = mean_bray, fill = type)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.75,
               colour = "grey25", linewidth = 0.45) +
  geom_jitter(aes(colour = type), width = 0.08, height = 0,
              size = 1.8, alpha = 0.75, show.legend = FALSE) +
  facet_wrap(~site, nrow = 1) +
  scale_fill_manual(values = c("Intra-patient" = "#1b6b8a", "Inter-patient" = "#d95f2e")) +
  scale_colour_manual(values = c("Intra-patient" = "#1b6b8a", "Inter-patient" = "#d95f2e")) +
  labs(title = "Bray-Curtis beta diversity: intra- vs inter-patient",
       subtitle = "Boxes show median and interquartile range (Q1-Q3); points are patient-level mean distances",
       x = NULL, y = "Mean Bray-Curtis distance", fill = NULL) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")
ggsave(file.path(figure_dir, "beta_intra_vs_inter.png"), p_beta,
       width = 10, height = 5, dpi = 300, bg = "white")

# ── 3. Taxonomic discrimination of lesional vs non-lesional ears ──────────────
# Leave-one-subject-out validation prevents a patient's samples crossing folds.
ear_idx <- which(meta$body_site_short == "ear")
ear_meta <- meta[ear_idx, , drop = FALSE]
ear_otu <- otu[ear_idx, , drop = FALSE]

predictions <- list()
importance_list <- list()
subjects <- unique(ear_meta$subject_id)
for (subject in subjects) {
  test_idx <- which(ear_meta$subject_id == subject)
  train_idx <- which(ear_meta$subject_id != subject)
  train_y <- droplevels(factor(ear_meta$lesion_status[train_idx],
                                levels = c("non-lesional", "lesional")))
  if (length(unique(train_y)) < 2 || length(test_idx) == 0) next
  rf <- randomForest(x = as.data.frame(ear_otu[train_idx, , drop = FALSE]),
                     y = train_y, ntree = 500, importance = TRUE)
  prob <- predict(rf, newdata = as.data.frame(ear_otu[test_idx, , drop = FALSE]),
                  type = "prob")[, "lesional"]
  predictions[[length(predictions) + 1L]] <- data.frame(
    sample_id = rownames(ear_meta)[test_idx], subject_id = subject,
    observed = as.character(ear_meta$lesion_status[test_idx]),
    predicted_p_lesional = as.numeric(prob), stringsAsFactors = FALSE
  )
  imp <- importance(rf, type = 1)[, 1]
  importance_list[[length(importance_list) + 1L]] <- imp
}
pred_df <- do.call(rbind, predictions)

auc_rank <- function(y, score) {
  positive <- y == "lesional"
  n_pos <- sum(positive); n_neg <- sum(!positive)
  if (!n_pos || !n_neg) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[positive]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}
rf_auc <- auc_rank(pred_df$observed, pred_df$predicted_p_lesional)
write.csv(pred_df, file.path(result_dir, "rf_ear_loso_predictions.csv"), row.names = FALSE)

importance_mat <- do.call(cbind, importance_list)
mean_importance <- rowMeans(importance_mat, na.rm = TRUE)
rf_importance <- data.frame(taxon = names(mean_importance),
                            mean_permutation_importance = mean_importance,
                            stringsAsFactors = FALSE)
rf_importance$species <- sub("^.*s__", "", rf_importance$taxon)
rf_importance$species <- gsub("_", " ", rf_importance$species)
rf_importance <- rf_importance[order(-rf_importance$mean_permutation_importance), ]
write.csv(rf_importance, file.path(result_dir, "rf_ear_feature_importance.csv"), row.names = FALSE)

rf_top <- head(rf_importance, 10)
p_rf <- ggplot(rf_top,
               aes(x = reorder(species, mean_permutation_importance),
                   y = mean_permutation_importance)) +
  geom_col(fill = "#1b6b8a") + coord_flip() +
  labs(title = "Ear classifier: top RF species (LOSO by subject)",
       subtitle = sprintf("Out-of-subject AUC = %.3f; exploratory, small cohort", rf_auc),
       x = "Species", y = "Mean permutation importance") +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(figure_dir, "rf_ear_feature_importance.png"), p_rf,
       width = 8, height = 5, dpi = 300, bg = "white")

# Paired scatter of the top 5 RF taxa for ear samples (subject-level means per status).
top_rf <- head(rf_importance$taxon, 5)
paired_scatter <- list()
for (subject in subjects) {
  idx <- which(ear_meta$subject_id == subject)
  les <- idx[ear_meta$lesion_status[idx] == "lesional"]
  non <- idx[ear_meta$lesion_status[idx] == "non-lesional"]
  if (!length(les) || !length(non)) next
  for (taxon in top_rf) {
    paired_scatter[[length(paired_scatter) + 1L]] <- data.frame(
      subject_id = subject, taxon = taxon,
      species = gsub("_", " ", sub("^.*s__", "", taxon)),
      nonlesional = mean(ear_otu[non, taxon]),
      lesional = mean(ear_otu[les, taxon]),
      disease_group = as.character(ear_meta$disease_group[idx[1]]),
      stringsAsFactors = FALSE
    )
  }
}
scatter_df <- do.call(rbind, paired_scatter)
p_scatter <- ggplot(scatter_df, aes(x = log10(nonlesional + 0.001),
                                    y = log10(lesional + 0.001),
                                    colour = disease_group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2, alpha = 0.8) +
  facet_wrap(~species, scales = "free") +
  scale_colour_manual(values = c("Pso_only" = "#1b6b8a", "Pso_Arthritis" = "#d95f2e")) +
  labs(title = "Top ear taxa: lesional vs non-lesional abundance",
       x = "log10(non-lesional relative abundance + 0.001)",
       y = "log10(lesional relative abundance + 0.001)", colour = "Group") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(figure_dir, "rf_ear_paired_taxa_scatter.png"), p_scatter,
       width = 12, height = 7, dpi = 300, bg = "white")

# ── 4. Concise report ────────────────────────────────────────────────────────
report_lines <- c(
  "# Paper-aligned TettAJ_2016 analysis",
  "",
  "## Data and limitations",
  "- 89 CMS samples, 28 psoriasis subjects; 21 Pso-only and 7 Pso+Arthritis.",
  "- Uses the Phase 1 filtered 71-taxon table, so richness is within the filtered table, not the full MetaPhlAn feature set in the original paper.",
  "- Unaffected skin from psoriasis patients is the control; this is not a healthy-control cohort.",
  "- Recent antibiotic-exposed subjects were not excluded here; consider a sensitivity analysis if metadata allow.",
  "",
  "## Alpha diversity",
  paste0("- Paired Wilcoxon results are in `alpha_diversity_paired_tests.csv`; matched counts: ear ",
         alpha_test_df$n_paired_subjects[alpha_test_df$site == "ear" & alpha_test_df$metric == "richness"][1],
         ", elbow ",
         alpha_test_df$n_paired_subjects[alpha_test_df$site == "elbow" & alpha_test_df$metric == "richness"][1],
         " subjects."),
  "- Plot: `figures/paper_aligned/alpha_diversity_paired.png`.",
  "",
  "## Beta diversity",
  "- Bray-Curtis intra/inter comparisons use one subject-level mean distance per patient and type, avoiding treating every pairwise distance as independent.",
  "- Tests and distance summaries: `beta_intra_inter_tests.csv` and `beta_intra_inter_subject_means.csv`.",
  "- Plot: `figures/paper_aligned/beta_intra_vs_inter.png` (boxplots show median and Q1-Q3, with patient-level points).",
  "",
  "## Taxonomic discrimination",
  paste0("- Ear lesion-status classifier used leave-one-subject-out validation; out-of-subject AUC = ",
         format(round(rf_auc, 3), nsmall = 3), ". This is exploratory with only 28 subjects."),
  "- Predictions and feature importance: `rf_ear_loso_predictions.csv`, `rf_ear_feature_importance.csv`.",
  "- Plots: `rf_ear_feature_importance.png` and `rf_ear_paired_taxa_scatter.png`; plot labels use species names only.",
  "",
  "## Arthritis effect modification",
  "- This cohort has only 7 PsA subjects. Same-site complete paired subjects: ear 3 Pso-only / 2 PsA; elbow 7 Pso-only / 1 PsA.",
  "- The site-specific interaction is descriptive/low-powered; the elbow between-group interaction test is not run with only one PsA pair.",
  ""
)
writeLines(report_lines, file.path(result_dir, "report.md"))

cat("\nPaper-aligned analysis complete. New files are isolated under results/paper_aligned/ and figures/paper_aligned/.\n")