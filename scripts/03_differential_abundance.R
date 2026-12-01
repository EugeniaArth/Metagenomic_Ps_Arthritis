#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# Find project root by walking upward from the current working directory.
# This works when running from the project root, scripts/, or knitting in RStudio.
find_project_root <- function(start = getwd()) {
  path <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(path, "README.md")) &&
        dir.exists(file.path(path, "data"))) return(path)
    parent <- dirname(path)
    if (identical(parent, path)) break
    path <- parent
  }
  stop("Could not find project root (expected README.md and data/). ",
       "Current working directory: ", getwd())
}

PROJ_ROOT <- find_project_root()
DATA_DIR  <- file.path(PROJ_ROOT, "data")
RESULT_DIR <- file.path(PROJ_ROOT, "results", "matched_reanalysis", "phase3")
FIG_DIR   <- file.path(PROJ_ROOT, "figures", "matched_reanalysis", "phase3")
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# Load precomputed data from Phase 1 & 2
ps         <- readRDS(file.path(DATA_DIR, "TettAJ_ps_arthritis/_phyloseq.rds"))
sd_df      <- as(sample_data(ps), "data.frame")   # plain df
ot_mat     <- t(as.matrix(otu_table(ps)))          # samples × taxa, numeric
sd_df      <- sd_df[rownames(ot_mat), , drop = FALSE]
stopifnot(identical(rownames(sd_df), rownames(ot_mat)))
taxonomy_df <- as.data.frame(tax_table(ps))        # taxa x taxonomy cols

cat(sprintf("Loaded: %d taxa, %d samples\n\n", ntaxa(ps), nsamples(ps)))

pal <- c(Pso_only = "#1b6b8a", Pso_Arthritis = "#d95f2e",
         lesional = "#d95f2e", `non-lesional` = "#1b6b8a")

# ══════════════════════════════════════════════════════════════════════════════
# GROUP COMPARISONS
# A-C: paired lesional vs non-lesional within subjects.
# D-F: Pso-only vs Pso+Arthritis in non-lesional skin.
# G-I: Pso-only vs Pso+Arthritis in lesional skin.
# All comparisons aggregate repeated samples to one abundance profile per subject.
# ══════════════════════════════════════════════════════════════════════════════
comparisons <- list(
  A_All = list(type = "lesion", family = "A_lesion_status", site = "all", desc = "Lesional vs non-lesional - all sites"),
  B_Ear = list(type = "lesion", family = "A_lesion_status", site = "ear", desc = "Lesional vs non-lesional - ear"),
  C_Elbow = list(type = "lesion", family = "A_lesion_status", site = "elbow", desc = "Lesional vs non-lesional - elbow"),
  D_Grp = list(type = "disease", family = "B_arthritis_nonlesional", site = "all", lesion = "non-lesional", desc = "Pso-only vs Pso+Arthritis - all sites - non-lesional"),
  E_Grp_E = list(type = "disease", family = "B_arthritis_nonlesional", site = "ear", lesion = "non-lesional", desc = "Pso-only vs Pso+Arthritis - ear - non-lesional"),
  F_Grp_L = list(type = "disease", family = "B_arthritis_nonlesional", site = "elbow", lesion = "non-lesional", desc = "Pso-only vs Pso+Arthritis - elbow - non-lesional"),
  G_Grp_Lesional = list(type = "disease", family = "C_arthritis_lesional", site = "all", lesion = "lesional", desc = "Pso-only vs Pso+Arthritis - all sites - lesional"),
  H_Grp_Lesional_E = list(type = "disease", family = "C_arthritis_lesional", site = "ear", lesion = "lesional", desc = "Pso-only vs Pso+Arthritis - ear - lesional"),
  I_Grp_Lesional_L = list(type = "disease", family = "C_arthritis_lesional", site = "elbow", lesion = "lesional", desc = "Pso-only vs Pso+Arthritis - elbow - lesional")
)

# ══════════════════════════════════════════════════════════════════════════════
# DIFFERENTIAL ABUNDANCE TESTS (per-taxon Wilcoxon rank-sum / paired Wilcoxon)
# For non-paired groups: Mann-Whitney U
# For paired groups: Wilcoxon signed-rank on Δ values
# ══════════════════════════════════════════════════════════════════════════════
cat("-- Computing per-taxon differential abundance ──\n\n")

# Samples are distinct swabs from different sides/sites, not technical replicates.
# They are nevertheless correlated within a participant; aggregate within each
# subject x required lesion/site stratum before inferential tests.
aggregate_subject_profiles <- function(meta, abund, keys) {
  key_frame <- meta[, keys, drop = FALSE]
  row_key <- do.call(paste, c(lapply(key_frame, as.character), sep = "|"))
  groups <- split(seq_len(nrow(meta)), row_key)
  first_rows <- vapply(groups, `[`, integer(1), 1L)
  agg_meta <- meta[first_rows, , drop = FALSE]
  agg_abund <- do.call(rbind, lapply(groups, function(ix) {
    colMeans(abund[ix, , drop = FALSE], na.rm = TRUE)
  }))
  rownames(agg_abund) <- names(groups)
  colnames(agg_abund) <- colnames(abund)
  rownames(agg_meta) <- names(groups)
  list(meta = agg_meta, otu = agg_abund)
}

# Build explicit contralateral pairs; only complete opposite-lesion pairs enter A-C.
make_contralateral_pairs <- function(meta) {
  strata <- split(seq_len(nrow(meta)),
                  interaction(meta$subject_id, meta$body_site_short, drop = TRUE))
  pairs <- lapply(strata, function(ix) {
    left <- ix[grepl("^left_", meta$body_subsite[ix])]
    right <- ix[grepl("^right_", meta$body_subsite[ix])]
    if (length(left) != 1L || length(right) != 1L) return(NULL)
    side_rows <- c(left, right)
    statuses <- as.character(meta$lesion_status[side_rows])
    if (!setequal(statuses, c("lesional", "non-lesional"))) return(NULL)
    lesion_idx <- side_rows[statuses == "lesional"]
    nonlesion_idx <- side_rows[statuses == "non-lesional"]
    data.frame(
      subject_id = as.character(meta$subject_id[lesion_idx]),
      site = as.character(meta$body_site_short[lesion_idx]),
      lesion_sample = rownames(meta)[lesion_idx],
      nonlesional_sample = rownames(meta)[nonlesion_idx],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pairs)
}
matched_pairs <- make_contralateral_pairs(sd_df)
rownames(matched_pairs) <- NULL
write.csv(matched_pairs, file.path(RESULT_DIR, "matched_contralateral_pairs.csv"),
          row.names = FALSE)
cat(sprintf("Exact contralateral lesion pairs: %d (ear=%d; elbow=%d)\n",
            nrow(matched_pairs), sum(matched_pairs$site == "ear"),
            sum(matched_pairs$site == "elbow")))

pdelta_list <- list()
for (sn in names(comparisons)) {
  cmp <- comparisons[[sn]]

  if (cmp$type == "lesion") {
    pair_set <- matched_pairs[cmp$site == "all" | matched_pairs$site == cmp$site, , drop = FALSE]
    if (!nrow(pair_set)) next
    subjects <- unique(pair_set$subject_id)
    lesion_rows <- match(pair_set$lesion_sample, rownames(ot_mat))
    nonlesion_rows <- match(pair_set$nonlesional_sample, rownames(ot_mat))
    if (anyNA(lesion_rows) || anyNA(nonlesion_rows)) stop("Matched samples absent from abundance matrix")

    average_profiles <- function(sample_rows) {
      do.call(rbind, lapply(subjects, function(subject) {
        pair_rows <- which(pair_set$subject_id == subject)
        colMeans(ot_mat[sample_rows[pair_rows], , drop = FALSE], na.rm = TRUE)
      }))
    }
    otu_lesional <- average_profiles(lesion_rows)
    otu_nonlesional <- average_profiles(nonlesion_rows)
    rownames(otu_lesional) <- paste0("lesional_", subjects)
    rownames(otu_nonlesional) <- paste0("nonlesional_", subjects)
    colnames(otu_lesional) <- colnames(ot_mat)
    colnames(otu_nonlesional) <- colnames(ot_mat)

    meta_lesional <- sd_df[match(pair_set$lesion_sample[match(subjects, pair_set$subject_id)],
                                 rownames(sd_df)), , drop = FALSE]
    meta_nonlesional <- sd_df[match(pair_set$nonlesional_sample[match(subjects, pair_set$subject_id)],
                                    rownames(sd_df)), , drop = FALSE]
    meta_lesional$lesion_status <- "lesional"
    meta_nonlesional$lesion_status <- "non-lesional"
    meta_lesional$subject_id <- subjects
    meta_nonlesional$subject_id <- subjects
    rownames(meta_lesional) <- rownames(otu_lesional)
    rownames(meta_nonlesional) <- rownames(otu_nonlesional)
    agg_meta <- rbind(meta_lesional, meta_nonlesional)
    agg_otu <- rbind(otu_lesional, otu_nonlesional)
    rownames(agg_otu) <- rownames(agg_meta)
  } else {
    keep <- !is.na(sd_df$lesion_status) & sd_df$lesion_status == cmp$lesion &
      (cmp$site == "all" | sd_df$body_site_short == cmp$site)
    keep[is.na(keep)] <- FALSE
    idx <- which(keep)
    if (!length(idx)) next
    agg <- aggregate_subject_profiles(sd_df[idx, , drop = FALSE],
                                      ot_mat[idx, , drop = FALSE], "subject_id")
    agg_meta <- agg$meta
    agg_otu <- agg$otu
  }

  pdelta_list[[sn]] <- list(
    meta = agg_meta,
    otu = agg_otu,
    desc = cmp$desc,
    type = cmp$type,
    is_paired = cmp$type == "lesion",
    group1 = if (cmp$type == "lesion") "lesional" else "Pso_only",
    group2 = if (cmp$type == "lesion") "non-lesional" else "Pso_Arthritis"
  )
}

# Per-taxon tests on subject-level profiles: paired Wilcoxon for lesion contrasts,
# independent Wilcoxon rank-sum for arthritis contrasts.
all_results <- list()
for (sn in names(pdelta_list)) {
  info <- pdelta_list[[sn]]
  cat(sprintf("%-16s: %s\n", sn, info$desc))

  if (info$is_paired) {
    subjects <- intersect(
      info$meta$subject_id[info$meta$lesion_status == info$group1],
      info$meta$subject_id[info$meta$lesion_status == info$group2]
    )
    i1 <- match(subjects, info$meta$subject_id[info$meta$lesion_status == info$group1])
    i2 <- match(subjects, info$meta$subject_id[info$meta$lesion_status == info$group2])
    rows1 <- which(info$meta$lesion_status == info$group1)[i1]
    rows2 <- which(info$meta$lesion_status == info$group2)[i2]
  } else {
    rows1 <- which(info$meta$disease_group == info$group1)
    rows2 <- which(info$meta$disease_group == info$group2)
    subjects <- character()
  }

  test_results <- lapply(seq_len(ncol(info$otu)), function(j) {
    x1 <- info$otu[rows1, j]
    x2 <- info$otu[rows2, j]
    tryCatch({
      if (info$is_paired && all(x1 == x2)) {
        statistic <- 0
        p_value <- 1
      } else if (!info$is_paired && length(unique(c(x1, x2))) == 1L) {
        statistic <- 0
        p_value <- 1
      } else {
        wt <- wilcox.test(x1, x2, paired = info$is_paired, exact = FALSE)
        statistic <- unname(wt$statistic)
        p_value <- wt$p.value
        if (is.na(p_value) && all(x1 == x2)) p_value <- 1
      }
      fc <- log2((mean(x1, na.rm = TRUE) + 1e-6) / (mean(x2, na.rm = TRUE) + 1e-6))
      list(statistic = statistic, p_value = p_value,
           log2fc = fc, n_grp1 = length(x1), n_grp2 = length(x2))
    }, error = function(e) {
      list(statistic = NA_real_, p_value = NA_real_, log2fc = NA_real_,
           n_grp1 = length(x1), n_grp2 = length(x2))
    })
  })

  all_results[[sn]] <- data.frame(
    statistic = vapply(test_results, function(z) as.numeric(z$statistic), numeric(1)),
    p_value = vapply(test_results, function(z) as.numeric(z$p_value), numeric(1)),
    log2fc = vapply(test_results, function(z) as.numeric(z$log2fc), numeric(1)),
    n_grp1 = vapply(test_results, function(z) as.integer(z$n_grp1), integer(1)),
    n_grp2 = vapply(test_results, function(z) as.integer(z$n_grp2), integer(1)),
    taxon_name = colnames(ot_mat),
    stringsAsFactors = FALSE
  )
  cat(sprintf("  Subjects: %d vs %d; taxa tested: %d\n",
              length(rows1), length(rows2), length(test_results)))
}

# Combine results with metadata
results_combined <- bind_rows(lapply(names(all_results), function(sn) {
  res <- all_results[[sn]]
  res$comparison_id <- sn
  res$comparison_desc <- pdelta_list[[sn]]$desc
  res$analysis_family <- comparisons[[sn]]$family
  res$is_paired <- pdelta_list[[sn]]$is_paired
  n_subs <- length(unique(pdelta_list[[sn]]$meta$subject_id))
  grp_vals <- unique(as.character(pdelta_list[[sn]]$meta$disease_group))
  grp_counts <- paste(sapply(grp_vals, function(g) paste0(g, "=", sum(pdelta_list[[sn]]$meta$disease_group==g))), collapse=", ")
  if (pdelta_list[[sn]]$is_paired) {
    res$analysis_unit <- rep("paired subjects", nrow(res))
    res$group_sizes <- rep(paste0(n_subs, " matched subjects"), nrow(res))
  } else {
    res$analysis_unit <- rep("independent subjects", nrow(res))
    res$group_sizes <- rep(paste0(grp_counts, " subjects"), nrow(res))
  }
  res
}))

# Apply Benjamini-Hochberg adjustment separately within EACH comparison
# (71 taxon tests per comparison), as requested.
results_combined <- results_combined |>
  group_by(comparison_id) |>
  mutate(padj = p.adjust(p_value, method = "BH")) |>
  ungroup()

results_combined$significant <- !is.na(results_combined$padj) & results_combined$padj < 0.05

cat(sprintf("\n  Significant features (FDR < 0.05): %d / %d tests (%d with NA adjusted p-values)\n",
            sum(results_combined$significant, na.rm = TRUE), nrow(results_combined),
            sum(is.na(results_combined$padj))))

# Save full results
write.csv(results_combined,
          file = file.path(RESULT_DIR, "diff_abundance_results.csv"),
          row.names = FALSE)
cat("Saved: results/matched_reanalysis/phase3/diff_abundance_results.csv\n")

# Save each of the nine comparisons separately, in addition to the combined table.
comparison_output_dir <- file.path(RESULT_DIR, "separate_analyses")
dir.create(comparison_output_dir, recursive = TRUE, showWarnings = FALSE)
for (sn in names(comparisons)) {
  out_file <- file.path(comparison_output_dir, paste0("diff_abundance_", sn, ".csv"))
  write.csv(results_combined[results_combined$comparison_id == sn, , drop = FALSE],
            out_file, row.names = FALSE)
  cat(sprintf("Saved per-comparison results: %s\n", basename(out_file)))
}
# Also refresh family bundles for convenient review; padj remains per comparison.
for (fam in unique(results_combined$analysis_family)) {
  fam_file <- file.path(comparison_output_dir, paste0("diff_abundance_family_", fam, ".csv"))
  write.csv(results_combined[results_combined$analysis_family == fam, , drop = FALSE],
            fam_file, row.names = FALSE)
}
cat("\n")

# ══════════════════════════════════════════════════════════════════════════════
# VOLCANO PLOTS (combined overview + one plot per analysis family)
# ══════════════════════════════════════════════════════════════════════════════
cat("-- Generating publication-ready volcano plots ──\n")

volcano_df <- results_combined |>
  mutate(
    comparison_desc = factor(comparison_desc,
      levels = vapply(pdelta_list, `[[`, character(1), "desc")),
    log10padj = -log10(pmax(padj, .Machine$double.xmin)),
    direction = case_when(
      is.na(padj) ~ "Unavailable",
      significant & log2fc > 0 ~ "FDR < 0.05; group 1 higher",
      significant & log2fc < 0 ~ "FDR < 0.05; group 2 higher",
      TRUE ~ "Not significant"
    )
  ) |>
  filter(is.finite(log2fc), is.finite(log10padj))

p_volcano <- ggplot(volcano_df, aes(x = log2fc, y = log10padj, colour = direction)) +
  geom_point(size = 1.6, alpha = 0.78) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", colour = "firebrick", linewidth = 0.5) +
  facet_wrap(~comparison_desc, ncol = 3, scales = "free_y",
             labeller = labeller(comparison_desc = label_wrap_gen(width = 34))) +
  scale_colour_manual(values = c(
    "FDR < 0.05; group 1 higher" = "#d95f2e",
    "FDR < 0.05; group 2 higher" = "#1b6b8a",
    "Not significant" = "grey65",
    "Unavailable" = "grey85"
  ), drop = FALSE) +
  labs(
    title = "Differential abundance across psoriasis and arthritis comparisons",
    subtitle = "Each point is a taxon; horizontal line marks adjusted p = 0.05.\nPositive log₂FC means higher abundance in the first group listed in each panel.",
    x = "log2 fold change (group 1 / group 2)",
    y = expression(-log[10](adjusted~p)),
    colour = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9),
    strip.text = element_text(face = "bold", size = 9),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(FIG_DIR, "fig04_volcano_all.png"), p_volcano,
       width = 15, height = 9, dpi = 300, bg = "white")
cat("Saved combined overview: fig04_volcano_all.png\n")

# Separate volcano panels for the three prespecified analysis families.
family_titles <- c(
  A_lesion_status = "A. Lesional vs non-lesional",
  B_arthritis_nonlesional = "B. Pso-only vs Pso+Arthritis in non-lesional skin",
  C_arthritis_lesional = "C. Pso-only vs Pso+Arthritis in lesional skin"
)
family_figures <- c(
  A_lesion_status = "fig04A_lesion_status_volcano.png",
  B_arthritis_nonlesional = "fig04B_arthritis_nonlesional_volcano.png",
  C_arthritis_lesional = "fig04C_arthritis_lesional_volcano.png"
)
for (fam in names(family_titles)) {
  fam_df <- volcano_df[volcano_df$analysis_family == fam, , drop = FALSE]
  p_fam <- ggplot(fam_df, aes(x = log2fc, y = log10padj, colour = direction)) +
    geom_point(size = 1.8, alpha = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", colour = "firebrick", linewidth = 0.5) +
    facet_wrap(~comparison_desc, ncol = 3, scales = "free_y",
               labeller = labeller(comparison_desc = label_wrap_gen(width = 32))) +
    scale_colour_manual(values = c(
      "FDR < 0.05; group 1 higher" = "#d95f2e",
      "FDR < 0.05; group 2 higher" = "#1b6b8a",
      "Not significant" = "grey65", "Unavailable" = "grey85"
    ), drop = FALSE) +
    labs(title = family_titles[[fam]],
         subtitle = "Positive log2FC means higher abundance in the first group listed.",
         x = "log2 fold change (group 1 / group 2)",
         y = expression(-log[10](adjusted~p)), colour = NULL) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9),
          strip.text = element_text(face = "bold", size = 9),
          legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(file.path(FIG_DIR, family_figures[[fam]]), p_fam,
         width = 12, height = 5.5, dpi = 300, bg = "white")
  cat(sprintf("Saved separate volcano figure: %s\n", family_figures[[fam]]))
}
cat("\n")

# Top differentially abundant taxa overall (by most significant p-value across any comparison)
top_taxa <- results_combined |>
  arrange(padj) |>
  distinct(taxon_name, .keep_all = TRUE) |>
  head(15)

cat("Top 15 taxa by significance:\n")
print(top_taxa[, c("taxon_name", "comparison_desc", "padj", "log2fc")])

# Show known key taxa results
key_taxa <- c("Staphylococcus_epidermidis", "Staphylococcus_caprae_capitis", 
              "Cutibacterium_acnes", "Micrococcus_luteus", "Malassezia_restricta")
known_key <- c("Staphylococcus_aureus", "Staphylococcus_caprae", 
               "Propionibacterium_acnes")

cat("\n--- Key clinical taxa ---\n")
for (kt in key_taxa) {
  matches <- grep(kt, results_combined$taxon_name, ignore.case = TRUE, value = TRUE)
  if (length(matches) > 0) {
    m_res <- results_combined[results_combined$taxon_name %in% matches & results_combined$significant, ]
    if (nrow(m_res) > 0) {
      for (mr in seq_len(nrow(m_res))) {
        row_data <- m_res[mr, , drop = FALSE]
        cat(sprintf("  %-70s %s: log2FC=%.2f, adj_p=%.4f\n",
                    row_data$taxon_name, row_data$comparison_desc,
                    row_data$log2fc, row_data$padj))
      }
    } else {
      m_any <- results_combined[results_combined$taxon_name %in% matches, ]
      best <- m_any[which.min(m_any$padj), ]
      cat(sprintf("  %-70s sig=no: best adj_p=%.4f (log2FC=%.2f)\n",
                  best$taxon_name, best$padj, best$log2fc))
    }
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# BOXPLOTS FOR SIGNIFICANT TAXA (grouped by comparison type)
# We'll plot the TOP 10 per comparison panel, sorted by padj across all comparisons
# ══════════════════════════════════════════════════════════════════════════════
cat("\n-- Generating taxon boxplots ──\n")

# Get global ranking of taxa by minimum padj across all comparisons
global_rank <- results_combined |>
  group_by(taxon_name) |>
  summarise(best_padj = min(padj), best_fc = median(log2fc, na.rm=TRUE), .groups="drop") |>
  arrange(best_padj) |>
  head(15)

# For each comparison, select top 5 taxa and assemble plotting rows consistently
plot_rows <- list()
plot_i <- 0L
for (sn in names(all_results)) {
  cmp_res <- results_combined[results_combined$comparison_id == sn, , drop = FALSE]
  cmp_res <- cmp_res[order(cmp_res$padj, na.last = TRUE), , drop = FALSE]
  ordered_taxa <- head(cmp_res$taxon_name, 5)

  tmp <- pdelta_list[[sn]]
  grp <- if (tmp$is_paired) tmp$meta$lesion_status else tmp$meta$disease_group

  for (tn in ordered_taxa) {
    plot_i <- plot_i + 1L
    plot_rows[[plot_i]] <- data.frame(
      taxon = rep(tn, nrow(tmp$otu)),
      abundance = as.numeric(tmp$otu[, tn]),
      group = as.character(grp),
      comparison_id = rep(sn, nrow(tmp$otu)),
      stringsAsFactors = FALSE
    )
  }
}
plot_data <- dplyr::bind_rows(plot_rows)

# Add log-transformed abundances for better visualization
plot_data$log_abund <- log10(plot_data$abundance + 0.001)

# Plot: one large figure with panels per comparison, colored by group
# Only show if there's enough data
if (nrow(plot_data) > 0) {
  # Sort by most significant first
  plot_data$taxon_sig <- match(plot_data$taxon, global_rank$taxon_name)
  plot_data$taxon_sig[is.na(plot_data$taxon_sig)] <- Inf
  
  p_box_all <- ggplot(plot_data, aes(x = group, y = log_abund, fill = group)) +
    geom_boxplot(width = 0.4, outlier.colour = "grey50", outlier.size = 1) +
    facet_grid(taxon~comparison_id, scales = "free_y", space = "free_y",
               labeller = label_both) +
    scale_fill_manual(values = pal) +
    labs(title = "Abundance Patterns: Top Differentially Abundant Taxa",
         x = "", y = "log₁₀(Abundance + 0.001)") +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 11),
          strip.text = element_text(size = 8),
          legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  
  ggsave(file.path(FIG_DIR, "fig05_taxa_abundance_patterns.png"),
         p_box_all, width = 14, height = 20, dpi = 300, bg = "white")
  cat("Saved combined overview: fig05_taxa_abundance_patterns.png\n")

  # Separate top-taxon abundance plots for each of the three analysis families.
  family_box_titles <- c(
    A_lesion_status = "A. Lesional vs non-lesional",
    B_arthritis_nonlesional = "B. Arthritis comparison - non-lesional",
    C_arthritis_lesional = "C. Arthritis comparison - lesional"
  )
  family_box_files <- c(
    A_lesion_status = "fig05A_lesion_status_taxa.png",
    B_arthritis_nonlesional = "fig05B_arthritis_nonlesional_taxa.png",
    C_arthritis_lesional = "fig05C_arthritis_lesional_taxa.png"
  )
  for (fam in names(family_box_titles)) {
    cmp_ids <- names(comparisons)[vapply(comparisons, function(x) x$family == fam, logical(1))]
    fam_plot_data <- plot_data[plot_data$comparison_id %in% cmp_ids, , drop = FALSE]
    p_fam_box <- ggplot(fam_plot_data, aes(x = group, y = log_abund, fill = group)) +
      geom_boxplot(width = 0.4, outlier.colour = "grey50", outlier.size = 0.8) +
      facet_grid(taxon ~ comparison_id, scales = "free_y", space = "free_y", labeller = label_both) +
      scale_fill_manual(values = pal) +
      labs(title = family_box_titles[[fam]], x = NULL,
           y = "log10(relative abundance + 0.001)") +
      theme_bw(base_size = 9) +
      theme(plot.title = element_text(face = "bold", size = 11),
            strip.text = element_text(size = 8),
            legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
    ggsave(file.path(FIG_DIR, family_box_files[[fam]]), p_fam_box,
           width = 11, height = 12, dpi = 300, bg = "white")
    cat(sprintf("Saved separate taxon plot: %s\n", family_box_files[[fam]]))
  }
  
  # Summary bar chart of signed significance across comparisons
  sig_bar <- results_combined |>
    mutate(signed_logpadj = sign(log2fc) * (-log10(padj + 1e-10))) |>
    filter(!is.na(signed_logpadj)) |>
    slice_max(order_by = abs(signed_logpadj), n = 15) |>
    mutate(taxon_clean = substr(taxon_name, 1, 25)) |>
    arrange(sign(significant) * (-log10(padj + 1e-10)))
  
  if (nrow(sig_bar) > 0) {
    p_sigbar <- ggplot(sig_bar, aes(x = reorder(taxon_clean, abs(signed_logpadj)), 
                                     y = signed_logpadj, fill = significant)) +
      geom_col(alpha = 0.8) +
      coord_flip() +
      scale_fill_manual(values = c("FALSE" = "grey50", "TRUE" = "#ff7f0e")) +
      labs(title = "Significance Across Comparisons",
           x = "Taxon", y = "Signed -log10(adjusted p-value)") +
      theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(size = 8),
            plot.title = element_text(face = "bold", size = 11))
    
    ggsave(file.path(FIG_DIR, "fig06_significance_heatmap.png"),
           p_sigbar, width = 10, height = 8, dpi = 300, bg = "white")
    cat("Saved: fig06_significance_heatmap.png\n\n")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# ARTHRITIS EFFECT MODIFICATION OF THE LESION SIGNATURE
# Subject-level paired-change analysis, matched within body site:
#   delta_CLR = mean(CLR lesional) - mean(CLR non-lesional)
#   interaction effect = mean(delta_CLR in Pso+Arth) - mean(delta_CLR in Pso-only)
# This tests effect modification; it is not a causal difference-in-differences estimate.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n-- Arthritis modification of lesion-associated taxon shifts --\n")

# CLR transform each sample across taxa; pseudocount is in relative-abundance units.
clr_mat <- log(ot_mat + 1e-6)
clr_mat <- sweep(clr_mat, 1, rowMeans(clr_mat), FUN = "-")
clr_mat <- clr_mat[rownames(sd_df), , drop = FALSE]

interaction_rows <- list()
for (site_name in c("ear", "elbow")) {
  site_idx <- which(sd_df$body_site_short == site_name)
  site_meta <- sd_df[site_idx, , drop = FALSE]
  site_clr <- clr_mat[site_idx, , drop = FALSE]
  site_rows <- list()

  for (subject in unique(site_meta$subject_id)) {
    sub_idx <- which(site_meta$subject_id == subject)
    les_idx <- sub_idx[site_meta$lesion_status[sub_idx] == "lesional"]
    non_idx <- sub_idx[site_meta$lesion_status[sub_idx] == "non-lesional"]
    if (!length(les_idx) || !length(non_idx)) next

    # Average repeated left/right samples within subject x site x lesion state.
    delta <- colMeans(site_clr[les_idx, , drop = FALSE]) -
             colMeans(site_clr[non_idx, , drop = FALSE])
    site_rows[[length(site_rows) + 1L]] <- data.frame(
      subject_id = subject,
      site = site_name,
      disease_group = as.character(site_meta$disease_group[sub_idx[1]]),
      taxon = names(delta),
      delta_clr = as.numeric(delta),
      stringsAsFactors = FALSE
    )
  }

  interaction_rows[[site_name]] <- if (length(site_rows)) dplyr::bind_rows(site_rows) else data.frame()
  if (nrow(interaction_rows[[site_name]])) {
    subject_groups <- unique(interaction_rows[[site_name]][, c("subject_id", "disease_group")])
    group_counts <- table(factor(subject_groups$disease_group,
                                 levels = c("Pso_only", "Pso_Arthritis")))
    cat(sprintf("  %s: complete paired subjects Pso-only=%d; Pso+Arthritis=%d\n",
                site_name, unname(group_counts["Pso_only"]),
                unname(group_counts["Pso_Arthritis"])))
  }
}

interaction_data <- dplyr::bind_rows(interaction_rows)
interaction_results <- list()

# Compare lesion deltas between arthritis groups, per taxon and site.
for (site_name in c("ear", "elbow")) {
  site_data <- interaction_data[interaction_data$site == site_name, , drop = FALSE]
  for (taxon_name in colnames(ot_mat)) {
    tax_data <- site_data[site_data$taxon == taxon_name, , drop = FALSE]
    pso_delta <- tax_data$delta_clr[tax_data$disease_group == "Pso_only"]
    psa_delta <- tax_data$delta_clr[tax_data$disease_group == "Pso_Arthritis"]
    p_value <- NA_real_
    if (length(pso_delta) >= 2 && length(psa_delta) >= 2) {
      p_value <- tryCatch(wilcox.test(psa_delta, pso_delta, exact = FALSE)$p.value,
                          error = function(e) NA_real_)
    }
    interaction_results[[length(interaction_results) + 1L]] <- data.frame(
      site = site_name,
      taxon = taxon_name,
      n_pso_only = length(pso_delta),
      n_pso_arthritis = length(psa_delta),
      mean_delta_pso_only = if (length(pso_delta)) mean(pso_delta) else NA_real_,
      mean_delta_pso_arthritis = if (length(psa_delta)) mean(psa_delta) else NA_real_,
      interaction_effect = if (length(pso_delta) && length(psa_delta))
        mean(psa_delta) - mean(pso_delta) else NA_real_,
      p_value = p_value,
      stringsAsFactors = FALSE
    )
  }
}
interaction_results <- dplyr::bind_rows(interaction_results)
interaction_results$padj <- p.adjust(interaction_results$p_value, method = "BH")
interaction_results$significant <- !is.na(interaction_results$padj) &
  interaction_results$padj < 0.05

write.csv(interaction_results,
          file.path(RESULT_DIR, "arthritis_lesion_interaction_results.csv"),
          row.names = FALSE)
cat(sprintf("  Interaction results: %d taxon-site rows; %d testable; %d FDR < 0.05\n",
            nrow(interaction_results), sum(!is.na(interaction_results$p_value)),
            sum(interaction_results$significant, na.rm = TRUE)))

# Plot the arthritis modification effect by site.
interaction_plot_data <- interaction_results[
  is.finite(interaction_results$interaction_effect) & is.finite(interaction_results$padj), , drop = FALSE]
if (nrow(interaction_plot_data)) {
  interaction_plot_data$minus_log10_padj <- -log10(pmax(interaction_plot_data$padj,
                                                        .Machine$double.xmin))
  p_interaction <- ggplot(interaction_plot_data,
                          aes(x = interaction_effect, y = minus_log10_padj,
                              colour = significant)) +
    geom_point(alpha = 0.75, size = 1.8) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", colour = "firebrick") +
    facet_wrap(~site, nrow = 1) +
    scale_colour_manual(values = c("FALSE" = "grey65", "TRUE" = "#d95f2e")) +
    labs(title = "Does arthritis modify the lesion-associated taxon shift?",
         subtitle = "Effect = lesion delta in Pso+Arthritis minus lesion delta in Pso-only; subject-level, exploratory.",
         x = "Difference in within-subject lesion effect (CLR units)",
         y = "-log10(BH-adjusted p-value)", colour = "FDR < 0.05") +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
  ggsave(file.path(FIG_DIR, "fig07_arthritis_lesion_interaction.png"),
         p_interaction, width = 10, height = 5, dpi = 300, bg = "white")
  cat("  Interaction figure saved: fig07_arthritis_lesion_interaction.png\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY REPORT
# ══════════════════════════════════════════════════════════════════════════════
cat(" PHASE 3 COMPLETE\n")
cat("============================================================\n\n")

cat("FILES GENERATED:\n")
for (f in list.files(FIG_DIR, full.names = TRUE)) {
  sz <- format(file.info(f)$size, unit = "auto", digits = 2)
  cat(sprintf("  %-45s %s\n", basename(f), sz))
}

cat(sprintf("\nTHREE ANALYSIS FAMILIES (BH correction is within each comparison):\n"))
family_labels <- c(
  A_lesion_status = "A: Lesional vs non-lesional",
  B_arthritis_nonlesional = "B: Pso-only vs PsA in non-lesional skin",
  C_arthritis_lesional = "C: Pso-only vs PsA in lesional skin"
)
for (fam in names(family_labels)) {
  fam_rows <- results_combined[results_combined$analysis_family == fam, , drop = FALSE]
  n_sig <- sum(fam_rows$significant, na.rm = TRUE)
  cat(sprintf("  %-42s %d / %d taxa-comparison tests FDR<0.05 (sum across 3 comparisons)\n",
              family_labels[[fam]], n_sig, nrow(fam_rows)))
}

cat("\nPer-comparison details:\n")
for (sn in names(all_results)) {
  n_sig <- sum(results_combined$comparison_id == sn & results_combined$significant,
               na.rm = TRUE)
  cat(sprintf("  %-20s %d / %d taxa FDR<0.05\n",
              sn, n_sig, nrow(all_results[[sn]])))
}

cat("\nNext step: Run scripts/04_multi_label_class.R\n")
cat("============================================================\n\n")
