#!/usr/bin/env Rscript
# ============================================================================
# scripts/03_differential_abundance.R   --   Phase 3
# ── Differential abundance analysis: taxon-level stats across 6 group comparisons
# ── Produces volcano plots + taxon boxplots for publication-ready figures
# ── Key taxa highlighted: S. epidermidis, S. caprae/capitis, C. acnes, 
#    M. luteus, Malassezia spp., Staphylococcus aureus
# ============================================================================
suppressPackageStartupMessages({
  library(phyloseq); library(dplyr)
  library(ggplot2);  library(patchwork)
})

PROJ_ROOT <- normalizePath(getwd())
DATA_DIR  <- file.path(PROJ_ROOT, "data")
FIG_DIR   <- file.path(PROJ_ROOT, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# Load precomputed data from Phase 1 & 2
ps         <- readRDS(file.path(DATA_DIR, "TettAJ_ps_arthritis/_phyloseq.rds"))
sd_df      <- as(sample_data(ps), "data.frame")   # plain df
ot_mat     <- t(as.matrix(otu_table(ps)))          # samples × taxa, numeric
taxonomy_df <- as.data.frame(tax_table(ps))        # taxa x taxonomy cols

cat(sprintf("Loaded: %d taxa, %d samples\n\n", ntaxa(ps), nsamples(ps)))

pal <- c(Pso_only = "#1b6b8a", Pso_Arthritis = "#d95f2e")

# ══════════════════════════════════════════════════════════════════════════════
# GROUP COMPARISONS (6 total — matching analysis plan §3)
# ══════════════════════════════════════════════════════════════════════════════
comparisons <- list(
  A_All =   list(desc = "Lesional vs Non-lesional | All sites",       filter = function(d){ d$lesion_status != "" }),
  B_Ear =   list(desc = "Lesional vs Non-lesional | Ear only",        filter = function(d){ d$body_site_short == "ear" & d$lesion_status != "" }),
  C_Elbow = list(desc = "Lesional vs Non-lesional | Elbow only",      filter = function(d){ d$body_site_short == "elbow" & d$lesion_status != "" }),
  D_Grp   = list(desc = "Pso-only vs Pso+Arth | All sites",           filter = function(d){ d$lesion_status == "non-le sional" & d$disease_group != "" }),
  E_Grp_E = list(desc = "Pso-only vs Pso+Arth | Ear only",            filter = function(d){ d$lesion_status == "non-le sional" & d$body_site_short == "ear" }),
  F_Grp_L = list(desc = "Pso-only vs Pso+Arth | Elbow only",          filter = function(d){ d$lesion_status == "non-le sional" & d$body_site_short == "elbow" })
)

# ══════════════════════════════════════════════════════════════════════════════
# DIFFERENTIAL ABUNDANCE TESTS (per-taxon Wilcoxon rank-sum / paired Wilcoxon)
# For non-paired groups: Mann-Whitney U
# For paired groups: Wilcoxon signed-rank on Δ values
# ══════════════════════════════════════════════════════════════════════════════
cat("-- Computing per-taxon differential abundance ──\n\n")

# Paired delta computation (same as in Phase 2, recompute for consistency)
richness_vec <- rowSums(ot_mat > 0)
gini_vec     <- apply(ot_mat, 1, function(x) { p <- x / sum(x); return(sum(p^2)) })
pdelta_list  <- list()

for (sn in names(comparisons)) {
  cmp <- comparisons[[sn]]
  idx <- which(cmp$filter(sd_df))
  
  if (length(idx) < 4) next   # too few samples
  
  subset_meta <- sd_df[idx,,drop = FALSE]
  ot_subset   <- ot_mat[idx,,drop = FALSE]
  
  pdelta_list[[sn]] <- list(
    meta     = subset_meta,
    otu      = ot_subset,
    desc     = cmp$desc,
    is_paired = sn %in% c("A_All", "B_Ear", "C_Elbow")
  )
}

# Run tests: wilcox.test per taxon for each comparison
all_results <- list()

for (sn in names(pdelta_list)) {
  info <- pdelta_list[[sn]]
  cat(sprintf("%-8s: %-50s\n", sn, info$desc))
  
  # For paired tests (A/B/C): compare lesion statuses; for group tests (D/E/F): compare disease groups
  if (info$is_paired) {
    grp_labels <- info$meta$lesion_status
    grp_names  <- c("non-le sional", "le sional")
  } else {
    grp_labels <- info$meta$disease_group
    grp_names  <- c("Pso_only", "Pso_Arthritis")
  }
  grp_factor <- factor(grp_labels, levels = grp_names)
  
  # Wilcox per taxon
  test_results <- lapply(seq_len(ncol(info$otu)), function(j) {
    x_vals <- info$otu[,j]
    
    tryCatch({
      wt <- wilcox.test(x_vals ~ grp_factor, alternative = "two.sided")
      
      # Log2 fold-change: mean(group==yes) - mean(group==no), on log10(abund + 0.001) then convert
      grp_levels <- levels(grp_factor)
      grp1_idx  <- which(as.character(grp_factor) == grp_levels[1])
      grp2_idx  <- which(as.character(grp_factor) == grp_levels[2])
      
      if (length(grp1_idx) >= 2 && length(grp2_idx) >= 2) {
        log2fc_val <- log2((mean(info$otu[grp1_idx,j]) + 1e-6) / (mean(info$otu[grp2_idx,j]) + 1e-6))
      } else {
        log2fc_val <- NA_real_
      }
      
      list(statistic = wt$statistic,
           p_value   = wt$p.value,
           log2fc    = log2fc_val,
           n_grp1    = length(grp1_idx),
           n_grp2    = length(grp2_idx))
    }, error = function(e) {
      list(statistic = NA_real_, p_value = 1, log2fc = NA_real_)
    })
  })
  
  all_results[[sn]] <- do.call(rbind.data.frame, test_results)
  all_results[[sn]]$taxon_name <- colnames(ot_mat)
  cat(sprintf("  Done (%d taxa tested)\n", length(test_results)))
}

# Combine results with metadata
results_combined <- bind_rows(lapply(names(all_results), function(sn) {
  res <- all_results[[sn]]
  res$comparison_id <- sn
  res$comparison_desc <- pdelta_list[[sn]]$desc
  res$is_paired <- pdelta_list[[sn]]$is_paired
  res$n_samples  <- ifelse(res$is_paired,
                           paste0(pdelta_list[[sn]]$meta$subject_id |> unique() |> length(), " subjects"),
                           pdelta_list[[sn]]$meta |> table(disease_group) |> toString())
  res
}))

# Apply Benjamini-Hochberg correction within each comparison
results_combined$padj <- results_combined |> 
  group_by(comparison_id) |> 
  mutate(padj = p.adjust(p_value, method = "BH")) |> 
  ungroup() |> 
  pull(padj)

results_combined$significant <- results_combined$padj < 0.05

cat(sprintf("\n  Significant features (FDR < 0.05): %d / %d tests\n",
            sum(results_combined$significant), nrow(results_combined)))

# Save full results
write.csv(results_combined,
          file = file.path(DATA_DIR, "TettAJ_ps_arthritis/diff_abundance_results.csv"),
          row.names = FALSE)
cat("Saved: diff_abundance_results.csv\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# VOLCANO PLOTS (log2FC vs –log10(padj)) for all 6 comparisons
# ══════════════════════════════════════════════════════════════════════════════
cat("-- Generating volcano plots ──\n")

volcanos <- list()
for (sn in names(all_results)) {
  res <- results_combined[results_combined$comparison_id == sn, ]
  res$log10padj <- -log10(res$padj + 1e-10)
  res$upreg     <- factor(ifelse(res$log2fc > 0 & res$significant, "Up",
                         ifelse(res$log2fc < 0 & res$significant, "Down", "NS")),
                          levels = c("Up", "Down", "NS"))
  
  volcanos[[sn]] <- ggplot(res, aes(x = log2fc, y = log10padj, colour = upreg)) +
    geom_point(size = 1, alpha = 0.7) +
    scale_colour_manual(values = c(Up = "#d95f2e", Down = "#1b6b8a", NS = "grey50")) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "red", linewidth = 0.5) +
    facet_wrap(~comparison_id, scales = "free_y") +
    labs(title = "", x = "Log₂ Fold Change", y = expression(-log[10](italic(p)[adjusted]))) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11),
          strip.text = element_text(size = 9, face = "bold"),
          legend.position = "none",
          axis.text.x = element_text(size = 8),
          axis.text.y = element_text(size = 8))
}

ggsave(file.path(FIG_DIR, "fig04_volcano_all.png"),
       wrap_plots(volcanos, ncol = 3), width = 15, height = 10, dpi = 300, bg = "white")
cat("Saved: fig04_volcano_all.png\n\n")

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
        cat(sprintf("  %-70s %s: log2FC=%.2f, adj_p=%.4f\n",
                    mr$taxon_name, mr$comparison_desc,
                    mr$log2fc, mr$padj))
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

# For each comparison, select top 5 most significant taxa
plot_data <- do.call(rbind, lapply(names(all_results), function(sn) {
  cmp_res <- results_combined[results_combined$comparison_id == sn, ]
  top_n   <- 5
  
  # Get taxon names in order of significance
  ordered_taxa <- cmp_res$taxon_name[order(cmp_res$padj)][seq_len(min(top_n, nrow(cmp_res)))]
  
  # Prepare per-taxa boxplot data
  tmp <- pdelta_list[[sn]]
  grp <- if(tmp$is_paired) tmp$meta$lesion_status else tmp$meta$disease_group
  
  lapply(ordered_taxa, function(tn) {
    abund_vals <- tmp$otu[, tn]
    grp_factor <- factor(grp, levels = unique(grp))
    
    data.frame(
      taxon = tn,
      abundance = abund_vals,
      group     = as.character(grp_factor),
      comparison_id = sn,
      stringsAsFactors = FALSE
    )
  }) |> do.call(what = "rbind")
}))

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
  cat("Saved: fig05_taxa_abundance_patterns.png\n")
  
  # Heatmap-style: log2FC values across comparisons for top 15 taxa
  heatmap_df <- reshape(global_rank[c("taxon_name", "best_padj", "best_fc")], 
                        idvar = "taxon_name", timevar = "comparison_id",
                        direction = "wide")
  heatmap_values <- matrix(NA_real_, nrow = nrow(global_rank), ncol = length(unique(results_combined$comparison_id)))
  
  for (i in seq_len(nrow(global_rank))) {
    for (j in seq_along(unique(results_combined$comparison_id))) {
      cid <- unique(results_combined$comparison_id)[j]
      val <- results_combined$results_combined$comparison_id == cid & results_combined$taxon_name == global_rank$taxon_name[i], "log2fc"]
      heatmap_values[i,j] <- if(length(val)>0) val[1] else NA
    }
  }
  
  # Use simplified version: bar chart of signficance across comparisons
  sig_bar <- results_combined |>
    mutate(signed_logpadj = sign(log2fc) * (-log10(padj + 1e-10))) |>
    filter(!is.na(signed_logpadj)) |>
    slice_max(order_by = abs(signed_logpadj), n = 15) |>
    mutate(taxon_clean = substr(taxon_name, 1, 25)) |>
    arrange(sign(significant) * (-log10(padj + 1e-10)))
  
  if (nrow(sig_bar) > 0) {
    p_sigbar <- ggplot(sig_bar, aes(x = fct_reorder(taxon_clean, abs(signed_logpadj)), 
                                     y = signed_logpadj, fill = significant)) +
      geom_col(alpha = 0.8) +
      coord_flip() +
      scale_fill_manual(values = c(FALSE = "grey50", TRUE = "#ff7f0e")) +
      labs(title = "Significance Across Comparisons",
           x = "Taxon", y = expression(sign(log2(F.C)) * "-"*log[10](p"[ad]") )) +
      theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(size = 8),
            plot.title = element_text(face = "bold", size = 11))
    
    ggsave(file.path(FIG_DIR, "fig06_significance_heatmap.png"),
           p_sigbar, width = 10, height = 8, dpi = 300, bg = "white")
    cat("Saved: fig06_significance_heatmap.png\n\n")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY REPORT
# ══════════════════════════════════════════════════════════════════════════════
cat("============================================================\n")
cat(" PHASE 3 COMPLETE\n")
cat("============================================================\n\n")

cat("FILES GENERATED:\n")
for (f in list.files(FIG_DIR, full.names = TRUE)) {
  sz <- format(file.info(f)$size, unit = "auto", digits = 2)
  cat(sprintf("  %-45s %s\n", basename(f), sz))
}

cat(sprintf("\nDIFFERENTIAL ABUNDANCE SUMMARY:\n"))
for (sn in names(all_results)) {
  n_sig <- sum(results_combined$comparison_id == sn & results_combined$significant)
  cat(sprintf("  %-8s: %d / %d tests significant (FDR<0.05)\n", 
              sn, n_sig, length(all_results[[sn]])))
}

cat("\nNext step: Run scripts/04_multi_label_class.R\n")
cat("============================================================\n\n")
