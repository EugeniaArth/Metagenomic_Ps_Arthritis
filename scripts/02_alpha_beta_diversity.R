# Find project root by walking upward from the current working directory.
# This works when running from the project root, scripts/, or knitting in RStudio.
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(dplyr)
  library(patchwork)
  library(ggplot2)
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
  stop("Could not find project root (expected README.md and data/). ",
       "Current working directory: ", getwd())
}

PROJ_ROOT <- find_project_root()
DATA_DIR  <- file.path(PROJ_ROOT, "data")
RESULT_DIR <- file.path(PROJ_ROOT, "results", "matched_reanalysis", "phase2")
FIG_DIR   <- file.path(PROJ_ROOT, "figures", "matched_reanalysis", "phase2")
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

ps         <- readRDS(file.path(DATA_DIR, "TettAJ_ps_arthritis/_phyloseq.rds"))

# FIX: as(..., "data.frame") strips the sample_data S4 class properly
sd_df      <- as(sample_data(ps), "data.frame")

# FIX: as.matrix() preserves dimnames, t() swaps dims — rownames = sample IDs
ot_mat     <- t(as.matrix(otu_table(ps)))

cat(sprintf("Loaded: %d taxa, %d samples\n\n", ntaxa(ps), nsamples(ps)))

pal <- c(Pso_only = "#1b6b8a", Pso_Arthritis = "#d95f2e")

# ──────────────────────────────────────────────────────────────────────────────
# 1. ALPHA DIVERSITY
# ──────────────────────────────────────────────────────────────────────────────
richness_vec  <- rowSums(ot_mat > 0)
gini_vec      <- apply(ot_mat, 1, function(x) { p <- x / sum(x); 1 - sum(p^2) })

# Align to sd_df rows via sample-name matching (not positional!)
m_idx  <- match(rownames(sd_df), names(richness_vec))
sd_df$richness  <- richness_vec[m_idx]
sd_df$gini_simp <- gini_vec[m_idx]

# Match left/right samples within subject and body region only when one side is
# lesional and the contralateral side is non-lesional.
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
cat(sprintf("Exact contralateral pairs: %d (ear=%d; elbow=%d)\n",
            nrow(matched_pairs), sum(matched_pairs$site == "ear"),
            sum(matched_pairs$site == "elbow")))

cat("Richness range:", min(sd_df$richness, na.rm = TRUE), "-",
    max(sd_df$richness, na.rm = TRUE), "\n")
cat("Gini-Simpson range:", round(min(sd_df$gini_simp, na.rm = TRUE), 4), "-",
    round(max(sd_df$gini_simp, na.rm = TRUE), 4), "\n\n")

# ──────────────────────────────────────────────────────────────────────────────
# 2. PAIRED Δ — lesional minus non-lesional within each subject
# ──────────────────────────────────────────────────────────────────────────────
cat("-- Computing paired lesional minus non-lesional differences ──\n")

lesion_rows <- match(matched_pairs$lesion_sample, rownames(sd_df))
nonlesion_rows <- match(matched_pairs$nonlesional_sample, rownames(sd_df))
stopifnot(!anyNA(lesion_rows), !anyNA(nonlesion_rows))
pdelta <- data.frame(
  pair_id = paste(matched_pairs$subject_id, matched_pairs$site, sep = "_"),
  subj_id = matched_pairs$subject_id,
  site = matched_pairs$site,
  lesion_sample = matched_pairs$lesion_sample,
  nonlesional_sample = matched_pairs$nonlesional_sample,
  drich = sd_df$richness[lesion_rows] - sd_df$richness[nonlesion_rows],
  dgini = sd_df$gini_simp[lesion_rows] - sd_df$gini_simp[nonlesion_rows],
  stringsAsFactors = FALSE
)
write.csv(pdelta, file.path(RESULT_DIR, "alpha_matched_pair_differences.csv"), row.names = FALSE)

cat(sprintf("  Exact contralateral pairs: %d\n", nrow(pdelta)))
print(table(pdelta$site))

alpha_test_rows <- list()
for (site_name in c("ear", "elbow")) {
  site_pairs <- pdelta[pdelta$site == site_name, , drop = FALSE]
  for (metric in c("richness", "gini")) {
    delta <- site_pairs[[if (metric == "richness") "drich" else "dgini"]]
    p_value <- if (length(delta) >= 2L) {
      wilcox.test(delta, mu = 0, exact = FALSE)$p.value
    } else NA_real_
    alpha_test_rows[[length(alpha_test_rows) + 1L]] <- data.frame(
      site = site_name, metric = metric, n_pairs = length(delta),
      n_subjects = length(unique(site_pairs$subj_id)),
      median_lesional_minus_nonlesional = if (length(delta)) median(delta) else NA_real_,
      p_value = p_value, stringsAsFactors = FALSE
    )
  }
}
alpha_test_df <- do.call(rbind, alpha_test_rows)
alpha_test_df$padj <- p.adjust(alpha_test_df$p_value, method = "BH")
write.csv(alpha_test_df, file.path(RESULT_DIR, "alpha_matched_pair_tests.csv"), row.names = FALSE)
print(alpha_test_df)

alpha_pair_plot <- do.call(rbind, lapply(seq_len(nrow(matched_pairs)), function(i) {
  lesion_i <- lesion_rows[i]
  nonlesion_i <- nonlesion_rows[i]
  rbind(
    data.frame(subject_id = matched_pairs$subject_id[i], site = matched_pairs$site[i],
               disease_group = as.character(sd_df$disease_group[lesion_i]),
               lesion_status = "lesional", metric = c("Richness", "Gini-Simpson"),
               value = c(sd_df$richness[lesion_i], sd_df$gini_simp[lesion_i])),
    data.frame(subject_id = matched_pairs$subject_id[i], site = matched_pairs$site[i],
               disease_group = as.character(sd_df$disease_group[nonlesion_i]),
               lesion_status = "non-lesional", metric = c("Richness", "Gini-Simpson"),
               value = c(sd_df$richness[nonlesion_i], sd_df$gini_simp[nonlesion_i]))
  )
}))
p_alpha_matched <- ggplot(alpha_pair_plot,
                           aes(x = lesion_status, y = value, group = interaction(subject_id, site, metric))) +
  geom_line(colour = "grey65", linewidth = 0.35) +
  geom_boxplot(aes(group = lesion_status), width = 0.5, outlier.shape = NA,
               alpha = 0.35, colour = "grey30") +
  geom_point(aes(colour = disease_group), size = 1.8, position = position_jitter(width = 0.025)) +
  facet_grid(metric ~ site, scales = "free_y") +
  scale_colour_manual(values = pal) +
  labs(title = "Alpha diversity in exact contralateral pairs",
       subtitle = "Points are swabs; lines connect matched participants; boxes show median and IQR",
       x = NULL, y = NULL, colour = "Disease group") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "fig02_alpha_matched_pairs.png"), p_alpha_matched,
       width = 9, height = 6, dpi = 300, bg = "white")

# ──────────────────────────────────────────────────────────────────────────────
# 3. ALFA DIVERSITY BOXPLOTS
# ──────────────────────────────────────────────────────────────────────────────
cat("-- Generating alpha diversity boxplots ──\n")

build_bp <- function(sd, site_name) {
  ix <- if (site_name == "All") seq_len(nrow(sd))
        else which(tolower(sd$body_site_short) == tolower(site_name))
  d      <- sd[ix, , drop = FALSE]
  data.frame(
    value  = c(d$richness, d$gini_simp * 100),
    metric = rep(c("Richness", "Gini-Simpson (%)"), each = length(ix)),
    group  = factor(rep(d$disease_group, times = 2),
                    levels = c("Pso_only", "Pso_Arthritis")),
    site   = site_name,
    lesion = rep(as.character(d$lesion_status), times = 2),
    stringsAsFactors = FALSE
  )
}

bp_full <- do.call(rbind, lapply(c("ear", "elbow", "All"), build_bp, sd = sd_df))

make_panel <- function(bp_df, title) {
  ggplot(bp_df, aes(x = group, y = value, fill = group)) +
    geom_boxplot(width = 0.45, outlier.color = "grey50", outlier.size = 1) +
    geom_jitter(width = 0.08, alpha = 0.5, size = 2) +
    facet_grid(metric ~ lesion, scales = "free_y") +
    scale_fill_manual(values = pal) +
    labs(title = title, x = "", y = "") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          strip.text = element_text(size = 10, face = "bold"),
          legend.position = "none")
}

p_combined <- wrap_plots(
  list(
    make_panel(bp_full[bp_full$site == "ear", ], "EAR ONLY"),
    make_panel(bp_full[bp_full$site == "elbow", ], "ELBOW ONLY"),
    make_panel(bp_full[bp_full$site == "All", ], "ALL SITES POOLED")
  ),
  ncol = 3
)

ggsave(file.path(FIG_DIR, "fig02_alpha_diversity.png"),
       p_combined, width = 14, height = 5, dpi = 300, bg = "white")
cat("Saved: fig02_alpha_diversity.png\n")

# Detail view: separate large panels
p_ear_det <- ggplot(subset(sd_df, body_site_short == "ear"),
                    aes(x = disease_group, y = richness, fill = disease_group)) +
  geom_boxplot(width = 0.4, outlier.color = "grey50", outlier.size = 1.5) +
  geom_jitter(width = 0.1, alpha = 0.6, color = "black", size = 2) +
  facet_wrap(~lesion_status, nrow = 2, scales = "free_x") +
  scale_fill_manual(values = pal) +
  labs(title = "Species Richness — Ear Only", x = "", y = "") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(size = 9),
        strip.text = element_text(size = 10))

p_elbow_det <- ggplot(subset(sd_df, body_site_short == "elbow"),
                      aes(x = disease_group, y = richness, fill = disease_group)) +
  geom_boxplot(width = 0.4, outlier.color = "grey50", outlier.size = 1.5) +
  geom_jitter(width = 0.1, alpha = 0.6, color = "black", size = 2) +
  facet_wrap(~lesion_status, nrow = 2, scales = "free_x") +
  scale_fill_manual(values = pal) +
  labs(title = "Species Richness — Elbow Only", x = "", y = "") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(size = 9),
        strip.text = element_text(size = 10))

ggsave(file.path(FIG_DIR, "fig02_alpha_richness_detail.png"),
       p_ear_det / p_elbow_det + plot_layout(heights = 1.2),
       width = 7, height = 8, dpi = 300, bg = "white")
cat("Saved: fig02_alpha_richness_detail.png\n\n")

# ──────────────────────────────────────────────────────────────────────────────
# 4. BETA DIVERSITY — Bray-Curtis PCoA (classical MDS)
#    BC(i,j) = Σ|y_ik − y_jk| / Σ(y_ik + y_jk)
#    cmdscale(eig=TRUE) → eigenvalues → % variance explained per axis
# ──────────────────────────────────────────────────────────────────────────────
cat("-- Beta diversity: Bray-Curtis PCoA ──\n")

bray_d  <- vegdist(ot_mat, method = "bray")
cmd_res <- cmdscale(bray_d, k = 2, eig = TRUE)

ev_pos <- cmd_res$values[cmd_res$values > 0]
te_sum <- sum(ev_pos)
pc1v   <- round(cmd_res$values[1] / te_sum * 100, 1)
pc2v   <- round(cmd_res$values[2] / te_sum * 100, 1)

sd_df$PC1 <- cmd_res$points[match(rownames(sd_df), rownames(cmd_res$points)), 1]
sd_df$PC2 <- cmd_res$points[match(rownames(sd_df), rownames(cmd_res$points)), 2]

cat(sprintf("  PCoA 1: %.1f%% | PCoA 2: %.1f%% total variance\n\n", pc1v, pc2v))

# ──────────────────────────────────────────────────────────────────────────────
# 5. PERMANOVA (adonis2)
#    Formula: Y ~ A*B*C
#    F-stat = (SS_model/k) / (SS_residual/(n−1−k))
#    Permutations: 999
# ──────────────────────────────────────────────────────────────────────────────
cat("-- PERMANOVA (vegan::adonis2, 999 permutations) ──\n")

# Test lesion status only in the explicit contralateral-pair subset.
# Restrict permutations within participant and adjust for body site.
matched_sample_ids <- as.vector(rbind(matched_pairs$lesion_sample,
                                      matched_pairs$nonlesional_sample))
matched_meta <- sd_df[matched_sample_ids, , drop = FALSE]
matched_meta$lesion_status <- factor(matched_meta$lesion_status,
                                     levels = c("non-lesional", "lesional"))
matched_bray <- vegan::vegdist(ot_mat[matched_sample_ids, , drop = FALSE],
                               method = "bray")
set.seed(202601)
ad_res <- vegan::adonis2(
  matched_bray ~ lesion_status + body_site_short,
  data = matched_meta, method = "bray", permutations = 999,
  strata = matched_meta$subject_id, by = "margin"
)
print(ad_res)
ad_table <- as.data.frame(ad_res)
ad_table$term <- rownames(ad_table)
write.csv(ad_table, file.path(RESULT_DIR, "beta_permanova_matched.csv"), row.names = FALSE)

# Check dispersion descriptively; no unblocked dispersion p-value is reported.
disp <- vegan::betadisper(matched_bray, matched_meta$lesion_status)
disp_df <- data.frame(
  sample_id = matched_sample_ids,
  subject_id = matched_meta$subject_id,
  site = matched_meta$body_site_short,
  lesion_status = matched_meta$lesion_status,
  distance_to_centroid = disp$distances,
  stringsAsFactors = FALSE
)
write.csv(disp_df, file.path(RESULT_DIR, "beta_dispersion_matched.csv"), row.names = FALSE)

# ──────────────────────────────────────────────────────────────────────────────
# 6. PCoA VISUALISATIONS
# ──────────────────────────────────────────────────────────────────────────────

p_pcoa_main <- ggplot(sd_df,
                      aes(x = PC1, y = PC2, colour = lesion_status,
                          shape = body_site_short)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_colour_manual(values = c(lesional = "#d95f2e",
                                  non.lesional = "#1b6b8a")) +
  scale_shape_manual(values = c(ear = 16, elbow = 17)) +
  stat_ellipse(type = "norm", linetype = 2, linewidth = 0.6,
               level = 0.95, alpha = 0.15) +
  labs(
    title     = sprintf("PCoA Bray-Curtis (%.1f%%)", pc1v + pc2v),
    x         = sprintf("PCoA 1 (%.1f%%)", pc1v),
    y         = sprintf("PCoA 2 (%.1f%%)", pc2v)
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        legend.position = "right")

ggsave(file.path(FIG_DIR, "fig03_beta_pcoa_main.png"), p_pcoa_main,
       width = 8, height = 6, dpi = 300, bg = "white")
cat("Saved: fig03_beta_pcoa_main.png\n")

p_pcoa_group <- ggplot(sd_df, aes(x = PC1, y = PC2, colour = disease_group)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_colour_manual(values = pal) +
  facet_grid(body_site_short ~ lesion_status) +
  stat_ellipse(type = "norm", linetype = 2, linewidth = 0.6,
               level = 0.95, alpha = 0.15) +
  labs(
    title = "PCoA by Disease Group",
    x     = sprintf("PCoA 1 (%.1f%%)", pc1v),
    y     = sprintf("PCoA 2 (%.1f%%)", pc2v)
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        legend.position = "bottom",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

ggsave(file.path(FIG_DIR, "fig03_beta_pcoa_faceted.png"), p_pcoa_group,
       width = 10, height = 6, dpi = 300, bg = "white")
cat("Saved: fig03_beta_pcoa_faceted.png\n\n")

# ──────────────────────────────────────────────────────────────────────────────

# ══════════════════════════════════════════════════════════════════════════════
# MATCHED-PAIR BETA DIVERSITY SUMMARY
# ══════════════════════════════════════════════════════════════════════════════
bray_matrix <- as.matrix(bray_d)
lesion_idx <- match(matched_pairs$lesion_sample, rownames(bray_matrix))
nonlesion_idx <- match(matched_pairs$nonlesional_sample, rownames(bray_matrix))
matched_pair_beta <- data.frame(
  subject_id = matched_pairs$subject_id,
  site = matched_pairs$site,
  lesion_sample = matched_pairs$lesion_sample,
  nonlesional_sample = matched_pairs$nonlesional_sample,
  bray_curtis = bray_matrix[cbind(lesion_idx, nonlesion_idx)],
  stringsAsFactors = FALSE
)
write.csv(matched_pair_beta, file.path(RESULT_DIR, "beta_matched_pair_distances.csv"),
          row.names = FALSE)

p_matched_beta <- ggplot(matched_pair_beta, aes(x = site, y = bray_curtis, colour = site)) +
  geom_boxplot(aes(group = site), outlier.shape = NA, colour = "grey35", width = 0.5) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.8) +
  labs(title = "Bray-Curtis distance within contralateral lesion pairs",
       subtitle = "Descriptive matched-pair distances; inference is from blocked PERMANOVA above",
       x = "Body site", y = "Bray-Curtis distance") +
  theme_bw(base_size = 11) + theme(legend.position = "none")
ggsave(file.path(FIG_DIR, "fig04_beta_matched_pairs.png"), p_matched_beta,
       width = 7, height = 5, dpi = 300, bg = "white")
cat(sprintf("Matched-pair Bray-Curtis distances saved for %d pairs.\n", nrow(matched_pair_beta)))

# Legacy all-distance rank-sum analysis is disabled: pairwise distances are
# dependent and must not be treated as independent observations.
if (FALSE) {
cat("-- Intra-patient vs inter-patient beta diversity ──\\n")

# Align metadata to otu matrix row order
meta_bp <- as.data.frame(sample_data(ps))
meta_bp <- meta_bp[rownames(ot_mat), , drop = FALSE]
stopifnot(identical(rownames(meta_bp), rownames(ot_mat)))

# Extract all unique pairwise Bray-Curtis distances
bray_matrix <- as.matrix(bray_d)
tri_idx      <- which(lower.tri(bray_matrix), arr.ind = TRUE)
pair_bp <- data.frame(
  samp_a = rownames(meta_bp)[tri_idx[, 1]],
  samp_b = rownames(meta_bp)[tri_idx[, 2]],
  bc_dist = bray_matrix[tri_idx],
  stringsAsFactors = FALSE
)

# Attach subject/site/lesion info for both samples in each pair
idx_a <- match(pair_bp$samp_a, rownames(meta_bp))
idx_b <- match(pair_bp$samp_b, rownames(meta_bp))
if (anyNA(idx_a) || anyNA(idx_b)) stop("Could not match distance pairs to sample metadata")

pair_bp$subj_a <- meta_bp$subject_id[idx_a]
pair_bp$subj_b <- meta_bp$subject_id[idx_b]
pair_bp$type   <- ifelse(pair_bp$subj_a == pair_bp$subj_b,
                         "Intra-patient", "Inter-patient")

pair_bp$site_a <- meta_bp$body_site_short[idx_a]
pair_bp$site_b <- meta_bp$body_site_short[idx_b]
pair_bp$group_a <- meta_bp$disease_group[idx_a]
pair_bp$group_b <- meta_bp$disease_group[idx_b]
pair_bp$lesion_a <- meta_bp$lesion_status[idx_a]
pair_bp$lesion_b <- meta_bp$lesion_status[idx_b]

# Create simplified groupings for plotting
pair_bp$site_pair <- ifelse(pair_bp$type == "Intra-patient",
                            paste0(pair_bp$site_a, "_within"),
                            paste0(unique(c(pair_bp$site_a, pair_bp$site_b)), "_between"))
pair_bp$comp_type <- factor(ifelse(pair_bp$type == "Intra-patient", "Within patient", "Between patients"),
                            levels = c("Within patient", "Between patients"))

# Remove intra pairs without valid site annotation (edge case)
pair_bp <- pair_bp[!is.na(pair_bp$site_a), ]

cat(sprintf("  Total pairs analyzed: %d (%d intra, %d inter)
",
            nrow(pair_bp), sum(pair_bp$type=="Intra-patient"), 
            sum(pair_bp$type=="Inter-patient")))

# Overall comparison
cat("
  Overall Wilcoxon rank-sum test:
")
w_overall <- wilcox.test(bc_dist ~ comp_type, data = pair_bp, alternative = "two.sided")
cat(sprintf("    Within vs Between: W=%d, p=%.4f
", w_overall$statistic, w_overall$p.value))

# Per body site
for (sn in c("ear", "elbow")) {
  sp <- pair_bp[pair_bp$site_a == sn | pair_bp$site_b == sn, ]
  if (nrow(sp) >= 3) {
    ws <- wilcox.test(bc_dist ~ comp_type, data = sp, alternative = "two.sided")
    cat(sprintf("    %-6s Within vs Between: W=%d p=%.4f
", 
                sn, ws$statistic, ws$p.value))
  } else {
    cat(sprintf("    %-6s: too few pairs
", sn))
  }
}

# ── Plot 1: Overall Intra vs Inter ──
p_intra_inter <- ggplot(pair_bp, aes(x = comp_type, y = bc_dist, fill = comp_type)) +
  geom_boxplot(width = 0.5, outlier.colour = "grey50", outlier.size = 1, alpha = 0.7) +
  geom_jitter(width = 0.08, alpha = 0.3, size = 1.2) +
  geom_text(data = {
    w <- wilcox.test(bc_dist ~ comp_type, data = pair_bp)
    p_val <- w$p.value
    star <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", 
                        ifelse(p_val < 0.05, "*", "")))
    data.frame(x = 1.5, y = max(pair_bp$bc_dist) * 1.05, labels = paste0("p=", round(p_val, 3), "\n[", star, "]"))
  }, aes(x = x, y = y, label = labels), inherit.aes = FALSE, size = 4) +
  scale_fill_manual(values = pal) +
  labs(title = "Beta Diversity: Within vs Between Patients",
       x = "", y = "Bray–Curtis Distance") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        legend.position = "none")

ggsave(file.path(FIG_DIR, "fig04_beta_within_between.png"), p_intra_inter,
       width = 7, height = 5, dpi = 300, bg = "white")
cat("Saved: fig04_beta_within_between.png
")

# ── Plot 2: Faceted by body site ──
p_intra_site <- ggplot(pair_bp, aes(x = comp_type, y = bc_dist, fill = comp_type)) +
  geom_boxplot(width = 0.4, outlier.colour = "grey50", outlier.size = 1, alpha = 0.7) +
  geom_jitter(width = 0.06, alpha = 0.3, size = 1) +
  facet_wrap(~factor(site_a, levels = c("ear", "elbow")), scales = "free_x",
             labeller = label_bquote(.(site_a))) +
  scale_fill_manual(values = pal) +
  labs(title = "Bray–Curtis Distances by Body Site",
       x = "", y = "Bray–Curtis Distance") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        strip.text = element_text(size = 10, face = "bold"),
        legend.position = "bottom", axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

ggsave(file.path(FIG_DIR, "fig04_beta_within_between_faceted.png"), p_intra_site,
       width = 9, height = 5, dpi = 300, bg = "white")
cat("Saved: fig04_beta_within_between_faceted.png
")

# ── Plot 3: Stratified by lesion status difference ──
pair_bp$lesion_diff <- ifelse(pair_bp$lesion_a == pair_bp$lesion_b & !is.na(pair_bp$lesion_a),
                              "Same lesion state", "Different lesion states")

p_intra_lesion <- ggplot(pair_bp, aes(x = comp_type, y = bc_dist, fill = comp_type)) +
  geom_boxplot(width = 0.4, outlier.colour = "grey50", outlier.size = 1, alpha = 0.7) +
  geom_jitter(width = 0.06, alpha = 0.3, size = 1) +
  facet_wrap(~lesion_diff, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = pal) +
  labs(title = "Effect of Lesion State Match on Beta Diversity",
       x = "", y = "Bray–Curtis Distance") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        strip.text = element_text(size = 10, face = "bold"),
        legend.position = "bottom", axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

ggsave(file.path(FIG_DIR, "fig04_beta_within_between_lesion.png"), p_intra_lesion,
       width = 10, height = 5, dpi = 300, bg = "white")
cat("Saved: fig04_beta_within_between_lesion.png

")
}

# ══════════════════════════════════════════════════════════════════════════════

# SUMMARY
# ──────────────────────────────────────────────────────────────────────────────
cat("============================================================\n")
cat(" PHASE 2 COMPLETE\n")
cat("============================================================\n\n")

cat("FILES GENERATED:\n")
for (f in list.files(FIG_DIR, full.names = TRUE)) {
  sz <- format(file.info(f)$size, unit = "auto", digits = 2)
  cat(sprintf("  %-40s %s\n", basename(f), sz))
}

cat(sprintf("\nALPHA DIVERSITY STATS:\n"))
cat(sprintf("  Mean richness:            %.1f ± %.1f\n",
            mean(sd_df$richness, na.rm = TRUE),
            sd(sd_df$richness, na.rm = TRUE)))
cat(sprintf("  Mean Gini-Simpson:        %.4f ± %.4f\n",
            mean(sd_df$gini_simp, na.rm = TRUE),
            sd(sd_df$gini_simp, na.rm = TRUE)))

cat("\nPERMANOVA RESULTS (participant-blocked matched pairs):\n")
for (i in seq_len(nrow(ad_table))) {
  nm <- rownames(ad_table)[i]
  p_value <- ad_table[["Pr(>F)"]][i]
  f_value <- ad_table[["F"]][i]
  star <- ifelse(is.na(p_value), "", ifelse(p_value < 0.001, "***",
                 ifelse(p_value < 0.01, "**", ifelse(p_value < 0.05, "*", ""))))
  cat(sprintf("  %-45s F=%6.2f Pr(>F)=%.4f %s\n",
              nm, f_value, p_value, star))
}

cat("\nNext step: Run scripts/03_differential_abundance.R\n")
cat("============================================================\n\n")
