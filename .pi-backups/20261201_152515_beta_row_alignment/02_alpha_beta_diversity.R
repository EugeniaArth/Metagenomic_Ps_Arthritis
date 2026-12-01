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
FIG_DIR   <- file.path(PROJ_ROOT, "figures")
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
gini_vec      <- apply(ot_mat, 1, function(x) { p <- x / sum(x); return(sum(p^2)) })

# Align to sd_df rows via sample-name matching (not positional!)
m_idx  <- match(rownames(sd_df), names(richness_vec))
sd_df$richness  <- richness_vec[m_idx]
sd_df$gini_simp <- gini_vec[m_idx]

cat("Richness range:", min(sd_df$richness, na.rm = TRUE), "-",
    max(sd_df$richness, na.rm = TRUE), "\n")
cat("Gini-Simpson range:", round(min(sd_df$gini_simp, na.rm = TRUE), 4), "-",
    round(max(sd_df$gini_simp, na.rm = TRUE), 4), "\n\n")

# ──────────────────────────────────────────────────────────────────────────────
# 2. PAIRED Δ — lesional minus non-lesional within each subject
# ──────────────────────────────────────────────────────────────────────────────
cat("-- Computing paired lesional minus non-lesional differences ──\n")

pdelta <- data.frame(subj_id   = character(),
                     site      = character(),
                     drich     = numeric(),
                     dgini     = numeric())

for (subj in unique(sd_df$subject_id)) {
  ss        <- sd_df[sd_df$subject_id == subj, , drop = FALSE]
  le_mask   <- ss$lesion_status == "lesional"
  nl_mask   <- ss$lesion_status == "non-lesional"
  if (!any(le_mask) || !any(nl_mask)) next

  li <- which(le_mask)
  ni <- which(nl_mask)

  for (j in li) {
    for (k in ni) {
      pdelta <- rbind(pdelta, data.frame(
        subj_id   = subj,
        site      = tolower(ss$body_site_short[k]),
        drich     = richness_vec[j] - richness_vec[k],
        dgini     = gini_vec[j] - gini_vec[k],
        stringsAsFactors = FALSE
      ))
    }
  }
}

cat(sprintf("  Total paired pairs: %d\n\n", nrow(pdelta)))

if (nrow(pdelta) > 0) {
  cat("  Pairs by body site:\n")
  print(table(pdelta$site, useNA = "ifany"))

  cat("\n  Wilcoxon signed-rank tests (two-sided):\n")
  for (sn in c("ear", "elbow")) {
    sp        <- pdelta[pdelta$site == sn, ]
    if (nrow(sp) >= 3) {
      wr       <- wilcox.test(sp$drich, alternative = "two.sided")
      wg       <- wilcox.test(sp$dgini, alternative = "two.sided")
      # FIX: statistic is numeric/double, not integer
      cat(sprintf("    %-6s Richness: W=%.0f p=%.4f | Gini:  W=%.0f p=%.4f\n",
                  sn, wr$statistic, wr$p.value,
                  wg$statistic, wg$p.value))
    } else {
      cat(sprintf("    %-6s: only %d pairs (too few)\n", sn, nrow(sp)))
    }
  }
}

# Compare to paper
if (nrow(pdelta) > 0) {
  ear_sp <- pdelta[pdelta$site == "ear", ]
  if (nrow(ear_sp) >= 3) {
    wt      <- wilcox.test(ear_sp$drich, alternative = "less")
    verdict <- ifelse(wt$p.value < 0.05, "consistent with paper ✓", "not significant")
    cat(sprintf("\nPaper: decreased richness in lesional ear (p=0.008).\n"))
    cat(sprintf("Ours: paired Wilcoxon one-sided p=%.4f → %s.\n\n", wt$p.value, verdict))
  } else {
    cat("\nPaper: decreased richness in lesional ear (p=0.008).\n")
    cat("Ours: not enough ear pairs for testing.\n\n")
  }
}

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

# FIX: adonis2 needs a TRUE plain data.frame, NOT an S4 subclass
plain_df <- data.frame(lapply(sd_df, unlist), stringsAsFactors = FALSE)

ad_formula <- formula(bray_d ~ lesion_status * disease_group * body_site_short)
ad_res     <- vegan::adonis2(ad_formula, data = plain_df,
                              method = "bray", permutations = 999)
print(ad_res)
cat("\n")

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
# BETA DIVERSITY PAIRWISE INTRA vs INTER PATIENT COMPARISON
# ──────────────────────────────────────────────────────────────────────────────
cat("-- Intra-patient vs inter-patient beta diversity ──\n")

# Align metadata to otu matrix row order
meta_bp <- as.data.frame(sample_data(ps))
rownames(meta_bp) <- colnames(ot_mat)

# Extract all unique pairwise Bray-Curtis distances
bray_matrix <- as.matrix(bray_dist)
tri_idx      <- which(lower.tri(bray_matrix), arr.ind = TRUE)
pair_bp <- data.frame(
  samp_a = rownames(meta_bp)[tri_idx[, 1]],
  samp_b = rownames(meta_bp)[tri_idx[, 2]],
  bc_dist = bray_matrix[tri_idx],
  stringsAsFactors = FALSE
)

# Attach subject/site/lesion info for both samples in each pair
pair_bp$subj_a <- meta_bp$subject_id[pair_bp$samp_a]
pair_bp$subj_b <- meta_bp$subject_id[pair_bp$samp_b]
pair_bp$type   <- ifelse(pair_bp$subj_a == pair_bp$subj_b, 
                         "Intra-patient", "Inter-patient")

pair_bp$site_a <- meta_bp$body_site_short[pair_bp$samp_a]
pair_bp$site_b <- meta_bp$body_site_short[pair_bp$samp_b]
pair_bp$group_a <- meta_bp$disease_group[pair_bp$samp_a]
pair_bp$group_b <- meta_bp$disease_group[pair_bp$samp_b]
pair_bp$lesion_a <- meta_bp$lesion_status[pair_bp$samp_a]
pair_bp$lesion_b <- meta_bp$lesion_status[pair_bp$samp_b]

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
  +
  {
    w <- wilcox.test(bc_dist ~ comp_type, data = pair_bp)
    p_val <- w$p.value
    star <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", 
                        ifelse(p_val < 0.05, "*", "")))
    data.frame(x = 1.5, y = max(pair_bp$bc_dist) * 1.05, labels = paste0("p=", round(p_val, 3), "\n[", star, "]"))
  } +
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

cat("\nPERMANOVA RESULTS:\n")
pr_val  <- ad_res$"Pr(>F)"
for (nm in rownames(ad_res)) {
  star <- ifelse(pr_val[nm] < 0.001, "***",
                 ifelse(pr_val[nm] < 0.01, "**",
                        ifelse(pr_val[nm] < 0.05, "*", "")))
  cat(sprintf("  %-45s F=%6.2f Pr(>F)=%.4f %s\n", nm, ad_res$"F"[nm], pr_val[nm], star))
}

cat("\nNext step: Run scripts/03_differential_abundance.R\n")
cat("============================================================\n\n")
