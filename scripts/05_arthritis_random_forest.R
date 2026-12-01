#!/usr/bin/env Rscript
# Exploratory subject-level classifier: PsA comorbidity vs psoriasis-only.
# Primary stratum is non-lesional ear to avoid mixing body site and lesion state.
suppressPackageStartupMessages({
  library(phyloseq)
  library(randomForest)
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
  stop("Could not find project root (expected README.md and data/).")
}

root <- find_project_root()
input_file <- file.path(root, "data", "TettAJ_ps_arthritis", "_phyloseq.rds")
result_dir <- file.path(root, "results", "matched_reanalysis", "arthritis_rf")
figure_dir <- file.path(root, "figures", "matched_reanalysis", "arthritis_rf")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

ps <- readRDS(input_file)
meta <- as(sample_data(ps), "data.frame")
X_sample <- t(as.matrix(otu_table(ps)))
meta <- meta[rownames(X_sample), , drop = FALSE]
stopifnot(identical(rownames(meta), rownames(X_sample)))

# One profile per participant, averaging only non-lesional ear swabs.
keep <- meta$body_site_short == "ear" & meta$lesion_status == "non-lesional"
keep[is.na(keep)] <- FALSE
meta_sub <- meta[keep, , drop = FALSE]
X_sub <- X_sample[keep, , drop = FALSE]
subject_rows <- split(seq_len(nrow(meta_sub)), as.character(meta_sub$subject_id))
subjects <- names(subject_rows)
X <- do.call(rbind, lapply(subject_rows, function(ix) {
  colMeans(X_sub[ix, , drop = FALSE], na.rm = TRUE)
}))
rownames(X) <- subjects
colnames(X) <- colnames(X_sample)
y <- vapply(subject_rows, function(ix) {
  groups <- unique(as.character(meta_sub$disease_group[ix]))
  if (length(groups) != 1L) stop("Disease group varies within subject")
  groups
}, character(1))
y <- factor(y, levels = c("Pso_only", "Pso_Arthritis"))

if (anyNA(y) || length(unique(y)) != 2L) stop("Both disease groups are required")
if (anyNA(X) || any(!is.finite(X))) stop("Non-finite feature values found")

cat(sprintf("Subject-level non-lesional ear profiles: %d subjects, %d taxa\n",
            nrow(X), ncol(X)))
cat("Groups:\n")
print(table(y))

# Leave-one-subject-out CV: each person contributes exactly one profile, and
# therefore cannot appear in both training and test data.
set.seed(20261201)
ntree <- 500L
mtry <- max(1L, floor(sqrt(ncol(X))))
predictions <- vector("list", nrow(X))
importance_by_fold <- vector("list", nrow(X))

for (i in seq_len(nrow(X))) {
  train_idx <- setdiff(seq_len(nrow(X)), i)
  train_y <- droplevels(y[train_idx])
  if (length(unique(train_y)) != 2L) stop("Training fold lacks a disease group")

  set.seed(20261201 + i)
  fit <- randomForest(
    x = as.data.frame(X[train_idx, , drop = FALSE]),
    y = train_y,
    ntree = ntree,
    mtry = mtry,
    importance = TRUE
  )
  probability <- predict(fit, newdata = as.data.frame(X[i, , drop = FALSE]),
                         type = "prob")[1, "Pso_Arthritis"]
  predicted <- if (probability >= 0.5) "Pso_Arthritis" else "Pso_only"
  predictions[[i]] <- data.frame(
    subject_id = subjects[i],
    observed = as.character(y[i]),
    predicted = predicted,
    p_arthritis = as.numeric(probability),
    stringsAsFactors = FALSE
  )
  imp <- importance(fit, type = 1)
  importance_by_fold[[i]] <- if (is.matrix(imp)) imp[, 1] else imp
}

pred <- do.call(rbind, predictions)
positive <- pred$observed == "Pso_Arthritis"
predicted_positive <- pred$predicted == "Pso_Arthritis"
tp <- sum(positive & predicted_positive)
fn <- sum(positive & !predicted_positive)
tn <- sum(!positive & !predicted_positive)
fp <- sum(!positive & predicted_positive)
sensitivity <- if (tp + fn) tp / (tp + fn) else NA_real_
specificity <- if (tn + fp) tn / (tn + fp) else NA_real_
balanced_accuracy <- mean(c(sensitivity, specificity), na.rm = TRUE)

auc_rank <- function(y_true, score) {
  pos <- y_true == "Pso_Arthritis"
  n_pos <- sum(pos)
  n_neg <- sum(!pos)
  if (n_pos == 0L || n_neg == 0L) return(NA_real_)
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[pos]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}
auc <- auc_rank(pred$observed, pred$p_arthritis)
accuracy <- mean(pred$observed == pred$predicted)

write.csv(pred, file.path(result_dir, "loso_subject_predictions.csv"), row.names = FALSE)
summary <- data.frame(
  analysis = "non-lesional ear; one mean profile per subject",
  n_subjects = nrow(X),
  n_pso_only = sum(y == "Pso_only"),
  n_psoriasis_arthritis = sum(y == "Pso_Arthritis"),
  n_taxa = ncol(X),
  ntree = ntree,
  mtry = mtry,
  validation = "leave-one-subject-out",
  auc = auc,
  accuracy = accuracy,
  balanced_accuracy = balanced_accuracy,
  sensitivity = sensitivity,
  specificity = specificity
)
write.csv(summary, file.path(result_dir, "performance_summary.csv"), row.names = FALSE)

importance_matrix <- do.call(cbind, importance_by_fold)
mean_importance <- rowMeans(importance_matrix, na.rm = TRUE)
importance_df <- data.frame(
  taxon = names(mean_importance),
  mean_fold_permutation_importance = as.numeric(mean_importance),
  stringsAsFactors = FALSE
)
importance_df$species <- gsub("_", " ", sub("^.*s__", "", importance_df$taxon))
importance_df <- importance_df[order(-importance_df$mean_fold_permutation_importance), ]
write.csv(importance_df, file.path(result_dir, "feature_importance.csv"), row.names = FALSE)

# ROC points from out-of-subject probabilities; no in-sample predictions used.
thresholds <- c(Inf, sort(unique(pred$p_arthritis), decreasing = TRUE), -Inf)
roc_df <- do.call(rbind, lapply(thresholds, function(threshold) {
  call_positive <- pred$p_arthritis >= threshold
  data.frame(
    threshold = threshold,
    sensitivity = sum(call_positive & positive) / sum(positive),
    false_positive_rate = sum(call_positive & !positive) / sum(!positive)
  )
}))

p_roc <- ggplot(roc_df, aes(x = false_positive_rate, y = sensitivity)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_path(colour = "#1b6b8a", linewidth = 1) +
  geom_point(colour = "#1b6b8a", size = 1.8) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(title = "PsA vs psoriasis-only: non-lesional ear RF",
       subtitle = sprintf("Leave-one-subject-out AUC = %.3f; n=5 PsA subjects", auc),
       x = "False-positive rate", y = "Sensitivity") +
  theme_bw(base_size = 11)
ggsave(file.path(figure_dir, "roc_loso.png"), p_roc,
       width = 6, height = 6, dpi = 300, bg = "white")

importance_top <- head(importance_df, 15)
p_importance <- ggplot(importance_top,
                       aes(x = reorder(species, mean_fold_permutation_importance),
                           y = mean_fold_permutation_importance)) +
  geom_col(fill = "#1b6b8a") +
  coord_flip() +
  labs(title = "Exploratory RF feature importance",
       subtitle = "Mean permutation importance across training folds; interpret cautiously",
       x = "Species", y = "Mean permutation importance") +
  theme_bw(base_size = 10)
ggsave(file.path(figure_dir, "feature_importance.png"), p_importance,
       width = 8, height = 6, dpi = 300, bg = "white")

report <- c(
  "# Exploratory Random Forest: Arthritis Status",
  "",
  "## Design",
  "- One mean abundance profile per participant, using non-lesional ear samples only.",
  "- Leave-one-subject-out cross-validation; all samples from a participant are aggregated before model fitting.",
  paste0("- Cohort stratum: ", nrow(X), " subjects (", sum(y == "Pso_only"),
         " Pso-only; ", sum(y == "Pso_Arthritis"), " Pso+Arthritis), ", ncol(X), " taxa."),
  paste0("- Random Forest: ", ntree, " trees; mtry = ", mtry, "."),
  "",
  "## Out-of-subject performance",
  paste0("- AUC: ", round(auc, 3), "; accuracy: ", round(accuracy, 3),
         "; balanced accuracy: ", round(balanced_accuracy, 3), "."),
  paste0("- Sensitivity: ", round(sensitivity, 3), "; specificity: ", round(specificity, 3), "."),
  "- Only five PsA subjects are available in this stratum. Performance and feature rankings are highly uncertain and exploratory; external validation is required.",
  "- Feature importance is descriptive, not evidence that a taxon is a validated biomarker.",
  "",
  "Predictions, performance, and feature importance are in this directory."
)
writeLines(report, file.path(result_dir, "report.md"))

cat(sprintf("LOSO RF complete: AUC=%.3f, balanced accuracy=%.3f\n", auc, balanced_accuracy))
cat(sprintf("Outputs: %s and %s\n", result_dir, figure_dir))
