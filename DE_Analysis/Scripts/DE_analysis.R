library(limma)
library(ggplot2)
library(ggrepel)
library(dplyr)

# ── Load data ──────────────────────────────────────────────────────────────────
expr <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                 row.names = 1, check.names = FALSE)
meta <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Metadata_669Patients.xlsx")

meta$`Anonymous ID` <- as.character(meta$`Anonymous ID`)
expr <- expr[, meta$`Anonymous ID`]
cat("Expression matrix:", nrow(expr), "genes x", ncol(expr), "samples\n")

# ── Helper: limma binary ───────────────────────────────────────────────────────
run_limma_binary <- function(expr_mat, group_vec, var_name) {
  keep   <- !is.na(group_vec)
  mat    <- as.matrix(expr_mat[, keep])
  grp    <- factor(group_vec[keep])
  cat(var_name, "— groups:", table(grp), "\n")
  design <- model.matrix(~ grp)
  fit    <- eBayes(lmFit(mat, design))
  topTable(fit, coef = 2, number = Inf, sort.by = "P") %>%
    tibble::rownames_to_column("Gene") %>%
    rename(log2FC = logFC, pval = P.Value, adj_pval = adj.P.Val)
}

# ── Helper: limma ordinal ──────────────────────────────────────────────────────
run_limma_ordinal <- function(expr_mat, score_vec, var_name) {
  keep   <- !is.na(score_vec)
  mat    <- as.matrix(expr_mat[, keep])
  score  <- as.numeric(score_vec[keep])
  cat(var_name, "— values:", table(score), "\n")
  design <- model.matrix(~ score)
  fit    <- eBayes(lmFit(mat, design))
  topTable(fit, coef = 2, number = Inf, sort.by = "P") %>%
    tibble::rownames_to_column("Gene") %>%
    rename(log2FC = logFC, pval = P.Value, adj_pval = adj.P.Val)
}

# ── Helper: volcano plot ───────────────────────────────────────────────────────
make_volcano <- function(res, var_name, out_dir,
                         fc_cut = 0.5, fdr_cut = 0.05, top_n = 20) {
  res <- res %>%
    mutate(sig = case_when(
      adj_pval < fdr_cut & log2FC >  fc_cut ~ "Up",
      adj_pval < fdr_cut & log2FC < -fc_cut ~ "Down",
      TRUE ~ "NS"
    ))
  top_genes <- res %>% filter(sig != "NS") %>% arrange(adj_pval) %>% slice_head(n = top_n)
  p <- ggplot(res, aes(x = log2FC, y = -log10(pval), color = sig)) +
    geom_point(alpha = 0.5, size = 1) +
    geom_text_repel(data = top_genes, aes(label = Gene), size = 3, max.overlaps = 30) +
    scale_color_manual(values = c(Up = "#e41a1c", Down = "#377eb8", NS = "grey70")) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
    labs(title    = var_name,
         subtitle = paste0("Up: ", sum(res$sig=="Up"), "  |  Down: ", sum(res$sig=="Down"),
                           "  (FDR<", fdr_cut, ", |log2FC|>", fc_cut, ")"),
         x = "log2 Fold Change", y = "-log10(p-value)", color = "") +
    theme_bw(base_size = 12)
  ggsave(file.path(out_dir, paste0("Volcano_", gsub("[ /]", "_", var_name), ".pdf")),
         p, width = 8, height = 6)
  res
}

# ── Helper: save results ───────────────────────────────────────────────────────
save_results <- function(res, var_name, out_dir, fdr_cut = 0.05, fc_cut = 0.5) {
  safe <- gsub("[ /]", "_", var_name)
  write.csv(res, file.path(out_dir, paste0(safe, "_full_results.csv")), row.names = FALSE)
  sig <- res %>% filter(adj_pval < fdr_cut & abs(log2FC) > fc_cut)
  write.csv(sig, file.path(out_dir, paste0(safe, "_significant.csv")), row.names = FALSE)
  cat(var_name, "— Significant (FDR<", fdr_cut, ", |log2FC|>", fc_cut, "):", nrow(sig), "\n")
}

# ── 1. PSA / BCR (MAIN) ───────────────────────────────────────────────────────
cat("\n========== PSA / BIOCHEMICAL RECURRENCE ==========\n")
psa_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA"

res_psa <- run_limma_binary(expr, meta$`Rising PSA or Biochemical Recurrence`, "Rising_PSA_BCR")
res_psa <- make_volcano(res_psa, "Rising PSA or Biochemical Recurrence", psa_dir)
save_results(res_psa, "Rising_PSA_BCR", psa_dir)

# ── 2. Other binary variables ──────────────────────────────────────────────────
cat("\n========== OTHER CLINICAL VARIABLES ==========\n")
other_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/Other_Variables"

for (v in c("Bladder Neck Invasion", "Lymphovascular Invasion",
            "Lymph Node Involvement", "Seminal Vesicle Invasion",
            "Extraprostatic Extension")) {
  res <- run_limma_binary(expr, meta[[v]], v)
  res <- make_volcano(res, v, other_dir)
  save_results(res, v, other_dir)
}

# ── 3. Gleason scores (ordinal trend) ─────────────────────────────────────────
cat("\n========== GLEASON SCORES (ORDINAL TREND) ==========\n")
for (v in c("Sample Primary Gleason", "Sample Secondary Gleason")) {
  res <- run_limma_ordinal(expr, meta[[v]], v)
  res <- make_volcano(res, v, other_dir)
  save_results(res, v, other_dir)
}

cat("\n========== DE ANALYSIS COMPLETE ==========\n")
cat("PSA results    →", psa_dir, "\n")
cat("Other results  →", other_dir, "\n")
