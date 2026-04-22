library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(dplyr)

base_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/PCA_Correlation"

# ── Load gene expression for 0760 patients ─────────────────────────────────────
link        <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Linking_List.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760   <- link[startsWith(link$`Anonymous ID`, "0760"), ]
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)

grid_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GRID march2025.csv",
                      row.names=1, check.names=FALSE)
expr_669  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                      row.names=1, check.names=FALSE)
expr_0760 <- grid_raw[rownames(grid_raw) %in% rownames(expr_669),
                       colnames(grid_raw) %in% link_0760$`.CEL File`]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]

bcr_genes <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_42genes.csv")$Gene
expr_bcr  <- as.matrix(expr_0760[intersect(bcr_genes, rownames(expr_0760)), ])

# ── Patient mapping for imaging files ─────────────────────────────────────────
df_0760     <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/0760 EAU.xlsx")
pat_col     <- "Patient_number ( letters for corrosponding institiution )"
pat_to_mrn  <- setNames(as.character(df_0760$MRN), df_0760[[pat_col]])
mrn_to_anon <- setNames(link_0760$`Anonymous ID`, as.character(link_0760$`Patient ID`))

load_img <- function(path, use_mrn=FALSE) {
  if (grepl("\\.xlsx$", path)) {
    df <- readxl::read_excel(path)
    df$Anonymous_ID <- mrn_to_anon[gsub("\\.0$","", as.character(df$MRN))]
  } else {
    df <- read.csv(path)
    df$MRN          <- pat_to_mrn[df$Patient_number]
    df$Anonymous_ID <- mrn_to_anon[df$MRN]
  }
  df <- df[!is.na(df$Anonymous_ID), ]
  rownames(df) <- df$Anonymous_ID
  df
}

# ── Core function: PCA reduction + correlation + outputs ──────────────────────
run_pca_correlation <- function(img_df, label, out_dir, variance_threshold=0.80) {
  feat_cols  <- paste0("feature_", 0:49)
  common_ids <- intersect(rownames(img_df), colnames(expr_bcr))
  cat(label, "- patients:", length(common_ids), "\n")

  img_mat  <- as.matrix(img_df[common_ids, feat_cols])
  expr_mat <- expr_bcr[, common_ids]

  # PCA on imaging features
  pca      <- prcomp(img_mat, scale.=TRUE)
  var_exp  <- cumsum(summary(pca)$importance[2, ])
  n_pcs    <- which(var_exp >= variance_threshold)[1]
  cat("  PCs explaining", variance_threshold*100, "% variance:", n_pcs, "\n")

  pc_scores <- pca$x[, 1:n_pcs, drop=FALSE]
  pc_names  <- colnames(pc_scores)
  n_tests   <- nrow(expr_mat) * n_pcs
  cat("  Total tests after PCA reduction:", n_tests, "\n")

  # Spearman correlation: genes x PCs
  results <- list()
  for (gene in rownames(expr_mat)) {
    for (pc in pc_names) {
      ct <- cor.test(as.numeric(expr_mat[gene, ]),
                     as.numeric(pc_scores[, pc]),
                     method="spearman", exact=FALSE)
      results[[paste0(gene,"_",pc)]] <- data.frame(
        Gene=gene, PC=pc, rho=ct$estimate, pval=ct$p.value)
    }
  }

  res_df          <- bind_rows(results)
  res_df$adj_pval <- p.adjust(res_df$pval, method="BH")
  res_df          <- res_df[order(res_df$pval), ]

  sig <- res_df[res_df$adj_pval < 0.05, ]
  cat("  Significant (FDR < 0.05):", nrow(sig), "\n")
  cat("  Significant (FDR < 0.10):", sum(res_df$adj_pval < 0.10), "\n\n")

  # 1. CSV - significant results (or top 20 exploratory if none)
  if (nrow(sig) > 0) {
    write.csv(sig, file.path(out_dir, paste0(label, "_significant_correlations.csv")), row.names=FALSE)
  } else {
    top20 <- res_df %>% filter(pval < 0.05 & abs(rho) > 0.3) %>% slice_head(n=20)
    write.csv(top20, file.path(out_dir, paste0(label, "_top_exploratory_correlations.csv")), row.names=FALSE)
  }

  # 2. Heatmap - rho matrix (genes x PCs)
  rho_mat <- matrix(NA, nrow=nrow(expr_mat), ncol=n_pcs,
                    dimnames=list(rownames(expr_mat), pc_names))
  for (i in seq_len(nrow(res_df)))
    rho_mat[res_df$Gene[i], res_df$PC[i]] <- res_df$rho[i]

  # Add variance explained to PC labels
  pc_labels <- paste0(pc_names, "\n(", round(summary(pca)$importance[2, 1:n_pcs]*100, 1), "%)")

  pdf(file.path(out_dir, paste0("Heatmap_", label, ".pdf")), width=10, height=10)
  pheatmap(rho_mat,
           color        = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
           breaks       = seq(-1, 1, length.out=101),
           cluster_rows = TRUE, cluster_cols = FALSE,
           labels_col   = pc_labels,
           fontsize_row = 8, fontsize_col = 9,
           main         = paste("Spearman Rho:", label, "PCs vs 42 BCR DE Genes"),
           border_color = NA)
  dev.off()

  # 3. Bar/Bubble plot - top hits
  plot_df <- res_df %>%
    filter(pval < 0.05 & abs(rho) > 0.3) %>%
    arrange(pval) %>%
    slice_head(n=25) %>%
    mutate(direction=ifelse(rho > 0, "Positive", "Negative"))

  if (nrow(plot_df) > 0) {
    p <- ggplot(plot_df, aes(x=PC, y=reorder(Gene, abs(rho)),
                              size=abs(rho), color=rho)) +
      geom_point(alpha=0.85) +
      scale_color_gradient2(low="#377eb8", mid="white", high="#e41a1c",
                            midpoint=0, limits=c(-1,1)) +
      scale_size_continuous(range=c(3,9)) +
      labs(title    = paste("Top Patho-Genomic Correlations:", label),
           subtitle = paste0("Nominal p < 0.05, |rho| > 0.3  (n=", length(common_ids), ")"),
           x="Imaging PC", y="Gene",
           color="Spearman rho", size="|rho|") +
      theme_bw(base_size=11) +
      theme(axis.text.x=element_text(angle=45, hjust=1))
    ggsave(file.path(out_dir, paste0("Bubbleplot_", label, ".pdf")), p,
           width=max(6, n_pcs*0.6+3), height=max(5, nrow(plot_df)*0.35+2))
  }
}

# ── Run for all three ──────────────────────────────────────────────────────────
gland_df    <- load_img("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_gland.csv")
stroma_df   <- load_img("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_stroma.csv")
combined_df <- load_img("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_with_MRN.xlsx")

run_pca_correlation(gland_df,    "Gland",    file.path(base_dir, "Gland"))
run_pca_correlation(stroma_df,   "Stroma",   file.path(base_dir, "Stroma"))
run_pca_correlation(combined_df, "Combined", file.path(base_dir, "Combined"))

cat("========== PCA CORRELATION COMPLETE ==========\n")
