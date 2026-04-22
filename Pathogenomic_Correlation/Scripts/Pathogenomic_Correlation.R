library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(dplyr)

base_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation"

# ── Load gene expression for 0760 patients ─────────────────────────────────────
cat("Loading gene expression for 0760 patients...\n")
link    <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Linking_List.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760 <- link[startsWith(link$`Anonymous ID`, "0760"), ]

# Load GRID and filter to protein-coding genes + 0760 CEL files
grid_cols <- c("Unnamed: 0", link_0760$`.CEL File`)
expr_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GRID march2025.csv",
                      row.names = 1, check.names = FALSE)

# Keep only 0760 patients and protein-coding genes
prot_genes <- rownames(read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                                row.names = 1, nrows = 1, check.names = FALSE))
prot_genes <- rownames(read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                                row.names = 1, check.names = FALSE))

expr_0760 <- expr_raw[rownames(expr_raw) %in% prot_genes,
                       colnames(expr_raw) %in% link_0760$`.CEL File`]

# Rename columns from CEL file names to Anonymous IDs
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]
cat("Expression matrix (0760):", nrow(expr_0760), "genes x", ncol(expr_0760), "patients\n")

# Focus on 42 BCR DE genes
bcr_genes <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_42genes.csv")$Gene
bcr_genes_avail <- intersect(bcr_genes, rownames(expr_0760))
cat("BCR DE genes available:", length(bcr_genes_avail), "/", length(bcr_genes), "\n\n")
expr_bcr <- expr_0760[bcr_genes_avail, ]

# ── Build patient matching function ───────────────────────────────────────────
df_0760_meta <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/0760 EAU.xlsx")
pat_col      <- "Patient_number ( letters for corrosponding institiution )"
pat_to_mrn   <- setNames(as.character(df_0760_meta$MRN),
                         df_0760_meta[[pat_col]])
mrn_to_anon  <- setNames(link_0760$`Anonymous ID`,
                         as.character(link_0760$`Patient ID`))

add_anon_id <- function(df) {
  df$MRN        <- pat_to_mrn[df$Patient_number]
  df$Anonymous_ID <- mrn_to_anon[df$MRN]
  df <- df[!is.na(df$Anonymous_ID), ]
  rownames(df) <- df$Anonymous_ID
  df
}

# ── Spearman correlation function ─────────────────────────────────────────────
run_correlation <- function(img_df, expr_mat, label, out_dir, vis_dir) {
  cat("Running Spearman correlation:", label, "\n")

  feat_cols <- paste0("feature_", 0:49)
  common_ids <- intersect(rownames(img_df), colnames(expr_mat))
  cat("  Matched patients:", length(common_ids), "\n")

  img_mat  <- as.matrix(img_df[common_ids, feat_cols])
  expr_mat <- as.matrix(expr_mat[, common_ids])

  results <- list()
  for (gene in rownames(expr_mat)) {
    gene_expr <- as.numeric(expr_mat[gene, ])
    for (feat in feat_cols) {
      feat_vals <- as.numeric(img_mat[, feat])
      ct <- cor.test(gene_expr, feat_vals, method = "spearman", exact = FALSE)
      results[[paste0(gene, "_", feat)]] <- data.frame(
        Gene    = gene,
        Feature = feat,
        rho     = ct$estimate,
        pval    = ct$p.value
      )
    }
  }

  res_df <- bind_rows(results)
  res_df$adj_pval <- p.adjust(res_df$pval, method = "BH")
  res_df <- res_df[order(res_df$pval), ]

  sig <- res_df[res_df$adj_pval < 0.05, ]
  cat("  Significant correlations (FDR < 0.05):", nrow(sig), "\n")

  write.csv(res_df, file.path(out_dir, paste0(label, "_correlation_full.csv")), row.names = FALSE)
  if (nrow(sig) > 0)
    write.csv(sig, file.path(out_dir, paste0(label, "_correlation_significant.csv")), row.names = FALSE)

  # Heatmap of Spearman rho (genes x features)
  rho_mat <- matrix(NA, nrow = nrow(expr_mat), ncol = length(feat_cols),
                    dimnames = list(rownames(expr_mat), feat_cols))
  for (i in seq_len(nrow(res_df))) {
    rho_mat[res_df$Gene[i], res_df$Feature[i]] <- res_df$rho[i]
  }

  pdf(file.path(vis_dir, paste0("Heatmap_Correlation_", label, ".pdf")), width = 16, height = 10)
  pheatmap(rho_mat,
           color        = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
           breaks       = seq(-1, 1, length.out = 101),
           cluster_rows = TRUE, cluster_cols = TRUE,
           fontsize_row = 8, fontsize_col = 7,
           main         = paste("Spearman Correlation:", label, "(BCR DE Genes vs Imaging Features)"),
           border_color = NA)
  dev.off()

  # Bubble plot: top significant correlations
  if (nrow(sig) > 0) {
    top_sig <- sig %>% arrange(adj_pval) %>% slice_head(n = 30)
    p <- ggplot(top_sig, aes(x = Feature, y = Gene, size = abs(rho),
                             color = rho)) +
      geom_point(alpha = 0.8) +
      scale_color_gradient2(low = "#377eb8", mid = "white", high = "#e41a1c",
                            midpoint = 0, limits = c(-1, 1)) +
      scale_size_continuous(range = c(2, 8)) +
      labs(title    = paste("Top Significant Correlations:", label),
           subtitle = paste0(nrow(sig), " significant pairs (FDR < 0.05)"),
           x = "Imaging Feature", y = "Gene",
           color = "Spearman rho", size = "|rho|") +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
    ggsave(file.path(vis_dir, paste0("Bubbleplot_", label, ".pdf")), p,
           width = 14, height = max(6, length(unique(top_sig$Gene)) * 0.4 + 3))
  }

  res_df
}

# ── Load and process imaging files ────────────────────────────────────────────
gland_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_gland.csv")
stroma_raw <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_stroma.csv")

gland_df  <- add_anon_id(gland_raw)
stroma_df <- add_anon_id(stroma_raw)

cat("Gland matched:", nrow(gland_df), "| Stroma matched:", nrow(stroma_df), "\n\n")

# ── Run correlations ───────────────────────────────────────────────────────────
gland_res  <- run_correlation(gland_df,  expr_bcr,
                              "Gland",
                              file.path(base_dir, "Gland"),
                              file.path(base_dir, "Gland", "Visualizations"))

stroma_res <- run_correlation(stroma_df, expr_bcr,
                              "Stroma",
                              file.path(base_dir, "Stroma"),
                              file.path(base_dir, "Stroma", "Visualizations"))

cat("\n========== PATHOGENOMIC CORRELATION COMPLETE ==========\n")
cat("Results saved to:", base_dir, "\n")
