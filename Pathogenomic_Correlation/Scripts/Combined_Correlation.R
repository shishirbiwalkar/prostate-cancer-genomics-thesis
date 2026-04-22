library(pheatmap)
library(RColorBrewer)
library(dplyr)

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/Combined"
vis_dir <- file.path(out_dir, "Visualizations")

# Load combined imaging features
combined_raw <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_with_MRN.xlsx")
link         <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Linking_List.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760    <- link[startsWith(link$`Anonymous ID`, "0760"), ]
mrn_to_anon  <- setNames(link_0760$`Anonymous ID`,
                          as.character(link_0760$`Patient ID`))

combined_raw$Anonymous_ID <- mrn_to_anon[gsub("\\.0$", "", as.character(combined_raw$MRN))]
combined_df  <- combined_raw[!is.na(combined_raw$Anonymous_ID), ]
rownames(combined_df) <- combined_df$Anonymous_ID
cat("Matched patients:", nrow(combined_df), "\n")

# Load 0760 gene expression
grid_raw    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GRID march2025.csv",
                        row.names=1, check.names=FALSE)
expr_669    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                        row.names=1, check.names=FALSE)
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
expr_0760   <- grid_raw[rownames(grid_raw) %in% rownames(expr_669),
                         colnames(grid_raw) %in% link_0760$`.CEL File`]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]

# 42 BCR signature genes
bcr_genes <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_42genes.csv")$Gene
expr_bcr  <- as.matrix(expr_0760[intersect(bcr_genes, rownames(expr_0760)), ])

# Common patients
feat_cols  <- paste0("feature_", 0:49)
common_ids <- intersect(rownames(combined_df), colnames(expr_bcr))
cat("Common patients for correlation:", length(common_ids), "\n")

img_mat  <- as.matrix(combined_df[common_ids, feat_cols])
expr_mat <- expr_bcr[, common_ids]

# Spearman rho matrix (genes x features)
rho_mat <- matrix(NA, nrow=nrow(expr_mat), ncol=length(feat_cols),
                  dimnames=list(rownames(expr_mat), feat_cols))
for (gene in rownames(expr_mat))
  for (feat in feat_cols)
    rho_mat[gene, feat] <- cor(as.numeric(expr_mat[gene, ]),
                                as.numeric(img_mat[, feat]),
                                method="spearman")

# Save rho matrix
write.csv(as.data.frame(rho_mat),
          file.path(out_dir, "Combined_rho_matrix.csv"))

# Heatmap: genes x features
pdf(file.path(vis_dir, "Heatmap_Combined_42genes.pdf"), width=14, height=10)
pheatmap(rho_mat,
         color        = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         breaks       = seq(-1, 1, length.out=101),
         cluster_rows = TRUE, cluster_cols = TRUE,
         fontsize_row = 8, fontsize_col = 7,
         main         = "Spearman Correlation: Combined Imaging Features vs 42 BCR DE Genes",
         border_color = NA)
dev.off()

# Full stats
results <- list()
for (gene in rownames(expr_mat)) {
  for (feat in feat_cols) {
    ct <- cor.test(as.numeric(expr_mat[gene, ]), as.numeric(img_mat[, feat]),
                   method="spearman", exact=FALSE)
    results[[paste0(gene, "_", feat)]] <- data.frame(
      Gene=gene, Feature=feat, rho=ct$estimate, pval=ct$p.value)
  }
}
res_df <- bind_rows(results)
res_df$adj_pval <- p.adjust(res_df$pval, method="BH")
res_df <- res_df[order(res_df$pval), ]

write.csv(res_df, file.path(out_dir, "Combined_correlation_full.csv"), row.names=FALSE)

sig_fdr05 <- res_df[res_df$adj_pval < 0.05, ]
sig_fdr10 <- res_df[res_df$adj_pval < 0.10, ]
exploratory <- res_df[res_df$pval < 0.05 & abs(res_df$rho) > 0.3, ]

if (nrow(sig_fdr05) > 0)
  write.csv(sig_fdr05, file.path(out_dir, "Combined_significant_FDR05.csv"), row.names=FALSE)
if (nrow(exploratory) > 0)
  write.csv(exploratory, file.path(out_dir, "Combined_exploratory_p05_rho03.csv"), row.names=FALSE)

cat("Significant (FDR < 0.05):", nrow(sig_fdr05), "\n")
cat("Significant (FDR < 0.10):", nrow(sig_fdr10), "\n")
cat("Exploratory (p < 0.05, |rho| > 0.3):", nrow(exploratory), "\n\n")
cat("Top 5:\n")
print(head(res_df[, c("Gene","Feature","rho","pval","adj_pval")], 5), row.names=FALSE)
cat("\nDone. Results saved to:", out_dir, "\n")
