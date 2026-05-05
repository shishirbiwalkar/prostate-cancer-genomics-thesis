library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(dplyr)

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/Histomics"

# ── Load and match histomics features ─────────────────────────────────────────
hist_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/histomics_features.csv")
link      <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/Linking_List.xlsx")
df_0760   <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/0760 EAU.xlsx")

link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760   <- link[startsWith(link$`Anonymous ID`, "0760"), ]
pat_col     <- "Patient_number ( letters for corrosponding institiution )"
pat_to_mrn  <- setNames(as.character(df_0760$MRN), df_0760[[pat_col]])
mrn_to_anon <- setNames(link_0760$`Anonymous ID`, as.character(link_0760$`Patient ID`))

hist_raw$MRN          <- pat_to_mrn[hist_raw$Patient_number]
hist_raw$Anonymous_ID <- mrn_to_anon[hist_raw$MRN]

# Remove unmatched and keep first occurrence of duplicates
hist_df <- hist_raw[!is.na(hist_raw$Anonymous_ID), ]
hist_df <- hist_df[!duplicated(hist_df$Anonymous_ID), ]
rownames(hist_df) <- hist_df$Anonymous_ID
cat("Histomics patients (matched, deduplicated):", nrow(hist_df), "\n")

# ── Load 0760 gene expression ──────────────────────────────────────────────────
grid_raw    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/GRID march2025.csv",
                        row.names=1, check.names=FALSE)
expr_669    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/GeneExpression_669Patients.csv",
                        row.names=1, check.names=FALSE)
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
expr_0760   <- grid_raw[rownames(grid_raw) %in% rownames(expr_669),
                         colnames(grid_raw) %in% link_0760$`.CEL File`]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]

bcr_genes <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv")$Gene
expr_bcr  <- as.matrix(expr_0760[intersect(bcr_genes, rownames(expr_0760)), ])

# ── Feature columns ───────────────────────────────────────────────────────────
feat_cols <- setdiff(colnames(hist_df),
                     c("Patient_number","BCR_event","MRN","Anonymous_ID"))
cat("Histomics features:", length(feat_cols), "\n")

# ── Common patients ───────────────────────────────────────────────────────────
common_ids <- intersect(rownames(hist_df), colnames(expr_bcr))
cat("Common patients for correlation:", length(common_ids), "\n\n")

img_mat  <- as.matrix(hist_df[common_ids, feat_cols])
expr_mat <- expr_bcr[, common_ids]

# Remove zero-variance features before PCA
zero_var  <- apply(img_mat, 2, var) == 0
img_mat   <- img_mat[, !zero_var]
cat("Removed zero-variance features:", sum(zero_var), "| Remaining:", ncol(img_mat), "\n")

# ── PCA on histomics features ─────────────────────────────────────────────────
pca     <- prcomp(img_mat, scale.=TRUE)
var_exp <- cumsum(summary(pca)$importance[2, ])
n_pcs   <- which(var_exp >= 0.80)[1]
cat("PCs explaining 80% variance:", n_pcs, "\n")
cat("Tests after PCA reduction:", nrow(expr_mat) * n_pcs, "\n\n")

pc_scores <- pca$x[, 1:n_pcs, drop=FALSE]
pc_names  <- colnames(pc_scores)

# ── PCA scatter plot coloured by BCR status ───────────────────────────────────
bcr_status <- factor(
  ifelse(hist_df[common_ids, "BCR_event"] == "yes", "BCR+", "BCR-"),
  levels = c("BCR-", "BCR+")
)
pca_plot_df <- data.frame(
  PC1 = pc_scores[, "PC1"],
  PC2 = pc_scores[, "PC2"],
  BCR = bcr_status
)
pve1 <- round(summary(pca)$importance[2, "PC1"] * 100, 1)
pve2 <- round(summary(pca)$importance[2, "PC2"] * 100, 1)

p_pca <- ggplot(pca_plot_df, aes(x=PC1, y=PC2, color=BCR, fill=BCR)) +
  geom_point(size=3, alpha=0.80) +
  stat_ellipse(geom="polygon", alpha=0.10, level=0.68, show.legend=FALSE) +
  scale_color_manual(values=c("BCR-"="#1f77b4", "BCR+"="#d62728")) +
  scale_fill_manual(values=c("BCR-"="#1f77b4", "BCR+"="#d62728")) +
  labs(title    = "Histomics PCA: BCR+ vs BCR- Patients",
       subtitle = paste0("n=", length(common_ids), " patients  |  68% confidence ellipses"),
       x = paste0("PC1 (", pve1, "% var)"),
       y = paste0("PC2 (", pve2, "% var)"),
       color = "BCR Status", fill = "BCR Status") +
  theme_bw(base_size=12) +
  theme(legend.position="right")
ggsave(file.path(out_dir, "PCA_BCR_scatter.pdf"), p_pca, width=7, height=5)
cat("PCA BCR scatter saved.\n")

# ── Spearman correlation ───────────────────────────────────────────────────────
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

sig_fdr05   <- res_df[res_df$adj_pval < 0.05, ]
sig_fdr25   <- res_df[res_df$adj_pval < 0.25 & abs(res_df$rho) > 0.3, ]
exploratory <- res_df[res_df$pval < 0.05 & abs(res_df$rho) > 0.3, ]

cat("Significant (FDR < 0.05):", nrow(sig_fdr05), "\n")
cat("Significant (FDR < 0.25, |rho| > 0.3):", nrow(sig_fdr25), "\n")
cat("Exploratory (p < 0.05, |rho| > 0.3):", nrow(exploratory), "\n\n")

cat("Top hits (FDR < 0.25, |rho| > 0.3):\n")
print(head(sig_fdr25[, c("Gene","PC","rho","pval","adj_pval")], 15), row.names=FALSE)

# ── 1. CSV ─────────────────────────────────────────────────────────────────────
write.csv(sig_fdr25, file.path(out_dir, "Histomics_significant_FDR25_rho03.csv"), row.names=FALSE)
write.csv(exploratory, file.path(out_dir, "Histomics_exploratory_p05_rho03.csv"), row.names=FALSE)

# ── 2. Heatmap: genes x PCs ───────────────────────────────────────────────────
rho_mat <- matrix(NA, nrow=nrow(expr_mat), ncol=n_pcs,
                  dimnames=list(rownames(expr_mat), pc_names))
for (i in seq_len(nrow(res_df)))
  rho_mat[res_df$Gene[i], res_df$PC[i]] <- res_df$rho[i]

pc_labels <- paste0(pc_names, "\n(",
                    round(summary(pca)$importance[2, 1:n_pcs]*100, 1), "%)")

pdf(file.path(out_dir, "Heatmap_Histomics.pdf"), width=10, height=10)
pheatmap(rho_mat,
         color        = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
         breaks       = seq(-1, 1, length.out=101),
         cluster_rows = TRUE, cluster_cols = FALSE,
         labels_col   = pc_labels,
         fontsize_row = 8, fontsize_col = 9,
         main         = "Spearman Rho: Histomics PCs vs 42 BCR DE Genes",
         border_color = NA)
dev.off()

# ── 3. Bubble plot ────────────────────────────────────────────────────────────
plot_df <- if (nrow(sig_fdr25) > 0) sig_fdr25 else exploratory
plot_df <- plot_df %>% arrange(pval) %>% slice_head(n=25)

if (nrow(plot_df) > 0) {
  p <- ggplot(plot_df, aes(x=PC, y=reorder(Gene, abs(rho)),
                            size=abs(rho), color=rho)) +
    geom_point(alpha=0.85) +
    scale_color_gradient2(low="#377eb8", mid="white", high="#e41a1c",
                          midpoint=0, limits=c(-1,1)) +
    scale_size_continuous(range=c(3,9)) +
    labs(title    = "Histomics Patho-Genomic Correlations",
         subtitle = paste0("n=", length(common_ids), " patients | FDR < 0.25, |rho| > 0.3"),
         x="Histomics PC", y="Gene",
         color="Spearman rho", size="|rho|") +
    theme_bw(base_size=11) +
    theme(axis.text.x=element_text(angle=45, hjust=1))
  ggsave(file.path(out_dir, "Bubbleplot_Histomics.pdf"), p,
         width=max(6, n_pcs*0.6+3), height=max(5, nrow(plot_df)*0.35+2))
}

cat("\nDone. Results saved to:", out_dir, "\n")
