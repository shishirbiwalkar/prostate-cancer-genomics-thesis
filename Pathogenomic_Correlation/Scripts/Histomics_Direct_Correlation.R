library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(gridExtra)

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/Histomics"
RHO_CUT <- 0.4

# ── Load and match data ────────────────────────────────────────────────────────
hist    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/histomics_features.csv")
link    <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/Linking_List.xlsx")
df_0760 <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/0760 EAU.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760   <- link[startsWith(link$`Anonymous ID`, "0760"), ]
pat_col     <- "Patient_number ( letters for corrosponding institiution )"
pat_to_mrn  <- setNames(as.character(df_0760$MRN), df_0760[[pat_col]])
mrn_to_anon <- setNames(link_0760$`Anonymous ID`, as.character(link_0760$`Patient ID`))
hist$Anon   <- mrn_to_anon[pat_to_mrn[hist$Patient_number]]
hist        <- hist[!is.na(hist$Anon) & !duplicated(hist$Anon), ]
rownames(hist) <- hist$Anon

grid        <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/GRID march2025.csv",
                        row.names=1, check.names=FALSE)
expr_ref    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/GeneExpression_669Patients.csv",
                        row.names=1, check.names=FALSE)
bcr_genes   <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv")$Gene
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
cols        <- colnames(grid)[colnames(grid) %in% link_0760$`.CEL File`]
expr_0760   <- grid[rownames(grid) %in% rownames(expr_ref), cols]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]
expr_bcr    <- as.matrix(expr_0760[rownames(expr_0760) %in% bcr_genes, ])

feat_cols   <- setdiff(colnames(hist), c("Patient_number","BCR_event","MRN","Anon"))
feat_cols   <- feat_cols[apply(hist[, feat_cols], 2, sd) > 0]
common      <- intersect(rownames(hist), colnames(expr_bcr))
cat("Patients:", length(common), "| Features:", length(feat_cols), "| Genes:", nrow(expr_bcr), "\n")

# ── Run Spearman correlation ───────────────────────────────────────────────────
results <- list()
for (gene in rownames(expr_bcr))
  for (feat in feat_cols) {
    ct <- cor.test(expr_bcr[gene, common], as.numeric(hist[common, feat]),
                   method="spearman", exact=FALSE)
    results[[paste0(gene,"_",feat)]] <- data.frame(Gene=gene, Feature=feat,
                                                    rho=ct$estimate, pval=ct$p.value)
  }
res_df <- do.call(rbind, results)
sig    <- res_df[abs(res_df$rho) >= RHO_CUT, ]
sig    <- sig[order(abs(sig$rho), decreasing=TRUE), ]
sig$Direction <- ifelse(sig$rho > 0, "Positive", "Negative")

cat("Pairs with |rho| >=", RHO_CUT, ":", nrow(sig), "\n\n")

# 1. CSV
write.csv(sig, file.path(out_dir, "Histomics_Direct_rho04.csv"), row.names=FALSE)

# 2. Heatmap: significant genes x features only
sig_genes <- unique(sig$Gene)
sig_feats <- unique(sig$Feature)
rho_mat   <- matrix(0, nrow=length(sig_genes), ncol=length(sig_feats),
                    dimnames=list(sig_genes, sig_feats))
for (i in seq_len(nrow(sig)))
  rho_mat[sig$Gene[i], sig$Feature[i]] <- sig$rho[i]

# Clean feature labels
colnames(rho_mat) <- gsub("\\.", " ", colnames(rho_mat))

pdf(file.path(out_dir, "Heatmap_Direct_rho04.pdf"), width=12, height=8)
pheatmap(rho_mat,
         color        = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
         breaks       = seq(-1, 1, length.out=101),
         cluster_rows = TRUE, cluster_cols = TRUE,
         fontsize_row = 9, fontsize_col = 8,
         main         = paste("Spearman Correlation: BCR Genes vs Histomics Features (|rho| >=", RHO_CUT, ")"),
         border_color = NA)
dev.off()
cat("Heatmap saved.\n")

# 3. Bubble plot: all 39 pairs
sig$Feature_clean <- gsub("\\.", " ", sig$Feature)
p_bubble <- ggplot(sig, aes(x=reorder(Feature_clean, abs(rho)),
                             y=reorder(Gene, abs(rho)),
                             size=abs(rho), color=rho)) +
  geom_point(alpha=0.85) +
  scale_color_gradient2(low="#377eb8", mid="white", high="#e41a1c",
                        midpoint=0, limits=c(-1,1)) +
  scale_size_continuous(range=c(3,9)) +
  labs(title    = "Patho-Genomic Correlations: BCR Genes vs Histomics",
       subtitle = paste0(nrow(sig), " pairs with |rho| >= ", RHO_CUT, "  (n=", length(common), " patients)"),
       x=NULL, y=NULL, color="Spearman rho", size="|rho|") +
  theme_bw(base_size=11) +
  theme(axis.text.x=element_text(angle=55, hjust=1, size=8),
        axis.text.y=element_text(size=9))
ggsave(file.path(out_dir, "Bubbleplot_Direct_rho04.pdf"), p_bubble,
       width=14, height=9)
cat("Bubble plot saved.\n")

# 4. Bar plot: top genes by number of significant feature correlations
gene_summary <- sig %>%
  group_by(Gene) %>%
  summarise(n_features=n(), mean_abs_rho=mean(abs(rho)), .groups="drop") %>%
  arrange(desc(mean_abs_rho))

p_bar <- ggplot(gene_summary, aes(x=reorder(Gene, mean_abs_rho),
                                   y=mean_abs_rho, fill=n_features)) +
  geom_bar(stat="identity", width=0.7) +
  scale_fill_gradient(low="#c6dbef", high="#084594") +
  coord_flip() +
  labs(title    = "BCR Genes: Mean Histomics Correlation Strength",
       subtitle = paste0("Features with |rho| >= ", RHO_CUT),
       x=NULL, y="Mean |Spearman rho|", fill="No. features") +
  theme_bw(base_size=11)
ggsave(file.path(out_dir, "Barplot_Gene_Summary_rho04.pdf"), p_bar,
       width=8, height=6)
cat("Bar plot saved.\n")

# 5. Scatter plots: top 6 pairs coloured by BCR status
top6 <- head(sig, 6)
plots <- list()
bcr_colors <- c("BCR-"="#1f77b4", "BCR+"="#d62728")
for (i in seq_len(nrow(top6))) {
  gene <- top6$Gene[i]
  feat <- top6$Feature[i]
  df_sc <- data.frame(
    x   = as.numeric(hist[common, feat]),
    y   = as.numeric(expr_bcr[gene, common]),
    BCR = factor(ifelse(hist[common, "BCR_event"] == "yes", "BCR+", "BCR-"),
                 levels=c("BCR-", "BCR+"))
  )
  plots[[i]] <- ggplot(df_sc, aes(x=x, y=y, color=BCR)) +
    geom_point(size=2.5, alpha=0.80) +
    geom_smooth(method="lm", se=TRUE, color="grey30", linewidth=0.7, linetype="dashed") +
    scale_color_manual(values=bcr_colors) +
    labs(title    = paste0(gene, " vs\n", gsub("\\.", " ", feat)),
         subtitle = paste0("rho = ", round(top6$rho[i], 3),
                           "  p = ", formatC(top6$pval[i], format="e", digits=2)),
         x="Histomics feature value", y="Gene expression",
         color="BCR") +
    theme_bw(base_size=10) +
    theme(legend.position="bottom", legend.key.size=unit(0.4,"cm"))
}
pdf(file.path(out_dir, "Scatterplots_Top6_rho04.pdf"), width=13, height=9)
grid.arrange(grobs=plots, ncol=3)
dev.off()
cat("Scatter plots saved.\n")

cat("\nAll outputs saved to:", out_dir, "\n")
cat("Files: CSV, Heatmap, Bubble plot, Bar plot, Scatter plots\n")
