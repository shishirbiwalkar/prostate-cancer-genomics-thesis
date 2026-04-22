library(umap)
library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(ggrepel)

# ── Load data ──────────────────────────────────────────────────────────────────
expr <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                 row.names = 1, check.names = FALSE)
meta <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Metadata_669Patients.xlsx")
meta$`Anonymous ID` <- as.character(meta$`Anonymous ID`)
expr <- expr[, meta$`Anonymous ID`]

bcr <- factor(meta$`Rising PSA or Biochemical Recurrence`,
              levels = c(0, 1), labels = c("No BCR", "BCR"))

# 42-gene list (FDR < 0.05, |log2FC| > 0.3)
res     <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_full_results.csv")
sig     <- res[res$adj_pval < 0.05 & abs(res$log2FC) > 0.3, ]
sig     <- sig[order(sig$log2FC, decreasing = TRUE), ]
sig_genes <- sig$Gene
cat("Genes used for visualizations:", length(sig_genes), "\n")

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA"

# ── 1. UMAP ───────────────────────────────────────────────────────────────────
cat("Running UMAP...\n")
expr_sig <- t(as.matrix(expr[sig_genes, ]))  # samples x genes

set.seed(42)
umap_res <- umap(expr_sig, n_neighbors = 15, min_dist = 0.3,
                 metric = "euclidean", n_components = 2)

umap_df <- data.frame(
  UMAP1 = umap_res$layout[, 1],
  UMAP2 = umap_res$layout[, 2],
  BCR   = bcr
)

p_umap <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = BCR)) +
  geom_point(size = 2.5, alpha = 0.8) +
  scale_color_manual(values = c("No BCR" = "#4393c3", "BCR" = "#d6604d")) +
  labs(title    = "UMAP — 669 Patients",
       subtitle = paste0("Based on ", length(sig_genes),
                         " DE genes (FDR<0.05, |log2FC|>0.3)"),
       x = "UMAP 1", y = "UMAP 2", color = "BCR Status") +
  theme_bw(base_size = 13) +
  theme(legend.position = "right")

ggsave(file.path(out_dir, "UMAP_PSA_BCR.pdf"), p_umap, width = 7, height = 6)
cat("UMAP saved.\n")

# ── 2. Heatmap ────────────────────────────────────────────────────────────────
cat("Building heatmap...\n")

mat        <- as.matrix(expr[sig_genes, ])
mat_scaled <- t(scale(t(mat)))
mat_scaled[mat_scaled >  3] <-  3
mat_scaled[mat_scaled < -3] <- -3

# Order samples: BCR patients first, then No BCR
sample_order <- order(meta$`Rising PSA or Biochemical Recurrence`, decreasing = TRUE)
mat_scaled   <- mat_scaled[, sample_order]
bcr_ordered  <- bcr[sample_order]

# Column annotation
ann_col <- data.frame(BCR = bcr_ordered)
rownames(ann_col) <- colnames(mat_scaled)
ann_colors <- list(BCR = c("No BCR" = "#4393c3", "BCR" = "#d6604d"))

pdf(file.path(out_dir, "Heatmap_PSA_BCR.pdf"), width = 14, height = 10)
pheatmap(mat_scaled,
         annotation_col    = ann_col,
         annotation_colors = ann_colors,
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         show_colnames     = FALSE,
         fontsize_row      = 8,
         color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         breaks            = seq(-3, 3, length.out = 101),
         main              = "DE Genes — Rising PSA / BCR  (z-scored, FDR<0.05, |log2FC|>0.3)",
         border_color      = NA)
dev.off()
cat("Heatmap saved.\n")

cat("\nDone. Files saved to:", out_dir, "\n")
