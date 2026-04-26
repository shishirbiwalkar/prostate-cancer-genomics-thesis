library(ggplot2)
library(gridExtra)

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/omiCLIP_Features/Combined/Visualizations"

# ── Patient ID mapping ─────────────────────────────────────────────────────────
link      <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/Linking_List.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760 <- link[startsWith(link$`Anonymous ID`, "0760"), ]
mrn_to_anon <- setNames(link_0760$`Anonymous ID`,
                        as.character(link_0760$`Patient ID`))

# ── Load combined imaging features ────────────────────────────────────────────
combined_raw <- readxl::read_excel(
  "/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/image_features_760_with_MRN.xlsx"
)
combined_raw$Anonymous_ID <- mrn_to_anon[
  gsub("\\.0$", "", as.character(combined_raw$MRN))
]
combined_df <- as.data.frame(combined_raw[!is.na(combined_raw$Anonymous_ID), ])
rownames(combined_df) <- combined_df$Anonymous_ID

# ── Load gene expression (0760 patients, 42 BCR genes) ────────────────────────
grid_raw    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/GRID march2025.csv",
                        row.names = 1, check.names = FALSE)
expr_669    <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/GeneExpression_669Patients.csv",
                        row.names = 1, check.names = FALSE)
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
expr_0760   <- grid_raw[rownames(grid_raw) %in% rownames(expr_669),
                         colnames(grid_raw) %in% link_0760$`.CEL File`]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]

bcr_genes <- read.csv(
  "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv"
)$Gene
expr_bcr  <- as.matrix(expr_0760[intersect(bcr_genes, rownames(expr_0760)), ])

# ── Common patients ────────────────────────────────────────────────────────────
common <- intersect(rownames(combined_df), colnames(expr_bcr))
cat("Common patients:", length(common), "\n")

# ── Top 6 pairs from exploratory results ──────────────────────────────────────
top6 <- read.csv(
  "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/omiCLIP_Features/Combined/Results/Combined_exploratory_p05_rho03.csv"
)
top6 <- head(top6, 6)

# ── Scatter plots ─────────────────────────────────────────────────────────────
plots <- list()
for (i in seq_len(nrow(top6))) {
  gene <- top6$Gene[i]
  feat <- top6$Feature[i]
  df_sc <- data.frame(
    x = as.numeric(combined_df[common, feat]),
    y = as.numeric(expr_bcr[gene, common])
  )
  plots[[i]] <- ggplot(df_sc, aes(x = x, y = y)) +
    geom_point(color = "#2166ac", size = 2.5, alpha = 0.75) +
    geom_smooth(method = "lm", se = TRUE, color = "#e41a1c", linewidth = 0.8) +
    labs(
      title    = paste0(gene, " vs\n", gsub("_", " ", feat)),
      subtitle = paste0("rho = ", round(top6$rho[i], 3),
                        "  p = ", formatC(top6$pval[i], format = "e", digits = 2)),
      x = "omiCLIP feature value",
      y = "Gene expression"
    ) +
    theme_bw(base_size = 10)
}

pdf(file.path(out_dir, "Scatterplots_Top6_Combined.pdf"), width = 13, height = 9)
grid.arrange(grobs = plots, ncol = 3)
dev.off()

cat("Saved:", file.path(out_dir, "Scatterplots_Top6_Combined.pdf"), "\n")
cat("Top 6 pairs plotted:\n")
print(top6[, c("Gene", "Feature", "rho", "pval")], row.names = FALSE)
