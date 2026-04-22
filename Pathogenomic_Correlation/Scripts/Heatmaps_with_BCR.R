library(pheatmap)
library(RColorBrewer)
library(dplyr)

base_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation"

# ── Build patient mapping ──────────────────────────────────────────────────────
df_0760  <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/0760 EAU.xlsx")
link     <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Linking_List.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760 <- link[startsWith(link$`Anonymous ID`, "0760"), ]

pat_col     <- "Patient_number ( letters for corrosponding institiution )"
bcr_col     <- "Biochemical recurrence (PSA >0.2 ng/ml) post surgery"

pat_to_mrn  <- setNames(as.character(df_0760$MRN), df_0760[[pat_col]])
mrn_to_anon <- setNames(link_0760$`Anonymous ID`, as.character(link_0760$`Patient ID`))

# BCR status: Patient_number -> Anonymous ID -> BCR
pat_to_bcr  <- setNames(df_0760[[bcr_col]], df_0760[[pat_col]])

# ── Load imaging features ──────────────────────────────────────────────────────
load_img <- function(path, prefix = "") {
  df <- read.csv(path)
  df$MRN          <- pat_to_mrn[df$Patient_number]
  df$Anonymous_ID <- mrn_to_anon[df$MRN]
  df$BCR          <- pat_to_bcr[df$Patient_number]
  df <- df[!is.na(df$Anonymous_ID), ]
  rownames(df) <- df$Anonymous_ID
  feat_cols <- paste0("feature_", 0:49)
  if (nchar(prefix) > 0)
    colnames(df)[colnames(df) %in% feat_cols] <- paste0(prefix, feat_cols)
  df
}

gland_df  <- load_img("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_gland.csv",  "G_")
stroma_df <- load_img("/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_stroma.csv", "S_")

# ── Load gene expression for 0760 ─────────────────────────────────────────────
grid_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GRID march2025.csv",
                      row.names=1, check.names=FALSE)
expr_669  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                      row.names=1, check.names=FALSE)
prot_genes <- rownames(expr_669)

cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
expr_0760   <- grid_raw[rownames(grid_raw) %in% prot_genes,
                         colnames(grid_raw) %in% link_0760$`.CEL File`]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]

bcr_genes <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_42genes.csv")$Gene
expr_bcr  <- as.matrix(expr_0760[intersect(bcr_genes, rownames(expr_0760)), ])

# ── Heatmap function: genes x patients with BCR annotation ────────────────────
make_corr_heatmap <- function(img_df, feat_prefix, label, vis_dir) {
  feat_cols  <- grep(feat_prefix, colnames(img_df), value=TRUE)
  common_ids <- intersect(rownames(img_df), colnames(expr_bcr))
  cat(label, "- patients:", length(common_ids), "\n")

  img_mat  <- as.matrix(img_df[common_ids, feat_cols])
  expr_mat <- expr_bcr[, common_ids]

  # BCR annotation
  bcr_status <- img_df[common_ids, "BCR"]
  ann_col    <- data.frame(BCR=factor(bcr_status, levels=c("no","yes"),
                                       labels=c("No BCR","BCR")))
  rownames(ann_col) <- common_ids
  ann_colors <- list(BCR=c("No BCR"="#4393c3", "BCR"="#d6604d"))

  # Heatmap 1: Gene expression (42 genes x patients) with BCR annotation
  expr_scaled <- t(scale(t(expr_mat)))
  expr_scaled[expr_scaled >  3] <-  3
  expr_scaled[expr_scaled < -3] <- -3

  pdf(file.path(vis_dir, paste0("Heatmap_GeneExpr_BCR_", label, ".pdf")), width=14, height=10)
  pheatmap(expr_scaled,
           annotation_col    = ann_col,
           annotation_colors = ann_colors,
           color             = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
           breaks            = seq(-3, 3, length.out=101),
           cluster_rows      = TRUE, cluster_cols      = TRUE,
           show_colnames     = FALSE,
           fontsize_row      = 8,
           main              = paste("BCR DE Genes Expression:", label, "Cohort (z-scored)"),
           border_color      = NA)
  dev.off()

  # Heatmap 2: Imaging features (50 features x patients) with BCR annotation
  img_scaled <- t(scale(img_mat))
  img_scaled[img_scaled >  3] <-  3
  img_scaled[img_scaled < -3] <- -3
  ann_col2 <- ann_col
  rownames(ann_col2) <- colnames(img_scaled)

  pdf(file.path(vis_dir, paste0("Heatmap_ImagingFeatures_BCR_", label, ".pdf")), width=14, height=10)
  pheatmap(img_scaled,
           annotation_col    = ann_col2,
           annotation_colors = ann_colors,
           color             = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
           breaks            = seq(-3, 3, length.out=101),
           cluster_rows      = TRUE, cluster_cols      = TRUE,
           show_colnames     = FALSE,
           fontsize_row      = 7,
           main              = paste("Imaging Features:", label, "Cohort (z-scored)"),
           border_color      = NA)
  dev.off()

  # Rho matrix saved as CSV
  rho_mat <- matrix(NA, nrow=nrow(expr_mat), ncol=length(feat_cols),
                    dimnames=list(rownames(expr_mat), feat_cols))
  for (gene in rownames(expr_mat))
    for (feat in feat_cols)
      rho_mat[gene, feat] <- cor(as.numeric(expr_mat[gene,]),
                                  as.numeric(img_mat[, feat]),
                                  method="spearman")
  write.csv(as.data.frame(rho_mat),
            file.path(dirname(vis_dir), paste0(label, "_rho_matrix.csv")))

  cat(label, "heatmaps saved.\n\n")
}

# ── Run for Gland, Stroma, Combined ───────────────────────────────────────────
make_corr_heatmap(gland_df,  "G_",  "Gland",
                  file.path(base_dir, "Gland",  "Visualizations"))

make_corr_heatmap(stroma_df, "S_",  "Stroma",
                  file.path(base_dir, "Stroma", "Visualizations"))

# Combined: merge gland and stroma features side by side
common_both <- intersect(rownames(gland_df), rownames(stroma_df))
combined_df <- cbind(gland_df[common_both, ],
                     stroma_df[common_both, grep("S_feature", colnames(stroma_df))])

make_corr_heatmap(combined_df, "feature",
                  "Combined",
                  file.path(base_dir, "Combined", "Visualizations"))

cat("========== ALL HEATMAPS WITH BCR LABELS COMPLETE ==========\n")
