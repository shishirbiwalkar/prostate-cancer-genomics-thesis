library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(dplyr)

base_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation"

FDR_PRIMARY    <- 0.10
RHO_EXPLORATORY <- 0.30
PVAL_EXPLORATORY <- 0.05

make_plots <- function(df, label, vis_dir) {
  cat("Generating visualizations:", label, "\n")

  primary    <- df %>% filter(adj_pval < FDR_PRIMARY)
  exploratory <- df %>% filter(pval < PVAL_EXPLORATORY & abs(rho) > RHO_EXPLORATORY)

  cat("  Primary (FDR <", FDR_PRIMARY, "):", nrow(primary), "pairs\n")
  cat("  Exploratory (p <", PVAL_EXPLORATORY, ", |rho| >", RHO_EXPLORATORY, "):", nrow(exploratory), "pairs\n")

  # Save significant results
  write.csv(primary,     file.path(dirname(vis_dir), paste0(label, "_primary_FDR10.csv")),     row.names=FALSE)
  write.csv(exploratory, file.path(dirname(vis_dir), paste0(label, "_exploratory_p05_rho03.csv")), row.names=FALSE)

  # 1. Full correlation heatmap (all 42 genes x 50 features, rho values)
  genes    <- unique(df$Gene)
  features <- paste0("feature_", 0:49)
  rho_mat  <- matrix(NA, nrow=length(genes), ncol=length(features),
                     dimnames=list(genes, features))
  for (i in seq_len(nrow(df))) rho_mat[df$Gene[i], df$Feature[i]] <- df$rho[i]

  pdf(file.path(vis_dir, paste0("Heatmap_Rho_", label, ".pdf")), width=16, height=10)
  pheatmap(rho_mat,
           color        = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
           breaks       = seq(-1, 1, length.out=101),
           cluster_rows = TRUE, cluster_cols = TRUE,
           fontsize_row = 8, fontsize_col = 7,
           main         = paste("Spearman Rho:", label, "Features vs BCR DE Genes"),
           border_color = NA)
  dev.off()

  # 2. Bubble plot — exploratory hits
  if (nrow(exploratory) > 0) {
    top <- exploratory %>% arrange(pval) %>% slice_head(n=40)
    p <- ggplot(top, aes(x=Feature, y=Gene, size=abs(rho), color=rho)) +
      geom_point(alpha=0.85) +
      scale_color_gradient2(low="#377eb8", mid="white", high="#e41a1c",
                            midpoint=0, limits=c(-1,1)) +
      scale_size_continuous(range=c(2,8)) +
      labs(title    = paste("Exploratory Patho-Genomic Correlations:", label),
           subtitle = paste0("Nominal p < 0.05, |rho| > 0.3  (n=44, exploratory)"),
           x="Imaging Feature", y="Gene",
           color="Spearman rho", size="|rho|") +
      theme_bw(base_size=10) +
      theme(axis.text.x=element_text(angle=45, hjust=1, size=7))
    ggsave(file.path(vis_dir, paste0("Bubbleplot_Exploratory_", label, ".pdf")), p,
           width=14, height=max(6, length(unique(top$Gene))*0.45+3))
  }

  # 3. Bar plot — top genes by number of correlated features
  gene_counts <- exploratory %>%
    group_by(Gene) %>%
    summarise(n_features=n(), mean_abs_rho=mean(abs(rho)), .groups="drop") %>%
    arrange(desc(mean_abs_rho))

  if (nrow(gene_counts) > 0) {
    p2 <- ggplot(gene_counts, aes(x=reorder(Gene, mean_abs_rho),
                                   y=mean_abs_rho, fill=n_features)) +
      geom_bar(stat="identity", width=0.7) +
      scale_fill_gradient(low="#c6dbef", high="#084594") +
      coord_flip() +
      labs(title    = paste("Genes with Most Imaging Correlations:", label),
           subtitle = "Mean |rho| across correlated features (p < 0.05, |rho| > 0.3)",
           x=NULL, y="Mean |Spearman rho|", fill="No. features") +
      theme_bw(base_size=11)
    ggsave(file.path(vis_dir, paste0("Barplot_Gene_Correlations_", label, ".pdf")), p2,
           width=8, height=max(4, nrow(gene_counts)*0.35+2))
  }

  # 4. Scatter plot for top 6 gene-feature pairs
  top_pairs <- exploratory %>% arrange(pval) %>% slice_head(n=6)
  if (nrow(top_pairs) > 0) {
    expr_0760 <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                          row.names=1, check.names=FALSE)

    img_file <- if (label=="Gland")
      "/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_gland.csv" else
      "/Users/shishirbiwalkar/Downloads/Thesis/image_features_760_stroma.csv"

    img_raw <- read.csv(img_file)
    df_0760_meta <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/0760 EAU.xlsx")
    link <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Linking_List.xlsx")
    link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
    link_0760 <- link[startsWith(link$`Anonymous ID`, "0760"), ]
    pat_col   <- "Patient_number ( letters for corrosponding institiution )"
    pat_to_mrn  <- setNames(as.character(df_0760_meta$MRN), df_0760_meta[[pat_col]])
    mrn_to_anon <- setNames(link_0760$`Anonymous ID`, as.character(link_0760$`Patient ID`))
    img_raw$MRN <- pat_to_mrn[img_raw$Patient_number]
    img_raw$Anonymous_ID <- mrn_to_anon[img_raw$MRN]
    img_raw <- img_raw[!is.na(img_raw$Anonymous_ID), ]
    rownames(img_raw) <- img_raw$Anonymous_ID

    grid_raw <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GRID march2025.csv",
                         row.names=1, check.names=FALSE)
    cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
    expr_0760_g <- grid_raw[rownames(grid_raw) %in% rownames(expr_0760),
                             colnames(grid_raw) %in% link_0760$`.CEL File`]
    colnames(expr_0760_g) <- cel_to_anon[colnames(expr_0760_g)]

    plots <- list()
    for (i in seq_len(nrow(top_pairs))) {
      gene <- top_pairs$Gene[i]
      feat <- top_pairs$Feature[i]
      common <- intersect(rownames(img_raw), colnames(expr_0760_g))
      scatter_df <- data.frame(
        x = as.numeric(img_raw[common, feat]),
        y = as.numeric(expr_0760_g[gene, common]),
        id = common
      )
      rho_val <- round(cor(scatter_df$x, scatter_df$y, method="spearman"), 3)
      p_val   <- formatC(top_pairs$pval[i], format="e", digits=2)
      plots[[i]] <- ggplot(scatter_df, aes(x=x, y=y)) +
        geom_point(color="#2166ac", size=2, alpha=0.7) +
        geom_smooth(method="lm", se=TRUE, color="#e41a1c", linewidth=0.8) +
        labs(title    = paste0(gene, " vs ", feat),
             subtitle = paste0("rho = ", rho_val, "  p = ", p_val),
             x=paste(feat, "(imaging)"), y=paste(gene, "(expression)")) +
        theme_bw(base_size=10)
    }

    pdf(file.path(vis_dir, paste0("Scatterplots_Top6_", label, ".pdf")), width=12, height=8)
    gridExtra::grid.arrange(grobs=plots, ncol=3)
    dev.off()
  }

  cat("  Plots saved.\n\n")
}

# Load results
gland_res  <- read.csv(file.path(base_dir, "Gland",  "Gland_correlation_full.csv"))
stroma_res <- read.csv(file.path(base_dir, "Stroma", "Stroma_correlation_full.csv"))

make_plots(gland_res,  "Gland",  file.path(base_dir, "Gland",  "Visualizations"))
make_plots(stroma_res, "Stroma", file.path(base_dir, "Stroma", "Visualizations"))

cat("========== VISUALIZATIONS COMPLETE ==========\n")
