library(limma)
library(fgsea)
library(msigdbr)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(umap)
library(pheatmap)
library(RColorBrewer)

base_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis"
FDR_CUT  <- 0.001
FC_CUT   <- 0.5

expr <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/GeneExpression_669Patients.csv",
                 row.names = 1, check.names = FALSE)
meta <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Metadata_669Patients.xlsx")
meta$`Anonymous ID` <- as.character(meta$`Anonymous ID`)
expr <- expr[, meta$`Anonymous ID`]

cat("Loading MSigDB gene sets...\n")
h_pathways     <- msigdbr(species="Homo sapiens", category="H") %>% split(x=.$gene_symbol, f=.$gs_name)
reactome_paths <- msigdbr(species="Homo sapiens", category="C2", subcategory="CP:REACTOME") %>% split(x=.$gene_symbol, f=.$gs_name)
kegg_paths     <- msigdbr(species="Homo sapiens", category="C2", subcategory="CP:KEGG_LEGACY") %>% split(x=.$gene_symbol, f=.$gs_name)
gobp_paths     <- msigdbr(species="Homo sapiens", category="C5", subcategory="GO:BP") %>% split(x=.$gene_symbol, f=.$gs_name)
c6_paths       <- msigdbr(species="Homo sapiens", category="C6") %>% split(x=.$gene_symbol, f=.$gs_name)

variables <- list(
  list(name="Bladder Neck Invasion",    folder="Bladder_Neck_Invasion",    type="binary"),
  list(name="Lymphovascular Invasion",  folder="Lymphovascular_Invasion",  type="binary"),
  list(name="Lymph Node Involvement",   folder="Lymph_Node_Involvement",   type="binary"),
  list(name="Seminal Vesicle Invasion", folder="Seminal_Vesicle_Invasion", type="binary"),
  list(name="Extraprostatic Extension", folder="Extraprostatic_Extension", type="binary"),
  list(name="Sample Primary Gleason",   folder="Primary_Gleason",          type="ordinal"),
  list(name="Sample Secondary Gleason", folder="Secondary_Gleason",        type="ordinal")
)

run_limma_binary <- function(expr_mat, group_vec) {
  keep <- !is.na(group_vec)
  mat  <- as.matrix(expr_mat[, keep])
  grp  <- factor(group_vec[keep])
  fit  <- eBayes(lmFit(mat, model.matrix(~ grp)))
  topTable(fit, coef=2, number=Inf, sort.by="P") %>%
    tibble::rownames_to_column("Gene") %>%
    rename(log2FC=logFC, pval=P.Value, adj_pval=adj.P.Val)
}

run_limma_ordinal <- function(expr_mat, score_vec) {
  keep  <- !is.na(score_vec)
  mat   <- as.matrix(expr_mat[, keep])
  score <- as.numeric(score_vec[keep])
  fit   <- eBayes(lmFit(mat, model.matrix(~ score)))
  topTable(fit, coef=2, number=Inf, sort.by="P") %>%
    tibble::rownames_to_column("Gene") %>%
    rename(log2FC=logFC, pval=P.Value, adj_pval=adj.P.Val)
}

make_volcano <- function(res, title, vis_dir) {
  res <- res %>% mutate(sig=case_when(
    adj_pval < FDR_CUT & log2FC >  FC_CUT ~ "Up",
    adj_pval < FDR_CUT & log2FC < -FC_CUT ~ "Down",
    TRUE ~ "NS"))
  top <- res %>% filter(sig != "NS") %>% arrange(adj_pval) %>% slice_head(n=20)
  p <- ggplot(res, aes(x=log2FC, y=-log10(pval), color=sig)) +
    geom_point(alpha=0.5, size=1) +
    geom_text_repel(data=top, aes(label=Gene), size=3, max.overlaps=30) +
    scale_color_manual(values=c(Up="#e41a1c", Down="#377eb8", NS="grey70")) +
    geom_vline(xintercept=c(-FC_CUT, FC_CUT), linetype="dashed", linewidth=0.4) +
    geom_hline(yintercept=-log10(0.05), linetype="dashed", linewidth=0.4) +
    labs(title    = title,
         subtitle = paste0("Up: ", sum(res$sig=="Up"), "  Down: ", sum(res$sig=="Down"),
                           "  (FDR < ", FDR_CUT, ", |log2FC| > ", FC_CUT, ")"),
         x="log2 Fold Change", y="-log10(p-value)", color="") +
    theme_bw(base_size=12)
  ggsave(file.path(vis_dir, paste0("Volcano_", gsub("[ /]","_",title), ".pdf")), p, width=8, height=6)
}

make_pca_umap <- function(expr_mat, group_vec, sig_genes, label, vis_dir) {
  keep  <- !is.na(group_vec)
  mat   <- t(as.matrix(expr_mat[sig_genes, keep]))
  grp   <- factor(group_vec[keep], levels=sort(unique(group_vec[keep])))
  colors <- c("#4393c3","#d6604d","#4daf4a","#984ea3","#ff7f00")

  pca     <- prcomp(mat, scale.=TRUE)
  var_exp <- round(summary(pca)$importance[2,1:2]*100, 1)
  pca_df  <- data.frame(PC1=pca$x[,1], PC2=pca$x[,2], Group=grp)

  p_pca <- ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
    geom_point(size=2.5, alpha=0.8) +
    stat_ellipse(aes(group=Group), linetype="dashed", linewidth=0.6) +
    scale_color_manual(values=setNames(colors[seq_along(levels(grp))], levels(grp))) +
    labs(title    = paste("PCA:", label),
         subtitle = paste0(length(sig_genes), " genes used"),
         x = paste0("PC1 (", var_exp[1], "%)"),
         y = paste0("PC2 (", var_exp[2], "%)"),
         color = "") +
    theme_bw(base_size=12)
  ggsave(file.path(vis_dir, paste0("PCA_", gsub("[ /]","_",label), ".pdf")), p_pca, width=7, height=6)

  set.seed(42)
  umap_res <- umap(mat, n_neighbors=15, min_dist=0.3, metric="euclidean", n_components=2)
  umap_df  <- data.frame(UMAP1=umap_res$layout[,1], UMAP2=umap_res$layout[,2], Group=grp)

  p_umap <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2, color=Group)) +
    geom_point(size=2.5, alpha=0.8) +
    scale_color_manual(values=setNames(colors[seq_along(levels(grp))], levels(grp))) +
    labs(title    = paste("UMAP:", label),
         subtitle = paste0(length(sig_genes), " genes used"),
         x="UMAP 1", y="UMAP 2", color="") +
    theme_bw(base_size=12)
  ggsave(file.path(vis_dir, paste0("UMAP_", gsub("[ /]","_",label), ".pdf")), p_umap, width=7, height=6)
}

make_heatmap <- function(expr_mat, group_vec, sig_genes, label, vis_dir) {
  keep       <- !is.na(group_vec)
  mat        <- as.matrix(expr_mat[sig_genes, keep])
  mat_scaled <- t(scale(t(mat)))
  mat_scaled[mat_scaled >  3] <-  3
  mat_scaled[mat_scaled < -3] <- -3
  grp <- factor(group_vec[keep], levels=sort(unique(group_vec[keep])))
  ord <- order(as.numeric(grp))
  mat_scaled <- mat_scaled[, ord]
  ann_col    <- data.frame(Group=grp[ord])
  rownames(ann_col) <- colnames(mat_scaled)
  pdf(file.path(vis_dir, paste0("Heatmap_", gsub("[ /]","_",label), ".pdf")),
      width=14, height=max(6, length(sig_genes)*0.25+3))
  pheatmap(mat_scaled, annotation_col=ann_col,
           cluster_rows=TRUE, cluster_cols=FALSE,
           show_colnames=FALSE, fontsize_row=7,
           color=colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
           breaks=seq(-3, 3, length.out=101),
           main=paste("DE Genes:", label, "(z-scored)"),
           border_color=NA)
  dev.off()
}

run_pathway_enrichment <- function(res, label, pe_dir) {
  ranked    <- setNames(res$t, res$Gene)
  ranked    <- sort(ranked, decreasing=TRUE)
  vis_dir   <- file.path(pe_dir, "Visualizations")

  run_one <- function(pathways, coll_name) {
    set.seed(42)
    r <- fgsea(pathways=pathways, stats=ranked, minSize=15, maxSize=500, nperm=10000) %>%
      arrange(pval) %>%
      mutate(direction=ifelse(NES > 0, "Activated", "Suppressed"))
    sig <- r %>% filter(padj < 0.05)
    cat("  ", coll_name, "significant:", nrow(sig), "\n")
    out <- r %>% mutate(leadingEdge=sapply(leadingEdge, paste, collapse=";"))
    write.csv(out, file.path(pe_dir, paste0(coll_name, "_GSEA_full.csv")), row.names=FALSE)
    if (nrow(sig) > 0) {
      sig_out <- sig %>% mutate(leadingEdge=sapply(leadingEdge, paste, collapse=";"))
      write.csv(sig_out, file.path(pe_dir, paste0(coll_name, "_GSEA_significant.csv")), row.names=FALSE)
      top <- sig %>% arrange(pval) %>% slice_head(n=20) %>%
        mutate(pathway=gsub("_"," ", gsub("^HALLMARK_|^KEGG_|^REACTOME_|^GOBP_","", pathway)),
               pathway=stringr::str_wrap(pathway, 45))
      p <- ggplot(top, aes(x=NES, y=reorder(pathway, NES), fill=direction)) +
        geom_bar(stat="identity", width=0.7) +
        scale_fill_manual(values=c(Activated="#e41a1c", Suppressed="#377eb8")) +
        geom_vline(xintercept=0, linewidth=0.4) +
        labs(title    = paste(coll_name, ":", label),
             subtitle = paste0(nrow(sig), " significant pathways (FDR < 0.05)"),
             x="NES", y=NULL, fill="") +
        theme_bw(base_size=10) +
        theme(axis.text.y=element_text(size=8))
      ggsave(file.path(vis_dir, paste0("Barplot_", coll_name, ".pdf")), p,
             width=10, height=max(5, nrow(top)*0.38+2.5))
    }
  }

  run_one(h_pathways,     "Hallmark")
  run_one(reactome_paths, "Reactome")
  run_one(kegg_paths,     "KEGG")
  run_one(gobp_paths,     "GOBP")
  run_one(c6_paths,       "Oncogenic")
}

for (v in variables) {
  cat("\n========== ", v$name, " ==========\n")
  var_dir <- file.path(base_dir, v$folder)
  vis_dir <- file.path(var_dir, "Visualizations")
  pe_dir  <- file.path(var_dir, "Pathway_Enrichment")

  group_vec <- meta[[v$name]]

  if (v$type == "binary") {
    res <- run_limma_binary(expr, group_vec)
  } else {
    res <- run_limma_ordinal(expr, group_vec)
  }

  write.csv(res, file.path(var_dir, paste0(gsub("[ /]","_",v$name), "_full_results.csv")), row.names=FALSE)
  sig <- res %>% filter(adj_pval < FDR_CUT & abs(log2FC) > FC_CUT)
  write.csv(sig, file.path(var_dir, paste0(gsub("[ /]","_",v$name), "_significant.csv")), row.names=FALSE)
  cat("Significant genes:", nrow(sig), "\n")

  viz_genes <- if (nrow(sig) >= 10) sig$Gene else head(res$Gene, 50)
  cat("Genes used for visualization:", length(viz_genes), "\n")

  make_volcano(res, v$name, vis_dir)
  make_pca_umap(expr, group_vec, viz_genes, v$name, vis_dir)
  make_heatmap(expr, group_vec, viz_genes, v$name, vis_dir)

  cat("Running pathway enrichment...\n")
  run_pathway_enrichment(res, v$name, pe_dir)

  cat(v$name, "DONE\n")
}

cat("\n========== ALL VARIABLES COMPLETE ==========\n")
