library(fgsea)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(dplyr)

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Pathway_Enrichment"

# ── Load DE results ────────────────────────────────────────────────────────────
res <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_full_results.csv")

# Ranked gene list by t-statistic (best metric for pre-ranked GSEA)
ranked <- setNames(res$t, res$Gene)
ranked <- sort(ranked, decreasing = TRUE)
cat("Ranked gene list:", length(ranked), "genes\n")

# Significant genes for ORA (42 genes)
sig_genes <- res$Gene[res$adj_pval < 0.05 & abs(res$log2FC) > 0.3]
cat("Genes for ORA:", length(sig_genes), "\n\n")

# ── Helper: build fgsea pathway list ──────────────────────────────────────────
get_pathways <- function(category, subcategory = NULL) {
  if (is.null(subcategory)) {
    msigdbr(species = "Homo sapiens", category = category) %>%
      split(x = .$gene_symbol, f = .$gs_name)
  } else {
    msigdbr(species = "Homo sapiens", category = category, subcategory = subcategory) %>%
      split(x = .$gene_symbol, f = .$gs_name)
  }
}

# ── Helper: run fgsea + save + plot ───────────────────────────────────────────
run_fgsea <- function(pathways, ranked, label, min_size = 15, max_size = 500) {
  cat("Running GSEA:", label, "\n")
  set.seed(42)
  res_gsea <- fgsea(pathways   = pathways,
                    stats      = ranked,
                    minSize    = min_size,
                    maxSize    = max_size,
                    nperm      = 10000) %>%
    arrange(pval) %>%
    mutate(direction = ifelse(NES > 0, "Activated", "Suppressed"))

  sig <- res_gsea %>% filter(padj < 0.05)
  cat("  Significant pathways (FDR<0.05):", nrow(sig), "\n")

  # Save full results
  res_out <- res_gsea %>% mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";"))
  write.csv(res_out, file.path(out_dir, paste0(label, "_GSEA_full.csv")), row.names = FALSE)

  # Save significant only
  sig_out <- sig %>% mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";"))
  write.csv(sig_out, file.path(out_dir, paste0(label, "_GSEA_significant.csv")), row.names = FALSE)

  # Dot plot — top 20 pathways
  if (nrow(sig) > 0) {
    top <- res_gsea %>%
      filter(padj < 0.05) %>%
      arrange(pval) %>%
      slice_head(n = 20) %>%
      mutate(pathway = gsub("_", " ", gsub("^HALLMARK_|^KEGG_|^REACTOME_|^GOBP_", "", pathway)),
             pathway = stringr::str_wrap(pathway, 45))

    p <- ggplot(top, aes(x = NES, y = reorder(pathway, NES),
                         color = direction, size = -log10(padj))) +
      geom_point() +
      scale_color_manual(values = c("Activated" = "#e41a1c", "Suppressed" = "#377eb8")) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
      labs(title    = paste("GSEA —", label),
           subtitle = paste0(nrow(sig), " significant pathways (FDR<0.05)"),
           x = "Normalized Enrichment Score (NES)",
           y = NULL, color = "", size = "-log10(FDR)") +
      theme_bw(base_size = 11) +
      theme(axis.text.y = element_text(size = 8))

    ggsave(file.path(out_dir, paste0(label, "_GSEA_dotplot.pdf")), p,
           width = 10, height = max(5, nrow(top) * 0.35 + 2))
  }

  res_gsea
}

# ── Helper: ORA ───────────────────────────────────────────────────────────────
run_ora <- function(pathways, sig_genes, universe, label) {
  cat("Running ORA:", label, "\n")

  pathway_df <- bind_rows(lapply(names(pathways), function(n)
    data.frame(gs_name = n, gene_symbol = pathways[[n]])))

  res_ora <- enricher(gene       = sig_genes,
                      universe   = universe,
                      TERM2GENE  = pathway_df,
                      pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05,
                      qvalueCutoff  = 0.2)

  if (!is.null(res_ora) && nrow(res_ora@result) > 0) {
    sig <- res_ora@result %>% filter(p.adjust < 0.05)
    cat("  Significant pathways (FDR<0.05):", nrow(sig), "\n")
    write.csv(res_ora@result, file.path(out_dir, paste0(label, "_ORA_full.csv")), row.names = FALSE)

    if (nrow(sig) > 0) {
      p <- dotplot(res_ora, showCategory = 20, font.size = 9) +
        labs(title = paste("ORA —", label)) +
        theme_bw(base_size = 11)
      ggsave(file.path(out_dir, paste0(label, "_ORA_dotplot.pdf")), p,
             width = 10, height = 7)
    }
  } else {
    cat("  No significant pathways found.\n")
  }
}

universe <- res$Gene

# ── 1. Hallmark ───────────────────────────────────────────────────────────────
cat("\n===== HALLMARK =====\n")
h_pathways <- get_pathways("H")
run_fgsea(h_pathways, ranked, "Hallmark")
run_ora(h_pathways, sig_genes, universe, "Hallmark")

# ── 2. C2 Reactome ────────────────────────────────────────────────────────────
cat("\n===== C2 REACTOME =====\n")
reactome_pathways <- get_pathways("C2", "CP:REACTOME")
run_fgsea(reactome_pathways, ranked, "Reactome")

# ── 3. C2 KEGG ────────────────────────────────────────────────────────────────
cat("\n===== C2 KEGG =====\n")
kegg_pathways <- get_pathways("C2", "CP:KEGG_LEGACY")
run_fgsea(kegg_pathways, ranked, "KEGG")

# ── 4. C5 GO Biological Process ───────────────────────────────────────────────
cat("\n===== GO BIOLOGICAL PROCESS =====\n")
gobp_pathways <- get_pathways("C5", "GO:BP")
run_fgsea(gobp_pathways, ranked, "GOBP")

# ── 5. C6 Oncogenic signatures ────────────────────────────────────────────────
cat("\n===== C6 ONCOGENIC SIGNATURES =====\n")
c6_pathways <- get_pathways("C6")
run_fgsea(c6_pathways, ranked, "Oncogenic")

cat("\n========== PATHWAY ENRICHMENT COMPLETE ==========\n")
cat("Results saved to:", out_dir, "\n")
