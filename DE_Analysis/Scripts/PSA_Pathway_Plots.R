library(fgsea)
library(msigdbr)
library(ggplot2)
library(ggrepel)
library(dplyr)

out_dir <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Pathway_Enrichment"

# ── Load ranked gene list ──────────────────────────────────────────────────────
res <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA/Rising_PSA_BCR_full_results.csv")
ranked <- setNames(res$t, res$Gene)
ranked <- sort(ranked, decreasing = TRUE)

# Hallmark gene sets
h_pathways <- msigdbr(species = "Homo sapiens", category = "H") %>%
  split(x = .$gene_symbol, f = .$gs_name)

# Load Hallmark GSEA results
gsea_res <- read.csv(file.path(out_dir, "Hallmark_GSEA_full.csv")) %>%
  filter(padj < 0.05) %>%
  mutate(
    pathway_clean = gsub("HALLMARK_", "", pathway),
    pathway_clean = gsub("_", " ", pathway_clean),
    pathway_clean = tools::toTitleCase(tolower(pathway_clean)),
    direction     = ifelse(NES > 0, "Activated", "Suppressed")
  ) %>%
  arrange(NES)

cat("Significant Hallmark pathways:", nrow(gsea_res), "\n")

# ── 1. Bar Plot ────────────────────────────────────────────────────────────────
p_bar <- ggplot(gsea_res, aes(x = NES, y = reorder(pathway_clean, NES), fill = direction)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("Activated" = "#e41a1c", "Suppressed" = "#377eb8")) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_text(aes(label = sprintf("FDR=%.3f", padj),
                x = ifelse(NES > 0, 0.05, -0.05),
                hjust = ifelse(NES > 0, 0, 1)),
            size = 2.8, color = "grey30") +
  labs(title    = "Hallmark Pathway Enrichment — PSA/BCR",
       subtitle = paste0(nrow(gsea_res), " significant pathways (FDR<0.05)"),
       x = "Normalized Enrichment Score (NES)", y = NULL, fill = "") +
  theme_bw(base_size = 11) +
  theme(axis.text.y  = element_text(size = 9),
        legend.position = "top")

ggsave(file.path(out_dir, "Barplot_Hallmark.pdf"), p_bar,
       width = 10, height = nrow(gsea_res) * 0.38 + 2.5)
cat("Bar plot saved.\n")

# ── 5. Split Bar Plot ──────────────────────────────────────────────────────────
top_n   <- 12
top_act <- gsea_res %>% filter(direction == "Activated") %>% arrange(desc(NES)) %>% slice_head(n = top_n)
top_sup <- gsea_res %>% filter(direction == "Suppressed") %>% arrange(NES) %>% slice_head(n = top_n)
split_df <- bind_rows(top_act, top_sup) %>% arrange(NES)

p_split <- ggplot(split_df, aes(x = NES, y = reorder(pathway_clean, NES), fill = direction)) +
  geom_bar(stat = "identity", width = 0.75) +
  scale_fill_manual(values = c("Activated" = "#e41a1c", "Suppressed" = "#377eb8")) +
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +
  annotate("text", x =  0.1, y = Inf, label = "Activated in BCR →",
           hjust = 0, vjust = 1.5, color = "#e41a1c", size = 3.5, fontface = "bold") +
  annotate("text", x = -0.1, y = Inf, label = "← Suppressed in BCR",
           hjust = 1, vjust = 1.5, color = "#377eb8", size = 3.5, fontface = "bold") +
  labs(title    = "Top Hallmark Pathways — PSA/BCR (Split View)",
       subtitle = paste0("Top ", top_n, " activated vs suppressed"),
       x = "Normalized Enrichment Score (NES)", y = NULL, fill = "") +
  theme_bw(base_size = 11) +
  theme(axis.text.y     = element_text(size = 9),
        legend.position = "none")

ggsave(file.path(out_dir, "SplitBarplot_Hallmark.pdf"), p_split,
       width = 11, height = nrow(split_df) * 0.38 + 2.5)
cat("Split bar plot saved.\n")

# ── 4. GSEA Enrichment Curves — Top pathways ──────────────────────────────────
# Pick top 4 most biologically interesting
top_paths <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_ANDROGEN_RESPONSE",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
)

# Re-run fgsea to get enrichment object for plotEnrichment
set.seed(42)
gsea_full <- fgsea(pathways = h_pathways, stats = ranked,
                   minSize = 15, maxSize = 500, nperm = 10000)

pdf(file.path(out_dir, "GSEA_EnrichmentCurves_Top4.pdf"), width = 10, height = 8)
par(mfrow = c(2, 2))
for (path in top_paths) {
  clean_name <- gsub("_", " ", gsub("HALLMARK_", "", path))
  nes_val    <- round(gsea_full$NES[gsea_full$pathway == path], 3)
  fdr_val    <- round(gsea_full$padj[gsea_full$pathway == path], 4)
  p <- plotEnrichment(h_pathways[[path]], ranked) +
    labs(title    = tools::toTitleCase(tolower(clean_name)),
         subtitle = paste0("NES = ", nes_val, "  |  FDR = ", fdr_val)) +
    theme_bw(base_size = 10)
  print(p)
}
dev.off()
cat("GSEA enrichment curves saved.\n")

cat("\nAll plots saved to:", out_dir, "\n")
