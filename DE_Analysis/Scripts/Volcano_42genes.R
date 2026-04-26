library(ggplot2)
library(ggrepel)
library(dplyr)

# ── Load full DE results (~17k genes) ─────────────────────────────────────────
res <- read.csv(
  "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_full_results.csv"
)

fc_cut  <- 0.3
fdr_cut <- 0.05

# Re-classify with fc_cut = 0.3  (full legend labels, no abbreviations)
res <- res %>%
  mutate(Direction = case_when(
    adj_pval < fdr_cut & log2FC >  fc_cut ~ "Upregulated",
    adj_pval < fdr_cut & log2FC < -fc_cut ~ "Downregulated",
    TRUE ~ "No Significance"
  ))

# Label the 42 significant genes
top_genes <- res %>% filter(Direction != "No Significance") %>% arrange(adj_pval)

n_up   <- sum(res$Direction == "Upregulated")
n_down <- sum(res$Direction == "Downregulated")

# ── Volcano plot ───────────────────────────────────────────────────────────────
p <- ggplot(res, aes(x = log2FC, y = -log10(pval), color = Direction)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_text_repel(
    data          = top_genes,
    aes(label = Gene),
    size          = 3,
    fontface      = "italic",
    max.overlaps  = 40,
    box.padding   = 0.35,
    segment.color = "grey60",
    segment.size  = 0.3,
    show.legend   = FALSE
  ) +
  scale_color_manual(
    values = c(
      "Upregulated"    = "#e41a1c",
      "Downregulated"  = "#377eb8",
      "No Significance" = "grey70"
    )
  ) +
  geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
  labs(
    title    = "Rising PSA or Biochemical Recurrence",
    subtitle = paste0("Upregulated: ", n_up, "  |  Downregulated: ", n_down,
                      "  (FDR < ", fdr_cut, ", |log2FC| > ", fc_cut, ")"),
    x        = "log2 Fold Change",
    y        = "-log10(p-value)",
    color    = ""
  ) +
  theme_bw(base_size = 12)

out_path <- "/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA_BCR/Visualizations/Volcano_42genes.pdf"
ggsave(out_path, p, width = 8, height = 6)
cat("Saved:", out_path, "\n")
cat("Upregulated:", n_up, " | Downregulated:", n_down, "\n")
