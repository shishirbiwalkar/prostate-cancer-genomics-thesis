library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

out_dir   <- "/Users/shishirbiwalkar/Downloads/Thesis/Pathogenomic_Correlation/Histomics"
bcr_genes <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv")$Gene

# ── Helper: make faceted boxplot ──────────────────────────────────────────────
make_boxplot <- function(long_df, cohort_label, n_pos, n_neg) {
  ggplot(long_df, aes(x=BCR, y=Expression, fill=BCR)) +
    geom_boxplot(outlier.shape=NA, width=0.5, alpha=0.7) +
    geom_jitter(aes(color=BCR), width=0.15, size=0.8, alpha=0.5) +
    scale_fill_manual(values=c("BCR-"="#1f77b4", "BCR+"="#d62728")) +
    scale_color_manual(values=c("BCR-"="#1f77b4", "BCR+"="#d62728")) +
    stat_compare_means(method="wilcox.test", label="p.signif",
                       comparisons=list(c("BCR-","BCR+")),
                       size=3, tip.length=0.01) +
    facet_wrap(~Gene, scales="free_y", ncol=7) +
    labs(title    = paste0("42 BCR DE Genes: Expression by BCR Status — ", cohort_label),
         subtitle = paste0("BCR- n=", n_neg, "  |  BCR+ n=", n_pos,
                           "  |  Wilcoxon p: ns >0.05  * <0.05  ** <0.01  *** <0.001"),
         x=NULL, y="Gene Expression") +
    theme_bw(base_size=9) +
    theme(legend.position="bottom",
          strip.text=element_text(size=7, face="bold"),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank())
}

# ── Cohort 1: 669 patients ────────────────────────────────────────────────────
expr_669 <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/GeneExpression_669Patients.csv",
                     row.names=1, check.names=FALSE)
meta_669 <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/Metadata_669Patients.xlsx")
meta_669$BCR <- factor(ifelse(meta_669$`Rising PSA or Biochemical Recurrence` == 1, "BCR+", "BCR-"),
                       levels=c("BCR-","BCR+"))

genes_669  <- intersect(bcr_genes, rownames(expr_669))
expr_sub   <- as.data.frame(t(expr_669[genes_669, meta_669$`Anonymous ID`]))
expr_sub$`Anonymous ID` <- rownames(expr_sub)

long_669 <- expr_sub %>%
  pivot_longer(-`Anonymous ID`, names_to="Gene", values_to="Expression") %>%
  left_join(meta_669[, c("Anonymous ID","BCR")], by="Anonymous ID") %>%
  filter(!is.na(BCR))

n_pos_669 <- sum(meta_669$BCR == "BCR+")
n_neg_669 <- sum(meta_669$BCR == "BCR-")

p669 <- make_boxplot(long_669, "669-Patient Cohort", n_pos_669, n_neg_669)
ggsave(file.path(out_dir, "Boxplots_42genes_669cohort.pdf"), p669,
       width=20, height=18)
cat("669 cohort boxplot saved.\n")

# ── Cohort 2: 0760 patients (44 with histomics) ───────────────────────────────
link      <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/Linking_List.xlsx")
link$`Anonymous ID` <- as.character(link$`Anonymous ID`)
link_0760 <- link[startsWith(link$`Anonymous ID`, "0760"), ]

grid_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/GRID march2025.csv",
                      row.names=1, check.names=FALSE)
expr_ref  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Processed_Data/GeneExpression_669Patients.csv",
                      row.names=1, check.names=FALSE)
cel_to_anon <- setNames(link_0760$`Anonymous ID`, link_0760$`.CEL File`)
cols        <- colnames(grid_raw)[colnames(grid_raw) %in% link_0760$`.CEL File`]
expr_0760   <- grid_raw[rownames(grid_raw) %in% rownames(expr_ref), cols]
colnames(expr_0760) <- cel_to_anon[colnames(expr_0760)]

hist_raw  <- read.csv("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/histomics_features.csv")
df_0760   <- readxl::read_excel("/Users/shishirbiwalkar/Downloads/Thesis/Raw_Data/0760 EAU.xlsx")
pat_col   <- "Patient_number ( letters for corrosponding institiution )"
pat_to_mrn  <- setNames(as.character(df_0760$MRN), df_0760[[pat_col]])
mrn_to_anon <- setNames(link_0760$`Anonymous ID`, as.character(link_0760$`Patient ID`))
hist_raw$Anon <- mrn_to_anon[pat_to_mrn[hist_raw$Patient_number]]
hist_matched  <- hist_raw[!is.na(hist_raw$Anon) & !duplicated(hist_raw$Anon), ]

bcr_df <- data.frame(
  `Anonymous ID` = hist_matched$Anon,
  BCR = factor(ifelse(hist_matched$BCR_event == "yes", "BCR+", "BCR-"),
               levels=c("BCR-","BCR+")),
  check.names=FALSE
)

common_ids <- intersect(bcr_df$`Anonymous ID`, colnames(expr_0760))
genes_0760 <- intersect(bcr_genes, rownames(expr_0760))

expr_sub2 <- as.data.frame(t(expr_0760[genes_0760, common_ids]))
expr_sub2$`Anonymous ID` <- rownames(expr_sub2)

long_0760 <- expr_sub2 %>%
  pivot_longer(-`Anonymous ID`, names_to="Gene", values_to="Expression") %>%
  left_join(bcr_df, by="Anonymous ID") %>%
  filter(!is.na(BCR))

n_pos_0760 <- sum(bcr_df$BCR == "BCR+")
n_neg_0760 <- sum(bcr_df$BCR == "BCR-")

p0760 <- make_boxplot(long_0760, "0760 Cohort (Histomics, n=44)", n_pos_0760, n_neg_0760)
ggsave(file.path(out_dir, "Boxplots_42genes_0760cohort.pdf"), p0760,
       width=20, height=18)
cat("0760 cohort boxplot saved.\n")

cat("\nDone. Saved to:", out_dir, "\n")
