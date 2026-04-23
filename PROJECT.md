# Prostate Cancer BCR Genomics Thesis — Technical Documentation

## Project Overview

Multi-modal analysis of prostate cancer Biochemical Recurrence (BCR) integrating:
- Gene expression from Affymetrix microarrays (PrimeView PR1, Clariom S PY1)
- Clinical outcome data (BCR, surgical pathology variables)
- Pathomics (omiCLIP abstract features, Histomics quantitative features)

**Primary goal:** Identify a gene expression signature associated with BCR, correlate with pathology imaging features, and spatially map expression using foundation models.

**Institution:** Indiana University (IU) — Bahler GRID cohort

---

## Environment

- **Platform:** macOS (local analysis), next phase on IU HPC
- **R version:** 4.5.2
- **Python:** 3.13 (miniconda)
- **Key R packages:** limma, fgsea, msigdbr, ggplot2, pheatmap, umap, dplyr, ggrepel, RColorBrewer
- **Array type:** Affymetrix PrimeView (PR1 prefix) and Clariom S (PY1 prefix)

---

## Data

### Source Files (Raw_Data/)

| File | Description |
|---|---|
| `GRID march2025.csv` | Full gene expression matrix — 46,050 genes x 851 CEL files (RMA-normalized, log2 scale) |
| `850Metadata.xlsx` | Metadata for 850 patients — MRN, Rising PSA/BCR, celfile_name, dv11_score |
| `0760 EAU.xlsx` | Clinical data for 0760 cohort (108 rows) — MRN, Patient_number, surgical pathology |
| `0790.xlsx` | Clinical data for 0790 cohort (112 rows) — MRN |
| `Updated_Unhide_Decipher...xlsx` | Full Decipher GRID clinical data — all 850 patients with 8 clinical variables |
| `histomics_features.csv` | 128 quantitative Histomics features for 47 patients (0760 cohort) — nuclear intensity, texture (Haralick), shape, spatial (Voronoi, Delaunay, MST) |
| `image_features_760_gland.csv` | 50 abstract omiCLIP gland features for 47 patients (0760 cohort) |
| `image_features_760_stroma.csv` | 50 abstract omiCLIP stroma features for 47 patients (0760 cohort) |
| `image_features_760_with_MRN.xlsx` | 50 combined omiCLIP features for 48 patients with MRN |
| `prostate_BCR_genes.txt` | Published BCR gene lists from 6 studies (non-platform-specific) |
| `prostate_BCR_affymetrix_genes.txt` | Published BCR gene lists from 3 Affymetrix-specific studies |

### Processed Files (Processed_Data/)

| File | Description |
|---|---|
| `Linking_List.xlsx` | Patient ID (MRN), Anonymous ID, .CEL File — 778 patients total |
| `Metadata_669Patients.xlsx` | Anonymized metadata for 669 remaining patients — 10 columns |
| `Metadata_Anonymized.xlsx` | Anonymized metadata for all 778 patients |
| `GeneExpression_669Patients.csv` | Filtered gene expression — 17,568 protein-coding genes x 669 patients |

---

## Cohort Structure

| Group | Patients | Anonymous IDs | Notes |
|---|---|---|---|
| 0760 (EAU cohort) | 48 matched | 0760 1 to 0760 48 | Imaging data available |
| 0790 cohort | 61 matched | 0790 1 to 0790 61 | No imaging data |
| Remaining | 669 matched | 1 to 669 | Main analysis cohort |
| **Total** | **778** | | |

**Matching:** Patient_number (0760-XX format) → MRN → Anonymous ID via Linking_List.xlsx

**3 patients unmatched in imaging:** 0760-33 (MRN 78055773), 0760-38 (MRN 75854853) — not in Linking List (no CEL file in 850Metadata)

---

## Data Preprocessing

### Gene Filtering
- **Started with:** 46,050 genes in GRID march2025.csv
- **Step 1 — Remove dot-containing names:** 15,520 removed (Ensembl IDs, clone names)
- **Step 2 — Remove underscore-containing names:** 49 removed (e.g., 5S_rRNA)
- **Step 3 — Remove LOC genes:** 4 removed (uncharacterized provisional symbols)
- **Step 4 — Filter to HGNC protein-coding genes:** retained only genes classified as "gene with protein product" via HGNC REST API
- **Final:** 17,568 protein-coding genes
- **Removed genes log:** Data_Cleaning/Removed_NonCoding_Pseudogenes.txt

### Expression Data
- Already RMA-normalized and log2-scaled (values range -1.97 to 9.1)
- Negative values present — data is mean-centered post-RMA
- No missing values, no zero-variance genes after filtering

---

## Differential Expression Analysis

### Tool: limma (R) with eBayes moderation

### PSA/BCR Analysis (Main — 669 patients)
- **Comparison:** BCR positive (n=26) vs BCR negative (n=643)
- **Cutoffs:** FDR < 0.05, |log2FC| > 0.3
- **Result:** 42 significant genes (21 up, 21 down)
- **Key file:** `DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv`

**Top upregulated in BCR:** RGS1 (FDR=5.46e-27), PDK4, DUSP1, FOS, HSPA1A, EGR1, CXCR4, SGK1
**Top downregulated in BCR:** MSMB, OR51E2, RLN1, CDH1, AGR2, SLC14A1

**Note:** Also saved at stricter cutoff FDR < 0.05, |log2FC| > 0.5 = 10 genes (PSA_genes_FDR05_FC05.txt)

### Other Clinical Variables (669 patients)
- **Cutoffs:** FDR < 0.001, |log2FC| > 0.5

| Variable | Positive n | Significant Genes |
|---|---|---|
| Bladder Neck Invasion | 7 | 35 |
| Lymphovascular Invasion | 9 | 9 |
| Lymph Node Involvement | 14 | 17 |
| Seminal Vesicle Invasion | 26 | 17 |
| Extraprostatic Extension | 59 | 17 |
| Primary Gleason (ordinal) | 513/145/7 | 0 |
| Secondary Gleason (ordinal) | 296/342/27 | 0 |

### Visualizations (per variable)
- Volcano plot, PCA, UMAP, Heatmap (z-scored expression)

---

## Pathway Enrichment Analysis

### Tool: fgsea (pre-ranked GSEA) + msigdbr

**Ranking metric:** limma t-statistic (all 17,568 genes ranked)

**Collections used:**
- H: Hallmark (50 gene sets)
- C2/CP:REACTOME: Reactome pathways
- C2/CP:KEGG_LEGACY: KEGG pathways
- C5/GO:BP: Gene Ontology Biological Process
- C6: Oncogenic signatures

### PSA/BCR Key Findings (Hallmark, 26 significant at FDR < 0.05)

**Activated in BCR:**
- TNFa Signaling via NFkB (NES=2.95) — strongest signal
- Angiogenesis (NES=2.05)
- Epithelial Mesenchymal Transition (NES=2.00)
- Hypoxia (NES=1.79)
- E2F Targets, Apoptosis, IL2/STAT5 Signaling

**Suppressed in BCR:**
- Oxidative Phosphorylation (NES=-2.26)
- Adipogenesis (NES=-1.87)
- DNA Repair (NES=-1.81)
- Protein Secretion, Glycolysis, Androgen Response, Notch Signaling

### Visualizations
- Bar plot, Split bar plot, GSEA enrichment curves (top 4 pathways), dot plots

---

## Comparison with Published BCR Gene Lists

**File:** `DE_Analysis/PSA_BCR/Results/BCR_Genes_Comparison_Report.txt`

**Compared against:**
1. Decipher 22-Gene Genomic Classifier (Erho et al. 2013, Affymetrix Human Exon 1.0 ST)
2. Corradi 5-Gene Signature (Corradi et al. 2021, Custom Affymetrix)
3. MSKCC/Taylor Cohort Genes (Taylor et al. 2010, Affymetrix Human Exon 1.0 ST, GSE21032)

**Result:** 0 direct gene overlaps — our 42-gene signature is novel

**Trending published genes (in our data, below FC cutoff):**
- RHOU (Corradi): rho=0.26, FDR=0.00009 — just below |log2FC| > 0.3
- ANO7 (Decipher): FDR=0.002
- LASP1 (Decipher): FDR=0.019

---

## Pathogenomic Correlation

**Cohort:** 0760 patients (44 matched with both imaging and gene expression)

### omiCLIP Abstract Features (50 features per tissue type)

**Approach:** Spearman correlation with PCA dimensionality reduction (80% variance threshold)

| Analysis | Patients | PCs | Tests | FDR < 0.05 |
|---|---|---|---|---|
| Gland | 44 | 12 | 504 | 0 |
| Stroma | 44 | 9 | 378 | 0 |
| Combined | 45 | 12 | 504 | 1 |

**Key finding:** EIF3C vs PC6 (Combined features) — rho=0.61, FDR=0.005

EIF3C is upregulated in BCR (log2FC=0.55, FDR=3.55e-09) and correlates with a morphological axis in combined gland+stroma features.

### Histomics Features (128 interpretable features)

**Features include:** Intensity (Min, Max, Mean, Std, Skewness, Kurtosis), Gradient (Canny, Mag), Haralick texture (16 features), Size (Area, Perimeter, Axes), Shape (Circularity, Eccentricity, Solidity, Hu Moments, FSD), Spatial (Voronoi, Delaunay, MST, Density neighbors)

**Approach:** Direct Spearman correlation, threshold |rho| >= 0.4 (no FDR — small n=44)

**Result:** 39 significant pairs

**Key patterns:**
- HSPA1A vs Haralick.DifferenceEntropy.Range: rho=-0.55 (strongest)
- FOS vs Haralick.SumVariance.Range: rho=-0.54
- FOS vs Haralick.Contrast.Range: rho=-0.53
- NR4A1 vs Haralick.SumVariance.Range: rho=-0.50
- Dominant pattern: BCR genes negatively correlate with Haralick texture heterogeneity features
- Genes: HSPA1A, FOS, NR4A1, DUSP1, EGR1, PDK4, HSP90AA1, JUN
- PRAC1 uniquely correlates with gradient features (edge characteristics)

**Note on statistics:** With n=44 and FDR correction, nothing survives at FDR < 0.25. Results are exploratory/hypothesis-generating. Larger imaging cohort needed for corrected significance.

---

## File Structure

```
Thesis/
├── Raw_Data/                    Original source files
├── Processed_Data/              Linking List, Metadata, Gene Expression matrix
├── Data_Cleaning/               Gene filtering logs
├── DE_Analysis/
│   ├── Scripts/                 R scripts for all DE analyses
│   ├── PSA_BCR/
│   │   ├── Results/             DE results, gene lists, comparison report
│   │   ├── Visualizations/      Volcano, PCA, UMAP, Heatmap
│   │   └── Pathway_Enrichment/
│   │       ├── Results/         GSEA CSVs (5 collections x full+significant)
│   │       └── Visualizations/  Bar plots, split bar, enrichment curves
│   └── Other_Variables/
│       └── [7 variables]/       Each: Results/, Visualizations/, Pathway_Enrichment/
└── Pathogenomic_Correlation/
    ├── Scripts/                 All R scripts
    ├── omiCLIP_Features/
    │   ├── Gland/               Results + Visualizations
    │   ├── Stroma/              Results + Visualizations
    │   └── Combined/            Results + Visualizations (key: EIF3C finding)
    └── Histomics/
        ├── Results/             39-pair correlation CSV
        └── Visualizations/      Heatmap, Bubble plot, Bar plot, Scatter plots
```

---

## Key Findings Summary

1. **42-gene BCR signature** identified (novel, no overlap with published panels)
2. **Pathway story:** NFkB/TNFa activation + EMT + Hypoxia vs suppressed OxPhos + DNA Repair + Androgen Response
3. **EIF3C** (BCR gene) significantly correlates with combined pathology features (FDR=0.005)
4. **Histomics:** BCR genes (HSPA1A, FOS, NR4A1) negatively correlate with Haralick texture heterogeneity — lower nuclear texture variation associates with higher BCR gene expression

---

## Pending / Next Steps

### 1. Foundation Model Spatial Expression Analysis (IU HPC)

**Goal:** Identify spatial expression of the 42-gene BCR subset on pathology slides using foundation models

**Data needed on HPC:**
- WSIs (Whole Slide Images) for 0760 patients
- `Raw_Data/histomics_features.csv` — patient matching
- `Processed_Data/Linking_List.xlsx` — Anonymous ID mapping
- `DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv` — 42 gene list
- Gene expression for 0760 patients (extract from Raw_Data/GRID march2025.csv using Linking_List)

**Planned approach (omiCLIP):**
- omiCLIP is a multimodal contrastive learning model aligning H&E image patches with gene expression profiles
- Learn joint representation of morphology and transcriptomics
- Predict spatial gene expression patterns from H&E images
- Map 42 BCR genes spatially across tissue

**HPC requirements:**
- GPU access (omiCLIP is GPU-intensive)
- Python environment with PyTorch
- WSI processing libraries (OpenSlide, QuPath outputs)

### 2. 0760 and 0790 Cohort DE Analysis (Validation)
- Extract gene expression for 0760 (48) and 0790 (61) patients from GRID
- Run same DE pipeline (limma, same cutoffs)
- Compare DE genes and pathways with 669-patient findings
- Frame as independent validation cohorts

### 3. Cross-Variable Overlap Analysis
- Venn/UpSet plot of DE genes across BCR, EPE, SVI, LNI
- Identify genes shared across multiple clinical aggressiveness markers

### 4. Survival / Outcome Analysis
- Kaplan-Meier curves splitting patients by expression of top BCR genes (RGS1, EGR1, FOS)
- Log-rank test for BCR-free survival

---

## Important Notes

- **No double dashes (--)** in code, filenames, or outputs (user preference)
- All patient IDs are anonymized — never use MRN in output files
- Expression data is log2 RMA-normalized — no further normalization needed
- Gleason scores show 0 significant DE genes — this is a biological reality, not a filtering issue
- Pathomics results are exploratory due to small n (44 patients) — state clearly in thesis
- 0760 patients are the imaging cohort; 669 patients are the main genomics cohort
