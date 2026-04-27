import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

# ── Load data ──────────────────────────────────────────────────────────────────
BASE = "/Users/shishirbiwalkar/Downloads/Thesis"

hist    = pd.read_csv(f"{BASE}/Raw_Data/histomics_features.csv")
df_0760 = pd.read_excel(f"{BASE}/Raw_Data/0760 EAU.xlsx")
link    = pd.read_excel(f"{BASE}/Processed_Data/Linking_List.xlsx")
grid    = pd.read_csv(f"{BASE}/Raw_Data/GRID march2025.csv", index_col=0)
ge_ref  = pd.read_csv(f"{BASE}/Processed_Data/GeneExpression_669Patients.csv", index_col=0)
bcr_genes = pd.read_csv(f"{BASE}/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv")['Gene'].tolist()
sig_df  = pd.read_csv(f"{BASE}/Pathogenomic_Correlation/Histomics/Results/Histomics_Direct_rho04.csv")

# ── Patient mapping ────────────────────────────────────────────────────────────
pat_col    = 'Patient_number ( letters for corrosponding institiution )'
pat_to_mrn = dict(zip(df_0760[pat_col].astype(str), df_0760['MRN'].astype(str)))
link_0760  = link[link['Anonymous ID'].astype(str).str.startswith('0760')]
mrn_to_anon = dict(zip(link_0760['Patient ID'].astype(str), link_0760['Anonymous ID'].astype(str)))
cel_to_anon = dict(zip(link_0760['.CEL File'].astype(str), link_0760['Anonymous ID'].astype(str)))

hist['Anon'] = hist['Patient_number'].map(pat_to_mrn).map(mrn_to_anon)
hist = hist.dropna(subset=['Anon']).drop_duplicates(subset='Anon')
hist.index = hist['Anon']

cols_in_link = [c for c in grid.columns if c in link_0760['.CEL File'].values]
expr_0760 = grid.loc[grid.index.isin(ge_ref.index), cols_in_link].copy()
expr_0760.columns = [cel_to_anon.get(c, c) for c in expr_0760.columns]
expr_bcr = expr_0760.loc[expr_0760.index.isin(bcr_genes)]

common = sorted(set(hist.index) & set(expr_bcr.columns))
print(f"Patients: {len(common)} | Genes: {len(expr_bcr)} | Features: {hist.shape[1]}")

# ── Top 6 gene-feature pairs (already ranked by |rho| in results CSV) ─────────
top6 = sig_df.head(6).reset_index(drop=True)

# ── Top 6 unique genes ─────────────────────────────────────────────────────────
best_gene_idx = sig_df.groupby('Gene')['rho'].apply(lambda x: x.abs().idxmax())
top6_genes = (sig_df.loc[best_gene_idx]
              .sort_values('rho', key=abs, ascending=False)
              .head(6).reset_index(drop=True))

# ── Top 6 unique features ──────────────────────────────────────────────────────
best_feat_idx = sig_df.groupby('Feature')['rho'].apply(lambda x: x.abs().idxmax())
top6_feats = (sig_df.loc[best_feat_idx]
              .sort_values('rho', key=abs, ascending=False)
              .head(6).reset_index(drop=True))

print("\nTop 6 Unique Genes:")
for _, r in top6_genes.iterrows():
    print(f"  {r['Gene']:12s}  rho={r['rho']:+.3f}  feat={r['Feature']}")

print("\nTop 6 Unique Features:")
for _, r in top6_feats.iterrows():
    print(f"  {r['Feature']:45s}  rho={r['rho']:+.3f}  gene={r['Gene']}")

# ── Scatterplots: top 6 pairs ──────────────────────────────────────────────────
fig = plt.figure(figsize=(15, 10))
fig.suptitle("Histomics–Gene Expression Correlations: Top 6 Pairs\n(Spearman, |ρ| ≥ 0.40)",
             fontsize=14, fontweight='bold', y=0.98)

axes = [fig.add_subplot(2, 3, i+1) for i in range(6)]
colors = ['#2166ac', '#4dac26', '#d01c8b', '#f1a340', '#762a83', '#1b7837']

for i, (ax, color) in enumerate(zip(axes, colors)):
    gene = top6.loc[i, 'Gene']
    feat = top6.loc[i, 'Feature']
    rho  = top6.loc[i, 'rho']
    pval = top6.loc[i, 'pval']

    x = hist.loc[common, feat].astype(float).values
    y = expr_bcr.loc[gene, common].astype(float).values

    ax.scatter(x, y, color=color, s=45, alpha=0.75, edgecolors='white', linewidth=0.4)

    # Regression line
    m, b, _, _, _ = stats.linregress(x, y)
    x_line = np.linspace(x.min(), x.max(), 100)
    ax.plot(x_line, m * x_line + b, color='#e41a1c', linewidth=1.8, alpha=0.9)

    # Labels
    feat_clean = feat.replace('.', ' ')
    ax.set_title(f"{gene}\nvs {feat_clean}", fontsize=9.5, fontweight='bold', pad=6)
    p_str = f"p = {pval:.2e}" if pval < 0.001 else f"p = {pval:.4f}"
    ax.set_xlabel(feat_clean, fontsize=8)
    ax.set_ylabel("Gene expression (log₂)", fontsize=8)
    ax.annotate(f"ρ = {rho:+.3f}\n{p_str}\nn = {len(common)}",
                xy=(0.05, 0.95), xycoords='axes fraction',
                ha='left', va='top', fontsize=8.5,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8))
    ax.tick_params(labelsize=7)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

plt.tight_layout(rect=[0, 0, 1, 0.96])
out_scatter = f"{BASE}/Pathogenomic_Correlation/Histomics/Visualizations/Top6_Scatterplots.png"
plt.savefig(out_scatter, dpi=150, bbox_inches='tight')
plt.close()
print(f"\nScatterplot saved: {out_scatter}")

# ── Summary tables ─────────────────────────────────────────────────────────────
fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 5))
fig2.suptitle("Histomics Correlation Summary  (|ρ| ≥ 0.40)", fontsize=13, fontweight='bold')

# Table 1: Top 6 genes
gene_tbl = top6_genes[['Gene', 'rho', 'pval', 'Feature']].copy()
gene_tbl['rho'] = gene_tbl['rho'].map(lambda v: f"{v:+.3f}")
gene_tbl['pval'] = gene_tbl['pval'].map(lambda v: f"{v:.2e}")
gene_tbl['Feature'] = gene_tbl['Feature'].str.replace('.', ' ', regex=False)
gene_tbl.columns = ['Gene', 'Best ρ', 'p-value', 'Best Feature']
gene_tbl.insert(0, 'Rank', range(1, 7))

ax1.axis('off')
t1 = ax1.table(cellText=gene_tbl.values, colLabels=gene_tbl.columns,
               loc='center', cellLoc='center')
t1.auto_set_font_size(False)
t1.set_fontsize(9)
t1.scale(1.3, 2.0)
for j in range(len(gene_tbl.columns)):
    t1[0, j].set_facecolor('#084594')
    t1[0, j].set_text_props(color='white', fontweight='bold')
for i in range(1, 7):
    bg = '#deebf7' if i % 2 == 0 else 'white'
    for j in range(len(gene_tbl.columns)):
        t1[i, j].set_facecolor(bg)
ax1.set_title("Top 6 Genes", fontsize=11, fontweight='bold', pad=12)

# Table 2: Top 6 features
feat_tbl = top6_feats[['Feature', 'rho', 'pval', 'Gene']].copy()
feat_tbl['rho'] = feat_tbl['rho'].map(lambda v: f"{v:+.3f}")
feat_tbl['pval'] = feat_tbl['pval'].map(lambda v: f"{v:.2e}")
feat_tbl['Feature'] = feat_tbl['Feature'].str.replace('.', ' ', regex=False)
feat_tbl.columns = ['Feature', 'Best ρ', 'p-value', 'Best Gene']
feat_tbl.insert(0, 'Rank', range(1, 7))

ax2.axis('off')
t2 = ax2.table(cellText=feat_tbl.values, colLabels=feat_tbl.columns,
               loc='center', cellLoc='center')
t2.auto_set_font_size(False)
t2.set_fontsize(8.5)
t2.scale(1.3, 2.0)
for j in range(len(feat_tbl.columns)):
    t2[0, j].set_facecolor('#084594')
    t2[0, j].set_text_props(color='white', fontweight='bold')
for i in range(1, 7):
    bg = '#deebf7' if i % 2 == 0 else 'white'
    for j in range(len(feat_tbl.columns)):
        t2[i, j].set_facecolor(bg)
ax2.set_title("Top 6 Histomics Features", fontsize=11, fontweight='bold', pad=12)

plt.tight_layout()
out_tables = f"{BASE}/Pathogenomic_Correlation/Histomics/Visualizations/Top6_Summary_Tables.png"
plt.savefig(out_tables, dpi=150, bbox_inches='tight')
plt.close()
print(f"Summary tables saved: {out_tables}")
