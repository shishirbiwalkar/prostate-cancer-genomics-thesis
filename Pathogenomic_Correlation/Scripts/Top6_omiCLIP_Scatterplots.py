import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

BASE = "/Users/shishirbiwalkar/Downloads/Thesis"

# ── Shared: patient mapping ────────────────────────────────────────────────────
df_0760 = pd.read_excel(f"{BASE}/Raw_Data/0760 EAU.xlsx")
link    = pd.read_excel(f"{BASE}/Processed_Data/Linking_List.xlsx")
grid    = pd.read_csv(f"{BASE}/Raw_Data/GRID march2025.csv", index_col=0)
ge_ref  = pd.read_csv(f"{BASE}/Processed_Data/GeneExpression_669Patients.csv", index_col=0)
bcr_genes = pd.read_csv(f"{BASE}/DE_Analysis/PSA_BCR/Results/Rising_PSA_BCR_42genes.csv")['Gene'].tolist()

pat_col     = 'Patient_number ( letters for corrosponding institiution )'
pat_to_mrn  = dict(zip(df_0760[pat_col].astype(str), df_0760['MRN'].astype(str)))
link_0760   = link[link['Anonymous ID'].astype(str).str.startswith('0760')]
mrn_to_anon = dict(zip(link_0760['Patient ID'].astype(str), link_0760['Anonymous ID'].astype(str)))
cel_to_anon = dict(zip(link_0760['.CEL File'].astype(str), link_0760['Anonymous ID'].astype(str)))

cols_in_link = [c for c in grid.columns if c in link_0760['.CEL File'].values]
expr_0760 = grid.loc[grid.index.isin(ge_ref.index), cols_in_link].copy()
expr_0760.columns = [cel_to_anon.get(c, c) for c in expr_0760.columns]
expr_bcr = expr_0760.loc[expr_0760.index.isin(bcr_genes)]

def map_patients(feat_df):
    feat_df = feat_df.copy()
    feat_df['Anon'] = feat_df['Patient_number'].map(pat_to_mrn).map(mrn_to_anon)
    feat_df = feat_df.dropna(subset=['Anon']).drop_duplicates(subset='Anon')
    feat_df.index = feat_df['Anon']
    return feat_df

# ── Three datasets ─────────────────────────────────────────────────────────────
DATASETS = {
    'Combined': {
        'feat_file':   f"{BASE}/Raw_Data/image_features_760_with_MRN.xlsx",
        'results_csv': f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Combined/Results/Combined_exploratory_p05_rho03.csv",
        'out_dir':     f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Combined/Visualizations",
        'color_set':   ['#2166ac','#4dac26','#d01c8b','#f1a340','#762a83','#1b7837'],
    },
    'Gland': {
        'feat_file':   f"{BASE}/Raw_Data/image_features_760_gland.csv",
        'results_csv': f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Gland/Results/Gland_exploratory_p05_rho03.csv",
        'out_dir':     f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Gland/Visualizations",
        'color_set':   ['#e31a1c','#ff7f00','#33a02c','#1f78b4','#6a3d9a','#b15928'],
    },
    'Stroma': {
        'feat_file':   f"{BASE}/Raw_Data/image_features_760_stroma.csv",
        'results_csv': f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Stroma/Results/Stroma_exploratory_p05_rho03.csv",
        'out_dir':     f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Stroma/Visualizations",
        'color_set':   ['#8c510a','#d8b365','#01665e','#5ab4ac','#c7eae5','#003c30'],
    },
}

# ── Process each dataset ───────────────────────────────────────────────────────
for ds_name, cfg in DATASETS.items():
    print(f"\n{'='*55}")
    print(f"  {ds_name.upper()}")
    print(f"{'='*55}")

    # Load features
    if cfg['feat_file'].endswith('.xlsx'):
        feat_df = pd.read_excel(cfg['feat_file'])
    else:
        feat_df = pd.read_csv(cfg['feat_file'])
    feat_df = map_patients(feat_df)

    # Load results
    sig_df = pd.read_csv(cfg['results_csv'])
    # Rename 'PC' to 'Feature' if Combined used PC naming
    if 'PC' in sig_df.columns and 'Feature' not in sig_df.columns:
        sig_df = sig_df.rename(columns={'PC': 'Feature'})
    sig_df = sig_df.sort_values('rho', key=abs, ascending=False).reset_index(drop=True)

    common = sorted(set(feat_df.index) & set(expr_bcr.columns))
    feat_cols = [c for c in feat_df.columns if c.startswith('feature_') or c.startswith('PC')]
    print(f"  Patients: {len(common)} | Features: {len(feat_cols)} | Sig pairs: {len(sig_df)}")

    # Top 6 unique genes
    best_gene_idx = sig_df.groupby('Gene')['rho'].apply(lambda x: x.abs().idxmax())
    top6_genes = (sig_df.loc[best_gene_idx]
                  .sort_values('rho', key=abs, ascending=False)
                  .head(6).reset_index(drop=True))

    # Top 6 unique features
    best_feat_idx = sig_df.groupby('Feature')['rho'].apply(lambda x: x.abs().idxmax())
    top6_feats = (sig_df.loc[best_feat_idx]
                  .sort_values('rho', key=abs, ascending=False)
                  .head(6).reset_index(drop=True))

    print(f"\n  Top 6 Genes:")
    for _, r in top6_genes.iterrows():
        print(f"    {r['Gene']:12s}  rho={r['rho']:+.3f}  feat={r['Feature']}")

    print(f"\n  Top 6 Features:")
    for _, r in top6_feats.iterrows():
        print(f"    {r['Feature']:15s}  rho={r['rho']:+.3f}  gene={r['Gene']}")

    # ── Scatterplots: top 6 pairs ──────────────────────────────────────────────
    top6_pairs = sig_df.head(6).reset_index(drop=True)
    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(f"omiCLIP {ds_name} Features – Gene Expression Correlations: Top 6 Pairs\n(Spearman, exploratory p<0.05, |ρ|≥0.30)",
                 fontsize=13, fontweight='bold', y=0.98)
    axes = [fig.add_subplot(2, 3, i+1) for i in range(6)]

    for i, (ax, color) in enumerate(zip(axes, cfg['color_set'])):
        gene = top6_pairs.loc[i, 'Gene']
        feat = top6_pairs.loc[i, 'Feature']
        rho  = top6_pairs.loc[i, 'rho']
        pval = top6_pairs.loc[i, 'pval']

        if feat not in feat_df.columns or gene not in expr_bcr.index:
            ax.text(0.5, 0.5, 'Data not found', ha='center', va='center', transform=ax.transAxes)
            continue

        x = feat_df.loc[common, feat].astype(float).values
        y = expr_bcr.loc[gene, common].astype(float).values

        ax.scatter(x, y, color=color, s=45, alpha=0.75, edgecolors='white', linewidth=0.4)
        m, b, _, _, _ = stats.linregress(x, y)
        x_line = np.linspace(x.min(), x.max(), 100)
        ax.plot(x_line, m * x_line + b, color='#e41a1c', linewidth=1.8, alpha=0.9)

        p_str = f"p = {pval:.2e}" if pval < 0.001 else f"p = {pval:.4f}"
        ax.set_title(f"{gene}\nvs {feat}", fontsize=9.5, fontweight='bold', pad=6)
        ax.set_xlabel(f"omiCLIP {feat} ({ds_name})", fontsize=8)
        ax.set_ylabel("Gene expression (log₂)", fontsize=8)
        ax.annotate(f"ρ = {rho:+.3f}\n{p_str}\nn = {len(common)}",
                    xy=(0.05, 0.95), xycoords='axes fraction',
                    ha='left', va='top', fontsize=8.5,
                    bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8))
        ax.tick_params(labelsize=7)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out_scatter = f"{cfg['out_dir']}/Top6_Scatterplots_{ds_name}.png"
    plt.savefig(out_scatter, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"\n  Scatterplot saved: {out_scatter}")

    # ── Summary tables ─────────────────────────────────────────────────────────
    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 4.5))
    fig2.suptitle(f"omiCLIP {ds_name} – Correlation Summary  (exploratory, p<0.05, |ρ|≥0.30)",
                  fontsize=12, fontweight='bold')

    for ax, df_tbl, title, gene_col, feat_col in [
        (ax1, top6_genes, f"Top 6 Genes ({ds_name})", 'Gene', 'Feature'),
        (ax2, top6_feats, f"Top 6 Features ({ds_name})", 'Gene', 'Feature'),
    ]:
        tbl = df_tbl[['Gene', 'Feature', 'rho', 'pval']].copy()
        tbl['rho']  = tbl['rho'].map(lambda v: f"{v:+.3f}")
        tbl['pval'] = tbl['pval'].map(lambda v: f"{v:.2e}")
        tbl.insert(0, 'Rank', range(1, len(tbl)+1))
        tbl.columns = ['Rank', 'Gene', 'Feature', 'ρ', 'p-value']

        ax.axis('off')
        t = ax.table(cellText=tbl.values, colLabels=tbl.columns, loc='center', cellLoc='center')
        t.auto_set_font_size(False)
        t.set_fontsize(8.5)
        t.scale(1.2, 1.9)
        for j in range(len(tbl.columns)):
            t[0, j].set_facecolor('#084594')
            t[0, j].set_text_props(color='white', fontweight='bold')
        for row in range(1, len(tbl)+1):
            bg = '#deebf7' if row % 2 == 0 else 'white'
            for j in range(len(tbl.columns)):
                t[row, j].set_facecolor(bg)
        ax.set_title(title, fontsize=10, fontweight='bold', pad=10)

    plt.tight_layout()
    out_tables = f"{cfg['out_dir']}/Top6_Summary_Tables_{ds_name}.png"
    plt.savefig(out_tables, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Summary table saved: {out_tables}")

print("\nAll done.")
