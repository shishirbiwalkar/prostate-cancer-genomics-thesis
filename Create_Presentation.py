from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.util import Inches, Pt
import os

BASE  = "/Users/shishirbiwalkar/Downloads/Thesis"
OUT   = f"{BASE}/Thesis_Results_Presentation.pptx"

# ── Colour palette ─────────────────────────────────────────────────────────────
NAVY    = RGBColor(0x08, 0x30, 0x6b)
WHITE   = RGBColor(0xFF, 0xFF, 0xFF)
ACCENT  = RGBColor(0xE4, 0x1A, 0x1C)
LGREY   = RGBColor(0xF2, 0xF2, 0xF2)
DGREY   = RGBColor(0x44, 0x44, 0x44)
BLUE2   = RGBColor(0x21, 0x66, 0xAC)

prs = Presentation()
prs.slide_width  = Inches(13.33)
prs.slide_height = Inches(7.5)

BLANK = prs.slide_layouts[6]   # completely blank

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
def add_rect(slide, l, t, w, h, fill=None, line=None, line_w=None):
    from pptx.util import Pt
    shape = slide.shapes.add_shape(1, Inches(l), Inches(t), Inches(w), Inches(h))
    shape.line.fill.background()
    if fill:
        shape.fill.solid(); shape.fill.fore_color.rgb = fill
    else:
        shape.fill.background()
    if line:
        shape.line.color.rgb = line
        if line_w:
            shape.line.width = Pt(line_w)
    else:
        shape.line.fill.background()
    return shape

def add_text(slide, text, l, t, w, h,
             font_size=18, bold=False, color=None, align=PP_ALIGN.LEFT,
             italic=False, wrap=True):
    txBox = slide.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    txBox.word_wrap = wrap
    tf = txBox.text_frame
    tf.word_wrap = wrap
    p  = tf.paragraphs[0]
    p.alignment = align
    run = p.add_run()
    run.text = text
    run.font.size  = Pt(font_size)
    run.font.bold  = bold
    run.font.italic = italic
    if color:
        run.font.color.rgb = color
    return txBox

def add_image(slide, path, l, t, w, h=None):
    if not os.path.exists(path):
        return
    if h:
        slide.shapes.add_picture(path, Inches(l), Inches(t), Inches(w), Inches(h))
    else:
        slide.shapes.add_picture(path, Inches(l), Inches(t), width=Inches(w))

def header_bar(slide, title, subtitle=None):
    add_rect(slide, 0, 0, 13.33, 1.1, fill=NAVY)
    add_text(slide, title, 0.3, 0.08, 12, 0.6,
             font_size=26, bold=True, color=WHITE, align=PP_ALIGN.LEFT)
    if subtitle:
        add_text(slide, subtitle, 0.3, 0.65, 12, 0.38,
                 font_size=13, bold=False, color=RGBColor(0xBB, 0xCC, 0xEE),
                 align=PP_ALIGN.LEFT)

def footer(slide, text="Prostate Cancer Pathogenomics  |  Shishir Biwalkar  |  2025"):
    add_rect(slide, 0, 7.15, 13.33, 0.35, fill=NAVY)
    add_text(slide, text, 0.3, 7.17, 12.7, 0.28,
             font_size=9, color=RGBColor(0xBB, 0xCC, 0xEE), align=PP_ALIGN.LEFT)

def bullet_box(slide, items, l, t, w, h, title=None, title_color=NAVY, font_size=11):
    if title:
        add_text(slide, title, l, t, w, 0.35,
                 font_size=13, bold=True, color=title_color)
        t += 0.35
        h -= 0.35
    txBox = slide.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    txBox.word_wrap = True
    tf = txBox.text_frame
    tf.word_wrap = True
    first = True
    for item in items:
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.alignment = PP_ALIGN.LEFT
        run = p.add_run()
        run.text = item
        run.font.size = Pt(font_size)
        run.font.color.rgb = DGREY


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 0 — TITLE
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=NAVY)
add_rect(sl, 0.5, 1.8, 12.33, 3.5, fill=RGBColor(0x0A, 0x40, 0x8A))

add_text(sl, "Prostate Cancer Pathogenomics", 0.8, 2.0, 11.5, 0.8,
         font_size=32, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
add_text(sl, "Integrating Histomics & omiCLIP Image Features with Gene Expression", 0.8, 2.85, 11.5, 0.6,
         font_size=18, bold=False, color=RGBColor(0xBB, 0xCC, 0xFF), align=PP_ALIGN.CENTER)
add_text(sl, "Spearman Correlation Analysis  ·  BCR / Rising-PSA Cohort  ·  n ≈ 44 patients",
         0.8, 3.55, 11.5, 0.45,
         font_size=13, italic=True, color=RGBColor(0x99, 0xBB, 0xEE), align=PP_ALIGN.CENTER)
add_text(sl, "Shishir Biwalkar  ·  2025",
         0.8, 6.5, 11.5, 0.4,
         font_size=12, color=RGBColor(0x88, 0xAA, 0xDD), align=PP_ALIGN.CENTER)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 1 — LogFC & FDR CUTOFF
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "Differential Expression Analysis",
           "Rising PSA / Biochemical Recurrence vs No-Event  ·  Cutoffs: FDR < 0.05, |log₂FC| > 0.5")
footer(sl)

# Left: volcano
add_image(sl, f"{BASE}/DE_Analysis/PSA_BCR/Visualizations/Volcano_42genes.png",
          0.25, 1.25, 6.3, 5.6)

# Right: table + text
add_image(sl, f"{BASE}/DE_Analysis/PSA_BCR/Visualizations/DE_SigTable.png",
          6.8, 1.25, 6.3, 3.5)

# Cutoff box
add_rect(sl, 6.8, 4.9, 6.3, 1.95, fill=WHITE, line=NAVY, line_w=1)
bullet_box(sl, [
    "▸  669 patients · 17,568 genes after QC",
    "▸  Limma-voom linear model (adj. for age, stage)",
    "▸  Strict cutoff:  FDR < 0.05  |  |log₂FC| > 0.5",
    "▸  10 strict genes (7 Up · 3 Down)",
    "▸  Relaxed (|log₂FC| > 0.3):  42 genes for pathomics",
], 7.0, 5.0, 5.9, 1.75, font_size=10.5)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 2a — HISTOMICS: Regions overview + top genes table
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "Histomics Correlation  —  Top 6 Genes & Features",
           "Spearman |ρ| ≥ 0.40  ·  n = 44 patients  ·  39 significant pairs")
footer(sl)

add_image(sl, f"{BASE}/Pathogenomic_Correlation/Histomics/Visualizations/Top6_Summary_Tables.png",
          0.2, 1.2, 12.9, 3.6)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/Histomics/Visualizations/Top6_Scatterplots.png",
          0.2, 4.85, 12.9, 2.35)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 2b — omiCLIP COMBINED
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "omiCLIP Combined Features  —  Top 6 Genes & Features",
           "Spearman |ρ| ≥ 0.30, p < 0.05  ·  n = 45 patients  ·  106 exploratory pairs")
footer(sl)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Combined/Visualizations/Top6_Summary_Tables_Combined.png",
          0.2, 1.2, 12.9, 3.6)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Combined/Visualizations/Top6_Scatterplots_Combined.png",
          0.2, 4.85, 12.9, 2.35)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 2c — omiCLIP GLAND
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "omiCLIP Gland Features  —  Top 6 Genes & Features",
           "Spearman |ρ| ≥ 0.30, p < 0.05  ·  n = 44 patients  ·  143 exploratory pairs")
footer(sl)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Gland/Visualizations/Top6_Summary_Tables_Gland.png",
          0.2, 1.2, 12.9, 3.6)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Gland/Visualizations/Top6_Scatterplots_Gland.png",
          0.2, 4.85, 12.9, 2.35)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 2d — omiCLIP STROMA
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "omiCLIP Stroma Features  —  Top 6 Genes & Features",
           "Spearman |ρ| ≥ 0.30, p < 0.05  ·  n = 44 patients  ·  126 exploratory pairs")
footer(sl)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Stroma/Visualizations/Top6_Summary_Tables_Stroma.png",
          0.2, 1.2, 12.9, 3.6)
add_image(sl, f"{BASE}/Pathogenomic_Correlation/omiCLIP_Features/Stroma/Visualizations/Top6_Scatterplots_Stroma.png",
          0.2, 4.85, 12.9, 2.35)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 2e — CROSS-DATASET GENE OVERLAP
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "Recurring Genes Across Feature Sets",
           "Genes appearing in top 6 of ≥ 2 pathomics modalities")
footer(sl)

# Repeating genes table (manual from our analysis)
repeating = [
    ("NR4A1",   "Histomics, Gland, Stroma",       "3 / 4",  "+0.355",  "Negative",   "Up"),
    ("FOS",     "Histomics, Combined, Gland, Stroma","4 / 4","+ 0.862", "Mostly Neg", "Up"),
    ("EGR1",    "Histomics, Combined, Gland, Stroma","4 / 4","+ 0.784", "Negative",   "Up"),
    ("DUSP1",   "Histomics, Combined, Gland, Stroma","4 / 4","+ 0.785", "Negative",   "Up"),
    ("HSPA1A",  "Histomics, Combined, Gland, Stroma","4 / 4","+ 0.575", "Mixed",      "Up"),
    ("HSP90AA1","Histomics, Combined, Gland, Stroma","4 / 4","+ 0.303", "Mixed",      "Up"),
    ("PLP2",    "Histomics, Combined, Gland",      "3 / 4",  "−0.357",  "Negative",   "Down"),
    ("SGK1",    "Combined, Gland, Stroma",         "3 / 4",  "+ 0.387", "Negative",   "Up"),
    ("PPDPF",   "Combined, Gland, Stroma",         "3 / 4",  "−0.335",  "Negative",   "Down"),
    ("SLC14A1", "Combined, Gland, Stroma",         "3 / 4",  "−0.384",  "Negative",   "Down"),
]
headers = ["Gene", "Datasets", "Modalities", "log₂FC", "Corr. Direction", "DE Direction"]
all_rows = [headers] + repeating

add_rect(sl, 0.3, 1.2, 12.7, 5.65, fill=WHITE, line=NAVY, line_w=0.5)

col_x  = [0.35, 1.55, 5.85, 7.4, 8.35, 10.5]
col_w  = [1.15, 4.25, 1.5,  0.9, 2.1,  2.0]
row_h  = 0.42
start_y = 1.25

for ri, row in enumerate(all_rows):
    y = start_y + ri * row_h
    if ri == 0:
        add_rect(sl, 0.3, y, 12.7, row_h, fill=NAVY)
        txt_color = WHITE; bold = True; fs = 10
    else:
        bg = RGBColor(0xDE, 0xEB, 0xF7) if ri % 2 == 0 else WHITE
        add_rect(sl, 0.3, y, 12.7, row_h, fill=bg)
        txt_color = DGREY; bold = False; fs = 9.5
        # colour DE direction cell
        de_dir = row[5]
        cell_color = RGBColor(0xFF, 0xE0, 0xD2) if de_dir == 'Up' else RGBColor(0xDE, 0xEB, 0xF7)
        add_rect(sl, col_x[5], y, col_w[5], row_h, fill=cell_color)

    for ci, (cx, cw, val) in enumerate(zip(col_x, col_w, row)):
        add_text(sl, str(val), cx + 0.05, y + 0.06, cw - 0.1, row_h - 0.1,
                 font_size=fs, bold=bold, color=txt_color, align=PP_ALIGN.CENTER)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 3 — ST EXPRESSION ON WSI (placeholder)
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "Spatial Transcriptomics Expression on WSI",
           "omiCLIP-derived features overlaid with ST gene expression — BCR cohort")
footer(sl)

# Placeholder box
add_rect(sl, 0.5, 1.3, 12.33, 5.5, fill=WHITE, line=NAVY, line_w=1.2)
add_rect(sl, 0.5, 1.3, 12.33, 5.5, fill=RGBColor(0xF0, 0xF4, 0xFA))

add_text(sl, "[ Paste ST expression on WSI image here ]",
         0.5, 3.5, 12.33, 0.7,
         font_size=20, bold=False, italic=True,
         color=RGBColor(0x88, 0x99, 0xBB), align=PP_ALIGN.CENTER)
add_text(sl, "omiCLIP spatial features  ·  Top correlated genes: NR4A1, FOS, EGR1, DUSP1",
         0.5, 4.3, 12.33, 0.5,
         font_size=12, italic=True,
         color=RGBColor(0xAA, 0xBB, 0xCC), align=PP_ALIGN.CENTER)


# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 4 — NEXT STEPS
# ══════════════════════════════════════════════════════════════════════════════
sl = prs.slides.add_slide(BLANK)
add_rect(sl, 0, 0, 13.33, 7.5, fill=LGREY)
header_bar(sl, "Next Steps", "Pathogenomic integration — planned analyses")
footer(sl)

sections = [
    ("1  Spatial Validation", NAVY, [
        "▸  Map top-correlated genes (NR4A1, FOS, EGR1) onto Visium / ST slides",
        "▸  Confirm spatial co-localisation of omiCLIP feature_41 hotspots with NR4A1 expression",
        "▸  Compare gland vs stroma compartment signal per patient",
    ]),
    ("2  Survival & BCR Modelling", RGBColor(0x1B, 0x78, 0x37), [
        "▸  Cox regression: do top pathomics–gene pairs predict BCR-free survival?",
        "▸  Build composite pathogenomic risk score (image + expression)",
        "▸  Validate in held-out cohort (850 patient dataset)",
    ]),
    ("3  Pathway & Functional Analysis", RGBColor(0x76, 0x2A, 0x83), [
        "▸  GSEA on correlated gene sets — stress response, ECM remodelling?",
        "▸  Annotate omiCLIP latent features (feature_41, feature_45) biologically",
        "▸  Compare with published BCR gene signatures (PTEN, AR axis)",
    ]),
    ("4  Manuscript Preparation", RGBColor(0xD0, 0x1C, 0x8B), [
        "▸  Finalise figure panel (volcano, heatmaps, scatterplots, ST overlay)",
        "▸  Write Methods: Limma-voom, Spearman pipeline, omiCLIP feature extraction",
        "▸  Target journal: European Urology / Cancer Research",
    ]),
]

box_x = [0.3, 3.55, 6.8, 10.05]
box_w = 3.1

for i, (title, color, bullets) in enumerate(sections):
    bx = box_x[i]
    add_rect(sl, bx, 1.2, box_w, 0.48, fill=color)
    add_text(sl, title, bx + 0.08, 1.24, box_w - 0.15, 0.4,
             font_size=11.5, bold=True, color=WHITE)
    add_rect(sl, bx, 1.68, box_w, 5.2, fill=WHITE, line=color, line_w=1)
    bullet_box(sl, bullets, bx + 0.12, 1.78, box_w - 0.2, 5.0, font_size=10)


# ══════════════════════════════════════════════════════════════════════════════
# SAVE
# ══════════════════════════════════════════════════════════════════════════════
prs.save(OUT)
print(f"Saved: {OUT}")
print(f"Slides: {len(prs.slides)}")
