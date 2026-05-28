"""
Generate publication-quality figures for the GLOF dataset descriptor paper.
Figures 2-5: Dataset overview, gene-level patterns, AA substitution analysis, top genes.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Patch
from collections import Counter
import warnings
warnings.filterwarnings('ignore')

# ---------------------------------------------------------------------------
# Global styling
# ---------------------------------------------------------------------------
mpl.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman'],
    'font.size': 9,
    'axes.titlesize': 10,
    'axes.labelsize': 9,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'legend.fontsize': 8,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.6,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
})

COLORS = {'NEUTRAL': '#999999', 'LOF': '#e07b39', 'GOF': '#2a9d8f'}
HATCHES = {'NEUTRAL': '', 'LOF': '', 'GOF': ''}
LABEL_ORDER = ['Neutral', 'LOF', 'GOF']
LABEL_MAP = {'NEUTRAL': 'Neutral', 'LOF': 'LOF', 'GOF': 'GOF'}
OUT_DIR = 'figures'

AMINO_ACIDS = list('ACDEFGHIKLMNPQRSTVWY')

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------
DATA_PATH = 'data/glof.tsv.gz'

print('Loading data...')
df = pd.read_csv(DATA_PATH, sep='\t')

# Extract single amino acid ref/alt and protein length
print('Extracting amino acid changes and protein lengths...')
df['protein_length'] = df['PROTEIN_REF'].str.len()

# Vectorized extraction of single ref/alt amino acids at mutation position
positions = df['AA_POSITION'].values - 1  # 0-indexed
ref_seqs = df['PROTEIN_REF'].values
alt_seqs = df['PROTEIN_ALT'].values
df['ref_aa'] = [s[p] if p < len(s) else None for s, p in zip(ref_seqs, positions)]
df['alt_aa'] = [s[p] if p < len(s) else None for s, p in zip(alt_seqs, positions)]
df['label_nice'] = df['LABEL'].map(LABEL_MAP)

# Relative position per gene (use protein length as denominator)
df['relative_position'] = df['AA_POSITION'] / df['protein_length']

# Drop heavy columns to save memory
df.drop(columns=['PROTEIN_REF', 'PROTEIN_ALT'], inplace=True)

# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------
def save(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(f'{OUT_DIR}/{name}.{ext}', bbox_inches='tight', dpi=300)
    print(f'  Saved {name}.png and {name}.pdf')

# ===================================================================
# FIGURE 2 -- Dataset Overview (4-panel, double-column width ~183mm)
# ===================================================================
print('\nGenerating Figure 2...')
fig2, axes2 = plt.subplots(2, 2, figsize=(7.2, 5.5))

# (a) Label distribution bar chart
ax = axes2[0, 0]
counts = df['LABEL'].value_counts().reindex(['NEUTRAL', 'LOF', 'GOF'])
total = counts.sum()
bars = ax.bar(LABEL_ORDER,
              counts.values,
              color=[COLORS['NEUTRAL'], COLORS['LOF'], COLORS['GOF']],
              hatch=[HATCHES['NEUTRAL'], HATCHES['LOF'], HATCHES['GOF']],
              edgecolor='black', linewidth=0.4, width=0.55)
for bar, cnt in zip(bars, counts.values):
    pct = cnt / total * 100
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + total * 0.008,
            f'{cnt:,}\n({pct:.1f}%)', ha='center', va='bottom', fontsize=7.5)
ax.set_ylabel('Number of variants')
ax.set_ylim(0, counts.max() * 1.18)
ax.set_title('(a) Label distribution', fontsize=9, fontweight='bold', loc='left')

# (b) Variants per gene histogram, colored by dominant label
ax = axes2[0, 1]
gene_counts = df.groupby('GENE_SYMBOL').agg(
    total=('LABEL', 'size'),
    dominant=('LABEL', lambda x: x.value_counts().index[0])
).reset_index()
gene_counts['dominant_nice'] = gene_counts['dominant'].map(LABEL_MAP)

for label_raw, label_nice in [('NEUTRAL', 'Neutral'), ('LOF', 'LOF'), ('GOF', 'GOF')]:
    subset = gene_counts[gene_counts['dominant'] == label_raw]['total']
    if len(subset) > 0:
        bins = np.logspace(0, np.log10(subset.max() + 1), 40)
        ax.hist(subset, bins=bins, alpha=0.7, label=label_nice,
                color=COLORS[label_raw], hatch=HATCHES[label_raw],
                edgecolor='white', linewidth=0.3)

ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel('Variants per gene')
ax.set_ylabel('Number of genes')
ax.legend(frameon=False, fontsize=7, title='Dominant label', title_fontsize=7)
ax.set_title('(b) Variants per gene', fontsize=9, fontweight='bold', loc='left')

# (c) Protein length distribution by class (box plot)
ax = axes2[1, 0]
data_box = [df.loc[df['LABEL'] == lab, 'protein_length'].values for lab in ['NEUTRAL', 'LOF', 'GOF']]
bp = ax.boxplot(data_box, labels=LABEL_ORDER, patch_artist=True, widths=0.5,
                showfliers=False,
                medianprops=dict(color='black', linewidth=1),
                boxprops=dict(linewidth=0.5),
                whiskerprops=dict(linewidth=0.5),
                capprops=dict(linewidth=0.5))
for patch, lab in zip(bp['boxes'], ['NEUTRAL', 'LOF', 'GOF']):
    patch.set_facecolor(COLORS[lab])
    patch.set_hatch(HATCHES[lab])
    patch.set_alpha(0.7)
ax.set_ylabel('Protein length (aa)')
ax.set_title('(c) Protein length by class', fontsize=9, fontweight='bold', loc='left')

# (d) Relative mutation position distribution (violin plot)
ax = axes2[1, 1]
data_vio = [df.loc[df['LABEL'] == lab, 'relative_position'].dropna().values
            for lab in ['NEUTRAL', 'LOF', 'GOF']]
vp = ax.violinplot(data_vio, positions=[1, 2, 3], showmedians=True, showextrema=False)
for i, (body, lab) in enumerate(zip(vp['bodies'], ['NEUTRAL', 'LOF', 'GOF'])):
    body.set_facecolor(COLORS[lab])
    body.set_hatch(HATCHES[lab])
    body.set_alpha(0.7)
    body.set_edgecolor('black')
    body.set_linewidth(0.5)
vp['cmedians'].set_color('black')
vp['cmedians'].set_linewidth(1)
ax.set_xticks([1, 2, 3])
ax.set_xticklabels(LABEL_ORDER)
ax.set_ylabel('Relative position (aa pos / protein length)')
ax.set_title('(d) Mutation position by class', fontsize=9, fontweight='bold', loc='left')

fig2.tight_layout(h_pad=2.5, w_pad=2.0)
save(fig2, 'fig2_dataset_overview')
plt.close(fig2)


# ===================================================================
# FIGURE 3 -- Gene-level Label Patterns (2-panel, double-column)
# ===================================================================
print('\nGenerating Figure 3...')
fig3, axes3 = plt.subplots(1, 2, figsize=(7.2, 3.2))

# Compute gene categories
gene_labels = df.groupby('GENE_SYMBOL')['LABEL'].apply(set)
has_lof = gene_labels.apply(lambda x: 'LOF' in x)
has_gof = gene_labels.apply(lambda x: 'GOF' in x)

categories = {
    'LOF-only': (has_lof & ~has_gof).sum(),
    'GOF-only': (~has_lof & has_gof).sum(),
    'Both\nLOF+GOF': (has_lof & has_gof).sum(),
    'Neutral-only': (~has_lof & ~has_gof).sum(),
}

# (a) Gene category bar chart
ax = axes3[0]
cat_names = list(categories.keys())
cat_vals = list(categories.values())
BOTH_COLOR = '#7b5ea7'
cat_colors = [COLORS['LOF'], COLORS['GOF'], BOTH_COLOR, COLORS['NEUTRAL']]
bars = ax.bar(cat_names, cat_vals, color=cat_colors,
              edgecolor='black', linewidth=0.4, width=0.55)
for bar, val in zip(bars, cat_vals):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(cat_vals) * 0.015,
            f'{val:,}', ha='center', va='bottom', fontsize=8)
ax.set_ylabel('Number of genes')
ax.set_ylim(0, max(cat_vals) * 1.12)
ax.set_title('(a) Gene categories by label presence', fontsize=9, fontweight='bold', loc='left')

# (b) Bidirectional genes: LOF vs GOF count scatter
ax = axes3[1]
bi_genes = gene_labels[has_lof & has_gof].index
bi_df = df[df['GENE_SYMBOL'].isin(bi_genes)]
bi_counts = bi_df[bi_df['LABEL'].isin(['LOF', 'GOF'])].groupby(
    ['GENE_SYMBOL', 'LABEL']).size().unstack(fill_value=0)

ax.scatter(bi_counts['LOF'], bi_counts['GOF'], s=22, alpha=0.65,
           color=BOTH_COLOR, edgecolors='black', linewidths=0.3, zorder=3)

# Label key genes
key_genes = ['KCNJ11', 'CASR', 'HBB', 'RET', 'ABCC8', 'FGFR3', 'FGFR2', 'EGFR']
offsets = {
    'KCNJ11': (4, 2), 'CASR': (4, -1), 'HBB': (-5, 4),
    'RET': (4, 2), 'ABCC8': (4, -4), 'FGFR3': (4, 1),
    'FGFR2': (-5, 4), 'EGFR': (4, 2),
}
for gene in key_genes:
    if gene in bi_counts.index:
        lof_c = bi_counts.loc[gene, 'LOF']
        gof_c = bi_counts.loc[gene, 'GOF']
        ox, oy = offsets.get(gene, (4, 2))
        ax.annotate(gene, (lof_c, gof_c), fontsize=6.5, fontstyle='italic',
                    xytext=(ox, oy), textcoords='offset points')

ax.set_xlabel('LOF variant count')
ax.set_ylabel('GOF variant count')
ax.set_title('(b) Bidirectional genes (n=97)', fontsize=9, fontweight='bold', loc='left')

# Diagonal reference
lim = max(ax.get_xlim()[1], ax.get_ylim()[1])
ax.plot([0, lim], [0, lim], '--', color='gray', linewidth=0.5, alpha=0.5, zorder=1)

fig3.tight_layout(w_pad=2.5)
save(fig3, 'fig3_gene_level_patterns')
plt.close(fig3)


# ===================================================================
# FIGURE 4 -- Amino Acid Substitution Analysis (2-panel)
# ===================================================================
print('\nGenerating Figure 4...')
fig4 = plt.figure(figsize=(7.2, 3.2))
# Use two gridspecs: one for heatmaps+colorbar (tight), one for bar chart (separate)
gs_left = fig4.add_gridspec(1, 3, width_ratios=[1, 1, 0.04],
                            left=0.06, right=0.62, wspace=0.35)
gs_right = fig4.add_gridspec(1, 1, left=0.72, right=0.97)
axes4 = [fig4.add_subplot(gs_left[0, 0]),
         fig4.add_subplot(gs_left[0, 1]),
         fig4.add_subplot(gs_right[0, 0])]
cbar_ax = fig4.add_subplot(gs_left[0, 2])

# Build substitution matrices
def build_sub_matrix(subset):
    mat = pd.DataFrame(0, index=AMINO_ACIDS, columns=AMINO_ACIDS, dtype=float)
    valid = subset.dropna(subset=['ref_aa', 'alt_aa'])
    valid = valid[valid['ref_aa'].isin(AMINO_ACIDS) & valid['alt_aa'].isin(AMINO_ACIDS)]
    cts = valid.groupby(['ref_aa', 'alt_aa']).size()
    for (r, a), c in cts.items():
        mat.loc[r, a] = c
    return mat

mat_neutral = build_sub_matrix(df[df['LABEL'] == 'NEUTRAL'])
mat_lof = build_sub_matrix(df[df['LABEL'] == 'LOF'])
mat_gof = build_sub_matrix(df[df['LABEL'] == 'GOF'])

# Normalize to row frequencies (per reference AA) for ratio computation
def normalize_rows(mat):
    row_sums = mat.sum(axis=1)
    row_sums = row_sums.replace(0, 1)
    return mat.div(row_sums, axis=0)

norm_neutral = normalize_rows(mat_neutral)
norm_lof = normalize_rows(mat_lof)
norm_gof = normalize_rows(mat_gof)

# Log2 ratios
def log2_ratio(target, baseline):
    ratio = (target + 1e-6) / (baseline + 1e-6)
    return np.log2(ratio)

ratio_lof = log2_ratio(norm_lof, norm_neutral)
ratio_gof = log2_ratio(norm_gof, norm_neutral)

vmax = max(ratio_lof.abs().values.max(), ratio_gof.abs().values.max())
vmax = min(vmax, 3.0)

# (a) LOF / Neutral ratio
ax = axes4[0]
im1 = ax.imshow(ratio_lof.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='equal')
ax.set_xticks(range(20))
ax.set_yticks(range(20))
ax.set_xticklabels(AMINO_ACIDS, fontsize=5.5)
ax.set_yticklabels(AMINO_ACIDS, fontsize=5.5)
ax.set_xlabel('Alternate AA', fontsize=8)
ax.set_ylabel('Reference AA', fontsize=8)
ax.set_title('(a) log$_2$(LOF / Neutral)', fontsize=9, fontweight='bold', loc='left')

# (b) GOF / Neutral ratio
ax = axes4[1]
im2 = ax.imshow(ratio_gof.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='equal')
ax.set_xticks(range(20))
ax.set_yticks(range(20))
ax.set_xticklabels(AMINO_ACIDS, fontsize=5.5)
ax.set_yticklabels(AMINO_ACIDS, fontsize=5.5)
ax.set_xlabel('Alternate AA', fontsize=8)
ax.set_ylabel('Reference AA', fontsize=8)
ax.set_title('(b) log$_2$(GOF / Neutral)', fontsize=9, fontweight='bold', loc='left')

# Shared colorbar in dedicated axis
cbar = fig4.colorbar(im2, cax=cbar_ax)
cbar.ax.set_title('log$_2$ ratio', fontsize=7, pad=4)
cbar.ax.tick_params(labelsize=6)
cbar.ax.yaxis.set_ticks_position('left')

# (c) Class-changing substitutions
ax = axes4[2]
# A substitution is "class-changing" if ref and alt have different physicochemical class
AA_CLASS = {
    'A': 'nonpolar', 'V': 'nonpolar', 'L': 'nonpolar', 'I': 'nonpolar',
    'M': 'nonpolar', 'F': 'nonpolar', 'W': 'nonpolar', 'P': 'nonpolar',
    'G': 'special', 'C': 'special',
    'S': 'polar', 'T': 'polar', 'Y': 'polar', 'N': 'polar', 'Q': 'polar',
    'D': 'negative', 'E': 'negative',
    'K': 'positive', 'R': 'positive', 'H': 'positive',
}

valid = df.dropna(subset=['ref_aa', 'alt_aa']).copy()
valid = valid[valid['ref_aa'].isin(AMINO_ACIDS) & valid['alt_aa'].isin(AMINO_ACIDS)]
valid['ref_class'] = valid['ref_aa'].map(AA_CLASS)
valid['alt_class'] = valid['alt_aa'].map(AA_CLASS)
valid['class_change'] = valid['ref_class'] != valid['alt_class']

pct_by_label = valid.groupby('LABEL')['class_change'].mean() * 100
pct_by_label = pct_by_label.reindex(['NEUTRAL', 'LOF', 'GOF'])

bars = ax.bar(LABEL_ORDER, pct_by_label.values,
              color=[COLORS['NEUTRAL'], COLORS['LOF'], COLORS['GOF']],
              hatch=[HATCHES['NEUTRAL'], HATCHES['LOF'], HATCHES['GOF']],
              edgecolor='black', linewidth=0.4, width=0.55)
for bar, val in zip(bars, pct_by_label.values):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.4,
            f'{val:.1f}%', ha='center', va='bottom', fontsize=7)
ax.set_ylabel('Radical\nsubstitutions (%)', fontsize=7)
ax.set_ylim(0, pct_by_label.max() * 1.12)
ax.set_title('(c) Radical\n     substitutions', fontsize=9, fontweight='bold', loc='left')

fig4.subplots_adjust(bottom=0.15, top=0.90)
save(fig4, 'fig4_aa_substitution')
plt.close(fig4)


# ===================================================================
# FIGURE 5 -- Top 30 Genes by Variant Count (single panel, single column)
# ===================================================================
print('\nGenerating Figure 5...')
fig5, ax5 = plt.subplots(figsize=(3.5, 5.5))

gene_label_counts = df.groupby(['GENE_SYMBOL', 'LABEL']).size().unstack(fill_value=0)
gene_label_counts['total'] = gene_label_counts.sum(axis=1)
top30 = gene_label_counts.nlargest(30, 'total').sort_values('total', ascending=True)

y_pos = np.arange(len(top30))
left = np.zeros(len(top30))

for label_raw, label_nice in [('NEUTRAL', 'Neutral'), ('LOF', 'LOF'), ('GOF', 'GOF')]:
    if label_raw in top30.columns:
        vals = top30[label_raw].values
        ax5.barh(y_pos, vals, left=left, height=0.7,
                 color=COLORS[label_raw], hatch=HATCHES[label_raw],
                 edgecolor='white', linewidth=0.2, label=label_nice)
        left += vals

ax5.set_yticks(y_pos)
ax5.set_yticklabels(top30.index, fontsize=6.5, fontstyle='italic')
ax5.set_xlabel('Number of variants')
ax5.legend(frameon=False, fontsize=7, loc='lower right')
ax5.set_title('Top 30 genes by variant count', fontsize=9, fontweight='bold', loc='left')

fig5.tight_layout()
save(fig5, 'fig5_top_genes')
plt.close(fig5)

print('\nAll figures generated.')
