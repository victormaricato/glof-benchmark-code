#!/usr/bin/env python3
"""
Assemble protein structure renders into combined panel with domain legends
and labeled highlight variants (Fig 1 examples on KCNJ11).
Domain boundaries from UniProt: Q14654 (KCNJ11), P41180 (CASR), P68871 (HBB).
"""

import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import matplotlib.patches as mpatches
import numpy as np
import os

OUTPUT_DIR = os.path.dirname(os.path.abspath(__file__))

genes = [
    {'name': 'KCNJ11', 'file': 'KCNJ11_bidirectional.png',
     'desc': 'Potassium channel\n(11 LOF, 26 GOF)',
     'domains': [
         ('N-terminal', (0.85, 0.85, 0.95)),
         ('TM helices', (0.80, 0.90, 0.80)),
         ('Pore region', (0.95, 0.85, 0.85)),
         ('C-terminal (ATP-binding)', (0.90, 0.88, 0.80)),
     ],
     # Annotations: (label, approx fraction x, approx fraction y, arrow_dx, arrow_dy)
     # These point to the dark-ringed highlighted spheres
     'annotations': []},
    {'name': 'CASR', 'file': 'CASR_bidirectional.png',
     'desc': 'Calcium-sensing receptor\n(38 LOF, 24 GOF)',
     'domains': [
         ('Venus flytrap', (0.85, 0.85, 0.95)),
         ('Cysteine-rich', (0.95, 0.85, 0.85)),
         ('7-TM domain', (0.80, 0.90, 0.80)),
         ('Intracellular', (0.90, 0.88, 0.80)),
     ],
     'annotations': []},
    {'name': 'HBB', 'file': 'HBB_bidirectional.png',
     'desc': 'Beta-globin\n(31 LOF, 16 GOF)',
     'domains': [
         ('Heme pocket', (0.95, 0.85, 0.85)),
         ('Allosteric interface', (0.80, 0.90, 0.80)),
         ('Dimer interface', (0.85, 0.85, 0.95)),
     ],
     'annotations': []},
]


def trim_whitespace(img, pad=20):
    if img.shape[2] == 4:
        mask = (img[:, :, 0] < 0.98) | (img[:, :, 1] < 0.98) | (img[:, :, 2] < 0.98)
    else:
        mask = (img[:, :, 0] < 0.98) | (img[:, :, 1] < 0.98) | (img[:, :, 2] < 0.98)
    rows = np.any(mask, axis=1)
    cols = np.any(mask, axis=0)
    rmin, rmax = np.where(rows)[0][[0, -1]]
    cmin, cmax = np.where(cols)[0][[0, -1]]
    rmin = max(0, rmin - pad)
    rmax = min(img.shape[0], rmax + pad)
    cmin = max(0, cmin - pad)
    cmax = min(img.shape[1], cmax + pad)
    return img[rmin:rmax, cmin:cmax]


images = []
for gene in genes:
    img = mpimg.imread(os.path.join(OUTPUT_DIR, gene['file']))
    img = trim_whitespace(img)
    images.append(img)

aspects = [img.shape[1] / img.shape[0] for img in images]

fig = plt.figure(figsize=(20, 10))
gs = fig.add_gridspec(3, 3, height_ratios=[0.08, 1, 0.12],
                      width_ratios=aspects, wspace=0.15, hspace=0.02)

for col, (gene, img) in enumerate(zip(genes, images)):
    # Title
    ax_title = fig.add_subplot(gs[0, col])
    ax_title.set_axis_off()
    panel_label = chr(ord('A') + col)
    ax_title.text(0.5, 0.5, f"({panel_label}) {gene['name']}\n{gene['desc']}",
                  fontsize=16, fontfamily='serif', fontweight='bold',
                  ha='center', va='center', transform=ax_title.transAxes)

    # Image
    ax_img = fig.add_subplot(gs[1, col])
    ax_img.imshow(img)
    ax_img.set_axis_off()

    # Annotations with arrows
    h, w = img.shape[:2]
    for ann in gene.get('annotations', []):
        ax_img.annotate(
            ann['label'],
            xy=(ann['arrow_x'] * w, ann['arrow_y'] * h),
            xytext=(ann['text_x'] * w, ann['text_y'] * h),
            fontsize=11, fontfamily='serif', fontweight='bold',
            color=ann['color'],
            ha='center', va='center',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                      edgecolor=ann['color'], linewidth=1.5, alpha=0.9),
            arrowprops=dict(arrowstyle='->', color=ann['color'],
                            lw=1.5, connectionstyle='arc3,rad=0.15'),
        )

    # Domain legend
    ax_leg = fig.add_subplot(gs[2, col])
    ax_leg.set_axis_off()
    domain_patches = [mpatches.Patch(facecolor=c, edgecolor='#666666',
                                     linewidth=0.5, label=name)
                      for name, c in gene['domains']]
    ax_leg.legend(handles=domain_patches, loc='center',
                  ncol=2, frameon=False, fontsize=10,
                  prop={'family': 'serif'}, handlelength=1.5, handletextpad=0.5,
                  columnspacing=1.0)

# Global LOF/GOF legend
lof_patch = mpatches.Patch(color='#e07b39', label='Loss-of-function')
gof_patch = mpatches.Patch(color='#2a9d8f', label='Gain-of-function')
fig.legend(handles=[lof_patch, gof_patch], loc='lower center', ncol=2,
           frameon=False, fontsize=13, prop={'family': 'serif'},
           bbox_to_anchor=(0.5, -0.02))

out_path = os.path.join(OUTPUT_DIR, 'fig_bidirectional_structures.png')
plt.savefig(out_path, dpi=300, bbox_inches='tight', facecolor='white')
print(f"Saved: {out_path}")

out_pdf = os.path.join(OUTPUT_DIR, 'fig_bidirectional_structures.pdf')
plt.savefig(out_pdf, bbox_inches='tight', facecolor='white')
print(f"Saved: {out_pdf}")
