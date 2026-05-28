import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import Patch
import matplotlib as mpl
import numpy as np

# Global styling matching existing figures
mpl.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman'],
    'font.size': 9,
    'figure.dpi': 300,
    'savefig.dpi': 300,
})

COLORS = {'NEUTRAL': '#7f7f7f', 'LOF': '#d62728', 'GOF': '#1f77b4', 'CURATION': '#FFD700'} # Gold for Curation

def create_workflow():
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 40)
    ax.axis('off')

    # Define box properties
    box_width = 18
    box_height = 25
    y_center = 20
    x_positions = [10, 35, 60, 85]
    
    # --- Stage 1: Data Collection ---
    rect1 = patches.FancyBboxPatch((x_positions[0]-box_width/2, y_center-box_height/2), box_width, box_height, 
                                   boxstyle="round,pad=0.5", linewidth=1, edgecolor='black', facecolor='white')
    ax.add_patch(rect1)
    ax.text(x_positions[0], y_center + 10, "Stage 1\nData Collection", ha='center', va='center', fontweight='bold', fontsize=10)
    
    sources = ["Mendelics Database\n(>1M individuals)", "ClinVar\n(March 2026)", "gnomAD v4.1"]
    for i, s in enumerate(sources):
        ax.text(x_positions[0], y_center + 3 - i*5, s, ha='center', va='center', fontsize=8, 
                bbox=dict(boxstyle="round,pad=0.3", fc="none", ec="gray", lw=0.5))

    # --- Stage 2: Filtering ---
    rect2 = patches.FancyBboxPatch((x_positions[1]-box_width/2, y_center-box_height/2), box_width, box_height, 
                                   boxstyle="round,pad=0.5", linewidth=1, edgecolor='black', facecolor='white')
    ax.add_patch(rect2)
    ax.text(x_positions[1], y_center + 10, "Stage 2\nFiltering", ha='center', va='center', fontweight='bold', fontsize=10)
    
    filters = ["• Missense variants only", "• High-quality calls", "• AF > 1% for neutral"]
    ax.text(x_positions[1], y_center, "\n\n".join(filters), ha='center', va='center', fontsize=8)

    # --- Stage 3: Expert Curation (Gold Highlight) ---
    rect3 = patches.FancyBboxPatch((x_positions[2]-box_width/2, y_center-box_height/2), box_width, box_height, 
                                   boxstyle="round,pad=0.5", linewidth=1.5, edgecolor='black', facecolor='#FFF9E5') # Light gold background
    ax.add_patch(rect3)
    ax.text(x_positions[2], y_center + 10, "Stage 3\nExpert Curation", ha='center', va='center', fontweight='bold', fontsize=10, color='#8B6508')
    
    curation = ["• Clinical Geneticists (PhD)", "• ACMG Guidelines", "• Functional Studies", "• Committee voting"]
    ax.text(x_positions[2], y_center - 1, "\n".join(curation), ha='center', va='center', fontsize=7.5)

    # --- Stage 4: Output ---
    rect4 = patches.FancyBboxPatch((x_positions[3]-box_width/2, y_center-box_height/2), box_width, box_height, 
                                   boxstyle="round,pad=0.5", linewidth=1.5, edgecolor='black', facecolor='white')
    ax.add_patch(rect4)
    ax.text(x_positions[3], y_center + 10, "Stage 4\nOutput - GLOF Dataset", ha='center', va='center', fontweight='bold', fontsize=10)
    
    ax.text(x_positions[3], y_center + 3, "112,399 variants\n2,809 genes", ha='center', va='center', fontsize=9, fontweight='bold')
    
    # Proportional bar chart inside Stage 4
    bar_x = x_positions[3] - 7
    bar_y = y_center - 6
    bar_h = 3
    bar_w_total = 14
    
    p_neu, p_lof, p_gof = 74.6, 22.6, 2.8
    w_neu = bar_w_total * (p_neu/100)
    w_lof = bar_w_total * (p_lof/100)
    w_gof = bar_w_total * (p_gof/100)
    
    ax.add_patch(patches.Rectangle((bar_x, bar_y), w_neu, bar_h, color=COLORS['NEUTRAL'], ec='black', lw=0.5))
    ax.add_patch(patches.Rectangle((bar_x + w_neu, bar_y), w_lof, bar_h, color=COLORS['LOF'], ec='black', lw=0.5))
    ax.add_patch(patches.Rectangle((bar_x + w_neu + w_lof, bar_y), w_gof, bar_h, color=COLORS['GOF'], ec='black', lw=0.5))
    
    # Bar labels
    ax.text(bar_x + w_neu/2, bar_y - 2, f"{p_neu}%", ha='center', fontsize=6, color=COLORS['NEUTRAL'], fontweight='bold')
    ax.text(bar_x + w_neu + w_lof/2, bar_y + 4, f"{p_lof}%", ha='center', fontsize=6, color=COLORS['LOF'], fontweight='bold')
    ax.text(bar_x + w_neu + w_lof + w_gof/2, bar_y - 2, f"{p_gof}%", ha='center', fontsize=6, color=COLORS['GOF'], fontweight='bold')
    
    # Manual legend labels
    ax.text(bar_x, bar_y - 6, "Neutral", fontsize=6, color=COLORS['NEUTRAL'], ha='left')
    ax.text(bar_x + 7, bar_y - 6, "LOF", fontsize=6, color=COLORS['LOF'], ha='center')
    ax.text(bar_x + 14, bar_y - 6, "GOF", fontsize=6, color=COLORS['GOF'], ha='right')

    # --- Arrows ---
    for i in range(len(x_positions)-1):
        ax.annotate('', xy=(x_positions[i+1]-box_width/2 - 1, y_center), 
                    xytext=(x_positions[i]+box_width/2 + 1, y_center),
                    arrowprops=dict(arrowstyle='->', lw=1.5, color='black'))

    plt.savefig('fig1_workflow.png', bbox_inches='tight', dpi=300)
    plt.savefig('fig1_workflow.pdf', bbox_inches='tight')
    print("Workflow diagram saved as fig1_workflow.png and fig1_workflow.pdf")

if __name__ == "__main__":
    create_workflow()
