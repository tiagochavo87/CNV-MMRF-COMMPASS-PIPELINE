"""Supplementary Figure S1: prevalence by patient versus recurrence by event (schematic; patient B has three
deletions, as stated in the legend).

Inputs:  none
Outputs: FigS1_V20.png in the working directory
Usage:   python figS1_prevalence_vs_recurrence.py
"""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
fig, ax = plt.subplots(figsize=(10, 5.4), dpi=300); ax.set_xlim(0, 100); ax.set_ylim(0, 56); ax.axis("off")
red, grey = "#C0392B", "#D5D8DC"
def chrom(y, dels, label, note):
    ax.add_patch(FancyBboxPatch((14, y), 84, 3, boxstyle="round,pad=0,rounding_size=1.5", fc=grey, ec="#7F8C8D", lw=0.8))
    for a, b in dels: ax.add_patch(Rectangle((a, y), b - a, 3, fc=red, ec="none"))
    ax.text(12, y + 1.5, label, ha="right", va="center", fontsize=11, fontweight="bold")
    ax.text(56, y - 2.2, note, ha="center", va="top", fontsize=9.5)
ax.text(56, 54, "Chromosome 13 (same region in both patients)", ha="center", fontsize=10)
chrom(46, [(32, 72)], "Patient A", "1 deletion (one large segment)")
chrom(33, [(30, 41), (48, 56), (63, 73)], "Patient B", "3 deletions (fragmented segments)")
def box(x, title, body, foot):
    ax.add_patch(FancyBboxPatch((x, 2), 46, 20, boxstyle="round,pad=0.4", fc="white", ec="#566573", lw=0.9))
    ax.text(x + 23, 19, title, ha="center", va="center", fontsize=10.5, fontweight="bold")
    ax.text(x + 23, 11.5, body, ha="center", va="center", fontsize=10)
    ax.text(x + 23, 4.5, foot, ha="center", va="center", fontsize=9, style="italic")
box(2, "1. Prevalence by patient", "A (yes) + B (yes) = 2 patients", "Main frequency metric")
box(52, "2. Recurrence by occurrence", "1 segment (A) + 3 segments (B) = 4", "Descriptive measure of local burden")
fig.tight_layout(); fig.savefig("FigS1_V20.png"); print("ok")
