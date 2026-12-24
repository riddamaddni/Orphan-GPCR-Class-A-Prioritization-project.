"""
OGPP — Script 10c: Disease Neighborhood Scatter (Dn vs Ga)
------------------------------------------------------------------------------
Generates a bubble scatter plot: X = Dn_score_700 (network-based disease
association), Y = Ga (genetic association via Open Targets), bubble
size = Composite_Base score. A y=x reference line separates
"genetics-driven" candidates (above the line) from "network-driven"
candidates (below), which is a useful one-glance read given that Dn
and Ga both draw on Open Targets data (see Methods/Limitations note
on shared data sources).

Points are color-coded and labeled with gene names; top-tier
receptors are highlighted.

Input:  data/OGPP_composite_ranked_table.xlsx
Output: figures/disease_neighborhood_scatter.png
"""

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"

INPUT_FILE = DATA_DIR / "OGPP_composite_ranked_table.xlsx"
OUTPUT_FILE = FIGURES_DIR / "disease_neighborhood_scatter.png"

X_COL = "Dn_score_700"
Y_COL = "Ga"
SIZE_COL = "Composite_Base"
GENE_COL = "Gene name"

TOP_TIER_CUTOFF = 5  # change to 6 if doing 6 dossiers
BUBBLE_SCALE = 1500   # multiplier to turn 0-1 composite scores into
                       # visible bubble sizes (pixel area)

TOP_COLOR = "#2E7D32"
OTHER_COLOR = "#90A4AE"


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)

    required = [X_COL, Y_COL, SIZE_COL, GENE_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required column(s): {missing}")

    df = df.sort_values(SIZE_COL, ascending=False).reset_index(drop=True)
    df["Rank"] = range(1, len(df) + 1)
    df["IsTop"] = df["Rank"] <= TOP_TIER_CUTOFF
    df["Color"] = df["IsTop"].map({True: TOP_COLOR, False: OTHER_COLOR})
    df["BubbleSize"] = df[SIZE_COL] * BUBBLE_SCALE

    fig, ax = plt.subplots(figsize=(9, 8))

    ax.scatter(
        df[X_COL], df[Y_COL],
        s=df["BubbleSize"],
        c=df["Color"],
        alpha=0.65,
        edgecolors="black",
        linewidths=0.6,
    )

    # y = x reference line
    max_val = max(df[X_COL].max(), df[Y_COL].max()) * 1.1
    ax.plot([0, max_val], [0, max_val], linestyle="--", color="gray",
             linewidth=1, alpha=0.6, zorder=0)
    ax.text(max_val * 0.95, max_val * 0.99, "Genetics-driven",
            fontsize=8, style="italic", color="gray", ha="right", va="bottom")
    ax.text(max_val * 0.99, max_val * 0.90, "Network-driven",
            fontsize=8, style="italic", color="gray", ha="right", va="top",
            rotation=0)

    # Label each point with gene name
    for _, row in df.iterrows():
        ax.annotate(
            row[GENE_COL],
            (row[X_COL], row[Y_COL]),
            fontsize=7.5,
            xytext=(4, 4), textcoords="offset points"
        )

    ax.set_xlabel("Dn — Disease Neighborhood Score (STRING + Open Targets)")
    ax.set_ylabel("Ga — Genetic Association Score (Open Targets)")
    ax.set_title(
        "Disease Association Evidence — Network vs Genetic\n"
        "(bubble size = composite priority score)",
        fontsize=12.5, fontweight="bold"
    )
    ax.set_xlim(-0.02, max_val)
    ax.set_ylim(-0.02, max_val)

    legend_elements = [
        Patch(facecolor=TOP_COLOR, label=f"Top {TOP_TIER_CUTOFF} (dossier candidates)"),
        Patch(facecolor=OTHER_COLOR, label="Other receptors"),
    ]
    ax.legend(handles=legend_elements, loc="upper left", frameon=True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")

    plt.close()


if __name__ == "__main__":
    main()