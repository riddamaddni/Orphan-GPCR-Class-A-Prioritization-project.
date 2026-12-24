"""
OGPP — Script 10e: Sensitivity Analysis Grouped Bar Chart
------------------------------------------------------------------------------
Generates a grouped bar chart: X-axis = the 5 weight schemes, bars =
composite score per top-6 receptor, side by side within each scheme
group. Lets a reader see at a glance whether your top candidates
stay near the top regardless of which weighting philosophy is used.

Input:  data/OGPP_composite_ranked_table.xlsx
Output: figures/sensitivity_grouped_barchart.png
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"

INPUT_FILE = DATA_DIR / "OGPP_composite_ranked_table.xlsx"
OUTPUT_FILE = FIGURES_DIR / "sensitivity_grouped_barchart.png"

GENE_COL = "Gene name"
BASE_COL = "Composite_Base"   # used to pick the top-N receptors
TOP_N = 6                      # change to 5 if presenting 5 receptors

# Column name -> display label for each weight scheme
SCHEME_COLUMNS = {
    "Composite_Base": "Base\n(equal)",
    "Composite_Disease-focused": "Disease-\nfocused",
    "Composite_Structure-focused": "Structure-\nfocused",
    "Composite_Novelty-focused": "Novelty-\nfocused",
    "Composite_Genetic-focused": "Genetic-\nfocused",
    "Composite_Expression-focused": "Expression-\nfocused",
}

# Consistent receptor colors — reuse these same colors in your radar
# chart / other multi-receptor figures so a reader doesn't have to
# relearn the color key each time
GENE_COLORS = {
    # Filled in automatically below in order of composite rank,
    # but you can hardcode specific genes here if you want a fixed
    # mapping regardless of rank, e.g.:
    # "GPR26": "#2E7D32", "GPR141": "#1565C0", ...
}
DEFAULT_PALETTE = ["#2E7D32", "#1565C0", "#EF6C00", "#8E24AA", "#C62828", "#00838F"]


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)

    missing = [c for c in SCHEME_COLUMNS if c not in df.columns]
    if missing:
        raise KeyError(
            f"Missing composite scheme column(s): {missing}. "
            f"Run the composite scorer script (06f) first."
        )

    df = df.sort_values(BASE_COL, ascending=False).reset_index(drop=True)
    top_df = df.head(TOP_N).copy()

    genes = top_df[GENE_COL].tolist()
    for i, g in enumerate(genes):
        if g not in GENE_COLORS:
            GENE_COLORS[g] = DEFAULT_PALETTE[i % len(DEFAULT_PALETTE)]

    scheme_cols = list(SCHEME_COLUMNS.keys())
    scheme_labels = list(SCHEME_COLUMNS.values())
    n_schemes = len(scheme_cols)
    n_genes = len(genes)

    x = np.arange(n_schemes)
    bar_width = 0.8 / n_genes

    fig, ax = plt.subplots(figsize=(12, 7))

    for i, gene in enumerate(genes):
        row = top_df[top_df[GENE_COL] == gene].iloc[0]
        values = [row[col] for col in scheme_cols]
        offset = (i - n_genes / 2) * bar_width + bar_width / 2
        ax.bar(x + offset, values, width=bar_width,
               label=gene, color=GENE_COLORS[gene])

    ax.set_xticks(x)
    ax.set_xticklabels(scheme_labels, fontsize=10)
    ax.set_ylabel("Composite Priority Score")
    ax.set_title(
        f"Sensitivity Analysis — Top {n_genes} Receptors Across Weight Schemes",
        fontsize=13, fontweight="bold"
    )
    ax.set_ylim(0, 1.0)
    ax.legend(title="Receptor", loc="upper left", bbox_to_anchor=(1.01, 1),
               frameon=True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.yaxis.grid(True, alpha=0.3)
    ax.set_axisbelow(True)

    plt.tight_layout()

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")
    plt.close()


if __name__ == "__main__":
    main()