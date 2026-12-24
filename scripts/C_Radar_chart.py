"""
OGPP — Script 10d: Radar / Spider Chart — Top Receptor Component Profiles
------------------------------------------------------------------------------
Generates an overlaid radar chart showing the five composite score
components (Ps, Dn, Es, Nv_adj, Ga) for your top-ranked receptors,
one colored polygon per receptor. All components are already on a
0-1 scale (per your normalization convention), so no extra scaling
is applied.

Input:  data/OGPP_composite_ranked_table.xlsx
Output: figures/top_receptors_radar_chart.png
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
OUTPUT_FILE = FIGURES_DIR / "top_receptors_radar_chart.png"

GENE_COL = "Gene name"
COMPOSITE_COL = "Composite_Base"

# Axis order and display labels
COMPONENTS = [
    ("Ps_Drug_Score", "Ps\n(Structural)"),
    ("Dn_score_700", "Dn\n(Network)"),
    ("Es", "Es\n(Expression)"),
    ("Nv_adj", "Nv_adj\n(Novelty)"),
    ("Ga", "Ga\n(Genetic)"),
]

TOP_N = 5   # change to 6 if presenting 6 receptors

# Distinct, high-contrast colors — extend this list if TOP_N > 6
COLORS = ["#2E7D32", "#1565C0", "#EF6C00", "#8E24AA", "#C62828", "#00838F"]


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)

    component_cols = [c for c, _ in COMPONENTS]
    required = component_cols + [GENE_COL, COMPOSITE_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required column(s): {missing}")

    df = df.sort_values(COMPOSITE_COL, ascending=False).reset_index(drop=True)
    top_df = df.head(TOP_N)

    labels = [label for _, label in COMPONENTS]
    n_axes = len(labels)

    # Angle for each axis, evenly spaced around the circle
    angles = np.linspace(0, 2 * np.pi, n_axes, endpoint=False).tolist()
    angles += angles[:1]  # close the loop

    fig, ax = plt.subplots(figsize=(8, 8), subplot_kw=dict(polar=True))

    for i, (_, row) in enumerate(top_df.iterrows()):
        values = [row[c] for c, _ in COMPONENTS]
        values += values[:1]  # close the loop

        color = COLORS[i % len(COLORS)]
        ax.plot(angles, values, linewidth=2, linestyle="solid",
                label=row[GENE_COL], color=color)
        ax.fill(angles, values, color=color, alpha=0.15)

    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(labels, fontsize=10)

    ax.set_ylim(0, 1)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticklabels(["0.2", "0.4", "0.6", "0.8", "1.0"], fontsize=8, color="gray")

    ax.set_title(
        f"Component Score Profiles — Top {TOP_N} Priority Receptors",
        fontsize=13, fontweight="bold", pad=30
    )

    ax.legend(loc="upper right", bbox_to_anchor=(1.3, 1.1), frameon=True)

    plt.tight_layout()

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")

    plt.close()


if __name__ == "__main__":
    main()
    