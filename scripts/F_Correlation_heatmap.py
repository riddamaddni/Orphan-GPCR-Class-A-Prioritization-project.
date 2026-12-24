"""
OGPP — Script 10g: Component Correlation Heatmap
------------------------------------------------------------------------------
Generates a 5x5 pairwise Pearson correlation heatmap across the five
composite score components (Ps, Dn, Es, Nv_adj, Ga) across all 21
receptors. Annotated with exact correlation values.

Useful for Discussion: a strong Dn-Ga correlation would support the
methods caveat that both draw on Open Targets data and are not fully
independent evidence sources.

Input:  data/OGPP_composite_ranked_table.xlsx
Output: figures/component_correlation_heatmap.png
"""

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"

INPUT_FILE = DATA_DIR / "OGPP_composite_ranked_table.xlsx"
OUTPUT_FILE = FIGURES_DIR / "component_correlation_heatmap.png"

COMPONENTS = {
    "Ps_Drug_Score": "Ps",
    "Dn_score_700": "Dn",
    "Es": "Es",
    "Nv_adj": "Nv_adj",
    "Ga": "Ga",
}

MASK_UPPER_TRIANGLE = True


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)

    missing = [c for c in COMPONENTS if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required column(s): {missing}")

    comp_df = df[list(COMPONENTS.keys())].rename(columns=COMPONENTS)
    corr = comp_df.corr(method="pearson")

    mask = None
    if MASK_UPPER_TRIANGLE:
        mask = np.triu(np.ones_like(corr, dtype=bool), k=1)

    fig, ax = plt.subplots(figsize=(7, 6))

    sns.heatmap(
        corr,
        mask=mask,
        annot=True,
        fmt=".2f",
        cmap="RdBu_r",
        vmin=-1, vmax=1, center=0,
        square=True,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Pearson correlation (r)"},
        ax=ax,
    )

    ax.set_title(
        "Pairwise Correlation — Composite Score Components\n(n = 21 receptors)",
        fontsize=12.5, fontweight="bold", pad=15
    )

    plt.tight_layout()

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")

    # Print a quick text summary flagging any notably strong correlations
    print("\n--- Correlation summary (|r| > 0.5) ---")
    cols = corr.columns.tolist()
    found_strong = False
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            r = corr.iloc[i, j]
            if abs(r) > 0.5:
                found_strong = True
                print(f"{cols[i]} vs {cols[j]}: r = {r:.2f}")
    if not found_strong:
        print("No pairs exceed |r| = 0.5 — components appear reasonably "
              "independent.")

    plt.close()


if __name__ == "__main__":
    main()