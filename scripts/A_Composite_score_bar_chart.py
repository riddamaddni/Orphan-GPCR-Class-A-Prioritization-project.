"""
OGPP — Script 10a: Composite Score Bar Chart
------------------------------------------------------------------------------
Generates a horizontal bar chart of all 21 receptors' composite priority
scores (equal-weight scheme), color-coded by rank tier (Top 5 dossier
candidates / Runner-up / Lower priority), with score values labeled on
each bar.

Note: Composite_Base was computed using Nv_adj (paralogy-adjusted
novelty), not raw Nv — see Methods section for justification. This is
noted as a subtitle on the figure itself.

Input:  data/OGPP_composite_ranked_table.xlsx
Output: figures/composite_score_barchart.png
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
OUTPUT_FILE = FIGURES_DIR / "composite_score_barchart.png"

COMPOSITE_COL = "Composite_Base"
TOP_TIER_CUTOFF = 5   # change to 6 if you're doing 6 dossiers

TIER_COLORS = {
    "Top tier (Dossier candidates)": "#2E7D32",
    "Runner-up": "#F9A825",
    "Lower priority": "#B0BEC5",
}


def assign_tier(rank: int) -> str:
    if rank <= TOP_TIER_CUTOFF:
        return "Top tier (Dossier candidates)"
    elif rank <= 10:
        return "Runner-up"
    else:
        return "Lower priority"


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)

    if COMPOSITE_COL not in df.columns:
        raise KeyError(
            f"Column '{COMPOSITE_COL}' not found. "
            f"Available columns: {list(df.columns)}"
        )

    df = df.sort_values(COMPOSITE_COL, ascending=False).reset_index(drop=True)
    df["Rank"] = range(1, len(df) + 1)
    df["Tier"] = df["Rank"].apply(assign_tier)
    df["Color"] = df["Tier"].map(TIER_COLORS)

    fig, ax = plt.subplots(figsize=(9, 10))

    bars = ax.barh(df["Gene name"], df[COMPOSITE_COL], color=df["Color"])
    ax.invert_yaxis()  # Rank 1 at top

    for bar, score in zip(bars, df[COMPOSITE_COL]):
        ax.text(
            bar.get_width() + 0.01,
            bar.get_y() + bar.get_height() / 2,
            f"{score:.2f}",
            va="center", fontsize=9
        )

    ax.set_xlabel("Composite Priority Score (Equal-Weight Scheme)")
    ax.set_title(
        "Composite Priority Score — All 21 Class A Orphan GPCRs",
        fontsize=13, fontweight="bold", pad=20
    )
    ax.set_xlim(0, max(df[COMPOSITE_COL]) * 1.15)

    legend_elements = [Patch(facecolor=c, label=t) for t, c in TIER_COLORS.items()]
    ax.legend(handles=legend_elements, loc="lower right", frameon=True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0, 0, 1, 0.96])

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")

    plt.close()


if __name__ == "__main__":
    main()