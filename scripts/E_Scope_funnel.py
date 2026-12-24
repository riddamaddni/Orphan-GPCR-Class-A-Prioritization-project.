"""
OGPP — Script 10f: Scope Funnel Diagram
------------------------------------------------------------------------------
Generates a simple funnel infographic showing the project's scope
narrowing logic: all human GPCRs -> orphan GPCRs -> Class A orphan
GPCRs -> final study set. Intended for the Introduction section /
first slide of your presentation, not a data-driven figure.

Widths are illustrative (a fixed visual funnel shape), NOT linearly
scaled to the actual counts, since 800 -> 21 would make later stages
invisible at true linear scale. Counts are shown as labels instead.

Edit STAGES below if your actual numbers or labels differ.

Output: figures/scope_funnel_diagram.png
"""

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
FIGURES_DIR = PROJECT_ROOT / "figures"
OUTPUT_FILE = FIGURES_DIR / "scope_funnel_diagram.png"

# (label, count, filter_note_below_this_stage)
STAGES = [
    ("All human GPCRs", "~800", "ligand unknown \u2192"),
    ("Orphan GPCRs", "~100\u2013120", "Class A subfamily only \u2192"),
    ("Class A Orphan GPCRs", "~35", "expression evidence +\nstudy scope narrowing \u2192"),
    ("Final study set", "21", None),
]

STAGE_COLORS = ["#B0BEC5", "#78909C", "#455A64", "#2E7D32"]

FUNNEL_TOP_WIDTH = 8.0     # relative width units, top of funnel
FUNNEL_BOTTOM_WIDTH = 2.2  # relative width units, bottom of funnel
STAGE_HEIGHT = 1.6
GAP = 0.5


def main():
    n = len(STAGES)
    fig, ax = plt.subplots(figsize=(7, 9))

    # Compute width at the top and bottom of each trapezoid stage,
    # linearly interpolated from full width down to narrow width —
    # illustrative funnel shape, not proportional to actual counts
    widths = [
        FUNNEL_TOP_WIDTH - (FUNNEL_TOP_WIDTH - FUNNEL_BOTTOM_WIDTH) * (i / n)
        for i in range(n + 1)
    ]

    y_top = n * (STAGE_HEIGHT + GAP)

    for i, (label, count, note) in enumerate(STAGES):
        w_top = widths[i]
        w_bottom = widths[i + 1]
        y1 = y_top - i * (STAGE_HEIGHT + GAP)
        y0 = y1 - STAGE_HEIGHT

        # Trapezoid: wider at top of this stage, narrower at bottom
        pts = [
            (-w_top / 2, y1), (w_top / 2, y1),
            (w_bottom / 2, y0), (-w_bottom / 2, y0),
        ]
        ax.add_patch(Polygon(pts, closed=True, facecolor=STAGE_COLORS[i],
                              edgecolor="white", linewidth=2))

        # Label + count, centered in the trapezoid
        ax.text(0, (y0 + y1) / 2 + 0.15, label,
                ha="center", va="center", fontsize=11.5,
                fontweight="bold", color="white")
        ax.text(0, (y0 + y1) / 2 - 0.3, count,
                ha="center", va="center", fontsize=13,
                color="white", alpha=0.95)

        # Filter-criterion note between this stage and the next
        if note:
            ax.text(w_top / 2 + 0.4, y0 + 0.05, note,
                    ha="left", va="center", fontsize=9,
                    style="italic", color="#333333")

    ax.set_xlim(-FUNNEL_TOP_WIDTH / 2 - 3.5, FUNNEL_TOP_WIDTH / 2 + 3.5)
    ax.set_ylim(-0.5, y_top + 1)
    ax.axis("off")
    ax.set_title(
        "OGPP Scope Narrowing — From All Human GPCRs to Final Study Set",
        fontsize=13, fontweight="bold", pad=20
    )

    plt.tight_layout()

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")

    plt.close()


if __name__ == "__main__":
    main()