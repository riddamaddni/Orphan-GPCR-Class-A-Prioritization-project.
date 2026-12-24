"""
OGPP — Script 10h: Paralogy Network Graph
------------------------------------------------------------------------------
Generates a node-edge network diagram of BLAST best-hit relationships:
each of your 21 study receptors is a node, connected to its best
non-self BLAST hit (which may be another study receptor, or an
external characterized/emerging-pharmacology gene). Edge presence
requires Identity_Pct >= MIN_IDENTITY_TO_DRAW (default 30, matching
your Band threshold) — below-threshold hits are not meaningful
paralogs and are omitted to avoid cluttering the graph.

Node color indicates category:
  - Study receptor (orphan, one of your 21)
  - Characterized paralog hit (confirmed ligand — Tier 1)
  - Emerging-pharmacology hit (orphan but with candidate leads — Tier 2)

Edge thickness scales with Identity_Pct.

Requires: pip install networkx

Input:  data/OGPP_composite_ranked_table.xlsx (or any version with
        Gene name, Best_Non_Self_Hit, Identity_Pct, Paralogy_Tier)
Output: figures/paralogy_network_graph.png
"""

import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"

INPUT_FILE = DATA_DIR / "OGPP_composite_ranked_table.xlsx"
OUTPUT_FILE = FIGURES_DIR / "paralogy_network_graph.png"

GENE_COL = "Gene name"
HIT_COL = "Best_Non_Self_Hit"
IDENTITY_COL = "Identity_Pct"
TIER_COL = "Paralogy_Tier"   # from Script 06e output

MIN_IDENTITY_TO_DRAW = 30.0  # matches your Band threshold (Below-threshold excluded)

NODE_COLORS = {
    "study_receptor": "#2E7D32",
    "characterized_hit": "#C62828",
    "emerging_hit": "#F9A825",
}


def classify_hit_node(tier: str) -> str:
    if isinstance(tier, str) and tier.startswith("Tier 1"):
        return "characterized_hit"
    if isinstance(tier, str) and tier.startswith("Tier 2"):
        return "emerging_hit"
    return None  # Tier 3 / no penalty — hit may be another study receptor


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)

    required = [GENE_COL, HIT_COL, IDENTITY_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required column(s): {missing}")

    has_tier = TIER_COL in df.columns
    if not has_tier:
        print(f"WARNING — '{TIER_COL}' column not found. All external hit "
              f"nodes will be colored generically since Tier info is "
              f"unavailable. Run Script 06e first for full categorization.")

    study_genes_upper = set(df[GENE_COL].astype(str).str.upper())

    G = nx.Graph()
    node_categories = {}

    for _, row in df.iterrows():
        gene = str(row[GENE_COL])
        hit = str(row[HIT_COL]).strip()
        identity = pd.to_numeric(row[IDENTITY_COL], errors="coerce")

        G.add_node(gene)
        node_categories[gene] = "study_receptor"

        if pd.isna(identity) or identity < MIN_IDENTITY_TO_DRAW:
            continue  # skip below-threshold / noise hits

        G.add_edge(gene, hit, weight=identity)

        if hit.upper() in study_genes_upper:
            # Hit is itself one of the 21 study receptors (e.g. GPR26<->GPR78)
            node_categories.setdefault(hit, "study_receptor")
        else:
            tier_cat = classify_hit_node(row[TIER_COL]) if has_tier else "characterized_hit"
            node_categories[hit] = tier_cat or "characterized_hit"

    if G.number_of_edges() == 0:
        print("No edges above the identity threshold — nothing to draw.")
        return

    node_colors = [NODE_COLORS[node_categories.get(n, "characterized_hit")]
                    for n in G.nodes()]

    edge_weights = [G[u][v]["weight"] for u, v in G.edges()]
    edge_widths = [0.3 + (w / 100.0) * 4.5 for w in edge_weights]

    pos = nx.spring_layout(G, seed=42, k=0.9)

    fig, ax = plt.subplots(figsize=(11, 9))

    nx.draw_networkx_edges(G, pos, width=edge_widths, edge_color="#B0BEC5",
                            ax=ax)
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=650,
                            edgecolors="white", linewidths=1.2, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=8.5, font_weight="bold", ax=ax)

    edge_labels = {(u, v): f"{G[u][v]['weight']:.0f}%" for u, v in G.edges()}
    nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_labels,
                                  font_size=7, ax=ax)

    legend_elements = [
        Patch(facecolor=NODE_COLORS["study_receptor"], label="Study receptor (orphan)"),
        Patch(facecolor=NODE_COLORS["characterized_hit"], label="Characterized paralog hit"),
        Patch(facecolor=NODE_COLORS["emerging_hit"], label="Emerging-pharmacology hit"),
    ]
    ax.legend(handles=legend_elements, loc="upper left", frameon=True, fontsize=9)

    ax.set_title(
        f"Paralogy Network — Best BLAST Hits (\u2265{MIN_IDENTITY_TO_DRAW:.0f}% identity)",
        fontsize=13, fontweight="bold"
    )
    ax.axis("off")

    plt.tight_layout()

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    print(f"Saved: {OUTPUT_FILE}")

    plt.close()


if __name__ == "__main__":
    main()