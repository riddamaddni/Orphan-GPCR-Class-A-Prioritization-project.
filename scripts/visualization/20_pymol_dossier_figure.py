"""
OGPP — Script 08: Batch PyMOL Dossier Figure Generator
------------------------------------------------------------------------------
WHAT THIS SCRIPT DOES:

For each receptor listed in your config CSV, this script:
  1. Loads the AlphaFold PDB structure
  2. Colors the whole structure by pLDDT confidence (blue=high, red=low),
     using the B-factor column where AlphaFold stores pLDDT
  3. Selects the top-ranked pocket residues (from your DoGSiteScorer
     output) and highlights them
  4. Renders and saves TWO images per receptor:
       - <gene>_full.png    : full structure, pLDDT-colored
       - <gene>_pocket.png  : zoomed pocket close-up with surface
  5. Moves to the next receptor and repeats

This replaces doing Steps 2-5 of the PyMOL procedure by hand, six
times over — same camera/rendering settings every time, so your
dossier figures look like a matched set.

------------------------------------------------------------------------------
HOW TO RUN:

  1. Install PyMOL open-source into your venv (one-time):
         pip install pymol-open-source

  2. Fill in the config CSV described below.

  3. Run headless (no GUI popup) from your terminal:
         pymol -cq scripts\\visualization\\20_pymol_dossier_figure.py

     NOTE: this must be run via the `pymol` command, not plain `python`,
     because it imports pymol.cmd which needs PyMOL's own launcher.
     If `pymol -cq` isn't recognized, use the full path to your venv's
     installed pymol executable, or run:
         python -m pymol -cq scripts\\visualization\\20_pymol_dossier_figure.py

------------------------------------------------------------------------------
CONFIG CSV FORMAT — create this file yourself:
    data/dossier_receptors.csv

Columns (all required except pocket_residue_file):
    gene_name         e.g. GPR26
    uniprot_id         e.g. Q8NDV2
    pdb_path           full path to the .pdb file
    pocket_residues     residue numbers for the top pocket, "+"-separated
                        e.g. 45+48+52+89+93+112+156
                        (pull these from your DoGSiteScorer _desc.txt /
                        residue-list output for that receptor's top-
                        ranked pocket — Script 03's output folder)
    pocket_residue_file  OPTIONAL — path to a plain text file containing
                        residue numbers (one per line, or comma/space
                        separated) INSTEAD of typing them in the CSV.
                        Leave blank if using pocket_residues directly.

Example row:
    GPR26,Q8NDV2,C:\\...\\structures\\Q8NDV2.pdb,45+48+52+89+93+112+156,

If both pocket_residues and pocket_residue_file are blank for a row,
that receptor is SKIPPED with a warning (better than silently
rendering a wrong/empty pocket selection).
------------------------------------------------------------------------------
"""

import csv
import re
from pathlib import Path

from pymol import cmd

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"

CONFIG_CSV = DATA_DIR / "dossier_receptors.csv"

IMAGE_SIZE = 800       # pixels, square
IMAGE_DPI = 150
PLDDT_MIN = 50          # color scale lower bound
PLDDT_MAX = 90          # color scale upper bound
POCKET_ZOOM_BUFFER = 8  # angstroms of padding around pocket in close-up


def parse_residue_list(raw: str) -> str:
    """Normalize a residue list (from CSV cell or file) into PyMOL's
    '+'-separated selection syntax, e.g. '45+48+52'."""
    # Accept "+", ",", whitespace, or newlines as separators
    numbers = re.split(r"[+,\s]+", raw.strip())
    numbers = [n for n in numbers if n.isdigit()]
    if not numbers:
        raise ValueError(f"No valid residue numbers found in: {raw!r}")
    return "+".join(numbers)


def load_pocket_residues(row: dict) -> str:
    inline = (row.get("pocket_residues") or "").strip()
    if inline:
        return parse_residue_list(inline)

    file_path = (row.get("pocket_residue_file") or "").strip()
    if file_path:
        p = Path(file_path)
        if not p.exists():
            raise FileNotFoundError(f"pocket_residue_file not found: {p}")
        return parse_residue_list(p.read_text())

    raise ValueError(
        "No pocket_residues or pocket_residue_file provided — "
        "fill in one of these columns in the config CSV."
    )


def render_receptor(row: dict):
    gene = row["gene_name"].strip()
    pdb_path = row["pdb_path"].strip()

    print(f"\n=== {gene} ===")

    if not Path(pdb_path).exists():
        print(f"SKIPPED — PDB file not found: {pdb_path}")
        return

    try:
        pocket_sel = load_pocket_residues(row)
    except (ValueError, FileNotFoundError) as e:
        print(f"SKIPPED — {e}")
        return

    obj_name = gene.lower()

    # Clean slate each receptor so settings/selections don't leak over
    cmd.reinitialize()
    cmd.load(pdb_path, obj_name)

    # --- Base rendering setup ---
    cmd.hide("everything")
    cmd.show("cartoon", obj_name)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)

    # Color by pLDDT (stored in B-factor column by AlphaFold)
    cmd.spectrum("b", "blue_white_red", obj_name,
                 minimum=PLDDT_MIN, maximum=PLDDT_MAX)

    # --- View 1: full structure, pLDDT-colored ---
    cmd.orient(obj_name)
    cmd.ray(IMAGE_SIZE, IMAGE_SIZE)
    full_out = FIGURES_DIR / f"{gene}_full.png"
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    cmd.png(str(full_out), dpi=IMAGE_DPI)
    print(f"Saved: {full_out}")

    # --- Pocket selection + highlight ---
    cmd.select("pocket", f"{obj_name} and resi {pocket_sel}")
    n_atoms = cmd.count_atoms("pocket")
    if n_atoms == 0:
        print(f"WARNING — pocket selection matched 0 atoms for {gene}. "
              f"Check residue numbers against the actual PDB numbering "
              f"(AlphaFold residue numbers should match UniProt sequence "
              f"positions, but always verify).")
    cmd.show("sticks", "pocket")
    cmd.color("yellow", "pocket")

    # --- View 2: pocket close-up with transparent surface ---
    cmd.show("surface", obj_name)
    cmd.set("transparency", 0.3)
    cmd.zoom("pocket", buffer=POCKET_ZOOM_BUFFER)
    cmd.ray(IMAGE_SIZE, IMAGE_SIZE)
    pocket_out = FIGURES_DIR / f"{gene}_pocket.png"
    cmd.png(str(pocket_out), dpi=IMAGE_DPI)
    print(f"Saved: {pocket_out}")


def main():
    if not CONFIG_CSV.exists():
        raise FileNotFoundError(
            f"Config CSV not found: {CONFIG_CSV}\n"
            f"Create it first — see the format documented at the top of "
            f"this script."
        )

    with open(CONFIG_CSV, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    if not rows:
        print("Config CSV is empty — nothing to render.")
        return

    print(f"Found {len(rows)} receptor(s) in config. Rendering...")

    for row in rows:
        render_receptor(row)

    print(f"\nDone. Figures saved to: {FIGURES_DIR}")


if __name__ == "__main__":
    main()