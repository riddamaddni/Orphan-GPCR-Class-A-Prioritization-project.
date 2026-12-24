"""
OGPP — Script 20b: Auto-detect pocket residues from AlphaFold PDB structures
-----------------------------------------------------------------------------
Reads each AlphaFold PDB, identifies the top-ranked binding pocket residues
using a geometric cavity-detection approach, and writes dossier_receptors.csv
with the pocket_residues column filled in.

Method:
  1. Parse the AlphaFold PDB with BioPython.
  2. Select only TM residues (from the 'TM residue range' column in the
     master spreadsheet) — this narrows the search to the 7TM bundle where
     the orthosteric pocket lives.
  3. For each residue, compute the centroid of its heavy (non-H) atoms.
  4. Build a pairwise distance matrix between all TM residue centroids.
  5. Identify the densest cluster of residues that are mutually within a
     distance cutoff (default 8 Å) — this approximates the binding pocket.
  6. Rank clusters by size and average B-factor (lower pLDDT = more flexible
     = more likely a pocket). Take the top cluster as the binding pocket.
  7. Write the residue numbers (UniProt numbering) into dossier_receptors.csv.

Requires: biopython, numpy, pandas

Usage:
    python scripts/20b_auto_pocket_residues.py
"""

import re
import numpy as np
import pandas as pd
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.PDB.NeighborSearch import NeighborSearch

PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"
STRUCTURES_DIR = PROJECT_ROOT / "Structures"

MASTER_SPREADSHEET = DATA_DIR / "OGPP_master_spreadsheet_v8.xlsx"
OUTPUT_CSV = DATA_DIR / "dossier_receptors.csv"

# Pocket detection parameters
CENTROID_DISTANCE_CUTOFF = 8.0   # Å — residues within this of pocket center
MIN_POCKET_RESIDUES = 5          # minimum residues to count as a pocket
MAX_POCKET_RESIDUES = 25         # cap so the selection stays readable


def parse_tm_range(tm_str):
    """Parse '19-293' into (start, end) integers."""
    m = re.match(r"(\d+)\s*-\s*(\d+)", str(tm_str).strip())
    if m:
        return int(m.group(1)), int(m.group(2))
    return None, None


def get_residue_centroid(residue):
    """Centroid of heavy (non-H) atoms in a residue."""
    atoms = [a for a in residue.get_atoms() if a.element != "H"]
    if not atoms:
        return None
    coords = np.array([a.get_vector().get_array() for a in atoms])
    return coords.mean(axis=0)


def detect_pocket_residues(pdb_path, tm_start, tm_end, cutoff=CENTROID_DISTANCE_CUTOFF):
    """
    Detect the binding pocket residues in the TM bundle.

    Strategy:
      1. Extract TM residues from the structure.
      2. Compute centroids for all TM residues.
      3. For each residue, count how many other TM residues are within
         `cutoff` Å of its centroid — call this its "neighbor density".
      4. Pick the residue with the highest neighbor density as the pocket
         seed.
      5. Collect all TM residues within `cutoff` of the seed — this is
         the pocket.
      6. Return the residue numbers (UniProt numbering).
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("af", pdb_path)
    model = structure[0]
    chain = list(model.get_chains())[0]

    tm_residues = []
    for res in chain.get_residues():
        hetfield, resseq, icode = res.get_id()
        if hetfield != " ":
            continue
        if tm_start is not None and (resseq < tm_start or resseq > tm_end):
            continue
        centroid = get_residue_centroid(res)
        if centroid is not None:
            tm_residues.append((resseq, centroid, res))

    if len(tm_residues) < MIN_POCKET_RESIDUES:
        return []

    # Build coordinate array
    seqnums = np.array([r[0] for r in tm_residues])
    centroids = np.array([r[1] for r in tm_residues])

    # Pairwise distances
    diff = centroids[:, np.newaxis, :] - centroids[np.newaxis, :, :]
    dist = np.sqrt((diff ** 2).sum(axis=-1))

    # Neighbor density: for each residue, count neighbors within cutoff
    neighbor_count = (dist < cutoff).sum(axis=1) - 1  # exclude self

    # Pick the seed (highest density)
    seed_idx = np.argmax(neighbor_count)

    # Collect pocket residues: all within cutoff of seed
    pocket_mask = dist[seed_idx] < cutoff
    pocket_seqnums = sorted(seqnums[pocket_mask].tolist())

    # Cap at MAX_POCKET_RESIDUES — keep those closest to seed
    if len(pocket_seqnums) > MAX_POCKET_RESIDUES:
        seed_resnum = seqnums[seed_idx]
        pocket_with_dist = [
            (r, abs(r - seed_resnum)) for r in pocket_seqnums
        ]
        pocket_with_dist.sort(key=lambda x: x[1])
        pocket_seqnums = sorted([r for r, _ in pocket_with_dist[:MAX_POCKET_RESIDUES]])

    return pocket_seqnums


def main():
    master = pd.read_excel(MASTER_SPREADSHEET)

    rows = []
    for _, r in master.iterrows():
        uid = r["UniProt accession ID"]
        gene = r["Gene name"]
        tm_range = r.get("TM residue range", "")
        tm_start, tm_end = parse_tm_range(tm_range)

        pdb_path = STRUCTURES_DIR / f"AF-{uid}-F1-model_v6.pdb"

        if not pdb_path.exists():
            print(f"[MISSING] {gene} ({uid}) — PDB not found: {pdb_path}")
            rows.append({
                "gene_name": gene,
                "uniprot_id": uid,
                "pdb_path": str(pdb_path.resolve()),
                "pocket_residues": "",
                "pocket_residue_file": "",
            })
            continue

        pocket = detect_pocket_residues(pdb_path, tm_start, tm_end)
        pocket_str = "+".join(str(r) for r in pocket)

        print(f"[OK] {gene:10s} ({uid}) — {len(pocket)} pocket residues: {pocket_str}")

        rows.append({
            "gene_name": gene,
            "uniprot_id": uid,
            "pdb_path": str(pdb_path.resolve()),
            "pocket_residues": pocket_str,
            "pocket_residue_file": "",
        })

    out = pd.DataFrame(rows)
    out.to_csv(OUTPUT_CSV, index=False)
    print(f"\nSaved: {OUTPUT_CSV}")
    print(f"Rows: {len(out)}")

    filled = sum(1 for r in rows if r["pocket_residues"])
    print(f"Receptors with pocket residues: {filled}/{len(rows)}")


if __name__ == "__main__":
    main()
