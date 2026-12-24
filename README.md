<div align="center">

# Orphan GPCR Class A Prioritization

**A reproducible, evidence-integrating workflow for ranking orphan Class A G protein-coupled receptors.**

Structure confidence, predicted pocket properties, disease context, expression, genetic evidence, and paralogy-aware novelty are combined to support target review.

</div>

---

## At a Glance

| | |
| --- | --- |
| **Purpose** | Prioritize orphan Class A GPCRs for follow-up research |
| **Implementation** | Python scripts with CSV, Excel, structure, and figure outputs |
| **Core result** | Composite-ranked receptor table plus weight-sensitivity analysis |
| **Primary entry point** | `scripts/pipeline/19_Composite_scoring.py` |

## Scoring Model

The composite workflow combines five normalized evidence components with equal base weights:

| Component | Evidence represented |
| --- | --- |
| `Ps` | Predicted pocket druggability |
| `Dn` | Disease-neighborhood evidence |
| `Es` | Tissue expression |
| `Nv` | Novelty, adjusted for paralogy where available |
| `Ga` | Genetic association evidence |

$$\mathrm{Composite}=0.20Ps+0.20Dn+0.20Es+0.20Nv+0.20Ga$$

The scoring script also calculates alternative weight schemes and summarizes how stable the top-ranked receptors are to those choices. Rankings are prioritization hypotheses, not evidence of clinical validity or experimental druggability.

## Workflow

```mermaid
flowchart LR
    A[Receptor list and structures] --> B[Structure confidence and pocket profiling]
    B --> C[Network and disease evidence]
    A --> D[Expression and genetic evidence]
    A --> E[Sequence mapping and paralogy]
    C --> F[Normalize and merge components]
    D --> F
    E --> F
    B --> F
    F --> G[Composite ranking and sensitivity analysis]
    G --> H[Tables, figures, and receptor dossiers]
```

Scripts are grouped by purpose. Run commands from the repository root because some early pipeline scripts use root-relative input and output paths.

### Pipeline stages

| Stage | Scripts | Work performed |
| --- | --- | --- |
| Structure preparation | `01`–`05`, `20b` | Retrieve AlphaFold structures, filter by pLDDT, profile pockets, run quality checks, and merge structure-derived scores |
| Network and disease evidence | `06`, `06b`, `07`, `08` | Score STRING/Open Targets neighborhoods and perform silent-receptor checks and cross-checks |
| Expression evidence | `09`, `09b`, `09c` | Prepare, normalize, and merge expression data |
| Sequence and paralogy | `10`–`13`, `17b` | Retrieve sequences, classify BLAST hits, map identifiers, and adjust novelty for paralogy |
| Genetic evidence | `14`, `14b`, `15` | Score genetic associations and merge results into the master workbook |
| Integration and quality | `16`–`19`, `build_v9_spreadsheet.py` | Validate inputs, normalize novelty, build the v9 workbook, calculate composite ranks, and test weight sensitivity |
| Visualization | `scripts/visualization/` | Generate score, disease, expression, sensitivity, correlation, paralog, and structure figures |

The numbered scripts represent the project’s analysis history; not every stage is required for every rerun. Check each script’s input/output constants and use the matching versioned workbook before running it.

## Repository Layout

```text
.
├── cache/                   API response caches
├── data/                    Source tables, intermediate scores, and result workbooks
├── figures/                 Generated plots and structure renders
├── scripts/
│   ├── pipeline/            Numbered scoring and data-processing workflow
│   ├── utilities/           Small analysis and troubleshooting helpers
│   └── visualization/       Charts and PyMOL dossier figures
├── Structures/              AlphaFold PDB models
├── tests/
│   └── manual_checks/        Exploratory checks (not an automated test suite)
├── requirements.txt
└── results.txt
```

`data/` contains the component CSVs, versioned master spreadsheets, the final ranked table, sensitivity results, and GTEx-related inputs. Generated results are retained alongside inputs to make the current analysis state inspectable.

## Setup

Use Python 3.11 or newer. From the repository root in PowerShell:

```powershell
py -3.11 -m venv venv
.\venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

The repository includes a Windows BLAST installer under `data/`; it is stored with Git LFS because it exceeds GitHub’s regular per-file limit. Install Git LFS before cloning so the actual installer is downloaded:

```powershell
git lfs install
git clone https://github.com/riddamaddni/Orphan-GPCR-Class-A-Prioritization-project..git
```

Some structure-rendering steps require the PyMOL executable in addition to the Python packages. BLAST-dependent steps require the NCBI BLAST+ tools to be installed and available to the scripts.

## Running the Analysis

Run an individual stage from the repository root, for example:

```powershell
python scripts/pipeline/16_quality_check_full.py
python scripts/pipeline/19_Composite_scoring.py
```

The composite script expects `data/OGPP_master_spreadsheet_v9.xlsx` with the component columns `Ps_Drug_Score`, `Dn_score_700`, `Es`, `Nv_adj`, and `Ga`. It writes the ranked workbook and sensitivity analysis under `data/`.

For a complete rerun, follow the stage dependencies and versioned workbook inputs documented in each script. Several data-collection stages call external services and may require network access; cache contents can avoid repeating some requests.

## Credentials and Data Handling

- The BioGRID cross-check reads a one-line API key from `data/biogrid_api_key.txt`. Create that file locally when running the step; it is deliberately excluded from Git. Never commit API keys or tokens.
- `venv/`, `.venv/`, Python bytecode, and Office temporary lock files are excluded. Analysis inputs, CSVs, caches, figures, structures, and reports are tracked in the repository.
- The project contains third-party scientific data and generated outputs. Preserve their source attribution and terms when reusing or redistributing them.

## Outputs

Key current outputs include:

- `data/OGPP_composite_ranked_table.xlsx` and `.pdf`
- `data/OGPP_sensitivity_analysis.xlsx`
- `figures/` charts and receptor structure renders
- Versioned master workbooks in `data/`

No software license is currently declared in this repository. Add one before distributing the code under specific reuse terms.