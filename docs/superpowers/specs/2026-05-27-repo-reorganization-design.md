# Repo Reorganization Design

**Date:** 2026-05-27
**Author:** Lorenzo Favaro
**Status:** Approved

---

## Overview

Reorganize the *Osmia rufa* on-target dsRNA design pipeline from a flat collection of scripts into a structured Python package following the patterns established in `RIsearch_pipeline` (commands + services) and `dsRNA_pipeline` (OrthoDB CDS fetching, Typer CLI).

Key changes:
- Replace NCBI FASTA extraction (`extract_sequences.py`) with OrthoDB-based CDS fetching
- Structure code as a proper Python package (`on_target_dsrna`) with `commands/` and `services/` layers
- Add Typer CLI (`on-target-dsrna`) with individual step commands and a `run-all` command
- Move Perl/shell helper scripts into `src/on_target_dsrna/tools/`
- Manage dependencies with `uv` and `pyproject.toml`

---

## Architecture

### Package Structure

```
src/
└── on_target_dsrna/
    ├── __init__.py
    ├── cli.py                     ← Typer app, registers all commands
    ├── _logging.py                ← loguru setup
    ├── models.py                  ← dataclasses/enums (Gene, etc.)
    ├── commands/
    │   ├── __init__.py
    │   ├── fetch_cds.py           ← `fetch` command
    │   ├── align.py               ← `align` command
    │   ├── rank_sirnas.py         ← `rank` command
    │   └── analyze_windows.py    ← `windows` command
    ├── services/
    │   ├── __init__.py
    │   ├── orthodb.py             ← OrthoDB REST API
    │   ├── alignment.py           ← pyfamsa MSA + plotting
    │   ├── sirna_ranking.py       ← wraps RNAxs Perl pipeline
    │   └── window_analysis.py    ← sliding window scoring
    └── tools/
        ├── RNAxs_21.pl
        ├── get_all_sirnas_21.py
        ├── run_rnaxs_single_21.sh
        └── conv_output_to_tsv.pl
```

### Layer Separation (same pattern as RIsearch_pipeline)

- **commands/**: Typer entry points. Parse CLI args, validate inputs, call services, handle errors. No business logic.
- **services/**: Business logic classes and functions. No Typer imports. Testable independently.
- **tools/**: External Perl/shell scripts. Referenced via `Path(__file__).parent.parent / "tools"`.

### CLI Commands

```bash
on-target-dsrna fetch      # Step 1: OrthoDB → data/clean/
on-target-dsrna align      # Step 2: MSA + plots → output/alignments/ + output/plots/
on-target-dsrna rank       # Step 3: RNAxs ranking → output/rnaxs/
on-target-dsrna windows    # Step 4: sliding window analysis → output/rnaxs/
on-target-dsrna run-all    # Steps 1–4 in sequence
```

---

## Data Flow

### Inputs

```
data/raw/
  gene_ids.txt       ← gene names (column 3, same format as current)
  organisms.txt      ← list of target organisms (new file)
```

**`organisms.txt` format:** one organism name per line, matching OrthoDB species names exactly (e.g. `Apis mellifera`, `Bombyx mori`). These names are matched against the organism metadata embedded in OrthoDB FASTA headers. Blank lines and `#` comments are ignored.

The NCBI genome FASTA (`GCF_907164935.1_iOsmBic2.1_cds_from_genomic.fna.gz`) is no longer required.

### Step 1: fetch (replaces extract_sequences.py + select_longest_sequence.py)

```
gene_ids.txt + organisms.txt
  → services/orthodb.py:
      find_cluster_for_gene(gene_name, taxon="6656")  ← Arthropoda
      fetch_fasta(cluster_id, seq_type="CDS")         ← all organisms
  → services/alignment.py:
      msa(sequences)  ← pyfamsa on all fetched CDS
  → per organism: select longest CDS from MSA
  → data/clean/<GeneName>.fasta  (one seq per organism)
```

**Why MSA before selection:** Multiple CDS for one organism (isoforms) are aligned together with other organisms' sequences. "Longest per organism" means: de-gap each sequence (remove alignment gap characters), compare ungapped lengths, keep the longest. This ensures representative, non-redundant CDS coverage per organism while using the MSA to confirm homology.

### Step 2: align

```
data/clean/*.fasta
  → services/alignment.py:
      pyfamsa MSA per gene
      identity matrix
      alignment plot + heatmap
  → output/alignments/<Gene>_alignment.fasta
  → output/plots/<Gene>_alignment_plot.png
  → output/plots/<Gene>_identity_matrix.png
```

### Step 3: rank

```
data/clean/*.fasta
  → services/sirna_ranking.py:
      calls tools/get_all_sirnas_21.py  ← generates 21-bp candidates
      calls tools/RNAxs_21.pl           ← thermodynamic ranking
      converts PS → PDF
  → output/rnaxs/<Gene>/
```

### Step 4: windows

```
output/rnaxs/<Gene>/  (ranked candidates + lunp accessibility)
  → services/window_analysis.py:
      sliding window analysis (300–500 bp windows)
      Σ(1/rank) combined score
  → output/rnaxs/<Gene>/<Gene>_window_by_*.csv + *.pdf
```

---

## Component Details

### services/orthodb.py

Ported from `dsRNA_pipeline/utils/orthodb.py`:

```python
BASE_URL = "https://data.orthodb.org/current"

def fetch_orthodb_data(endpoint: str, params: dict) -> dict
def fetch_fasta(cluster_id: str, seq_type: str = "CDS") -> str
def find_cluster_for_gene(gene_name: str, taxon: str = "6656") -> str | None
```

Dependencies: `httpx`, `loguru`

### services/alignment.py

Wraps existing `run_pyfamsa_plots.py` + `plot_alignments.py` logic:

```python
class AlignmentService:
    def align(self, sequences: list[SeqRecord]) -> MultipleSeqAlignment
    def select_longest_per_organism(self, alignment: MultipleSeqAlignment,
                                    organisms: list[str]) -> list[SeqRecord]
    def plot_alignment(self, alignment: MultipleSeqAlignment, output_path: Path)
    def plot_identity_matrix(self, alignment: MultipleSeqAlignment, output_path: Path)
```

### services/sirna_ranking.py

```python
class SiRNARankingService:
    TOOLS_DIR = Path(__file__).parent / "tools"
    # = src/on_target_dsrna/tools/ at runtime

    def generate_candidates(self, fasta_path: Path, output_dir: Path)
        # subprocess: sys.executable tools/get_all_sirnas_21.py
    def rank_candidates(self, candidates_path: Path, output_dir: Path)
        # subprocess: perl tools/RNAxs_21.pl
        # ViennaRNA tools loaded from /home/projects/rth/sirna_uchida/bin/
    def convert_ps_to_pdf(self, output_dir: Path)
        # ps2pdf or ghostscript via subprocess
```

`run_rnaxs_single_21.sh` is not called directly; its logic is reproduced in `rank_candidates` to avoid shell path issues. The ViennaRNA bin path (`/home/projects/rth/sirna_uchida/bin/`) is configurable via env var `VIENNARNA_BIN` with that path as default.

### services/window_analysis.py

Refactored from `analyze_windows.py`. Pure Python, no subprocess. Handles:
- Sliding window (300–500 bp, configurable)
- Rank-based scoring: count of good candidates per window, Σ(1/rank) combined score
- lunp accessibility integration
- CSV + PDF output

### models.py

```python
@dataclass
class Gene:
    name: str
    tc_id: str | None = None
    ib_id: str | None = None

@dataclass
class WindowResult:
    gene: str
    window_start: int
    window_end: int
    good_count: int
    combined_score: float
```

---

## pyproject.toml (new)

```toml
[project]
name = "on-target-dsrna"
version = "0.1.0"
requires-python = ">=3.11"
dependencies = [
  "biopython",
  "httpx",
  "loguru",
  "matplotlib",
  "pyfamsa",
  "rich",
  "seaborn",
  "typer",
]

[project.scripts]
on-target-dsrna = "on_target_dsrna.cli:entrypoint"

[tool.uv]
package = true
```

---

## Files Removed

| File | Reason |
|------|--------|
| `src/extract_sequences.py` | Replaced by `commands/fetch_cds.py` + `services/orthodb.py` |
| `src/select_longest_sequence.py` | Logic absorbed into `services/alignment.py` |
| `src/run_pyfamsa_plots.py` | Replaced by `commands/align.py` + `services/alignment.py` |
| `src/analyze_windows.py` | Replaced by `commands/analyze_windows.py` + `services/window_analysis.py` |
| `src/run_rnaxs_single_21.sh` | Moved to `tools/`, wrapped by `services/sirna_ranking.py` |
| `src/RNAxs_21.pl` | Moved to `tools/` |
| `src/get_all_sirnas_21.py` | Moved to `tools/` |
| `src/conv_output_to_tsv.pl` | Moved to `tools/` |
| `src/plot_alignments.py` | Logic absorbed into `services/alignment.py` |

---

## Files Kept / Moved

| Old path | New path | Notes |
|----------|----------|-------|
| `src/RNAxs_21.pl` | `src/on_target_dsrna/tools/RNAxs_21.pl` | Unchanged content |
| `src/run_rnaxs_single_21.sh` | `src/on_target_dsrna/tools/run_rnaxs_single_21.sh` | Unchanged content |
| `src/get_all_sirnas_21.py` | `src/on_target_dsrna/tools/get_all_sirnas_21.py` | Unchanged content |
| `src/conv_output_to_tsv.pl` | `src/on_target_dsrna/tools/conv_output_to_tsv.pl` | Unchanged content |
| `data/clean/*.fasta` | `data/clean/*.fasta` | Now populated by `fetch` command |
| `data/raw/gene_ids.txt` | `data/raw/gene_ids.txt` | Unchanged |
| `output/` | `output/` | Structure unchanged |

---

## Error Handling

- OrthoDB API failures: logged as warnings, gene skipped, logged to `output/fetch_errors.log`
- Missing cluster for gene: logged, skipped
- MSA failures: logged, gene skipped
- RNAxs subprocess failures: logged with stderr, raised as exception
- All errors surface via `loguru` + `rich` console output

---

## Out of Scope

- Off-target analysis (separate pipeline)
- Automated tests (can be added later)
- Config YAML file (not needed at this stage; all params via CLI flags)
