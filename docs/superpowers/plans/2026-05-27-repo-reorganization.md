# Repo Reorganization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Reorganize the on-target dsRNA pipeline into a structured Python package (`on_target_dsrna`) with Typer CLI, commands/services layers, and OrthoDB-based CDS fetching replacing the NCBI FASTA extraction.

**Architecture:** `src/on_target_dsrna/` package with `commands/` (thin Typer entry points), `services/` (business logic), and `tools/` (Perl/shell scripts). Ported OrthoDB client from `dsRNA_pipeline`. All old flat scripts in `src/` are removed.

**Tech Stack:** Python 3.14, Typer, Biopython, pyfamsa, httpx, loguru, rich, matplotlib, seaborn, pandas, numpy, uv

---

## File Map

**Create:**
- `pyproject.toml` — package metadata, deps, entry point
- `src/on_target_dsrna/__init__.py`
- `src/on_target_dsrna/cli.py` — Typer app
- `src/on_target_dsrna/_logging.py` — loguru setup
- `src/on_target_dsrna/models.py` — Gene, WindowResult dataclasses
- `src/on_target_dsrna/commands/__init__.py`
- `src/on_target_dsrna/commands/fetch_cds.py`
- `src/on_target_dsrna/commands/align.py`
- `src/on_target_dsrna/commands/rank_sirnas.py`
- `src/on_target_dsrna/commands/analyze_windows.py`
- `src/on_target_dsrna/services/__init__.py`
- `src/on_target_dsrna/services/orthodb.py`
- `src/on_target_dsrna/services/alignment.py`
- `src/on_target_dsrna/services/sirna_ranking.py`
- `src/on_target_dsrna/services/window_analysis.py`
- `data/raw/organisms.txt` — placeholder with example organisms

**Move (git mv):**
- `src/RNAxs_21.pl` → `src/on_target_dsrna/tools/RNAxs_21.pl`
- `src/get_all_sirnas_21.py` → `src/on_target_dsrna/tools/get_all_sirnas_21.py`
- `src/run_rnaxs_single_21.sh` → `src/on_target_dsrna/tools/run_rnaxs_single_21.sh`
- `src/conv_output_to_tsv.pl` → `src/on_target_dsrna/tools/conv_output_to_tsv.pl`

**Delete:**
- `src/extract_sequences.py`
- `src/select_longest_sequence.py`
- `src/run_pyfamsa_plots.py`
- `src/plot_alignments.py`
- `src/analyze_windows.py`

**Modify:**
- `CLAUDE.md` — update to reflect new structure and commands

---

## Task 1: Scaffold — pyproject.toml, package skeleton, move tools

**Files:**
- Create: `pyproject.toml`
- Create: `src/on_target_dsrna/__init__.py`
- Create: `src/on_target_dsrna/commands/__init__.py`
- Create: `src/on_target_dsrna/services/__init__.py`
- Create: `src/on_target_dsrna/tools/__init__.py` (empty, marks it Python-accessible)
- Move: `src/{RNAxs_21.pl,get_all_sirnas_21.py,run_rnaxs_single_21.sh,conv_output_to_tsv.pl}` → `src/on_target_dsrna/tools/`

- [ ] **Step 1: Create pyproject.toml**

```toml
[project]
name = "on-target-dsrna"
version = "0.1.0"
description = "On-target dsRNA/siRNA design pipeline for Osmia rufa"
readme = "README.md"
requires-python = ">=3.14"
dependencies = [
  "biopython",
  "httpx",
  "loguru",
  "matplotlib",
  "numpy",
  "pandas",
  "pyfamsa",
  "rich>=14.0.0",
  "seaborn",
  "typer",
]

[project.scripts]
on-target-dsrna = "on_target_dsrna.cli:entrypoint"

[dependency-groups]
dev = [
  "pytest",
  "ruff",
]

[tool.pytest.ini_options]
pythonpath = ["src"]
testpaths = ["tests"]

[tool.uv]
package = true
```

- [ ] **Step 2: Create package skeleton directories and empty `__init__.py` files**

```bash
mkdir -p src/on_target_dsrna/commands
mkdir -p src/on_target_dsrna/services
mkdir -p src/on_target_dsrna/tools
touch src/on_target_dsrna/__init__.py
touch src/on_target_dsrna/commands/__init__.py
touch src/on_target_dsrna/services/__init__.py
```

- [ ] **Step 3: Move tools into package with git mv**

```bash
git mv src/RNAxs_21.pl src/on_target_dsrna/tools/RNAxs_21.pl
git mv src/get_all_sirnas_21.py src/on_target_dsrna/tools/get_all_sirnas_21.py
git mv src/run_rnaxs_single_21.sh src/on_target_dsrna/tools/run_rnaxs_single_21.sh
git mv src/conv_output_to_tsv.pl src/on_target_dsrna/tools/conv_output_to_tsv.pl
```

- [ ] **Step 4: Install the package in editable mode**

```bash
uv pip install -e .
```

Expected: No errors. Package `on_target_dsrna` is importable.

- [ ] **Step 5: Verify import works**

```bash
python -c "import on_target_dsrna; print('OK')"
```

Expected output: `OK`

- [ ] **Step 6: Commit**

```bash
git add pyproject.toml src/on_target_dsrna/
git commit -m "feat: scaffold on_target_dsrna package and move tools"
```

---

## Task 2: models.py + _logging.py

**Files:**
- Create: `src/on_target_dsrna/models.py`
- Create: `src/on_target_dsrna/_logging.py`

- [ ] **Step 1: Create `src/on_target_dsrna/_logging.py`**

```python
"""Logging configuration using loguru."""
import sys
from loguru import logger


def setup_logging(verbose: bool = False) -> None:
    """Configure loguru: INFO by default, DEBUG if verbose."""
    logger.remove()
    level = "DEBUG" if verbose else "INFO"
    logger.add(
        sys.stderr,
        level=level,
        colorize=True,
        format="<green>{time:HH:mm:ss}</green> | <level>{level: <8}</level> | {message}",
    )
```

- [ ] **Step 2: Create `src/on_target_dsrna/models.py`**

```python
"""Domain dataclasses for the on-target dsRNA pipeline."""
from dataclasses import dataclass


@dataclass
class Gene:
    """A target gene read from gene_ids.txt."""
    name: str
    tc_id: str | None = None
    ib_id: str | None = None


@dataclass
class WindowResult:
    """Best sliding-window result for one scoring metric."""
    gene: str
    window_size: int
    window_start: int
    metric_value: float
    metric_name: str  # "avg_rank", "good_density", "recip_rank_sum"
```

- [ ] **Step 3: Verify imports**

```bash
python -c "from on_target_dsrna.models import Gene, WindowResult; print(Gene('test'))"
```

Expected: `Gene(name='test', tc_id=None, ib_id=None)`

- [ ] **Step 4: Commit**

```bash
git add src/on_target_dsrna/_logging.py src/on_target_dsrna/models.py
git commit -m "feat: add models and logging setup"
```

---

## Task 3: services/orthodb.py

**Files:**
- Create: `src/on_target_dsrna/services/orthodb.py`

Ported from `dsRNA_pipeline/utils/orthodb.py`, adapted so `fetch_fasta` fetches ALL organisms (no taxon filter) and `find_cluster_for_gene` takes only `gene_name + taxon`.

- [ ] **Step 1: Create `src/on_target_dsrna/services/orthodb.py`**

```python
"""OrthoDB REST API client.

Ported from dsRNA_pipeline/utils/orthodb.py with adaptations:
- fetch_fasta: no species filter (returns all organisms)
- find_cluster_for_gene: takes gene_name only (no gene_id)
"""
import json
from typing import Optional

import httpx
from loguru import logger

ORTHODB_BASE_URL = "https://data.orthodb.org/current"


def fetch_orthodb_data(endpoint: str, params: dict) -> Optional[dict]:
    """GET {ORTHODB_BASE_URL}/{endpoint}?{params} → parsed JSON, or None on error."""
    url = f"{ORTHODB_BASE_URL}/{endpoint}"
    try:
        with httpx.Client(timeout=30.0) as client:
            response = client.get(url, params=params)
            response.raise_for_status()
            return response.json()
    except Exception as e:
        logger.error(f"OrthoDB request failed [{url}]: {e}")
        return None


def fetch_fasta(cluster_id: str, seq_type: str = "cds") -> Optional[str]:
    """Fetch all CDS sequences for a cluster (all organisms).

    Args:
        cluster_id: OrthoDB cluster ID (e.g. "6656at6656").
        seq_type: "cds" or "protein".

    Returns:
        Raw FASTA text, or None on error.
    """
    url = f"{ORTHODB_BASE_URL}/fasta"
    params = {"id": cluster_id, "seqtype": seq_type}
    try:
        with httpx.Client(timeout=120.0) as client:
            response = client.get(url, params=params)
            response.raise_for_status()
            return response.text
    except Exception as e:
        logger.error(f"FASTA fetch failed [cluster={cluster_id}]: {e}")
        return None


def find_cluster_for_gene(gene_name: str, taxon: str = "6656") -> Optional[str]:
    """Find the OrthoDB cluster ID for a gene name.

    Two-tier search: first with taxon-level filter, then broader search.

    Args:
        gene_name: Gene name as it appears in gene_ids.txt (e.g. "26S proteasome regulatory subunit 10B").
        taxon: OrthoDB taxon ID for level filter (default "6656" = Arthropoda).

    Returns:
        Cluster ID string, or None if not found.
    """
    search_data = fetch_orthodb_data("search", {"query": gene_name, "level": taxon})
    if not search_data or not search_data.get("data"):
        logger.debug(f"Taxon-filtered search for '{gene_name}' returned no data; trying broad search")
        search_data = fetch_orthodb_data("search", {"query": gene_name})

    if not search_data or not search_data.get("data"):
        logger.warning(f"No OrthoDB cluster found for '{gene_name}'")
        return None

    # Handle "bigdata" response (large result set)
    if search_data.get("bigdata"):
        for entry in search_data["bigdata"]:
            cluster_id = entry.get("id")
            if cluster_id and f"at{taxon}" in cluster_id:
                return cluster_id
        return search_data["bigdata"][0].get("id")

    data = search_data["data"]
    if not data:
        return None

    first = data[0]
    if isinstance(first, dict):
        return first.get("id")
    return str(first)
```

- [ ] **Step 2: Verify import**

```bash
python -c "from on_target_dsrna.services.orthodb import find_cluster_for_gene; print('OK')"
```

Expected: `OK`

- [ ] **Step 3: Commit**

```bash
git add src/on_target_dsrna/services/orthodb.py
git commit -m "feat: add OrthoDB service (port from dsRNA_pipeline)"
```

---

## Task 4: services/alignment.py

**Files:**
- Create: `src/on_target_dsrna/services/alignment.py`

Extracts logic from `src/run_pyfamsa_plots.py`. Adds `select_longest_per_organism` for the fetch pipeline.

- [ ] **Step 1: Create `src/on_target_dsrna/services/alignment.py`**

```python
"""Alignment service: pyfamsa MSA, organism selection, and visualization."""
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pyfamsa
import seaborn as sns
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from loguru import logger
from matplotlib.colors import ListedColormap


class AlignmentService:
    """Wraps pyfamsa MSA and downstream plotting."""

    def align(self, sequences: list[SeqRecord]) -> list[tuple[bytes, bytes]]:
        """Run pyfamsa MSA on a list of SeqRecords.

        Returns:
            List of (id_bytes, gapped_sequence_bytes) tuples in alignment order.
        """
        pyfamsa_seqs = [
            pyfamsa.Sequence(rec.id.encode(), str(rec.seq).encode())
            for rec in sequences
        ]
        aligner = pyfamsa.Aligner()
        alignment = aligner.align(pyfamsa_seqs)
        return [(seq.id, seq.sequence) for seq in alignment]

    def select_longest_per_organism(
        self,
        alignment: list[tuple[bytes, bytes]],
        organisms: list[str],
    ) -> list[SeqRecord]:
        """For each organism in the list, pick the sequence with the longest degapped CDS.

        Organism matching: checks whether the organism name (case-insensitive) appears
        anywhere in the sequence header string.

        Args:
            alignment: Output of align() — list of (id_bytes, gapped_seq_bytes).
            organisms: Organism names from organisms.txt.

        Returns:
            One SeqRecord per organism (degapped sequence, longest isoform).
        """
        # Group sequences by matched organism name
        org_seqs: dict[str, list[tuple[str, str]]] = defaultdict(list)
        for seq_id_b, seq_b in alignment:
            header = seq_id_b.decode()
            for org in organisms:
                if org.lower() in header.lower():
                    org_seqs[org].append((header, seq_b.decode()))
                    break  # assign to first matching organism only

        result: list[SeqRecord] = []
        for org, seqs in org_seqs.items():
            # Pick longest by degapped length
            best_header, best_gapped = max(seqs, key=lambda x: len(x[1].replace("-", "")))
            degapped = best_gapped.replace("-", "")
            rec_id = best_header.split()[0]
            result.append(SeqRecord(Seq(degapped), id=rec_id, description=best_header))
            logger.debug(f"  {org}: selected {rec_id} ({len(degapped)} bp)")
        return result

    def plot_alignment(
        self,
        aligned_ids: list[str],
        aligned_seqs: list[str],
        gene_name: str,
        output_path: Path,
    ) -> None:
        """Save a colour-coded alignment overview PNG.

        Colour scheme: A=red, C=blue, G=green, T=purple, gap/other=white.
        """
        mapping = {"A": 1, "C": 2, "G": 3, "T": 4}
        data = np.array([[mapping.get(c.upper(), 0) for c in s] for s in aligned_seqs])
        custom_cmap = ListedColormap(["white", "#e41a1c", "#377eb8", "#4daf4a", "#984ea3"])
        num_seqs = len(aligned_seqs)
        short_ids = [i.split("|")[-1][:15] if "|" in i else i[:15] for i in aligned_ids]

        plt.figure(figsize=(15, 6))
        plt.imshow(data, aspect="auto", cmap=custom_cmap, interpolation="nearest", vmin=0, vmax=4)
        plt.yticks(range(num_seqs), short_ids)
        plt.title(f"Pyfamsa Alignment Overview\n{gene_name}")
        plt.xlabel("Alignment Position")
        cbar = plt.colorbar(ticks=[0, 1, 2, 3, 4])
        cbar.ax.set_yticklabels(["Gap/N", "A", "C", "G", "T"])
        plt.tight_layout()
        plt.savefig(output_path, dpi=300)
        plt.close()
        logger.debug(f"Saved alignment plot: {output_path}")

    def plot_identity_matrix(
        self,
        aligned_ids: list[str],
        aligned_seqs: list[str],
        gene_name: str,
        output_path: Path,
    ) -> None:
        """Save a pairwise identity heatmap PNG."""
        num_seqs = len(aligned_seqs)
        identity_matrix = np.zeros((num_seqs, num_seqs))

        def calc_identity(s1: str, s2: str) -> float:
            matches = sum(1 for a, b in zip(s1, s2) if a == b and a != "-")
            total = sum(1 for a, b in zip(s1, s2) if not (a == "-" and b == "-"))
            return (matches / total * 100) if total > 0 else 0.0

        for i in range(num_seqs):
            for j in range(num_seqs):
                identity_matrix[i, j] = calc_identity(aligned_seqs[i], aligned_seqs[j])

        short_ids = [i.split("|")[-1][:15] if "|" in i else i[:15] for i in aligned_ids]
        plt.figure(figsize=(10, 8))
        sns.heatmap(
            identity_matrix, annot=True, fmt=".1f",
            xticklabels=short_ids, yticklabels=short_ids,
            cmap="YlGnBu", vmin=0, vmax=100,
        )
        plt.title(f"Pairwise Percentage Identity\n{gene_name}")
        plt.tight_layout()
        plt.savefig(output_path, dpi=300)
        plt.close()
        logger.debug(f"Saved identity matrix: {output_path}")
```

- [ ] **Step 2: Verify import**

```bash
python -c "from on_target_dsrna.services.alignment import AlignmentService; print('OK')"
```

Expected: `OK`

- [ ] **Step 3: Commit**

```bash
git add src/on_target_dsrna/services/alignment.py
git commit -m "feat: add AlignmentService (pyfamsa MSA + select_longest_per_organism)"
```

---

## Task 5: commands/fetch_cds.py

**Files:**
- Create: `src/on_target_dsrna/commands/fetch_cds.py`
- Create: `data/raw/organisms.txt`

- [ ] **Step 1: Create `data/raw/organisms.txt` placeholder**

```
# One organism name per line, matching OrthoDB species names exactly.
# Example:
# Apis mellifera
# Bombus terrestris
# Tribolium castaneum
```

- [ ] **Step 2: Create `src/on_target_dsrna/commands/fetch_cds.py`**

```python
"""fetch command: download CDS sequences from OrthoDB for all genes."""
import io
from pathlib import Path

import typer
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from loguru import logger
from rich.console import Console

from on_target_dsrna.services.alignment import AlignmentService
from on_target_dsrna.services.orthodb import fetch_fasta, find_cluster_for_gene


def _parse_gene_ids(path: Path) -> list[str]:
    """Read gene names (column 3) from gene_ids.txt."""
    names: list[str] = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(",")
            if len(parts) >= 3:
                names.append(parts[2].strip())
    return names


def _parse_organisms(path: Path) -> list[str]:
    """Read organism names (one per line) from organisms.txt."""
    orgs: list[str] = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                orgs.append(line)
    return orgs


def _parse_fasta_text(fasta_text: str) -> list[SeqRecord]:
    return list(SeqIO.parse(io.StringIO(fasta_text), "fasta"))


def run(
    gene_ids: Path = typer.Option(
        Path("data/raw/gene_ids.txt"), "--gene-ids", "-g",
        help="Path to gene_ids.txt",
    ),
    organisms: Path = typer.Option(
        Path("data/raw/organisms.txt"), "--organisms", "-o",
        help="Path to organisms.txt",
    ),
    output_dir: Path = typer.Option(
        Path("data/clean"), "--output", "-O",
        help="Directory to write per-gene FASTA files",
    ),
    taxon: str = typer.Option(
        "6656", "--taxon", "-t",
        help="OrthoDB taxon level ID (default 6656 = Arthropoda)",
    ),
    errors_log: Path = typer.Option(
        Path("output/fetch_errors.log"), "--errors-log",
        help="File to record genes that could not be fetched",
    ),
) -> None:
    """Fetch CDS sequences from OrthoDB for all genes in gene_ids.txt.

    For each gene:
      1. Query OrthoDB for the cluster ID.
      2. Download all CDS sequences (all organisms).
      3. Filter to organisms listed in organisms.txt.
      4. Run pyfamsa MSA on the filtered set.
      5. Per organism, keep the longest (degapped) CDS.
      6. Write data/clean/<GeneName>.fasta.
    """
    console = Console(stderr=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    errors_log.parent.mkdir(parents=True, exist_ok=True)

    gene_names = _parse_gene_ids(gene_ids)
    organism_list = _parse_organisms(organisms)

    if not gene_names:
        console.print("[red]No genes found in gene_ids.txt[/red]")
        raise typer.Exit(code=1)
    if not organism_list:
        console.print("[red]No organisms found in organisms.txt[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]CDS Fetch[/bold]")
    console.print(f"  Genes:     {len(gene_names)}")
    console.print(f"  Organisms: {len(organism_list)}")
    console.print(f"  Taxon:     {taxon}\n")

    svc = AlignmentService()
    errors: list[str] = []

    for gene_name in gene_names:
        safe_name = gene_name.replace(" ", "_")
        out_path = output_dir / f"{safe_name}.fasta"

        # 1. Find cluster
        cluster_id = find_cluster_for_gene(gene_name, taxon=taxon)
        if not cluster_id:
            msg = f"{gene_name}: no OrthoDB cluster found"
            logger.warning(msg)
            errors.append(msg)
            console.print(f"  [yellow]✗[/yellow] {gene_name}: no cluster")
            continue

        # 2. Fetch all CDS sequences
        fasta_text = fetch_fasta(cluster_id, seq_type="cds")
        if not fasta_text or not fasta_text.strip():
            msg = f"{gene_name}: empty FASTA for cluster {cluster_id}"
            logger.warning(msg)
            errors.append(msg)
            console.print(f"  [yellow]✗[/yellow] {gene_name}: empty FASTA")
            continue

        all_seqs = _parse_fasta_text(fasta_text)

        # 3. Filter to target organisms (match organism name in header)
        filtered: list[SeqRecord] = []
        for rec in all_seqs:
            header = rec.id + " " + rec.description
            for org in organism_list:
                if org.lower() in header.lower():
                    filtered.append(rec)
                    break

        if not filtered:
            msg = f"{gene_name}: no sequences matched any organism in organisms.txt"
            logger.warning(msg)
            errors.append(msg)
            console.print(f"  [yellow]✗[/yellow] {gene_name}: no organism match")
            continue

        # 4-5. MSA + select longest per organism
        if len(filtered) == 1:
            # Single sequence: skip MSA, write directly
            SeqIO.write(filtered, out_path, "fasta")
            console.print(f"  [green]✓[/green] {gene_name} — 1 seq (no MSA needed)")
            continue

        try:
            alignment = svc.align(filtered)
            selected = svc.select_longest_per_organism(alignment, organism_list)
        except Exception as e:
            msg = f"{gene_name}: alignment failed: {e}"
            logger.error(msg)
            errors.append(msg)
            console.print(f"  [red]✗[/red] {gene_name}: alignment error")
            continue

        SeqIO.write(selected, out_path, "fasta")
        console.print(f"  [green]✓[/green] {gene_name} — {len(selected)} seq(s) → {out_path.name}")

    if errors:
        with open(errors_log, "w") as f:
            f.write("\n".join(errors) + "\n")
        console.print(f"\n[yellow]{len(errors)} gene(s) had errors — see {errors_log}[/yellow]")
    else:
        console.print("\n[green bold]✓ All genes fetched[/green bold]")
```

- [ ] **Step 3: Verify import**

```bash
python -c "from on_target_dsrna.commands.fetch_cds import run; print('OK')"
```

Expected: `OK`

- [ ] **Step 4: Commit**

```bash
git add src/on_target_dsrna/commands/fetch_cds.py data/raw/organisms.txt
git commit -m "feat: add fetch command (OrthoDB CDS download + MSA longest selection)"
```

---

## Task 6: commands/align.py

**Files:**
- Create: `src/on_target_dsrna/commands/align.py`

Replaces `src/run_pyfamsa_plots.py`.

- [ ] **Step 1: Create `src/on_target_dsrna/commands/align.py`**

```python
"""align command: run pyfamsa MSA and generate plots for all genes."""
from pathlib import Path

import typer
from Bio import SeqIO
from loguru import logger
from rich.console import Console

from on_target_dsrna.services.alignment import AlignmentService


def run(
    input_dir: Path = typer.Option(
        Path("data/clean"), "--input", "-i",
        help="Directory of per-gene FASTA files",
    ),
    align_out: Path = typer.Option(
        Path("output/alignments"), "--alignments", "-a",
        help="Output directory for aligned FASTA files",
    ),
    plots_out: Path = typer.Option(
        Path("output/plots"), "--plots", "-p",
        help="Output directory for PNG plots",
    ),
) -> None:
    """Run pyfamsa alignment and generate plots for every gene in data/clean/."""
    console = Console(stderr=True)
    align_out.mkdir(parents=True, exist_ok=True)
    plots_out.mkdir(parents=True, exist_ok=True)

    fasta_files = sorted(input_dir.glob("*.fasta"))
    if not fasta_files:
        console.print(f"[red]No .fasta files found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]Alignment[/bold]")
    console.print(f"  Input:      {input_dir} ({len(fasta_files)} genes)")
    console.print(f"  Alignments: {align_out}")
    console.print(f"  Plots:      {plots_out}\n")

    svc = AlignmentService()

    for fasta_path in fasta_files:
        gene_name = fasta_path.stem
        records = list(SeqIO.parse(fasta_path, "fasta"))

        if len(records) < 2:
            console.print(f"  [yellow]Skip[/yellow] {gene_name}: fewer than 2 sequences")
            continue

        try:
            alignment = svc.align(records)
        except Exception as e:
            logger.error(f"Alignment failed for {gene_name}: {e}")
            console.print(f"  [red]✗[/red] {gene_name}: alignment error")
            continue

        aligned_ids = [seq_id.decode() for seq_id, _ in alignment]
        aligned_seqs = [seq.decode() for _, seq in alignment]

        # Write aligned FASTA
        aln_path = align_out / f"{gene_name}_alignment.fasta"
        with open(aln_path, "w") as f:
            for sid, sseq in zip(aligned_ids, aligned_seqs):
                f.write(f">{sid}\n{sseq}\n")

        svc.plot_alignment(
            aligned_ids, aligned_seqs, gene_name,
            plots_out / f"{gene_name}_alignment_plot.png",
        )
        svc.plot_identity_matrix(
            aligned_ids, aligned_seqs, gene_name,
            plots_out / f"{gene_name}_identity_matrix.png",
        )
        console.print(f"  [green]✓[/green] {gene_name}")

    console.print("\n[green bold]✓ Alignment complete[/green bold]")
```

- [ ] **Step 2: Verify import**

```bash
python -c "from on_target_dsrna.commands.align import run; print('OK')"
```

Expected: `OK`

- [ ] **Step 3: Smoke-test against existing data/clean/**

```bash
python -c "
from pathlib import Path
from on_target_dsrna.commands.align import run
run(input_dir=Path('data/clean'), align_out=Path('/tmp/aln_test'), plots_out=Path('/tmp/plots_test'))
"
```

Expected: Processes genes that have ≥2 sequences; skips those with 1. No errors.

- [ ] **Step 4: Commit**

```bash
git add src/on_target_dsrna/commands/align.py
git commit -m "feat: add align command (replaces run_pyfamsa_plots.py)"
```

---

## Task 7: services/sirna_ranking.py

**Files:**
- Create: `src/on_target_dsrna/services/sirna_ranking.py`

Replaces the logic in `src/run_rnaxs_single_21.sh`. Wraps the tools via subprocess.

- [ ] **Step 1: Create `src/on_target_dsrna/services/sirna_ranking.py`**

```python
"""SiRNA ranking service: wraps get_all_sirnas_21.py and RNAxs_21.pl via subprocess."""
import os
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO
from loguru import logger

TOOLS_DIR = Path(__file__).parent.parent / "tools"
VIENNARNA_BIN = os.environ.get("VIENNARNA_BIN", "/home/projects/rth/sirna_uchida/bin")


class SiRNARankingService:
    """Orchestrates the RNAxs 21-mer siRNA design pipeline for a single gene."""

    def __init__(
        self,
        tools_dir: Path = TOOLS_DIR,
        viennarna_bin: str = VIENNARNA_BIN,
    ) -> None:
        self.tools_dir = tools_dir
        self.viennarna_bin = viennarna_bin

    def _env(self) -> dict:
        """Build subprocess env with ViennaRNA bin prepended to PATH."""
        env = os.environ.copy()
        existing_path = env.get("PATH", "")
        env["PATH"] = f"{self.viennarna_bin}:{existing_path}"
        return env

    def select_longest(self, fasta_path: Path) -> str:
        """Return the single longest sequence from a multi-FASTA as a FASTA string."""
        best = None
        for rec in SeqIO.parse(fasta_path, "fasta"):
            if best is None or len(rec.seq) > len(best.seq):
                best = rec
        if best is None:
            raise ValueError(f"No sequences found in {fasta_path}")
        return f">{best.id}\n{best.seq}\n"

    def generate_candidates(
        self, fasta_path: Path, gene_name: str, output_dir: Path
    ) -> tuple[Path, Path]:
        """Run get_all_sirnas_21.py on the longest sequence.

        Generates <gene_name>.transcript.fa and <gene_name>.all.sirnas.fa
        in output_dir.

        Returns:
            (transcript_fa_path, all_sirnas_fa_path)
        """
        longest_seq = self.select_longest(fasta_path)
        script = self.tools_dir / "get_all_sirnas_21.py"

        result = subprocess.run(
            [sys.executable, str(script), gene_name],
            input=longest_seq,
            capture_output=True,
            text=True,
            env=self._env(),
            cwd=str(output_dir),
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"get_all_sirnas_21.py failed for '{gene_name}':\n{result.stderr}"
            )

        transcript_fa = output_dir / f"{gene_name}.transcript.fa"
        sirnas_fa = output_dir / f"{gene_name}.all.sirnas.fa"

        if not transcript_fa.exists():
            raise RuntimeError(f"Expected output not found: {transcript_fa}")
        if not sirnas_fa.exists():
            raise RuntimeError(f"Expected output not found: {sirnas_fa}")

        return transcript_fa, sirnas_fa

    def rank_candidates(self, gene_name: str, output_dir: Path) -> Path:
        """Run RNAxs_21.pl to rank siRNA candidates.

        Reads <gene_name>.transcript.fa and <gene_name>.all.sirnas.fa from output_dir.
        Writes <gene_name>_output.csv (tab-separated) to output_dir.

        Returns:
            Path to the output CSV (TSV format).
        """
        transcript_fa = output_dir / f"{gene_name}.transcript.fa"
        sirnas_fa = output_dir / f"{gene_name}.all.sirnas.fa"
        output_csv = output_dir / f"{gene_name}_output.csv"

        perl_script = self.tools_dir / "RNAxs_21.pl"

        with open(output_csv, "w") as out_f:
            result = subprocess.run(
                [
                    "perl", str(perl_script),
                    "-s", str(transcript_fa),
                    "-c", str(sirnas_fa),
                ],
                stdout=out_f,
                stderr=subprocess.PIPE,
                text=True,
                env=self._env(),
                cwd=str(output_dir),
            )

        if result.returncode != 0:
            logger.error(f"RNAxs_21.pl stderr for '{gene_name}':\n{result.stderr}")
            raise RuntimeError(f"RNAxs_21.pl failed for '{gene_name}'")

        return output_csv

    def convert_ps_to_pdf(self, output_dir: Path) -> None:
        """Convert all .ps files in output_dir to PDF using ps2pdf."""
        for ps_file in sorted(output_dir.glob("*.ps")):
            pdf_file = ps_file.with_suffix(".pdf")
            result = subprocess.run(
                ["ps2pdf", str(ps_file), str(pdf_file)],
                capture_output=True,
                env=self._env(),
            )
            if result.returncode != 0:
                logger.warning(
                    f"ps2pdf failed for {ps_file.name}: "
                    f"{result.stderr.decode(errors='replace').strip()}"
                )
            else:
                logger.debug(f"Converted {ps_file.name} → {pdf_file.name}")
```

- [ ] **Step 2: Verify import and TOOLS_DIR points correctly**

```bash
python -c "
from on_target_dsrna.services.sirna_ranking import SiRNARankingService, TOOLS_DIR
print('TOOLS_DIR:', TOOLS_DIR)
print('Exists:', TOOLS_DIR.exists())
print('RNAxs_21.pl:', (TOOLS_DIR / 'RNAxs_21.pl').exists())
"
```

Expected: `Exists: True`, `RNAxs_21.pl: True`

- [ ] **Step 3: Commit**

```bash
git add src/on_target_dsrna/services/sirna_ranking.py
git commit -m "feat: add SiRNARankingService (wraps RNAxs_21.pl via subprocess)"
```

---

## Task 8: commands/rank_sirnas.py

**Files:**
- Create: `src/on_target_dsrna/commands/rank_sirnas.py`

- [ ] **Step 1: Create `src/on_target_dsrna/commands/rank_sirnas.py`**

```python
"""rank command: run the RNAxs 21-mer siRNA pipeline for all genes."""
from pathlib import Path

import typer
from loguru import logger
from rich.console import Console

from on_target_dsrna.services.sirna_ranking import SiRNARankingService


def run(
    input_dir: Path = typer.Option(
        Path("data/clean"), "--input", "-i",
        help="Directory of per-gene FASTA files",
    ),
    output_dir: Path = typer.Option(
        Path("output/rnaxs"), "--output", "-o",
        help="Root output directory (one subdirectory per gene)",
    ),
    viennarna_bin: str = typer.Option(
        "/home/projects/rth/sirna_uchida/bin",
        "--viennarna-bin",
        help="Path to ViennaRNA tools directory",
        envvar="VIENNARNA_BIN",
    ),
) -> None:
    """Run the RNAxs 21-mer siRNA ranking pipeline for every gene in data/clean/."""
    console = Console(stderr=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    fasta_files = sorted(input_dir.glob("*.fasta"))
    if not fasta_files:
        console.print(f"[red]No .fasta files found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]RNAxs Ranking[/bold]")
    console.print(f"  Input:  {input_dir} ({len(fasta_files)} genes)")
    console.print(f"  Output: {output_dir}")
    console.print(f"  ViennaRNA bin: {viennarna_bin}\n")

    svc = SiRNARankingService(viennarna_bin=viennarna_bin)

    for fasta_path in fasta_files:
        gene_name = fasta_path.stem
        gene_out = output_dir / gene_name
        gene_out.mkdir(parents=True, exist_ok=True)

        console.print(f"  Processing {gene_name}...")
        try:
            svc.generate_candidates(fasta_path, gene_name, gene_out)
            svc.rank_candidates(gene_name, gene_out)
            svc.convert_ps_to_pdf(gene_out)
            console.print(f"  [green]✓[/green] {gene_name}")
        except Exception as e:
            logger.error(f"Ranking failed for '{gene_name}': {e}")
            console.print(f"  [red]✗[/red] {gene_name}: {e}")

    console.print("\n[green bold]✓ Ranking complete[/green bold]")
```

- [ ] **Step 2: Verify import**

```bash
python -c "from on_target_dsrna.commands.rank_sirnas import run; print('OK')"
```

Expected: `OK`

- [ ] **Step 3: Commit**

```bash
git add src/on_target_dsrna/commands/rank_sirnas.py
git commit -m "feat: add rank command (wraps SiRNARankingService)"
```

---

## Task 9: services/window_analysis.py

**Files:**
- Create: `src/on_target_dsrna/services/window_analysis.py`

Direct port of `src/analyze_windows.py` into a service class. Logic is unchanged.

- [ ] **Step 1: Create `src/on_target_dsrna/services/window_analysis.py`**

```python
"""Window analysis service: sliding-window scoring of siRNA candidates.

Ported directly from src/analyze_windows.py. Three metrics:
  1. Lowest average rank of GOOD siRNAs in window.
  2. Highest GOOD siRNA density (count / bp).
  3. Highest Σ(1/rank) of GOOD siRNAs (rewards top-ranked candidates).
"""
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from loguru import logger


class WindowAnalysisService:
    def _parse_lunp(self, lunp_file: Path) -> pd.DataFrame:
        """Parse sequence_lunp: return DataFrame with columns [Pos, Accessibility]."""
        pos, acc = [], []
        with open(lunp_file) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.split()
                if len(parts) < 2:
                    continue
                try:
                    p = int(parts[0])
                    val = parts[1]
                    v = np.nan if val == "NA" else float(val)
                    pos.append(p)
                    acc.append(v)
                except ValueError:
                    continue
        return pd.DataFrame({"Pos": pos, "Accessibility": acc})

    def _rolling_shift(self, series: pd.Series, w: int, agg: str = "mean") -> pd.Series:
        if agg == "mean":
            r = series.rolling(window=w, min_periods=1).mean()
        else:
            r = series.rolling(window=w, min_periods=1).sum()
        return r.shift(-(w - 1))

    def _highlight_window(self, ax1, ax2, start: int, size: int, label: str) -> None:
        for ax in (ax1, ax2):
            ax.axvspan(start, start + size, alpha=0.2, color="gold", label=label)

    def analyze(
        self,
        input_csv: Path,
        lunp_file: Path,
        gene_name: str,
        out_dir: Path,
        window_sizes: list[int] | None = None,
    ) -> None:
        """Run all three window analyses and save plots + CSV files.

        Args:
            input_csv: Path to <gene>_output.csv (TSV from RNAxs_21.pl).
            lunp_file: Path to sequence_lunp (ViennaRNA RNAplfold output).
            gene_name: Gene name for plot titles and output filenames.
            out_dir: Directory to write output files.
            window_sizes: List of window sizes in bp (default [300]).
        """
        if window_sizes is None:
            window_sizes = [300]

        df = pd.read_csv(input_csv, sep="\t")
        df = df.sort_values("Pos")
        good = df[df["Status"] == "GOOD"].copy()
        bad = df[df["Status"] == "BAD"].copy()
        df["RANK"] = pd.to_numeric(df["RANK"], errors="coerce")
        n_good, n_bad = len(good), len(bad)

        acc_df = self._parse_lunp(lunp_file)

        pos_min, pos_max = int(df["Pos"].min()), int(df["Pos"].max())
        full_range = range(pos_min, pos_max + 1)

        good_binary = pd.Series(0.0, index=list(full_range))
        for p in good["Pos"]:
            good_binary[p] = 1.0

        good_rank_series = pd.Series(np.nan, index=list(full_range))
        for _, row in good.iterrows():
            good_rank_series[int(row["Pos"])] = float(row["RANK"])

        acc_range = range(int(acc_df["Pos"].min()), int(acc_df["Pos"].max()) + 1)
        indexed_acc = acc_df.set_index("Pos")["Accessibility"].reindex(acc_range)

        # ── Plot 1: best window by lowest average RANK ──────────────────────
        fig1, (ax1a, ax1b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

        if not bad.empty:
            ax1a.scatter(bad["Pos"], bad["RANK"], color="red", s=1, alpha=0.2,
                         label=f"BAD ({n_bad})", zorder=2)
        if not good.empty:
            ax1a.scatter(good["Pos"], good["RANK"], color="green", s=2, alpha=0.4,
                         label=f"GOOD ({n_good})", zorder=3)

        ax1b.plot(acc_df["Pos"], acc_df["Accessibility"], color="lightgray",
                  linewidth=0.5, alpha=0.5, label="Nucleotide Accessibility")

        best_rank_window: dict = {"size": None, "start": None, "avg_rank": np.inf}
        rank_results = []

        for w in window_sizes:
            rolled_acc = self._rolling_shift(indexed_acc, w, "mean")
            temp_acc = rolled_acc.dropna().reset_index()
            temp_acc.columns = ["Window_Start", "Avg_Accessibility"]
            ax1b.plot(temp_acc["Window_Start"], temp_acc["Avg_Accessibility"],
                      linewidth=2, label=f"Win {w}")

            rolled = good_rank_series.rolling(window=w, min_periods=1).mean().shift(-(w - 1))
            valid = rolled.dropna()
            if valid.empty:
                continue

            temp = valid.reset_index()
            temp.columns = ["Window_Start", "Avg_Rank"]
            temp["Window_Size"] = w
            rank_results.append(temp)
            ax1a.plot(temp["Window_Start"], temp["Avg_Rank"], linewidth=2, label=f"Win {w}")

            min_idx = int(valid.idxmin())
            min_val = float(valid.min())
            if min_val < best_rank_window["avg_rank"]:
                best_rank_window = {"size": w, "start": min_idx, "avg_rank": round(min_val, 2)}

        if best_rank_window["size"] is not None:
            lbl = (f"Best window: size={best_rank_window['size']}bp, "
                   f"start={best_rank_window['start']}, "
                   f"avg_rank={best_rank_window['avg_rank']}")
            self._highlight_window(ax1a, ax1b, best_rank_window["start"], best_rank_window["size"], lbl)
            logger.info(f"[Rank-based]  {lbl}")

        ax1a.set_title(f"{gene_name} — Best Window by Lowest Average Rank (GOOD siRNAs only)")
        ax1a.set_ylabel("Avg Rank (GOOD siRNAs)")
        ax1a.legend(loc="upper right", fontsize="small", ncol=2)
        ax1a.grid(True, linestyle="--", alpha=0.5)
        ax1b.set_title("mRNA Target Accessibility (Higher is Better)")
        ax1b.set_ylabel("Avg Unpaired Probability")
        ax1b.set_xlabel("mRNA Position")
        ax1b.set_ylim(0, 1)
        ax1b.legend(loc="upper right", fontsize="small", ncol=2)
        ax1b.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        out_plot1 = out_dir / f"{gene_name}_window_by_rank.pdf"
        plt.savefig(out_plot1)
        plt.close()

        # ── Plot 2: best window by highest GOOD siRNA density ────────────────
        fig2, (ax2a, ax2b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)
        ax2a_rank = ax2a.twinx()

        if not bad.empty:
            ax2a_rank.scatter(bad["Pos"], bad["RANK"], color="red", s=1, alpha=0.2,
                              label=f"BAD ({n_bad})", zorder=2)
        if not good.empty:
            ax2a_rank.scatter(good["Pos"], good["RANK"], color="green", s=2, alpha=0.4,
                              label=f"GOOD ({n_good})", zorder=3)
        ax2a_rank.set_ylabel("Rank", color="gray")
        ax2a_rank.tick_params(axis="y", labelcolor="gray")
        ax2b.plot(acc_df["Pos"], acc_df["Accessibility"], color="lightgray",
                  linewidth=0.5, alpha=0.5, label="Nucleotide Accessibility")

        best_count_window: dict = {"size": None, "start": None, "density": -1.0, "good_count": 0}
        count_results = []

        for w in window_sizes:
            rolled_good = self._rolling_shift(good_binary, w, "sum") / w
            valid_good = rolled_good.dropna()
            if valid_good.empty:
                continue

            temp = valid_good.reset_index()
            temp.columns = ["Window_Start", "Good_Density"]
            temp["Window_Size"] = w
            count_results.append(temp)
            ax2a.plot(temp["Window_Start"], temp["Good_Density"], linewidth=2, label=f"Win {w}")

            rolled_acc = self._rolling_shift(indexed_acc, w, "mean")
            temp_acc = rolled_acc.dropna().reset_index()
            temp_acc.columns = ["Window_Start", "Avg_Accessibility"]
            ax2b.plot(temp_acc["Window_Start"], temp_acc["Avg_Accessibility"],
                      linewidth=2, label=f"Win {w}")

            max_idx = int(valid_good.idxmax())
            max_val = float(valid_good.max())
            if max_val > best_count_window["density"]:
                best_count_window = {
                    "size": w, "start": max_idx,
                    "density": max_val,
                    "good_count": int(round(max_val * w)),
                }

        if best_count_window["size"] is not None:
            lbl = (f"Best window: size={best_count_window['size']}bp, "
                   f"start={best_count_window['start']}, "
                   f"good_siRNAs={best_count_window['good_count']}, "
                   f"density={best_count_window['density']:.4f}/bp")
            self._highlight_window(ax2a, ax2b, best_count_window["start"], best_count_window["size"], lbl)
            logger.info(f"[Count-based] {lbl}")

        ax2a.set_title(f"{gene_name} — Best Window by Highest GOOD siRNA Density")
        ax2a.set_ylabel("number of GOOD siRNAs per bp")
        handles_left, labels_left = ax2a.get_legend_handles_labels()
        handles_right, labels_right = ax2a_rank.get_legend_handles_labels()
        ax2a.legend(handles_left + handles_right, labels_left + labels_right,
                    loc="upper left", fontsize="small", ncol=2)
        ax2a.grid(True, linestyle="--", alpha=0.5)
        ax2b.set_title("mRNA Target Accessibility (Higher is Better)")
        ax2b.set_ylabel("Avg Unpaired Probability")
        ax2b.set_xlabel("mRNA Position")
        ax2b.set_ylim(0, 1)
        ax2b.legend(loc="upper right", fontsize="small", ncol=2)
        ax2b.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        out_plot2 = out_dir / f"{gene_name}_window_by_good_count.pdf"
        plt.savefig(out_plot2)
        plt.close()

        # ── Plot 3: best window by Σ(1/rank) ────────────────────────────────
        fig3, (ax3a, ax3b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

        good_recip_series = pd.Series(np.nan, index=list(full_range))
        for _, row in good.iterrows():
            r = float(row["RANK"])
            if r > 0:
                good_recip_series[int(row["Pos"])] = 1.0 / r

        if not bad.empty:
            ax3a.scatter(bad["Pos"], bad["RANK"], color="red", s=1, alpha=0.2,
                         label=f"BAD ({n_bad})", zorder=2)
        if not good.empty:
            ax3a.scatter(good["Pos"], good["RANK"], color="green", s=2, alpha=0.4,
                         label=f"GOOD ({n_good})", zorder=3)
        ax3a.set_ylabel("Rank (scatter)", color="gray")

        ax3a_score = ax3a.twinx()
        ax3b.plot(acc_df["Pos"], acc_df["Accessibility"], color="lightgray",
                  linewidth=0.5, alpha=0.5, label="Nucleotide Accessibility")

        best_recip_window: dict = {"size": None, "start": None, "score": -np.inf}
        recip_results = []

        for w in window_sizes:
            rolled_recip = good_recip_series.rolling(window=w, min_periods=1).sum().shift(-(w - 1))
            valid_recip = rolled_recip.dropna()
            valid_recip = valid_recip[valid_recip > 0]
            if valid_recip.empty:
                continue

            temp = valid_recip.reset_index()
            temp.columns = ["Window_Start", "Recip_Rank_Sum"]
            temp["Window_Size"] = w
            recip_results.append(temp)
            ax3a_score.plot(temp["Window_Start"], temp["Recip_Rank_Sum"],
                            linewidth=2, color="steelblue", label=f"Σ(1/rank) Win {w}")

            rolled_acc = self._rolling_shift(indexed_acc, w, "mean")
            temp_acc = rolled_acc.dropna().reset_index()
            temp_acc.columns = ["Window_Start", "Avg_Accessibility"]
            ax3b.plot(temp_acc["Window_Start"], temp_acc["Avg_Accessibility"],
                      linewidth=2, label=f"Win {w}")

            max_idx = int(valid_recip.idxmax())
            max_val = float(valid_recip.max())
            if max_val > best_recip_window["score"]:
                best_recip_window = {"size": w, "start": max_idx, "score": round(max_val, 4)}

        if best_recip_window["size"] is not None:
            lbl = (f"Best window: size={best_recip_window['size']}bp, "
                   f"start={best_recip_window['start']}, "
                   f"Σ(1/rank)={best_recip_window['score']}")
            self._highlight_window(ax3a, ax3b, best_recip_window["start"], best_recip_window["size"], lbl)
            ax3a_score.axvline(best_recip_window["start"], color="gold", linewidth=1.5, linestyle="--")
            logger.info(f"[Recip-rank]  {lbl}")

        ax3a.set_title(f"{gene_name} — Best Window by Σ(1/rank) of GOOD siRNAs")
        ax3a.set_ylabel("Rank (scatter)", color="gray")
        ax3a.tick_params(axis="y", labelcolor="gray")
        ax3a_score.set_ylabel("Σ(1/rank) score", color="steelblue")
        ax3a_score.tick_params(axis="y", labelcolor="steelblue")
        handles_l, labels_l = ax3a.get_legend_handles_labels()
        handles_r, labels_r = ax3a_score.get_legend_handles_labels()
        ax3a.legend(handles_l + handles_r, labels_l + labels_r,
                    loc="upper right", fontsize="small", ncol=2)
        ax3a.grid(True, linestyle="--", alpha=0.5)
        ax3b.set_title("mRNA Target Accessibility (Higher is Better)")
        ax3b.set_ylabel("Avg Unpaired Probability")
        ax3b.set_xlabel("mRNA Position")
        ax3b.set_ylim(0, 1)
        ax3b.legend(loc="upper right", fontsize="small", ncol=2)
        ax3b.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        out_plot3 = out_dir / f"{gene_name}_window_by_combined_score.pdf"
        plt.savefig(out_plot3)
        plt.close()

        # ── Save CSVs ────────────────────────────────────────────────────────
        if rank_results:
            pd.concat(rank_results).to_csv(
                out_dir / f"{gene_name}_window_by_rank.csv", index=False)
        if count_results:
            pd.concat(count_results).to_csv(
                out_dir / f"{gene_name}_window_by_good_count.csv", index=False)
        if recip_results:
            pd.concat(recip_results).to_csv(
                out_dir / f"{gene_name}_window_by_combined_score.csv", index=False)

        logger.info(f"Window analysis complete for {gene_name} → {out_dir}")
```

- [ ] **Step 2: Smoke-test against existing output**

```bash
python -c "
from pathlib import Path
from on_target_dsrna.services.window_analysis import WindowAnalysisService
svc = WindowAnalysisService()
gene = '26S_proteasome_regulatory_subunit_10B'
base = Path('output/rnaxs') / gene
svc.analyze(
    base / f'{gene}_output.csv',
    base / 'sequence_lunp',
    gene,
    Path('/tmp/window_test'),
)
print('OK — check /tmp/window_test/')
"
```

Expected: Creates 3 PDFs and 3 CSVs in `/tmp/window_test/`. No errors.

- [ ] **Step 3: Commit**

```bash
git add src/on_target_dsrna/services/window_analysis.py
git commit -m "feat: add WindowAnalysisService (port of analyze_windows.py)"
```

---

## Task 10: commands/analyze_windows.py

**Files:**
- Create: `src/on_target_dsrna/commands/analyze_windows.py`

- [ ] **Step 1: Create `src/on_target_dsrna/commands/analyze_windows.py`**

```python
"""windows command: run sliding window analysis for all genes."""
from pathlib import Path

import typer
from loguru import logger
from rich.console import Console

from on_target_dsrna.services.window_analysis import WindowAnalysisService


def run(
    input_dir: Path = typer.Option(
        Path("output/rnaxs"), "--input", "-i",
        help="Root directory containing per-gene RNAxs output subdirectories",
    ),
    window_sizes: str = typer.Option(
        "300", "--windows", "-w",
        help="Comma-separated window sizes in bp (e.g. '300' or '300,400,500')",
    ),
) -> None:
    """Run sliding window analysis for all genes in output/rnaxs/.

    For each gene subdirectory, reads <gene>_output.csv and sequence_lunp,
    and produces three PDF plots + three CSV files per gene.
    """
    console = Console(stderr=True)
    svc = WindowAnalysisService()

    ws = [int(x.strip()) for x in window_sizes.split(",") if x.strip()]
    if not ws:
        console.print("[red]No valid window sizes provided[/red]")
        raise typer.Exit(code=1)

    gene_dirs = sorted([d for d in input_dir.iterdir() if d.is_dir()])
    if not gene_dirs:
        console.print(f"[red]No gene subdirectories found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]Window Analysis[/bold]")
    console.print(f"  Input:   {input_dir} ({len(gene_dirs)} genes)")
    console.print(f"  Windows: {ws} bp\n")

    for gene_dir in gene_dirs:
        gene_name = gene_dir.name
        output_csv = gene_dir / f"{gene_name}_output.csv"
        lunp_file = gene_dir / "sequence_lunp"

        if not output_csv.exists():
            console.print(f"  [yellow]Skip[/yellow] {gene_name}: no _output.csv")
            continue
        if not lunp_file.exists():
            console.print(f"  [yellow]Skip[/yellow] {gene_name}: no sequence_lunp")
            continue

        try:
            svc.analyze(output_csv, lunp_file, gene_name, gene_dir, window_sizes=ws)
            console.print(f"  [green]✓[/green] {gene_name}")
        except Exception as e:
            logger.error(f"Window analysis failed for '{gene_name}': {e}")
            console.print(f"  [red]✗[/red] {gene_name}: {e}")

    console.print("\n[green bold]✓ Window analysis complete[/green bold]")
```

- [ ] **Step 2: Verify import**

```bash
python -c "from on_target_dsrna.commands.analyze_windows import run; print('OK')"
```

Expected: `OK`

- [ ] **Step 3: Commit**

```bash
git add src/on_target_dsrna/commands/analyze_windows.py
git commit -m "feat: add windows command (wraps WindowAnalysisService)"
```

---

## Task 11: cli.py — main Typer app with run-all

**Files:**
- Create: `src/on_target_dsrna/cli.py`

- [ ] **Step 1: Create `src/on_target_dsrna/cli.py`**

```python
"""Typer CLI for the on-target dsRNA design pipeline."""
from pathlib import Path
from typing import Optional

import typer
from rich.console import Console

from on_target_dsrna._logging import setup_logging
from on_target_dsrna.commands import align, analyze_windows, fetch_cds, rank_sirnas

app = typer.Typer(
    name="on-target-dsrna",
    help="On-target dsRNA/siRNA design pipeline for Osmia rufa.",
    add_completion=False,
)

app.command(name="fetch")(fetch_cds.run)
app.command(name="align")(align.run)
app.command(name="rank")(rank_sirnas.run)
app.command(name="windows")(analyze_windows.run)


@app.command(name="run-all")
def run_all(
    gene_ids: Path = typer.Option(
        Path("data/raw/gene_ids.txt"), "--gene-ids", "-g",
    ),
    organisms: Path = typer.Option(
        Path("data/raw/organisms.txt"), "--organisms", "-o",
    ),
    clean_dir: Path = typer.Option(
        Path("data/clean"), "--clean",
        help="Per-gene FASTA directory (output of fetch, input of align+rank)",
    ),
    align_out: Path = typer.Option(Path("output/alignments"), "--alignments"),
    plots_out: Path = typer.Option(Path("output/plots"), "--plots"),
    rnaxs_out: Path = typer.Option(Path("output/rnaxs"), "--rnaxs"),
    window_sizes: str = typer.Option("300", "--windows", "-w"),
    viennarna_bin: str = typer.Option(
        "/home/projects/rth/sirna_uchida/bin",
        "--viennarna-bin",
        envvar="VIENNARNA_BIN",
    ),
    verbose: bool = typer.Option(False, "--verbose", "-v"),
) -> None:
    """Run the full pipeline: fetch → align → rank → windows."""
    setup_logging(verbose)
    console = Console(stderr=True)
    console.print("[bold]Running full pipeline[/bold]\n")

    console.rule("[bold]Step 1: fetch[/bold]")
    fetch_cds.run(gene_ids=gene_ids, organisms=organisms, output_dir=clean_dir)

    console.rule("[bold]Step 2: align[/bold]")
    align.run(input_dir=clean_dir, align_out=align_out, plots_out=plots_out)

    console.rule("[bold]Step 3: rank[/bold]")
    rank_sirnas.run(input_dir=clean_dir, output_dir=rnaxs_out, viennarna_bin=viennarna_bin)

    console.rule("[bold]Step 4: windows[/bold]")
    analyze_windows.run(input_dir=rnaxs_out, window_sizes=window_sizes)

    console.print("\n[green bold]✓ Pipeline complete[/green bold]")


@app.callback(invoke_without_command=True)
def main(
    ctx: typer.Context,
    verbose: bool = typer.Option(False, "--verbose", "-v"),
) -> None:
    """On-target dsRNA design pipeline for Osmia rufa."""
    setup_logging(verbose)
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())


def entrypoint() -> None:
    """Entry point registered in pyproject.toml."""
    app()


if __name__ == "__main__":
    entrypoint()
```

- [ ] **Step 2: Reinstall and verify CLI entry point**

```bash
uv pip install -e .
on-target-dsrna --help
```

Expected output includes: `fetch`, `align`, `rank`, `windows`, `run-all` commands listed.

- [ ] **Step 3: Verify each subcommand shows help**

```bash
on-target-dsrna fetch --help
on-target-dsrna align --help
on-target-dsrna rank --help
on-target-dsrna windows --help
on-target-dsrna run-all --help
```

Expected: Each shows its options without errors.

- [ ] **Step 4: Smoke-test windows command against existing output**

```bash
on-target-dsrna windows --input output/rnaxs --windows 300
```

Expected: Processes `26S_proteasome_regulatory_subunit_10B` (and any other gene with output), recreates PDFs and CSVs.

- [ ] **Step 5: Commit**

```bash
git add src/on_target_dsrna/cli.py
git commit -m "feat: add Typer CLI with fetch/align/rank/windows/run-all commands"
```

---

## Task 12: Remove old scripts + update CLAUDE.md

**Files:**
- Delete: `src/extract_sequences.py`, `src/select_longest_sequence.py`, `src/run_pyfamsa_plots.py`, `src/plot_alignments.py`, `src/analyze_windows.py`
- Modify: `CLAUDE.md`

- [ ] **Step 1: Delete obsolete source files**

```bash
git rm src/extract_sequences.py
git rm src/select_longest_sequence.py
git rm src/run_pyfamsa_plots.py
git rm src/plot_alignments.py
git rm src/analyze_windows.py
```

- [ ] **Step 2: Verify src/ only has the package**

```bash
ls src/
```

Expected: Only `on_target_dsrna/` directory. No loose `.py` files.

- [ ] **Step 3: Rewrite CLAUDE.md**

Replace the entire `CLAUDE.md` in the repo root with the following content:

```markdown
# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Computational pipeline for designing double-stranded RNA (dsRNA/siRNA) targeting *Osmia rufa* (mason bee).
Targets 35 genes (primarily 26S proteasome subunits). CDS sequences are fetched from OrthoDB.
siRNA candidates are ranked thermodynamically using the RNAxs pipeline.

## Environment Setup

```bash
# Install package in editable mode
uv pip install -e .

# ViennaRNA tools are required for the rank step:
export VIENNARNA_BIN=/home/projects/rth/sirna_uchida/bin
```

## Running the Pipeline

```bash
# Full pipeline (all steps)
on-target-dsrna run-all

# Individual steps
on-target-dsrna fetch      # OrthoDB → data/clean/
on-target-dsrna align      # MSA + plots → output/alignments/ + output/plots/
on-target-dsrna rank       # RNAxs ranking → output/rnaxs/
on-target-dsrna windows    # Sliding window analysis → output/rnaxs/

# Options
on-target-dsrna fetch --help
```

## Package Structure

```
src/on_target_dsrna/
  cli.py                    ← Typer app, all commands
  _logging.py               ← loguru setup
  models.py                 ← Gene, WindowResult dataclasses
  commands/
    fetch_cds.py            ← fetch command (OrthoDB CDS download)
    align.py                ← align command (pyfamsa MSA + plots)
    rank_sirnas.py          ← rank command (RNAxs pipeline)
    analyze_windows.py      ← windows command (sliding window scoring)
  services/
    orthodb.py              ← OrthoDB REST API client
    alignment.py            ← AlignmentService (pyfamsa + plots + organism selection)
    sirna_ranking.py        ← SiRNARankingService (wraps RNAxs tools)
    window_analysis.py      ← WindowAnalysisService (3 scoring metrics)
  tools/
    RNAxs_21.pl             ← thermodynamic siRNA ranking (Perl)
    get_all_sirnas_21.py    ← 21-mer candidate generator
    run_rnaxs_single_21.sh  ← legacy shell orchestrator (kept for reference)
    conv_output_to_tsv.pl   ← RNAxs output converter (auxiliary)
```

## Key Data Files

- `data/raw/gene_ids.txt` — target gene list (format: `TC_ID,iB_ID,Gene Name`)
- `data/raw/organisms.txt` — target organism names matching OrthoDB species names
- `data/clean/<GeneName>.fasta` — per-gene CDS FASTA (one seq per organism, written by `fetch`)
- `output/rnaxs/<Gene>/<Gene>_output.csv` — RNAxs TSV output (RANK, Pos, Status, ...)
- `output/rnaxs/<Gene>/sequence_lunp` — ViennaRNA accessibility profile

## siRNA Ranking Criteria (RNAxs_21.pl)

Ranks 21-bp candidates using thermodynamic thresholds:
- Free energy threshold: -18.40 kcal/mol
- Other thresholds set to -100 (disabled)

## Window Analysis Scoring

Three metrics, all with configurable window size (default 300 bp):
1. **by_rank** — window with lowest average rank of GOOD siRNAs
2. **by_good_count** — window with highest GOOD siRNA density (count/bp)
3. **by_combined_score** — window with highest Σ(1/rank) score
```

- [ ] **Step 4: Stage and commit everything**

```bash
git add CLAUDE.md
git commit -m "feat: remove old scripts, update CLAUDE.md for new package structure"
```

- [ ] **Step 5: Final smoke-test — full CLI help**

```bash
on-target-dsrna --help
on-target-dsrna fetch --help
on-target-dsrna windows --help
```

Expected: All commands listed and described. No import errors.
