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

# ViennaRNA tools must be on PATH (load module before running rank/run-all):
# module load ViennaRNA  (or equivalent)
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
