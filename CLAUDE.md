# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Computational pipeline for designing double-stranded RNA (dsRNA/siRNA) targeting *Osmia rufa* (mason bee). The pipeline identifies optimal 21-bp siRNA candidates targeting 35 genes (primarily 26S proteasome subunits) from the NCBI reference genome assembly GCF_907164935.1.

## Environment Setup

Dependencies are managed with `uv`. The project has a `.venv/` virtual environment.

```bash
# Activate virtual environment
source .venv/bin/activate

# Install dependencies (pyfamsa, matplotlib, seaborn, biopython, pandas)
uv pip install -r requirements.txt
```

ViennaRNA tools are loaded from `/home/projects/rth/sirna_uchida/bin/` (required for the RNAxs pipeline).

## Pipeline Workflow

The pipeline runs in sequence:

### 1. Sequence Extraction
```bash
python src/extract_sequences.py
```
Reads gene names from `data/raw/gene_ids.txt` (column 3), parses the gzipped NCBI FASTA (`data/raw/GCF_907164935.1_iOsmBic2.1_cds_from_genomic.fna.gz`), and writes one FASTA per gene to `data/processed/`.

### 2. Multiple Sequence Alignment & Visualization
```bash
python src/run_pyfamsa_plots.py
```
Processes all FASTA files in `data/clean/`, runs pyfamsa alignment, and generates per-gene outputs in `output/alignments/` (aligned FASTA) and `output/plots/` (alignment plot + identity matrix heatmap).

### 3. siRNA Candidate Generation & Ranking (RNAxs pipeline)
```bash
bash src/run_rnaxs_single_21.sh <multi_fasta_file>
```
For each gene in the input FASTA:
1. `get_all_sirnas_21.py` — splits FASTA and generates all 21-bp siRNA candidates from reverse-complement sequences
2. `RNAxs_21.pl` — ranks candidates by thermodynamic criteria (free energy threshold: -18.40 kcal/mol)
3. PostScript plots converted to PDF
4. `analyze_windows.py` — sliding window analysis (300–500 bp windows) on ranked candidates + mRNA accessibility (lunp format)

### 4. Format Conversion
```bash
perl src/conv_output_to_tsv.pl <rnaxs_output>
```
Converts RNAxs ranked output to TSV.

## Architecture

```
data/
  raw/          # NCBI genome FASTA (gzipped) + gene_ids.txt
  clean/        # Manually curated per-gene FASTA files (33 genes)
  processed/    # Output of extract_sequences.py

src/
  extract_sequences.py      # NCBI FASTA → per-gene FASTA files
  run_pyfamsa_plots.py      # Alignment + visualization workflow
  plot_alignments.py        # Alignment/identity matrix plotting functions
  get_all_sirnas_21.py      # Generates all 21-bp siRNA candidates
  run_rnaxs_single_21.sh    # Orchestrates full RNAxs ranking pipeline
  RNAxs_21.pl               # Core siRNA thermodynamic ranking (Perl)
  analyze_windows.py        # Sliding window analysis of siRNA rankings
  conv_output_to_tsv.pl     # RNAxs output → TSV converter

output/
  alignments/   # Aligned FASTA files (*_alignment.fasta)
  plots/        # PNG visualizations (*_alignment_plot.png, *_identity_matrix.png)
```

## Key Data Formats

- **gene_ids.txt**: Three columns — `TC_ID`, `iB_ID`, `Gene_Name [optional_range]`; gene names read from column 3
- **siRNA candidates**: FASTA files named `{gene_id}.all.sirnas.fa`; siRNA positions are 1-based from the reverse complement
- **RNAxs output**: Space-delimited, converted to TSV by `conv_output_to_tsv.pl`
- **Accessibility data**: lunp format (ViennaRNA RNAplfold output)

## siRNA Ranking Criteria (RNAxs_21.pl)

The Perl script ranks 21-bp candidates using four thermodynamic thresholds (all set to -100 to disable filtering, except free energy max = -18.40 kcal/mol):
- Folding energy
- Unpaired probability
- Secondary structure
- Minimum free energy
