# On-target dsRNA Design Pipeline for *Osmia rufa* — Technical Report

---

## 1. Project Overview

This pipeline designs double-stranded RNA (dsRNA) candidates for RNA interference (RNAi)-based gene silencing in *Osmia rufa* (red mason bee). The approach targets 35 essential genes — primarily subunits of the 26S proteasome complex and other core cellular machinery — using coding sequences from the *Osmia bicornis* reference genome assembly **GCF_907164935.1** (iOsmBic2.1, NCBI).

For each target gene, the pipeline (i) extracts the relevant coding sequence from the genome, (ii) aligns multiple isoforms to identify conserved regions, (iii) generates and thermodynamically scores all possible 21-nucleotide siRNA candidates from the longest transcript, and (iv) identifies the optimal 300 bp window of the transcript to use as a dsRNA construct. All outputs are organised per gene in `output/rnaxs/<gene_name>/`.

---

## 2. Target Genes

Thirty-five genes were selected, spanning essential cellular processes. They are defined in `data/raw/gene_ids.txt` with a *Tribolium castaneum* TC-ID (orthology reference), an iBeetle ID, and a gene name.

| Category | Target genes |
|----------|-------------|
| 26S Proteasome regulatory (ATPase) | Subunits 4, 6B, 7, 10B |
| 26S Proteasome regulatory (non-ATPase) | Subunits 1, 6, 8 |
| Proteasome structural subunits | Alpha type-6; Beta types 1, 3, 4 |
| Ribosomal proteins | 40S S3a; 60S L7a |
| RNA processing and splicing | RNA-binding protein 15; Pre-mRNA-splicing factor SYF1; Splicing factor 3B subunit 1; DNA-directed RNA polymerases RPABC1 |
| Translation initiation | eIF3 subunit A |
| Vesicle trafficking / cytoskeleton | Dynamin; Clathrin heavy chain; Coatomer subunit beta; transport Sec23A; Ras-related Rab-1A; ROP |
| Chaperones | Heat shock 70 kDa cognate 3 |
| Metabolism | Acetyl-CoA carboxylase; Bifunctional PAPS synthase |
| Other | Signal recognition particle 54 kDa; ATP-binding cassette E member 1; Polyadenylate-binding protein 1; Glycine-tRNA ligase; Prolactin regulatory element-binding; Snakeskin |

Of the 35 genes, **33 were successfully extracted** from the reference genome and processed through the full pipeline (Tubulin beta-3 chain and one additional gene were not matched).

---

## 3. Pipeline Architecture

The pipeline runs in four sequential stages:

```
data/raw/gene_ids.txt
         │
         ▼
[1] Sequence Extraction              extract_sequences.py
         │  per-gene FASTA → data/clean/
         ▼
[2] Multiple Sequence Alignment      run_pyfamsa_plots.py
         │  alignments + identity plots → output/alignments/, output/plots/
         ▼
[3] siRNA Candidate Generation       run_rnaxs_single_21.sh
    & Thermodynamic Ranking          select_longest_sequence.py
                                     get_all_sirnas_21.py
                                     RNAxs_21.pl (ViennaRNA)
         │  ranked + classified siRNA list → <gene>_output.csv
         ▼
[4] Window Analysis                  analyze_windows.py
         │  best dsRNA window → PDFs + CSVs
         ▼
    output/rnaxs/<gene_name>/
```

---

## 4. Stage 1 — Sequence Extraction

**Script:** `src/extract_sequences.py`

The gzip-compressed NCBI CDS FASTA (`GCF_907164935.1_iOsmBic2.1_cds_from_genomic.fna.gz`) is scanned for sequences matching each gene name. The matching algorithm normalises protein names (lowercasing, removal of thin spaces and en-dashes, handling of "Short" suffix variants and ribosomal protein nomenclature variants) and accepts both exact and substring matches. All CDS isoforms for each matched gene are written to a dedicated FASTA file in `data/clean/`.

---

## 5. Stage 2 — Multiple Sequence Alignment and Visualisation

**Script:** `src/run_pyfamsa_plots.py`

For genes with multiple isoforms or paralogues, multiple sequence alignment (MSA) is performed using **pyfamsa** (Python wrapper for FAMSA). This serves two purposes: identifying conserved coding regions that are suitable targets for a single dsRNA (covering all isoforms), and assessing the degree of sequence identity between paralogues to anticipate potential off-target effects within *O. rufa*.

Two outputs are produced per gene in `output/alignments/` and `output/plots/`:

- **Aligned FASTA** (`*_alignment.fasta`) — pyfamsa-aligned sequences.
- **Alignment plot** (`*_alignment_plot.png`) — colour-coded alignment (A = red, C = blue, G = green, T = purple) with per-column conservation bars.
- **Identity matrix** (`*_identity_matrix.png`) — heatmap of pairwise sequence identity (%) across all isoforms.

---

## 6. Stage 3 — siRNA Candidate Generation and Ranking

This is the core computational stage, orchestrated by `src/run_rnaxs_single_21.sh`.

### 6.1 Longest Isoform Selection

**Script:** `src/select_longest_sequence.py`

Each gene FASTA may contain multiple splice variants. The pipeline selects the **longest CDS** as the representative target. This maximises the number of candidate 21-mers and ensures coverage of the most complete transcript.

### 6.2 Candidate siRNA Generation

**Script:** `src/get_all_sirnas_21.py`

A sliding window of 21 nt is moved one position at a time across the **reverse complement** of the target transcript. Each position yields one candidate antisense siRNA, written to `<gene>.all.sirnas.fa`. For a transcript of length *L*, this produces *L* − 20 candidates. Positions are reported as 1-based coordinates on the sense strand.

### 6.3 Thermodynamic Scoring

**Script:** `src/RNAxs_21.pl` (modified from the RNAxs framework), using **ViennaRNA** tools.

Each candidate is evaluated against the target transcript. RNAplfold (window = 80 nt, max base-pair distance = 40 nt) computes per-nucleotide unpaired probabilities; RNAcofold computes duplex thermodynamics. Six biophysical properties are reported for every siRNA:

| Column | Property | Description |
|--------|----------|-------------|
| `Acc_8` | Seed accessibility | Average unpaired probability of target nucleotides 1–8. Measures how accessible the seed region is to RISC binding. |
| `Acc_16` | Extended accessibility | Average unpaired probability of target nucleotides 1–16. Captures accessibility beyond the seed. |
| `Asy_E` | Energy asymmetry | Free-energy difference between the 5′ and 3′ ends of the siRNA duplex. A large value indicates correct thermodynamic orientation for antisense strand loading. |
| `Asy_S` | Sequence asymmetry | A/U content asymmetry favouring a less stable 5′ end, following the asymmetry rule for RISC strand selection. |
| `SelfFld` | Self-folding penalty | Penalises siRNAs that form stable intramolecular structures, which reduce availability for RISC loading. |
| `FreeEnd` | Free 3′ end | Rewards siRNAs with an unpaired 3′ overhang, required for RISC recognition. |

All scores are normalised to [0, 1]; higher values are always better.

### 6.4 Quality Classification (GOOD / BAD)

Before ranking, each siRNA is classified as **GOOD** or **BAD** by simultaneously applying six thresholds. All six must be satisfied for a GOOD classification; failing any single criterion results in BAD.

| Criterion | Threshold | Biological rationale |
|-----------|-----------|----------------------|
| `Acc_8` ≥ 0.01157 | Seed region must be accessible | Low accessibility blocks RISC binding at the target |
| `Acc_16` ≥ 0.001002 | Extended region must be accessible | Ensures RISC can fully unwind the target beyond the seed |
| `Asy_E` ≥ 0.4625 | Sufficient duplex energy asymmetry | Prevents loading of the sense (passenger) strand instead of antisense |
| `Asy_S` ≥ 0.5 | Sufficient sequence asymmetry | A/U-rich 5′ end of antisense strand favours correct strand selection |
| `SelfFld` ≥ 0.90 | Minimal self-complementarity | Avoids intramolecular folding of the siRNA that sequesters it from RISC |
| `FreeEnd` ≥ 0.625 | Unpaired 3′ end | Required for RISC recognition and Argonaute loading |

Both GOOD and BAD siRNAs are retained in the output (`<gene>_output.csv`) with their `Status` label, so that their distribution along the transcript can be visualised.

### 6.5 Multi-criteria Ranking

All siRNAs (GOOD and BAD) are ranked together using a **worst-rank** strategy across four criteria: `Acc_8`, `Acc_16`, `Asy_E`, and `Asy_S`. For each criterion independently, candidates are sorted by descending score and assigned a positional index (0 = best). The final rank is the **maximum** (worst) positional index across the four criteria. This conservative strategy ensures that a top-ranked siRNA performs well across all four dimensions simultaneously, rather than excelling in one while performing poorly in another. The output file is sorted by ascending final rank (rank 0 = best overall candidate).

`SelfFld` and `FreeEnd` contribute to the GOOD/BAD classification but not to the numeric rank.

---

## 7. Stage 4 — Window Analysis and dsRNA Region Selection

**Script:** `src/analyze_windows.py`

A dsRNA construct delivered in vivo or produced by in vitro transcription is typically ~300 bp long. When introduced into cells, it is processed by Dicer into a mixture of 21-mer siRNAs spanning the entire construct. The window analysis therefore identifies the **optimal 300 bp region** of the transcript to target, by aggregating the quality of all siRNAs within a sliding window.

A fixed window size of **300 bp** is used. Two complementary selection criteria are applied, yielding two output plots per gene.

### 7.1 Plot 1 — Best Window by Average Rank (`*_window_by_rank.pdf`)

For each window position, the **average rank of GOOD siRNAs** within the window is computed (BAD siRNAs are excluded from the average). The **best window is the one with the lowest average GOOD rank**, indicating that the siRNAs predicted to be functional in that region are consistently of high thermodynamic quality.

*Panel 1* shows individual siRNA ranks (GOOD = green, BAD = red) with rolling rank score curves per window size, and the best window highlighted in gold.
*Panel 2* shows per-nucleotide mRNA accessibility (ViennaRNA RNAplfold) with rolling mean curves.

### 7.2 Plot 2 — Best Window by GOOD siRNA Density (`*_window_by_good_count.pdf`)

The **GOOD siRNA density** is the number of GOOD siRNAs per base pair within the window:

$$\text{Density} = \frac{n_{\text{GOOD}}}{w}$$

The **best window has the highest density**, ensuring that the maximum fraction of Dicer products from the dsRNA construct will be active siRNAs.

*Panel 1* shows rolling density curves (left axis, GOOD siRNAs per bp) with individual siRNA rank scatter (right axis, grey). The best window is highlighted in gold.
*Panel 2* shows rolling mRNA accessibility curves.

### 7.3 Best Window Selection

When both criteria (rank score and density) identify the same genomic region, that region is the primary candidate for dsRNA synthesis. When they diverge:

- The **density-based window** is generally preferred for long dsRNA applications (where Dicer produces many siRNAs), as it maximises the fraction of active Dicer products.
- The **rank score window** may be preferred when a single chemically synthesised 21-mer is to be selected from the region, as it prioritises thermodynamic quality.

---

## 8. Output Files per Gene

All outputs are written to `output/rnaxs/<gene_name>/`:

| File | Content |
|------|---------|
| `<gene>_output.csv` | Ranked siRNA table: RANK, Pos, target and siRNA sequences, 6 scores, Status |
| `<gene>.transcript.fa` | Target mRNA sequence (longest isoform selected) |
| `<gene>.all.sirnas.fa` | All 21-mer siRNA candidates (antisense strand) |
| `<gene>_window_by_rank.pdf` | Window analysis — rank score criterion |
| `<gene>_window_by_good_count.pdf` | Window analysis — GOOD density criterion |
| `<gene>_window_by_rank.csv` | Rolling rank score data per window size |
| `<gene>_window_by_good_count.csv` | Rolling GOOD density data per window size |
| `sequence_lunp` | ViennaRNA RNAplfold per-nucleotide unpaired probability |
| `dot.pdf`, `rna.pdf`, `sequence_dp.pdf` | ViennaRNA secondary structure plots |

---

## 9. Results Summary

### 9.1 Per-gene siRNA Statistics

The table below reports, for each processed gene: the transcript length (longest isoform), the total number of evaluated 21-mer candidates, and the number classified as GOOD or BAD under the six quality thresholds.

| Gene | Transcript (bp) | Total siRNAs | GOOD | BAD | % GOOD |
|------|----------------|-------------|------|-----|--------|
| 26S proteasome non-ATPase subunit 1 | 3,054 | 3,034 | 748 | 2,286 | 24.7 |
| 26S proteasome non-ATPase subunit 6 | 1,170 | 1,150 | 450 | 700 | 39.1 |
| 26S proteasome non-ATPase subunit 8 | 801 | 781 | 315 | 466 | 40.3 |
| 26S proteasome regulatory subunit 10B | 1,182 | 1,162 | 425 | 737 | 36.6 |
| 26S proteasome regulatory subunit 4 | 1,323 | 1,303 | 470 | 833 | 36.1 |
| 26S proteasome regulatory subunit 6B | 1,248 | 1,228 | 412 | 816 | 33.6 |
| 26S proteasome regulatory subunit 7 | 1,305 | 1,285 | 431 | 854 | 33.5 |
| 40S ribosomal S3a | 804 | 784 | 225 | 559 | 28.7 |
| 60S ribosomal L7a | 810 | 790 | 242 | 548 | 30.6 |
| Acetyl-CoA carboxylase | 7,272 | 7,252 | 1,889 | 5,363 | 26.0 |
| ATP-binding cassette E member 1 | 1,827 | 1,807 | 596 | 1,211 | 33.0 |
| Bifunctional PAPS synthase | 1,998 | 1,978 | 580 | 1,398 | 29.3 |
| Clathrin heavy chain | 5,037 | 5,017 | 1,618 | 3,399 | 32.3 |
| Coatomer subunit beta | 2,877 | 2,857 | 621 | 2,236 | 21.7 |
| DNA-directed RNA pol. RPABC1 | 633 | 613 | 229 | 384 | 37.4 |
| Dynamin | 3,543 | 3,523 | 1,401 | 2,122 | 39.8 |
| eIF3 subunit A | 3,231 | 3,211 | 955 | 2,256 | 29.7 |
| Glycine-tRNA ligase | 2,223 | 2,203 | 787 | 1,416 | 35.7 |
| Heat shock 70 kDa cognate 3 | 2,889 | 2,869 | 906 | 1,963 | 31.6 |
| Polyadenylate-binding protein 1 | 1,893 | 1,873 | 516 | 1,357 | 27.6 |
| Pre-mRNA-splicing factor SYF1 | 2,526 | 2,506 | 879 | 1,627 | 35.1 |
| Prolactin regulatory element-binding | 1,326 | 1,306 | 421 | 885 | 32.2 |
| Proteasome subunit alpha type-6 | 741 | 721 | 236 | 485 | 32.7 |
| Proteasome subunit beta type-1 | 711 | 691 | 225 | 466 | 32.6 |
| Proteasome subunit beta type-3 | 618 | 598 | 222 | 376 | 37.1 |
| Proteasome subunit beta type-4 | 720 | 700 | 231 | 469 | 33.0 |
| Ras-related Rab-1A | 621 | 601 | 243 | 358 | 40.4 |
| RNA-binding protein 15 | 2,319 | 2,299 | 694 | 1,605 | 30.2 |
| ROP | 1,758 | 1,738 | 562 | 1,176 | 32.3 |
| Signal recognition particle 54 kDa | 1,521 | 1,501 | 597 | 904 | 39.8 |
| Snakeskin | 492 | 472 | 145 | 327 | 30.7 |
| Splicing factor 3B subunit 1 | 3,951 | 3,931 | 1,265 | 2,666 | 32.2 |
| transport Sec23A | 2,328 | 2,308 | 659 | 1,649 | 28.5 |

Across all 33 genes, the median fraction of GOOD siRNAs is approximately **32%**, with a range from 21.7% (Coatomer subunit beta) to 40.4% (Ras-related Rab-1A).

### 9.2 Best dsRNA Windows (Density Criterion)

The table below reports the best 300–500 bp window for each gene, selected by highest GOOD siRNA density. These coordinates define the recommended region for PCR amplification and in vitro transcription of the dsRNA construct.

| Gene | Start | End | GOOD siRNAs | Density (/bp) |
|------|-------|-----|-------------|---------------|
| 26S proteasome non-ATPase subunit 1 | 2,641 | 2,941 | 134 | 0.447 |
| 26S proteasome non-ATPase subunit 6 | 176 | 476 | 138 | 0.460 |
| 26S proteasome non-ATPase subunit 8 | 231 | 531 | 142 | 0.473 |
| 26S proteasome regulatory subunit 10B | 812 | 1,112 | 146 | 0.487 |
| 26S proteasome regulatory subunit 4 | 146 | 446 | 152 | 0.507 |
| 26S proteasome regulatory subunit 6B | 19 | 319 | 141 | 0.470 |
| 26S proteasome regulatory subunit 7 | 1 | 301 | 132 | 0.440 |
| 40S ribosomal S3a | 349 | 649 | 99 | 0.330 |
| 60S ribosomal L7a | 38 | 338 | 115 | 0.383 |
| Acetyl-CoA carboxylase | 6,589 | 6,889 | 123 | 0.410 |
| ATP-binding cassette E member 1 | 992 | 1,292 | 121 | 0.403 |
| Bifunctional PAPS synthase | 1,040 | 1,340 | 116 | 0.387 |
| Clathrin heavy chain | 4,479 | 4,779 | 137 | 0.457 |
| Coatomer subunit beta | 188 | 488 | 116 | 0.387 |
| DNA-directed RNA pol. RPABC1 | 186 | 486 | 134 | 0.447 |
| Dynamin | 1,476 | 1,776 | 158 | 0.527 |
| eIF3 subunit A | 2,353 | 2,653 | 140 | 0.467 |
| Glycine-tRNA ligase | 1,420 | 1,720 | 153 | 0.510 |
| Heat shock 70 kDa cognate 3 | 149 | 449 | 130 | 0.433 |
| Polyadenylate-binding protein 1 | 191 | 491 | 129 | 0.430 |
| Pre-mRNA-splicing factor SYF1 | 720 | 1,020 | 134 | 0.447 |
| Prolactin regulatory element-binding | 228 | 528 | 142 | 0.473 |
| Proteasome subunit alpha type-6 | 400 | 700 | 112 | 0.373 |
| Proteasome subunit beta type-1 | 325 | 625 | 117 | 0.390 |
| Proteasome subunit beta type-3 | 169 | 469 | 146 | 0.487 |
| Proteasome subunit beta type-4 | 174 | 474 | 130 | 0.433 |
| Ras-related Rab-1A | 82 | 382 | 143 | 0.477 |
| RNA-binding protein 15 | 1,834 | 2,134 | 140 | 0.467 |
| ROP | 1,027 | 1,327 | 137 | 0.457 |
| Signal recognition particle 54 kDa | 1,142 | 1,442 | 155 | 0.517 |
| Snakeskin | 9 | 309 | 104 | 0.347 |
| Splicing factor 3B subunit 1 | 2,355 | 2,655 | 140 | 0.467 |
| transport Sec23A | 256 | 556 | 120 | 0.400 |

All windows use a fixed size of 300 bp. GOOD siRNA density in the best window ranges from 0.33 to 0.53 siRNAs per bp, meaning the 300 bp dsRNA construct will yield approximately **99–158 active 21-mer siRNAs** upon Dicer processing.

---

## 10. Software and Dependencies

| Tool | Version / source | Role |
|------|-----------------|------|
| ViennaRNA | `/home/projects/rth/sirna_uchida/bin/` | RNAplfold (accessibility), RNAcofold (duplex thermodynamics) |
| RNAxs | `src/RNAxs_21.pl` (modified Perl) | siRNA scoring and ranking |
| pyfamsa | Python package | Multiple sequence alignment |
| Biopython | Python package | Sequence I/O |
| pandas / numpy | Python packages | Rolling window statistics |
| matplotlib / seaborn | Python packages | Visualisation |
| uv | Python package manager | Virtual environment management |

---

*Report generated from pipeline output in `output/rnaxs/`. Reference genome: GCF_907164935.1 (iOsmBic2.1, *Osmia bicornis*).*
