# Osmia rufa on-target dsRNA design

Project to design a dsRNA targeting *Osmia rufa* by focusing on the "26S proteasome regulatory" gene family.

## Project Structure

- `data/`
    - `raw/`: Original genome sequences and provided reference files.
    - `processed/`: Extracted target sequences and combined files for alignment.
- `output/`
    - `alignments/`: Multiple sequence alignment files (.aln, .fasta).
    - `plots/`: Visualization of alignments and identity matrices.
- `scripts/`: Python scripts for sequence processing and visualization.
- `.venv/`: Virtual environment managed by `uv`.

## Steps to Reproduce

### 1. Environment Setup
This project uses `uv` for dependency management.

```bash
uv venv
source .venv/bin/activate
uv pip install pyfamsa matplotlib seaborn biopython pandas
```

### 2. Download CDS from NCBI
The CDS sequences for *Osmia rufa* (assembly GCF_907164935.1) are downloaded into `data/raw/`.

```bash
mkdir -p data/raw data/processed output/alignments output/plots
wget -P data/raw/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/907/164/935/GCF_907164935.1_iOsmBic2.1/GCF_907164935.1_iOsmBic2.1_cds_from_genomic.fna.gz
```

### 3. Extract 26S Proteasome Regulatory Subunits
Extract all CDS sequences with the protein name "26s proteasome regulatory".

```bash
python3 scripts/extract_sequences.py
```

### 4. Multiple Sequence Alignment and Visualization
Perform MSA using Clustal Omega and generate the requested plots.

```bash
# Combine sequences (ensure newline between files)
echo >> data/raw/PC_26s_proteasome_regulatory_subunit.fa
cat data/raw/PC_26s_proteasome_regulatory_subunit.fa data/processed/26s_proteasome_regulatory_subunits.fasta > data/processed/sequences_to_align.fasta

# Run Clustal Omega
module load clustal-omega/1.2.4
clustalo -i data/processed/sequences_to_align.fasta -o output/alignments/alignment.aln --outfmt=clu --force

# Run visualization scripts
python3 scripts/plot_msa_styled.py
python3 scripts/plot_identity.py
```

## Results
- **Main Alignment:** `output/alignments/alignment.aln`
- **Styled Alignment Plot:** `output/plots/alignment_visual.png`
- **Identity Matrix:** `output/plots/identity_matrix.png`
