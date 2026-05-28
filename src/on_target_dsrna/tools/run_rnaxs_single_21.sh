#!/bin/bash
# run_rnaxs_single_21.sh
# Iterates over all FASTA files in data/clean/, picks the longest sequence
# from each, and runs the full RNAxs 21-mer siRNA design pipeline.
# Output for each gene goes to output/rnaxs/<gene_name>/

SCRIPT_DIR=$(dirname $(realpath "$0"))
REPO_DIR=$(realpath "$SCRIPT_DIR/..")
DATA_DIR="$REPO_DIR/data/clean"
OUT_ROOT="$REPO_DIR/output/rnaxs"

# Path to ViennaRNA tools and other dependencies
export PATH=/home/projects/rth/sirna_uchida/bin:/home/projects/rth/sirna_uchida/bin/sirna_pipeline/RIsearch2-siRNA-off-targets.v1.0/src:$PATH

mkdir -p "$OUT_ROOT"

for FASTA_FILE in "$DATA_DIR"/*.fasta; do
    GENE_NAME=$(basename "$FASTA_FILE" .fasta)
    OUT_DIR="$OUT_ROOT/$GENE_NAME"

    echo "=========================================="
    echo "Gene: $GENE_NAME"

    mkdir -p "$OUT_DIR"

    echo "Selecting longest sequence and generating 21-mer candidates..."
    # Pass GENE_NAME so all output files and siRNA headers use it
    python3 "$SCRIPT_DIR/select_longest_sequence.py" "$FASTA_FILE" \
        | python3 "$SCRIPT_DIR/get_all_sirnas_21.py" "$GENE_NAME" > /dev/null

    # Move generated files into the output directory
    mv "${GENE_NAME}.transcript.fa"  "$OUT_DIR/"
    mv "${GENE_NAME}.all.sirnas.fa"  "$OUT_DIR/"

    cd "$OUT_DIR"

    # 1. Run RNAxs with default quality thresholds
    echo "Running RNAxs_21..."
    perl "$SCRIPT_DIR/RNAxs_21.pl" \
        -s "${GENE_NAME}.transcript.fa" \
        -c "${GENE_NAME}.all.sirnas.fa" \
        > "${GENE_NAME}_output.csv"

    # 2. Convert PostScript plots to PDF
    echo "Converting plots to PDF..."
    for ps_file in *.ps; do
        if [ -f "$ps_file" ]; then
            ps2pdf "$ps_file" "${ps_file%.ps}.pdf"
        fi
    done

    # 3. Sliding Window Rank & Accessibility Analysis
    echo "Running sliding window analysis..."
    python3 "$SCRIPT_DIR/analyze_windows.py" "${GENE_NAME}_output.csv"

    echo "Gene $GENE_NAME complete. Results in: $OUT_DIR"
    cd "$REPO_DIR"
done

echo "=========================================="
echo "All genes processed. Results in: $OUT_ROOT"
