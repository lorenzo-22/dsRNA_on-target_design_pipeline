import os
import matplotlib.pyplot as plt
import numpy as np
from Bio import AlignIO
import collections
import matplotlib.patches as patches
import seaborn as sns

def get_color(base):
    colors = {
        'A': '#4daf4a', # Green
        'C': '#377eb8', # Blue
        'G': '#ff7f00', # Orange
        'T': '#e41a1c', # Red
        'U': '#e41a1c', # Red
        '-': '#ffffff', # White
    }
    return colors.get(base.upper(), '#cccccc') # Grey for N or others

def get_consensus(alignment):
    consensus = ""
    for i in range(alignment.get_alignment_length()):
        col = alignment[:, i]
        counts = collections.Counter(col)
        most_common = counts.most_common(1)[0][0]
        consensus += most_common
    return consensus

def plot_msa(alignment_file, output_file, wrap=100):
    alignment = AlignIO.read(alignment_file, "clustal")
    num_seqs = len(alignment)
    seq_len = alignment.get_alignment_length()
    
    # Calculate consensus manual way to avoid deprecated SummaryInfo
    consensus_seq = get_consensus(alignment)
    
    # Calculate conservation for bars
    conservation = []
    for i in range(seq_len):
        col = alignment[:, i]
        counts = collections.Counter(col)
        most_common_count = counts.most_common(1)[0][1]
        conservation.append(most_common_count / num_seqs)

    # Calculate number of blocks
    num_blocks = (seq_len + wrap - 1) // wrap
    fig_height = num_blocks * (num_seqs + 6) * 0.4 # Adjusted height factor
    fig, ax = plt.subplots(figsize=(20, fig_height))
    ax.set_axis_off()

    for b in range(num_blocks):
        start = b * wrap
        end = min((b + 1) * wrap, seq_len)
        block_len = end - start
        
        # Base Y offset for this block (blocks go from top to bottom)
        y_block_start = (num_blocks - 1 - b) * (num_seqs + 7)

        for i, record in enumerate(alignment):
            # Sequence ID
            ax.text(-0.5, y_block_start + num_seqs - 1 - i + 0.5, record.id, 
                    va='center', ha='right', fontsize=8, family='monospace')
            
            # Bases
            for j in range(block_len):
                base = record.seq[start + j]
                color = get_color(base)
                rect = patches.Rectangle((j, y_block_start + num_seqs - 1 - i), 1, 1, 
                                        linewidth=0.1, edgecolor='black', facecolor=color)
                ax.add_patch(rect)
                if base != '-':
                    ax.text(j + 0.5, y_block_start + num_seqs - 1 - i + 0.5, base, 
                            va='center', ha='center', fontsize=6, family='monospace', weight='bold')

        # Conservation Bars (below sequences)
        for j in range(block_len):
            h = conservation[start + j]
            ax.add_patch(patches.Rectangle((j, y_block_start - 1), 1, h, facecolor='#2b8cbe', edgecolor='none'))
            
        # Consensus Text (below bars)
        ax.text(-0.5, y_block_start - 2, "Consensus", va='center', ha='right', fontsize=8, family='monospace', weight='bold')
        for j in range(block_len):
            base = consensus_seq[start + j]
            ax.text(j + 0.5, y_block_start - 2, base, va='center', ha='center', fontsize=6, family='monospace')

        # Position Markers (above sequences)
        for j in range(0, block_len, 20):
            ax.text(j, y_block_start + num_seqs + 0.2, str(start + j), fontsize=7)

    ax.set_xlim(-20, wrap)
    ax.set_ylim(-5, num_blocks * (num_seqs + 7))
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Alignment plot saved to {output_file}")

def calculate_identity(seq1, seq2):
    matches = 0
    total = 0
    for c1, c2 in zip(seq1, seq2):
        if c1 == '-' and c2 == '-':
            continue
        if c1 == c2:
            matches += 1
        total += 1
    return (matches / total) * 100 if total > 0 else 0

def plot_identity(alignment_file, output_plot):
    sequences = collections.defaultdict(str)
    with open(alignment_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("CLUSTAL") or line.startswith(" "):
                continue
            parts = line.split()
            if len(parts) == 2:
                id_ = parts[0]
                seq_part = parts[1]
                if all(c in "ACGTUNacgtun-" for c in seq_part):
                    sequences[id_] += seq_part

    if not sequences:
        print(f"Warning: No valid sequences parsed from {alignment_file}")
        return

    all_ids = list(sequences.keys())
    all_seqs = [sequences[id_] for id_ in all_ids]
    max_len = max(len(s) for s in all_seqs)
    all_seqs = [s.ljust(max_len, '-') for s in all_seqs]

    num_seqs = len(all_seqs)
    identity_matrix = np.zeros((num_seqs, num_seqs))

    for i in range(num_seqs):
        for j in range(num_seqs):
            identity_matrix[i, j] = calculate_identity(all_seqs[i], all_seqs[j])

    # Shorten IDs for better plot labels
    short_ids = [id_.split('|')[-1] if '|' in id_ else id_ for id_ in all_ids]
    # Further shorten the long ID 80249_0:000714
    short_ids = [id_.split()[0][:15] for id_ in short_ids]

    plt.figure(figsize=(10, 8))
    sns.heatmap(identity_matrix, annot=True, fmt=".1f", xticklabels=short_ids, yticklabels=short_ids, cmap="YlGnBu")
    plt.title('Pairwise Percentage Identity')
    plt.tight_layout()
    plt.savefig(output_plot, dpi=300)
    plt.close()
    print(f"Identity matrix saved to {output_plot}")

if __name__ == "__main__":
    alignment_path = "output/alignments/alignment.aln"
    msa_plot_path = "output/plots/alignment_visual.png"
    identity_plot_path = "output/plots/identity_matrix.png"
    
    # Create the output directory if it doesn't exist to fix FileNotFoundError
    os.makedirs(os.path.dirname(msa_plot_path), exist_ok=True)
    
    if os.path.exists(alignment_path):
        plot_msa(alignment_path, msa_plot_path)
        plot_identity(alignment_path, identity_plot_path)
    else:
        print(f"Error: Alignment file not found: {alignment_path}")
