import pyfamsa
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import seaborn as sns
from Bio import SeqIO
import os
import glob

def run_alignment_and_plots():
    input_dir = "data/clean"
    align_out_dir = "output/alignments"
    plots_out_dir = "output/plots"
    
    os.makedirs(align_out_dir, exist_ok=True)
    os.makedirs(plots_out_dir, exist_ok=True)
    
    fasta_files = glob.glob(os.path.join(input_dir, "*.fasta"))
    if not fasta_files:
        print(f"No fasta files found in {input_dir}")
        return

    for input_fasta in fasta_files:
        base_name = os.path.splitext(os.path.basename(input_fasta))[0]
        
        # 1. Load sequences
        records = list(SeqIO.parse(input_fasta, "fasta"))
        
        # We need at least 2 sequences to align and compare
        if len(records) < 2:
            print(f"Skipping {base_name}: contains less than 2 sequences.")
            continue
            
        print(f"Processing {base_name} ({len(records)} sequences)...")
        sequences = [pyfamsa.Sequence(record.id.encode(), str(record.seq).encode()) for record in records]
        
        # 2. Perform alignment using pyfamsa
        aligner = pyfamsa.Aligner()
        alignment = aligner.align(sequences)
        
        # 3. Save aligned sequences
        aligned_ids = []
        aligned_seqs = []
        alignment_file = os.path.join(align_out_dir, f"{base_name}_alignment.fasta")
        with open(alignment_file, "w") as f:
            for seq in alignment:
                f.write(f">{seq.id.decode()}\n{seq.sequence.decode()}\n")
                aligned_ids.append(seq.id.decode())
                aligned_seqs.append(seq.sequence.decode())

        # 4. Identity Matrix Plot
        num_seqs = len(aligned_seqs)
        identity_matrix = np.zeros((num_seqs, num_seqs))
        
        def calculate_identity(s1, s2):
            matches = sum(1 for a, b in zip(s1, s2) if a == b and a != '-')
            total = sum(1 for a, b in zip(s1, s2) if not (a == '-' and b == '-'))
            return (matches / total * 100) if total > 0 else 0

        for i in range(num_seqs):
            for j in range(num_seqs):
                identity_matrix[i, j] = calculate_identity(aligned_seqs[i], aligned_seqs[j])

        # Plot Identity Matrix
        short_ids = [id_.split('|')[-1][:15] if '|' in id_ else id_[:15] for id_ in aligned_ids]
        plt.figure(figsize=(10, 8))
        sns.heatmap(identity_matrix, annot=True, fmt=".1f", xticklabels=short_ids, yticklabels=short_ids, 
                    cmap="YlGnBu", vmin=0, vmax=100)
        plt.title(f'Pairwise Percentage Identity\n{base_name}')
        plt.tight_layout()
        ident_plot_file = os.path.join(plots_out_dir, f"{base_name}_identity_matrix.png")
        plt.savefig(ident_plot_file, dpi=300)
        plt.close()

        # 5. Alignment Plot
        # Map: Others(0)->white, A(1)->red, C(2)->blue, G(3)->green, T(4)->purple
        mapping = {'A': 1, 'C': 2, 'G': 3, 'T': 4}
        data = np.array([[mapping.get(c.upper(), 0) for c in s] for s in aligned_seqs])
        
        custom_cmap = ListedColormap(['white', '#e41a1c', '#377eb8', '#4daf4a', '#984ea3'])
        
        plt.figure(figsize=(15, 6))
        plt.imshow(data, aspect='auto', cmap=custom_cmap, interpolation='nearest', vmin=0, vmax=4)
        plt.yticks(range(num_seqs), short_ids)
        plt.title(f'Pyfamsa Alignment Overview\n{base_name}')
        plt.xlabel('Alignment Position')
        
        cbar = plt.colorbar(ticks=[0, 1, 2, 3, 4])
        cbar.ax.set_yticklabels(['Gap/N', 'A', 'C', 'G', 'T'])
        
        plt.tight_layout()
        align_plot_file = os.path.join(plots_out_dir, f"{base_name}_alignment_plot.png")
        plt.savefig(align_plot_file, dpi=300)
        plt.close()
        
    print("All applicable files processed.")

if __name__ == "__main__":
    run_alignment_and_plots()
