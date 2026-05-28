"""Alignment service: pyfamsa MSA, organism selection, and visualization."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from collections import defaultdict
from pathlib import Path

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
            pyfamsa.Sequence(rec.description.encode(), str(rec.seq).encode())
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
