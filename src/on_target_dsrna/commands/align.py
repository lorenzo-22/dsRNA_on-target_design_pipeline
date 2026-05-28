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
