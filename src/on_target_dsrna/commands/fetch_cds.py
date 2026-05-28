"""fetch command: download CDS sequences from OrthoDB for all genes."""
import io
import re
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
            parts = line.split(",", 2)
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

    if not gene_ids.exists():
        console.print(f"[red]File not found: {gene_ids}[/red]")
        raise typer.Exit(code=1)
    if not organisms.exists():
        console.print(f"[red]File not found: {organisms}[/red]")
        raise typer.Exit(code=1)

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
        safe_name = re.sub(r"[^a-zA-Z0-9_\-]", "_", gene_name.replace(" ", "_"))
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
