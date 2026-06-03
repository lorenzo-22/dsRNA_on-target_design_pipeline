"""extract-windows-fasta command: best window per gene/organism → FASTA."""
from pathlib import Path

import pandas as pd
import typer
from Bio import SeqIO
from loguru import logger
from rich.console import Console


def run(
    input_dir: Path = typer.Option(
        Path("output/rnaxs"), "--input", "-i",
        help="Root directory containing per-gene/per-organism RNAxs output",
    ),
    output_fasta: Path = typer.Option(
        Path("output/best_windows.fasta"), "--output", "-o",
        help="Output FASTA file path",
    ),
    window_size: int = typer.Option(
        300, "--window-size", "-w",
        help="Window size in bp",
    ),
) -> None:
    """Extract best window (highest GOOD siRNA count) per gene/organism to FASTA."""
    console = Console(stderr=True)

    if not input_dir.is_dir():
        console.print(f"[red]Input directory not found: {input_dir}[/red]")
        raise typer.Exit(code=1)

    output_fasta.parent.mkdir(parents=True, exist_ok=True)

    entries = []
    for csv_file in sorted(input_dir.rglob("*_output.csv")):
        result_dir = csv_file.parent
        transcript_files = list(result_dir.glob("*.transcript.fa"))
        if transcript_files:
            gene_name = csv_file.stem.removesuffix("_output")
            org_name = result_dir.name
            entries.append((csv_file, transcript_files[0], gene_name, org_name))

    if not entries:
        console.print(f"[red]No result directories found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]Extracting Best Windows[/bold]")
    console.print(f"  Input:   {input_dir} ({len(entries)} result dir(s))")
    console.print(f"  Output:  {output_fasta}")
    console.print(f"  Window:  {window_size} bp\n")

    fasta_records: list[str] = []
    for csv_file, transcript_fa, gene_name, org_name in entries:
        try:
            df = pd.read_csv(csv_file, sep="\t")
            good = df[df["Status"] == "GOOD"]
            if good.empty:
                logger.warning(f"No GOOD siRNAs for {gene_name}/{org_name}, skipping")
                console.print(f"  [yellow]skip[/yellow] {gene_name}/{org_name}: no GOOD siRNAs")
                continue

            pos_min = int(df["Pos"].min())
            pos_max = int(df["Pos"].max())
            full_range = list(range(pos_min, pos_max + 1))
            good_binary = pd.Series(0.0, index=full_range)
            for p in good["Pos"]:
                good_binary[int(p)] = 1.0

            rolled = (
                good_binary
                .rolling(window=window_size, min_periods=1)
                .sum()
                .shift(-(window_size - 1))
            )
            valid = rolled.dropna()
            best_start = int(valid.idxmax())
            best_count = int(valid.max())

            seq_records = list(SeqIO.parse(transcript_fa, "fasta"))
            if not seq_records:
                logger.warning(f"Empty transcript: {transcript_fa}, skipping")
                continue
            seq = str(seq_records[0].seq)
            # Pos is 1-based; slice to window
            start_0 = best_start - 1
            window_seq = seq[start_0 : start_0 + window_size]

            header = f"{org_name} gene={gene_name} start={best_start} good_count={best_count}"
            fasta_records.append(f">{header}\n{window_seq}")
            logger.info(f"{gene_name}/{org_name}: start={best_start}, good_count={best_count}")
            console.print(f"  [green]✓[/green] {gene_name}/{org_name}: start={best_start}, good={best_count}")

        except Exception as e:
            logger.error(f"Failed for {gene_name}/{org_name}: {e}")
            console.print(f"  [red]✗[/red] {gene_name}/{org_name}: {e}")

    with open(output_fasta, "w") as f:
        f.write("\n".join(fasta_records) + "\n")

    console.print(f"\n[green bold]✓ Wrote {len(fasta_records)} sequences → {output_fasta}[/green bold]")
