"""windows command: run sliding window analysis for all genes."""
from pathlib import Path

import typer
from loguru import logger
from rich.console import Console

from on_target_dsrna.services.window_analysis import WindowAnalysisService


def run(
    input_dir: Path = typer.Option(
        Path("output/rnaxs"), "--input", "-i",
        help="Root directory containing per-gene RNAxs output subdirectories",
    ),
    window_sizes: str = typer.Option(
        "300", "--windows", "-w",
        help="Comma-separated window sizes in bp (e.g. '300' or '300,400,500')",
    ),
) -> None:
    """Run sliding window analysis for all genes in output/rnaxs/.

    For each gene subdirectory, reads <gene>_output.csv and sequence_lunp,
    and produces three PDF plots + three CSV files per gene.
    """
    console = Console(stderr=True)
    svc = WindowAnalysisService()

    ws = [int(x.strip()) for x in window_sizes.split(",") if x.strip()]
    if not ws:
        console.print("[red]No valid window sizes provided[/red]")
        raise typer.Exit(code=1)

    if not input_dir.is_dir():
        console.print(f"[red]Input directory not found: {input_dir}[/red]")
        raise typer.Exit(code=1)

    gene_dirs = sorted([d for d in input_dir.iterdir() if d.is_dir()])
    if not gene_dirs:
        console.print(f"[red]No gene subdirectories found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]Window Analysis[/bold]")
    console.print(f"  Input:   {input_dir} ({len(gene_dirs)} genes)")
    console.print(f"  Windows: {ws} bp\n")

    for gene_dir in gene_dirs:
        gene_name = gene_dir.name
        output_csv = gene_dir / f"{gene_name}_output.csv"
        lunp_file = gene_dir / "sequence_lunp"

        if not output_csv.exists():
            console.print(f"  [yellow]Skip[/yellow] {gene_name}: no _output.csv")
            continue
        if not lunp_file.exists():
            console.print(f"  [yellow]Skip[/yellow] {gene_name}: no sequence_lunp")
            continue

        try:
            svc.analyze(output_csv, lunp_file, gene_name, gene_dir, window_sizes=ws)
            console.print(f"  [green]✓[/green] {gene_name}")
        except Exception as e:
            logger.error(f"Window analysis failed for '{gene_name}': {e}")
            console.print(f"  [red]✗[/red] {gene_name}: {e}")

    console.print("\n[green bold]✓ Window analysis complete[/green bold]")
