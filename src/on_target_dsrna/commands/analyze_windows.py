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

    # Find all result dirs: any dir containing both sequence_lunp and *_output.csv.
    # Handles flat (output/rnaxs/<Gene>/) and nested (output/rnaxs/<Gene>/<Org>/) layouts.
    result_entries: list[tuple[Path, Path]] = []
    for lunp in sorted(input_dir.rglob("sequence_lunp")):
        result_dir = lunp.parent
        csv_files = sorted(result_dir.glob("*_output.csv"))
        if csv_files:
            result_entries.append((result_dir, csv_files[0]))

    if not result_entries:
        console.print(f"[red]No result directories found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]Window Analysis[/bold]")
    console.print(f"  Input:   {input_dir} ({len(result_entries)} result dir(s))")
    console.print(f"  Windows: {ws} bp\n")

    for result_dir, csv_file in result_entries:
        gene_name = csv_file.stem.removesuffix("_output")
        label = str(result_dir.relative_to(input_dir))
        lunp_file = result_dir / "sequence_lunp"

        try:
            svc.analyze(csv_file, lunp_file, gene_name, result_dir, window_sizes=ws)
            console.print(f"  [green]✓[/green] {label}")
        except Exception as e:
            logger.error(f"Window analysis failed for '{label}': {e}")
            console.print(f"  [red]✗[/red] {label}: {e}")

    console.print("\n[green bold]✓ Window analysis complete[/green bold]")
