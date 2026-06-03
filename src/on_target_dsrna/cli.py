"""Typer CLI for the on-target dsRNA design pipeline."""
from pathlib import Path

import typer
from rich.console import Console

from on_target_dsrna._logging import setup_logging
from on_target_dsrna.commands import align, analyze_windows, extract_windows_fasta, fetch_cds, rank_sirnas

app = typer.Typer(
    name="on-target-dsrna",
    help="On-target dsRNA/siRNA design pipeline for Osmia rufa.",
    add_completion=False,
)

app.command(name="fetch")(fetch_cds.run)
app.command(name="align")(align.run)
app.command(name="rank")(rank_sirnas.run)
app.command(name="windows")(analyze_windows.run)
app.command(name="extract-windows-fasta")(extract_windows_fasta.run)


@app.command(name="run-all")
def run_all(
    gene_ids: Path = typer.Option(
        Path("data/raw/gene_ids.txt"), "--gene-ids", "-g",
    ),
    organisms: Path = typer.Option(
        Path("data/raw/organisms.txt"), "--organisms", "-o",
    ),
    clean_dir: Path = typer.Option(
        Path("data/clean"), "--clean",
        help="Per-gene FASTA directory (output of fetch, input of align+rank)",
    ),
    align_out: Path = typer.Option(Path("output/alignments"), "--alignments"),
    plots_out: Path = typer.Option(Path("output/plots"), "--plots"),
    rnaxs_out: Path = typer.Option(Path("output/rnaxs"), "--rnaxs"),
    window_sizes: str = typer.Option("300", "--windows", "-w"),
    viennarna_bin: str = typer.Option(
        "",
        "--viennarna-bin",
        envvar="VIENNARNA_BIN",
        help="Path to ViennaRNA bin dir (empty = use PATH as-is)",
    ),
    skip_fetch: bool = typer.Option(
        False, "--skip-fetch",
        help="Skip the OrthoDB fetch step; use --clean dir as-is.",
    ),
) -> None:
    """Run the full pipeline: fetch → align → rank → windows."""
    console = Console(stderr=True)
    console.print("[bold]Running full pipeline[/bold]\n")

    if skip_fetch:
        console.print("[dim]Step 1: fetch skipped (--skip-fetch)[/dim]")
    else:
        console.rule("[bold]Step 1: fetch[/bold]")
        try:
            fetch_cds.run(
                gene_ids=gene_ids,
                organisms=organisms,
                output_dir=clean_dir,
                taxon="6656",
                errors_log=Path("output/fetch_errors.log"),
            )
        except (SystemExit, Exception) as e:
            console.print(f"[red]Step 1 (fetch) failed: {e}[/red]")
            raise typer.Exit(code=1)

    console.rule("[bold]Step 2: align[/bold]")
    try:
        align.run(input_dir=clean_dir, align_out=align_out, plots_out=plots_out)
    except (SystemExit, Exception) as e:
        console.print(f"[red]Step 2 (align) failed: {e}[/red]")
        raise typer.Exit(code=1)

    console.rule("[bold]Step 3: rank[/bold]")
    try:
        rank_sirnas.run(input_dir=clean_dir, output_dir=rnaxs_out, viennarna_bin=viennarna_bin, timeout=3600)
    except (SystemExit, Exception) as e:
        console.print(f"[red]Step 3 (rank) failed: {e}[/red]")
        raise typer.Exit(code=1)

    console.rule("[bold]Step 4: windows[/bold]")
    try:
        analyze_windows.run(input_dir=rnaxs_out, window_sizes=window_sizes)
    except (SystemExit, Exception) as e:
        console.print(f"[red]Step 4 (windows) failed: {e}[/red]")
        raise typer.Exit(code=1)

    console.print("\n[green bold]✓ Pipeline complete[/green bold]")


@app.callback(invoke_without_command=True)
def main(
    ctx: typer.Context,
    verbose: bool = typer.Option(False, "--verbose", "-v"),
) -> None:
    """On-target dsRNA design pipeline for Osmia rufa."""
    setup_logging(verbose)
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())


def entrypoint() -> None:
    """Entry point registered in pyproject.toml."""
    app()


if __name__ == "__main__":
    entrypoint()
