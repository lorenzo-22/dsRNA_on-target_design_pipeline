"""rank command: run the RNAxs 21-mer siRNA pipeline for all genes."""
import json
import re as _re
from pathlib import Path

import typer
from Bio import SeqIO
from loguru import logger
from rich.console import Console

from on_target_dsrna.services.sirna_ranking import SiRNARankingService


def _org_name(rec) -> str:
    """Extract organism_name from OrthoDB JSON header, fall back to rec.id."""
    m = _re.search(r'\{.*\}', rec.description)
    if m:
        try:
            data = json.loads(m.group())
            if "organism_name" in data:
                return data["organism_name"]
        except json.JSONDecodeError:
            pass
    return rec.id


def _safe(s: str) -> str:
    return _re.sub(r'[^a-zA-Z0-9_\-]', '_', s.replace(' ', '_'))


def run(
    input_dir: Path = typer.Option(
        Path("data/clean"), "--input", "-i",
        help="Directory of per-gene FASTA files",
    ),
    output_dir: Path = typer.Option(
        Path("output/rnaxs"), "--output", "-o",
        help="Root output directory (one subdirectory per gene)",
    ),
    viennarna_bin: str = typer.Option(
        "",
        "--viennarna-bin",
        help="Path to ViennaRNA bin dir (empty = use PATH as-is)",
        envvar="VIENNARNA_BIN",
    ),
    timeout: int = typer.Option(
        3600,
        "--timeout",
        help="Per-gene subprocess timeout in seconds (large genes may need >1h)",
    ),
) -> None:
    """Run the RNAxs 21-mer siRNA ranking pipeline for every gene in data/clean/."""
    console = Console(stderr=True)

    if not input_dir.is_dir():
        console.print(f"[red]Input directory not found: {input_dir}[/red]")
        raise typer.Exit(code=1)

    output_dir.mkdir(parents=True, exist_ok=True)

    fasta_files = sorted(input_dir.glob("*.fasta"))
    if not fasta_files:
        console.print(f"[red]No .fasta files found in {input_dir}[/red]")
        raise typer.Exit(code=1)

    console.print(f"\n[bold]RNAxs Ranking[/bold]")
    console.print(f"  Input:  {input_dir} ({len(fasta_files)} genes)")
    console.print(f"  Output: {output_dir}")
    console.print(f"  ViennaRNA bin: {viennarna_bin}\n")

    svc = SiRNARankingService(viennarna_bin=viennarna_bin, timeout=timeout)

    errors: list[str] = []
    for fasta_path in fasta_files:
        gene_name = fasta_path.stem
        console.print(f"  Processing {gene_name}...")
        records = list(SeqIO.parse(fasta_path, "fasta"))
        if not records:
            console.print(f"  [yellow]Skip[/yellow] {gene_name}: empty FASTA")
            errors.append(gene_name)
            continue

        for rec in records:
            org_name = _org_name(rec)
            org_out = output_dir / gene_name / _safe(org_name)
            org_out.mkdir(parents=True, exist_ok=True)
            seq_str = f">{rec.id}\n{str(rec.seq)}\n"
            label = f"{gene_name} / {org_name}"
            try:
                svc.generate_candidates(seq_str, gene_name, org_out)
                svc.rank_candidates(gene_name, org_out)
                svc.convert_ps_to_pdf(org_out)
                console.print(f"    [green]✓[/green] {label}")
            except Exception as e:
                logger.error(f"Ranking failed for '{label}': {e}")
                console.print(f"    [red]✗[/red] {label}: {e}")
                errors.append(label)

    if errors:
        console.print(f"\n[yellow]Ranking complete with {len(errors)} error(s): {', '.join(errors)}[/yellow]")
    else:
        console.print("\n[green bold]✓ Ranking complete[/green bold]")
