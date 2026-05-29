# Design: `--skip-fetch` flag for `run-all`

**Date:** 2026-05-29

## Problem

The pipeline always runs the OrthoDB fetch step in `run-all`. Users with pre-existing per-gene FASTA files (one file per gene, same format as `data/clean/`) have no way to skip fetch and run only `align → rank → windows`.

## Solution

Add a `--skip-fetch` boolean flag to the `run-all` command. When set, step 1 (fetch) is skipped and the `--clean` directory is used as-is.

## Interface

```bash
# Use default data/clean/ dir with pre-populated FASTAs:
on-target-dsrna run-all --skip-fetch

# Use a custom directory:
on-target-dsrna run-all --skip-fetch --clean /path/to/my/fastas/
```

## Implementation

**File:** `src/on_target_dsrna/cli.py` — `run_all()` function only.

Add one parameter:

```python
skip_fetch: bool = typer.Option(
    False, "--skip-fetch",
    help="Skip the OrthoDB fetch step; use --clean dir as-is.",
),
```

Wrap step 1 in a conditional:

```python
if skip_fetch:
    console.print("[dim]Step 1: fetch skipped (--skip-fetch)[/dim]")
else:
    console.rule("[bold]Step 1: fetch[/bold]")
    fetch_cds.run(
        gene_ids=gene_ids,
        organisms=organisms,
        output_dir=clean_dir,
        taxon="6656",
        errors_log=Path("output/fetch_errors.log"),
    )
```

## Scope

- Single file: `cli.py`
- ~5 lines added
- No changes to `fetch`, `align`, `rank`, `windows`, or any service

## Non-goals

- No validation that `--clean` dir is non-empty (downstream `align`/`rank` already handle missing files)
- No per-gene skip logic (if needed later, add `--skip-existing` to `fetch` command separately)
