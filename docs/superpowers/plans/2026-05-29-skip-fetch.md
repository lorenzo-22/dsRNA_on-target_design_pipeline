# `--skip-fetch` Flag Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add `--skip-fetch` boolean flag to `run-all` so users can bypass the OrthoDB fetch step and supply their own per-gene FASTA files.

**Architecture:** Single conditional added to `run_all()` in `cli.py`. When `--skip-fetch` is set, step 1 is skipped and the `--clean` directory is used as-is by `align`, `rank`, and `windows`.

**Tech Stack:** Python 3.14, Typer, pytest, typer.testing.CliRunner

---

### Task 1: Write failing test for `--skip-fetch`

**Files:**
- Create: `tests/__init__.py`
- Create: `tests/test_cli.py`

- [ ] **Step 1: Create `tests/__init__.py`**

```python
```

(empty file)

- [ ] **Step 2: Write the failing test in `tests/test_cli.py`**

```python
from unittest.mock import patch, MagicMock
from typer.testing import CliRunner
from on_target_dsrna.cli import app

runner = CliRunner()


def test_run_all_skip_fetch_does_not_call_fetch(tmp_path):
    """--skip-fetch must bypass fetch_cds.run entirely."""
    # Put a dummy FASTA in the clean dir so align/rank don't bail
    clean_dir = tmp_path / "clean"
    clean_dir.mkdir()
    (clean_dir / "Gene1.fasta").write_text(">seq1\nATGC\n")

    with (
        patch("on_target_dsrna.commands.fetch_cds.run") as mock_fetch,
        patch("on_target_dsrna.commands.align.run") as mock_align,
        patch("on_target_dsrna.commands.rank_sirnas.run") as mock_rank,
        patch("on_target_dsrna.commands.analyze_windows.run") as mock_windows,
    ):
        result = runner.invoke(app, [
            "run-all",
            "--skip-fetch",
            "--clean", str(clean_dir),
        ])

    assert result.exit_code == 0, result.output
    mock_fetch.assert_not_called()
    mock_align.assert_called_once()
    mock_rank.assert_called_once()
    mock_windows.assert_called_once()


def test_run_all_default_calls_fetch(tmp_path):
    """Without --skip-fetch, fetch_cds.run must be called."""
    clean_dir = tmp_path / "clean"
    clean_dir.mkdir()

    with (
        patch("on_target_dsrna.commands.fetch_cds.run") as mock_fetch,
        patch("on_target_dsrna.commands.align.run") as mock_align,
        patch("on_target_dsrna.commands.rank_sirnas.run") as mock_rank,
        patch("on_target_dsrna.commands.analyze_windows.run") as mock_windows,
    ):
        result = runner.invoke(app, [
            "run-all",
            "--clean", str(clean_dir),
        ])

    mock_fetch.assert_called_once()
```

- [ ] **Step 3: Run tests to confirm they fail**

```bash
cd /home/projects/rth/ENSAFE/projects/siRNA/projects/subproject1/Osmia_rufa_on-target_dsRNA_design
uv run pytest tests/test_cli.py -v
```

Expected: `FAILED tests/test_cli.py::test_run_all_skip_fetch_does_not_call_fetch` — `--skip-fetch` option not recognised.

---

### Task 2: Implement `--skip-fetch` in `cli.py`

**Files:**
- Modify: `src/on_target_dsrna/cli.py` — `run_all()` function

- [ ] **Step 1: Add `skip_fetch` parameter to `run_all()`**

Open `src/on_target_dsrna/cli.py`. In `run_all()`, add this parameter after `viennarna_bin`:

```python
    skip_fetch: bool = typer.Option(
        False, "--skip-fetch",
        help="Skip the OrthoDB fetch step; use --clean dir as-is.",
    ),
```

- [ ] **Step 2: Wrap step 1 in the conditional**

Replace the current step-1 block:

```python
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
```

With:

```python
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
```

- [ ] **Step 3: Run tests to confirm they pass**

```bash
uv run pytest tests/test_cli.py -v
```

Expected:
```
PASSED tests/test_cli.py::test_run_all_skip_fetch_does_not_call_fetch
PASSED tests/test_cli.py::test_run_all_default_calls_fetch
```

- [ ] **Step 4: Verify help text shows the new flag**

```bash
uv run on-target-dsrna run-all --help
```

Expected: `--skip-fetch` appears in the options list.

- [ ] **Step 5: Commit**

```bash
git add tests/__init__.py tests/test_cli.py src/on_target_dsrna/cli.py
git commit -m "feat: add --skip-fetch flag to run-all"
```
