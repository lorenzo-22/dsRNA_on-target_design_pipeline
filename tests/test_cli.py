from unittest.mock import patch
from typer.testing import CliRunner
from on_target_dsrna.cli import app

runner = CliRunner()


def test_run_all_skip_fetch_does_not_call_fetch(tmp_path):
    """--skip-fetch must bypass fetch_cds.run entirely."""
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

    assert result.exit_code == 0, result.output
    mock_fetch.assert_called_once()
    mock_align.assert_called_once()
    mock_rank.assert_called_once()
    mock_windows.assert_called_once()
