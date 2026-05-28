"""SiRNA ranking service: wraps get_all_sirnas_21.py and RNAxs_21.pl via subprocess."""
import os
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO
from loguru import logger

TOOLS_DIR = Path(__file__).parent.parent / "tools"
VIENNARNA_BIN = os.environ.get("VIENNARNA_BIN", "")


class SiRNARankingService:
    """Orchestrates the RNAxs 21-mer siRNA design pipeline for a single gene."""

    def __init__(
        self,
        tools_dir: Path = TOOLS_DIR,
        viennarna_bin: str = VIENNARNA_BIN,
        timeout: int = 3600,
    ) -> None:
        self.tools_dir = tools_dir
        self.viennarna_bin = viennarna_bin
        self.timeout = timeout

    def _env(self) -> dict[str, str]:
        """Build subprocess env with ViennaRNA bin prepended to PATH."""
        env = os.environ.copy()
        existing_path = env.get("PATH", "")
        if self.viennarna_bin:
            env["PATH"] = f"{self.viennarna_bin}:{existing_path}"
        return env

    def select_longest(self, fasta_path: Path) -> str:
        """Return the single longest sequence from a multi-FASTA as a FASTA string."""
        best = None
        for rec in SeqIO.parse(fasta_path, "fasta"):
            if best is None or len(rec.seq) > len(best.seq):
                best = rec
        if best is None:
            raise ValueError(f"No sequences found in {fasta_path}")
        return f">{best.id}\n{best.seq}\n"

    def generate_candidates(
        self, seq_str: str, gene_name: str, output_dir: Path
    ) -> tuple[Path, Path]:
        """Run get_all_sirnas_21.py on the provided single-sequence FASTA string.

        Generates <gene_name>.transcript.fa and <gene_name>.all.sirnas.fa
        in output_dir.

        Returns:
            (transcript_fa_path, all_sirnas_fa_path)
        """
        output_dir = output_dir.resolve()
        script = self.tools_dir / "get_all_sirnas_21.py"

        result = subprocess.run(
            [sys.executable, str(script), gene_name],
            input=seq_str,
            capture_output=True,
            text=True,
            env=self._env(),
            cwd=str(output_dir),
            timeout=self.timeout,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"get_all_sirnas_21.py failed for '{gene_name}':\n{result.stderr}"
            )

        transcript_fa = output_dir / f"{gene_name}.transcript.fa"
        sirnas_fa = output_dir / f"{gene_name}.all.sirnas.fa"

        if not transcript_fa.exists():
            raise RuntimeError(f"Expected output not found: {transcript_fa}")
        if not sirnas_fa.exists():
            raise RuntimeError(f"Expected output not found: {sirnas_fa}")

        return transcript_fa, sirnas_fa

    def compute_accessibility(self, transcript_fa: Path, output_dir: Path) -> Path:
        """Run RNAplfold on the transcript sequence to produce sequence_lunp.

        RNAxs_21.pl calls RNAplfold internally via a shell backtick with no error
        checking, so if ViennaRNA is not on the subprocess PATH the lunp file is
        silently missing and all accessibility values become near-zero.  Running
        RNAplfold explicitly here ensures the file exists (and is correct) before
        the Perl script reads it.

        The sequence is piped as '>sequence\\n<seq>' to match the header used
        inside RNAxs_21.pl so that RNAplfold writes 'sequence_lunp'.

        Returns:
            Path to the produced sequence_lunp file.
        """
        output_dir = output_dir.resolve()
        records = list(SeqIO.parse(transcript_fa, "fasta"))
        if not records:
            raise ValueError(f"No sequences in {transcript_fa}")
        seq = str(max(records, key=lambda r: len(r.seq)).seq)
        fasta_input = f">sequence\n{seq}\n"

        result = subprocess.run(
            ["RNAplfold", "-W", "80", "-L", "40", "-u", "16"],
            input=fasta_input,
            capture_output=True,
            text=True,
            env=self._env(),
            cwd=str(output_dir),
            timeout=self.timeout,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"RNAplfold failed:\n{result.stderr.strip()}"
            )
        lunp = output_dir / "sequence_lunp"
        if not lunp.exists():
            raise RuntimeError(
                "RNAplfold exited 0 but sequence_lunp was not created. "
                "Check ViennaRNA version and PATH."
            )
        return lunp

    def rank_candidates(self, gene_name: str, output_dir: Path) -> Path:
        """Run RNAxs_21.pl to rank siRNA candidates.

        Reads <gene_name>.transcript.fa and <gene_name>.all.sirnas.fa from output_dir.
        Writes <gene_name>_output.csv (tab-separated) to output_dir.

        Returns:
            Path to the output CSV (TSV format).
        """
        output_dir = output_dir.resolve()
        transcript_fa = output_dir / f"{gene_name}.transcript.fa"
        sirnas_fa = output_dir / f"{gene_name}.all.sirnas.fa"
        output_csv = output_dir / f"{gene_name}_output.csv"

        perl_script = self.tools_dir / "RNAxs_21.pl"

        if not transcript_fa.exists():
            raise FileNotFoundError(f"Transcript FASTA not found: {transcript_fa}")
        if not sirnas_fa.exists():
            raise FileNotFoundError(f"siRNA candidates FASTA not found: {sirnas_fa}")

        self.compute_accessibility(transcript_fa, output_dir)

        with open(output_csv, "w") as out_f:
            result = subprocess.run(
                [
                    "perl", str(perl_script),
                    "-s", str(transcript_fa),
                    "-c", str(sirnas_fa),
                ],
                stdout=out_f,
                stderr=subprocess.PIPE,
                text=True,
                env=self._env(),
                cwd=str(output_dir),
                timeout=self.timeout,
            )

        if result.returncode != 0:
            output_csv.unlink(missing_ok=True)
            logger.error(f"RNAxs_21.pl stderr for '{gene_name}':\n{result.stderr}")
            raise RuntimeError(f"RNAxs_21.pl failed for '{gene_name}'")

        return output_csv

    def convert_ps_to_pdf(self, output_dir: Path) -> None:
        """Convert all .ps files in output_dir to PDF using ps2pdf."""
        for ps_file in sorted(output_dir.glob("*.ps")):
            pdf_file = ps_file.with_suffix(".pdf")
            result = subprocess.run(
                ["ps2pdf", str(ps_file), str(pdf_file)],
                capture_output=True,
                text=True,
                env=self._env(),
            )
            if result.returncode != 0:
                logger.warning(
                    f"ps2pdf failed for {ps_file.name}: "
                    f"{result.stderr.strip()}"
                )
            else:
                logger.debug(f"Converted {ps_file.name} → {pdf_file.name}")
