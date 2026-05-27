"""Window analysis service: sliding-window scoring of siRNA candidates.

Ported directly from src/analyze_windows.py. Three metrics:
  1. Lowest average rank of GOOD siRNAs in window.
  2. Highest GOOD siRNA density (count / bp).
  3. Highest Σ(1/rank) of GOOD siRNAs (rewards top-ranked candidates).
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from loguru import logger


class WindowAnalysisService:
    def _parse_lunp(self, lunp_file: Path) -> pd.DataFrame:
        """Parse sequence_lunp: return DataFrame with columns [Pos, Accessibility]."""
        pos, acc = [], []
        with open(lunp_file) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.split()
                if len(parts) < 2:
                    continue
                try:
                    p = int(parts[0])
                    val = parts[1]
                    v = np.nan if val == "NA" else float(val)
                    pos.append(p)
                    acc.append(v)
                except ValueError:
                    continue
        return pd.DataFrame({"Pos": pos, "Accessibility": acc})

    def _rolling_shift(self, series: pd.Series, w: int, agg: str = "mean") -> pd.Series:
        if agg == "mean":
            r = series.rolling(window=w, min_periods=1).mean()
        else:
            r = series.rolling(window=w, min_periods=1).sum()
        return r.shift(-(w - 1))

    def _highlight_window(self, ax1, ax2, start: int, size: int, label: str) -> None:
        for ax in (ax1, ax2):
            ax.axvspan(start, start + size, alpha=0.2, color="gold", label=label)

    def analyze(
        self,
        input_csv: Path,
        lunp_file: Path,
        gene_name: str,
        out_dir: Path,
        window_sizes: list[int] | None = None,
    ) -> None:
        """Run all three window analyses and save plots + CSV files.

        Args:
            input_csv: Path to <gene>_output.csv (TSV from RNAxs_21.pl).
            lunp_file: Path to sequence_lunp (ViennaRNA RNAplfold output).
            gene_name: Gene name for plot titles and output filenames.
            out_dir: Directory to write output files.
            window_sizes: List of window sizes in bp (default [300]).
        """
        if window_sizes is None:
            window_sizes = [300]

        out_dir.mkdir(parents=True, exist_ok=True)
        df = pd.read_csv(input_csv, sep="\t")
        df = df.sort_values("Pos")
        df["RANK"] = pd.to_numeric(df["RANK"], errors="coerce")
        good = df[df["Status"] == "GOOD"].copy()
        bad = df[df["Status"] == "BAD"].copy()
        n_good, n_bad = len(good), len(bad)

        acc_df = self._parse_lunp(lunp_file)

        pos_min, pos_max = int(df["Pos"].min()), int(df["Pos"].max())
        full_range = range(pos_min, pos_max + 1)

        good_binary = pd.Series(0.0, index=list(full_range))
        for p in good["Pos"]:
            good_binary[p] = 1.0

        good_rank_series = pd.Series(np.nan, index=list(full_range))
        for _, row in good.iterrows():
            good_rank_series[int(row["Pos"])] = float(row["RANK"])

        acc_range = range(int(acc_df["Pos"].min()), int(acc_df["Pos"].max()) + 1)
        indexed_acc = acc_df.set_index("Pos")["Accessibility"].reindex(acc_range)

        # ── Plot 1: best window by lowest average RANK ──────────────────────
        fig1, (ax1a, ax1b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

        if not bad.empty:
            ax1a.scatter(bad["Pos"], bad["RANK"], color="red", s=1, alpha=0.2,
                         label=f"BAD ({n_bad})", zorder=2)
        if not good.empty:
            ax1a.scatter(good["Pos"], good["RANK"], color="green", s=2, alpha=0.4,
                         label=f"GOOD ({n_good})", zorder=3)

        ax1b.plot(acc_df["Pos"], acc_df["Accessibility"], color="lightgray",
                  linewidth=0.5, alpha=0.5, label="Nucleotide Accessibility")

        best_rank_window: dict = {"size": None, "start": None, "avg_rank": np.inf}
        rank_results = []

        for w in window_sizes:
            rolled_acc = self._rolling_shift(indexed_acc, w, "mean")
            temp_acc = rolled_acc.dropna().reset_index()
            temp_acc.columns = ["Window_Start", "Avg_Accessibility"]
            ax1b.plot(temp_acc["Window_Start"], temp_acc["Avg_Accessibility"],
                      linewidth=2, label=f"Win {w}")

            rolled = good_rank_series.rolling(window=w, min_periods=1).mean().shift(-(w - 1))
            valid = rolled.dropna()
            if valid.empty:
                continue

            temp = valid.reset_index()
            temp.columns = ["Window_Start", "Avg_Rank"]
            temp["Window_Size"] = w
            rank_results.append(temp)
            ax1a.plot(temp["Window_Start"], temp["Avg_Rank"], linewidth=2, label=f"Win {w}")

            min_idx = int(valid.idxmin())
            min_val = float(valid.min())
            if min_val < best_rank_window["avg_rank"]:
                best_rank_window = {"size": w, "start": min_idx, "avg_rank": round(min_val, 2)}

        if best_rank_window["size"] is not None:
            lbl = (f"Best window: size={best_rank_window['size']}bp, "
                   f"start={best_rank_window['start']}, "
                   f"avg_rank={best_rank_window['avg_rank']}")
            self._highlight_window(ax1a, ax1b, best_rank_window["start"], best_rank_window["size"], lbl)
            logger.info(f"[Rank-based]  {lbl}")

        ax1a.set_title(f"{gene_name} — Best Window by Lowest Average Rank (GOOD siRNAs only)")
        ax1a.set_ylabel("Avg Rank (GOOD siRNAs)")
        ax1a.legend(loc="upper right", fontsize="small", ncol=2)
        ax1a.grid(True, linestyle="--", alpha=0.5)
        ax1b.set_title("mRNA Target Accessibility (Higher is Better)")
        ax1b.set_ylabel("Avg Unpaired Probability")
        ax1b.set_xlabel("mRNA Position")
        ax1b.set_ylim(0, 1)
        ax1b.legend(loc="upper right", fontsize="small", ncol=2)
        ax1b.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        out_plot1 = out_dir / f"{gene_name}_window_by_rank.pdf"
        plt.savefig(out_plot1)
        plt.close()

        # ── Plot 2: best window by highest GOOD siRNA density ────────────────
        fig2, (ax2a, ax2b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)
        ax2a_rank = ax2a.twinx()

        if not bad.empty:
            ax2a_rank.scatter(bad["Pos"], bad["RANK"], color="red", s=1, alpha=0.2,
                              label=f"BAD ({n_bad})", zorder=2)
        if not good.empty:
            ax2a_rank.scatter(good["Pos"], good["RANK"], color="green", s=2, alpha=0.4,
                              label=f"GOOD ({n_good})", zorder=3)
        ax2a_rank.set_ylabel("Rank", color="gray")
        ax2a_rank.tick_params(axis="y", labelcolor="gray")
        ax2b.plot(acc_df["Pos"], acc_df["Accessibility"], color="lightgray",
                  linewidth=0.5, alpha=0.5, label="Nucleotide Accessibility")

        best_count_window: dict = {"size": None, "start": None, "density": -1.0, "good_count": 0}
        count_results = []

        for w in window_sizes:
            rolled_good = self._rolling_shift(good_binary, w, "sum") / w
            valid_good = rolled_good.dropna()
            if valid_good.empty:
                continue

            temp = valid_good.reset_index()
            temp.columns = ["Window_Start", "Good_Density"]
            temp["Window_Size"] = w
            count_results.append(temp)
            ax2a.plot(temp["Window_Start"], temp["Good_Density"], linewidth=2, label=f"Win {w}")

            rolled_acc = self._rolling_shift(indexed_acc, w, "mean")
            temp_acc = rolled_acc.dropna().reset_index()
            temp_acc.columns = ["Window_Start", "Avg_Accessibility"]
            ax2b.plot(temp_acc["Window_Start"], temp_acc["Avg_Accessibility"],
                      linewidth=2, label=f"Win {w}")

            max_idx = int(valid_good.idxmax())
            max_val = float(valid_good.max())
            if max_val > best_count_window["density"]:
                best_count_window = {
                    "size": w, "start": max_idx,
                    "density": max_val,
                    "good_count": int(round(max_val * w)),
                }

        if best_count_window["size"] is not None:
            lbl = (f"Best window: size={best_count_window['size']}bp, "
                   f"start={best_count_window['start']}, "
                   f"good_siRNAs={best_count_window['good_count']}, "
                   f"density={best_count_window['density']:.4f}/bp")
            self._highlight_window(ax2a, ax2b, best_count_window["start"], best_count_window["size"], lbl)
            logger.info(f"[Count-based] {lbl}")

        ax2a.set_title(f"{gene_name} — Best Window by Highest GOOD siRNA Density")
        ax2a.set_ylabel("number of GOOD siRNAs per bp")
        handles_left, labels_left = ax2a.get_legend_handles_labels()
        handles_right, labels_right = ax2a_rank.get_legend_handles_labels()
        ax2a.legend(handles_left + handles_right, labels_left + labels_right,
                    loc="upper left", fontsize="small", ncol=2)
        ax2a.grid(True, linestyle="--", alpha=0.5)
        ax2b.set_title("mRNA Target Accessibility (Higher is Better)")
        ax2b.set_ylabel("Avg Unpaired Probability")
        ax2b.set_xlabel("mRNA Position")
        ax2b.set_ylim(0, 1)
        ax2b.legend(loc="upper right", fontsize="small", ncol=2)
        ax2b.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        out_plot2 = out_dir / f"{gene_name}_window_by_good_count.pdf"
        plt.savefig(out_plot2)
        plt.close()

        # ── Plot 3: best window by Σ(1/rank) ────────────────────────────────
        fig3, (ax3a, ax3b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

        good_recip_series = pd.Series(np.nan, index=list(full_range))
        for _, row in good.iterrows():
            r = float(row["RANK"])
            if r > 0:
                good_recip_series[int(row["Pos"])] = 1.0 / r

        if not bad.empty:
            ax3a.scatter(bad["Pos"], bad["RANK"], color="red", s=1, alpha=0.2,
                         label=f"BAD ({n_bad})", zorder=2)
        if not good.empty:
            ax3a.scatter(good["Pos"], good["RANK"], color="green", s=2, alpha=0.4,
                         label=f"GOOD ({n_good})", zorder=3)
        ax3a.set_ylabel("Rank (scatter)", color="gray")

        ax3a_score = ax3a.twinx()
        ax3b.plot(acc_df["Pos"], acc_df["Accessibility"], color="lightgray",
                  linewidth=0.5, alpha=0.5, label="Nucleotide Accessibility")

        best_recip_window: dict = {"size": None, "start": None, "score": -np.inf}
        recip_results = []

        for w in window_sizes:
            rolled_recip = good_recip_series.rolling(window=w, min_periods=1).sum().shift(-(w - 1))
            valid_recip = rolled_recip.dropna()
            valid_recip = valid_recip[valid_recip > 0]
            if valid_recip.empty:
                continue

            temp = valid_recip.reset_index()
            temp.columns = ["Window_Start", "Recip_Rank_Sum"]
            temp["Window_Size"] = w
            recip_results.append(temp)
            ax3a_score.plot(temp["Window_Start"], temp["Recip_Rank_Sum"],
                            linewidth=2, color="steelblue", label=f"Σ(1/rank) Win {w}")

            rolled_acc = self._rolling_shift(indexed_acc, w, "mean")
            temp_acc = rolled_acc.dropna().reset_index()
            temp_acc.columns = ["Window_Start", "Avg_Accessibility"]
            ax3b.plot(temp_acc["Window_Start"], temp_acc["Avg_Accessibility"],
                      linewidth=2, label=f"Win {w}")

            max_idx = int(valid_recip.idxmax())
            max_val = float(valid_recip.max())
            if max_val > best_recip_window["score"]:
                best_recip_window = {"size": w, "start": max_idx, "score": round(max_val, 4)}

        if best_recip_window["size"] is not None:
            lbl = (f"Best window: size={best_recip_window['size']}bp, "
                   f"start={best_recip_window['start']}, "
                   f"Σ(1/rank)={best_recip_window['score']}")
            self._highlight_window(ax3a, ax3b, best_recip_window["start"], best_recip_window["size"], lbl)
            ax3a_score.axvline(best_recip_window["start"], color="gold", linewidth=1.5, linestyle="--")
            logger.info(f"[Recip-rank]  {lbl}")

        ax3a.set_title(f"{gene_name} — Best Window by Σ(1/rank) of GOOD siRNAs")
        ax3a.set_ylabel("Rank (scatter)", color="gray")
        ax3a.tick_params(axis="y", labelcolor="gray")
        ax3a_score.set_ylabel("Σ(1/rank) score", color="steelblue")
        ax3a_score.tick_params(axis="y", labelcolor="steelblue")
        handles_l, labels_l = ax3a.get_legend_handles_labels()
        handles_r, labels_r = ax3a_score.get_legend_handles_labels()
        ax3a.legend(handles_l + handles_r, labels_l + labels_r,
                    loc="upper right", fontsize="small", ncol=2)
        ax3a.grid(True, linestyle="--", alpha=0.5)
        ax3b.set_title("mRNA Target Accessibility (Higher is Better)")
        ax3b.set_ylabel("Avg Unpaired Probability")
        ax3b.set_xlabel("mRNA Position")
        ax3b.set_ylim(0, 1)
        ax3b.legend(loc="upper right", fontsize="small", ncol=2)
        ax3b.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        out_plot3 = out_dir / f"{gene_name}_window_by_combined_score.pdf"
        plt.savefig(out_plot3)
        plt.close()

        # ── Save CSVs ────────────────────────────────────────────────────────
        if rank_results:
            pd.concat(rank_results).to_csv(
                out_dir / f"{gene_name}_window_by_rank.csv", index=False)
        if count_results:
            pd.concat(count_results).to_csv(
                out_dir / f"{gene_name}_window_by_good_count.csv", index=False)
        if recip_results:
            pd.concat(recip_results).to_csv(
                out_dir / f"{gene_name}_window_by_combined_score.csv", index=False)

        logger.info(f"Window analysis complete for {gene_name} → {out_dir}")
