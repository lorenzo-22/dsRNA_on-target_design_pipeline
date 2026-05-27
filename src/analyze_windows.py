#!/usr/bin/env python3
import sys
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import os
import numpy as np

def parse_lunp(lunp_file):
    """Parse sequence_lunp to get l=1 per-nucleotide unpaired probability."""
    pos, acc = [], []
    with open(lunp_file, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                p = int(parts[0])
                val = parts[1]
                v = np.nan if val == 'NA' else float(val)
                pos.append(p)
                acc.append(v)
            except ValueError:
                continue
    return pd.DataFrame({'Pos': pos, 'Accessibility': acc})


def rolling_shift(series, w, agg='mean'):
    """Rolling aggregate with min_periods=1, shifted to align with window start."""
    if agg == 'mean':
        r = series.rolling(window=w, min_periods=1).mean()
    else:  # sum
        r = series.rolling(window=w, min_periods=1).sum()
    return r.shift(-(w - 1))


def highlight_window(ax1, ax2, start, size, label):
    for ax in (ax1, ax2):
        ax.axvspan(start, start + size, alpha=0.2, color='gold', label=label)


def analyze_windows(input_file, lunp_file, gene_name, out_dir):
    df = pd.read_csv(input_file, sep='\t')
    df = df.sort_values('Pos')

    good = df[df['Status'] == 'GOOD'].copy()
    bad  = df[df['Status'] == 'BAD'].copy()
    df['RANK'] = pd.to_numeric(df['RANK'], errors='coerce')

    n_good, n_bad = len(good), len(bad)

    acc_df = parse_lunp(lunp_file)

    window_sizes = [300]

    pos_min, pos_max = int(df['Pos'].min()), int(df['Pos'].max())
    full_range = range(pos_min, pos_max + 1)

    # Dense binary series for count rolling (0/1, never NaN)
    good_binary = pd.Series(0.0, index=list(full_range))
    for p in good['Pos']:
        good_binary[p] = 1.0

    # Sparse GOOD rank series: GOOD siRNA positions carry their rank, others NaN
    good_rank_series = pd.Series(np.nan, index=list(full_range))
    for _, row in good.iterrows():
        good_rank_series[int(row['Pos'])] = float(row['RANK'])

    # Accessibility
    acc_range = range(int(acc_df['Pos'].min()), int(acc_df['Pos'].max()) + 1)
    indexed_acc = acc_df.set_index('Pos')['Accessibility'].reindex(acc_range)

    # ------------------------------------------------------------------ #
    # Plot 1: Best window by lowest average RANK of GOOD siRNAs           #
    # ------------------------------------------------------------------ #
    fig1, (ax1a, ax1b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

    # Scatter: RANK vs Pos, green=GOOD, red=BAD (both have numeric ranks)
    if not bad.empty:
        ax1a.scatter(bad['Pos'], bad['RANK'], color='red', s=1, alpha=0.2,
                     label=f'BAD ({n_bad})', zorder=2)
    if not good.empty:
        ax1a.scatter(good['Pos'], good['RANK'], color='green', s=2, alpha=0.4,
                     label=f'GOOD ({n_good})', zorder=3)

    ax1b.plot(acc_df['Pos'], acc_df['Accessibility'], color='lightgray',
              linewidth=0.5, alpha=0.5, label='Nucleotide Accessibility')

    best_rank_window = {'size': None, 'start': None, 'avg_rank': np.inf}
    rank_results = []

    for w in window_sizes:
        # Accessibility curves — always drawn regardless of GOOD/BAD
        rolled_acc = rolling_shift(indexed_acc, w, 'mean')
        temp_acc = rolled_acc.dropna().reset_index()
        temp_acc.columns = ['Window_Start', 'Avg_Accessibility']
        ax1b.plot(temp_acc['Window_Start'], temp_acc['Avg_Accessibility'],
                  linewidth=2, label=f'Win {w}')

        # Simple rolling average of GOOD siRNA ranks (NaN positions ignored)
        rolled = good_rank_series.rolling(window=w, min_periods=1).mean().shift(-(w - 1))
        valid = rolled.dropna()
        if valid.empty:
            continue

        temp = valid.reset_index()
        temp.columns = ['Window_Start', 'Avg_Rank']
        temp['Window_Size'] = w
        rank_results.append(temp)
        ax1a.plot(temp['Window_Start'], temp['Avg_Rank'], linewidth=2, label=f'Win {w}')

        min_idx = int(valid.idxmin())
        min_val = float(valid.min())
        if min_val < best_rank_window['avg_rank']:
            best_rank_window = {'size': w, 'start': min_idx, 'avg_rank': round(min_val, 2)}

    if best_rank_window['size'] is not None:
        lbl = (f"Best window: size={best_rank_window['size']}bp, "
               f"start={best_rank_window['start']}, "
               f"avg_rank={best_rank_window['avg_rank']}")
        highlight_window(ax1a, ax1b, best_rank_window['start'], best_rank_window['size'], lbl)
        print(f"[Rank-based]  {lbl}")

    ax1a.set_title(f'{gene_name} — Best Window by Lowest Average Rank (GOOD siRNAs only)')
    ax1a.set_ylabel('Avg Rank (GOOD siRNAs)')
    ax1a.legend(loc='upper right', fontsize='small', ncol=2)
    ax1a.grid(True, linestyle='--', alpha=0.5)
    ax1b.set_title('mRNA Target Accessibility (Higher is Better)')
    ax1b.set_ylabel('Avg Unpaired Probability')
    ax1b.set_xlabel('mRNA Position')
    ax1b.set_ylim(0, 1)
    ax1b.legend(loc='upper right', fontsize='small', ncol=2)
    ax1b.grid(True, linestyle='--', alpha=0.5)

    plt.tight_layout()
    out_plot1 = os.path.join(out_dir, f'{gene_name}_window_by_rank.pdf')
    plt.savefig(out_plot1)
    plt.close()

    # ------------------------------------------------------------------ #
    # Plot 2: Best window by highest normalized GOOD siRNA density         #
    # ------------------------------------------------------------------ #
    fig2, (ax2a, ax2b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

    # Secondary right y-axis for rank scatter
    ax2a_rank = ax2a.twinx()
    if not bad.empty:
        ax2a_rank.scatter(bad['Pos'], bad['RANK'], color='red', s=1, alpha=0.2,
                          label=f'BAD ({n_bad})', zorder=2)
    if not good.empty:
        ax2a_rank.scatter(good['Pos'], good['RANK'], color='green', s=2, alpha=0.4,
                          label=f'GOOD ({n_good})', zorder=3)
    ax2a_rank.set_ylabel('Rank', color='gray')
    ax2a_rank.tick_params(axis='y', labelcolor='gray')

    ax2b.plot(acc_df['Pos'], acc_df['Accessibility'], color='lightgray',
              linewidth=0.5, alpha=0.5, label='Nucleotide Accessibility')

    best_count_window = {'size': None, 'start': None, 'density': -1.0, 'good_count': 0}
    count_results = []

    for w in window_sizes:
        # Normalized: GOOD siRNAs per bp in window
        rolled_good = rolling_shift(good_binary, w, 'sum') / w
        valid_good = rolled_good.dropna()
        if valid_good.empty:
            continue

        temp = valid_good.reset_index()
        temp.columns = ['Window_Start', 'Good_Density']
        temp['Window_Size'] = w
        count_results.append(temp)
        ax2a.plot(temp['Window_Start'], temp['Good_Density'], linewidth=2, label=f'Win {w}')

        rolled_acc = rolling_shift(indexed_acc, w, 'mean')
        temp_acc = rolled_acc.dropna().reset_index()
        temp_acc.columns = ['Window_Start', 'Avg_Accessibility']
        ax2b.plot(temp_acc['Window_Start'], temp_acc['Avg_Accessibility'],
                  linewidth=2, label=f'Win {w}')

        max_idx = int(valid_good.idxmax())
        max_val = float(valid_good.max())
        if max_val > best_count_window['density']:
            best_count_window = {
                'size': w, 'start': max_idx,
                'density': max_val,
                'good_count': int(round(max_val * w)),
            }

    if best_count_window['size'] is not None:
        lbl = (f"Best window: size={best_count_window['size']}bp, "
               f"start={best_count_window['start']}, "
               f"good_siRNAs={best_count_window['good_count']}, "
               f"density={best_count_window['density']:.4f}/bp")
        highlight_window(ax2a, ax2b, best_count_window['start'], best_count_window['size'], lbl)
        print(f"[Count-based] {lbl}")

    ax2a.set_title(f'{gene_name} — Best Window by Highest GOOD siRNA Density')
    ax2a.set_ylabel('number of GOOD siRNAs per bp')
    # Combine legend handles from density axis (left) and rank scatter axis (right)
    handles_left, labels_left = ax2a.get_legend_handles_labels()
    handles_right, labels_right = ax2a_rank.get_legend_handles_labels()
    ax2a.legend(handles_left + handles_right, labels_left + labels_right,
                loc='upper left', fontsize='small', ncol=2)
    ax2a.grid(True, linestyle='--', alpha=0.5)
    ax2b.set_title('mRNA Target Accessibility (Higher is Better)')
    ax2b.set_ylabel('Avg Unpaired Probability')
    ax2b.set_xlabel('mRNA Position')
    ax2b.set_ylim(0, 1)
    ax2b.legend(loc='upper right', fontsize='small', ncol=2)
    ax2b.grid(True, linestyle='--', alpha=0.5)

    plt.tight_layout()
    out_plot2 = os.path.join(out_dir, f'{gene_name}_window_by_good_count.pdf')
    plt.savefig(out_plot2)
    plt.close()

    # ------------------------------------------------------------------ #
    # Plot 3: Best window by highest sum of reciprocal ranks (Σ 1/rank)  #
    # Rewards windows with many top-ranked GOOD siRNAs; rank-1 siRNA     #
    # contributes 1.0, rank-2 → 0.5, rank-10 → 0.1, etc.                #
    # ------------------------------------------------------------------ #
    fig3, (ax3a, ax3b) = plt.subplots(2, 1, figsize=(14, 10), sharex=True)

    # Sparse reciprocal-rank series: GOOD positions → 1/rank, others → NaN
    good_recip_series = pd.Series(np.nan, index=list(full_range))
    for _, row in good.iterrows():
        r = float(row['RANK'])
        if r > 0:
            good_recip_series[int(row['Pos'])] = 1.0 / r

    if not bad.empty:
        ax3a.scatter(bad['Pos'], bad['RANK'], color='red', s=1, alpha=0.2,
                     label=f'BAD ({n_bad})', zorder=2)
    if not good.empty:
        ax3a.scatter(good['Pos'], good['RANK'], color='green', s=2, alpha=0.4,
                     label=f'GOOD ({n_good})', zorder=3)
    ax3a.set_ylabel('Rank (scatter)', color='gray')

    ax3a_score = ax3a.twinx()

    ax3b.plot(acc_df['Pos'], acc_df['Accessibility'], color='lightgray',
              linewidth=0.5, alpha=0.5, label='Nucleotide Accessibility')

    best_recip_window = {'size': None, 'start': None, 'score': -np.inf}
    recip_results = []

    for w in window_sizes:
        # Rolling sum of 1/rank; NaN positions ignored (min_periods=1)
        rolled_recip = good_recip_series.rolling(window=w, min_periods=1).sum().shift(-(w - 1))
        # Windows with zero GOOD siRNAs → NaN after shift; drop them
        valid_recip = rolled_recip.dropna()
        valid_recip = valid_recip[valid_recip > 0]
        if valid_recip.empty:
            continue

        temp = valid_recip.reset_index()
        temp.columns = ['Window_Start', 'Recip_Rank_Sum']
        temp['Window_Size'] = w
        recip_results.append(temp)
        ax3a_score.plot(temp['Window_Start'], temp['Recip_Rank_Sum'],
                        linewidth=2, color='steelblue', label=f'Σ(1/rank) Win {w}')

        rolled_acc = rolling_shift(indexed_acc, w, 'mean')
        temp_acc = rolled_acc.dropna().reset_index()
        temp_acc.columns = ['Window_Start', 'Avg_Accessibility']
        ax3b.plot(temp_acc['Window_Start'], temp_acc['Avg_Accessibility'],
                  linewidth=2, label=f'Win {w}')

        max_idx = int(valid_recip.idxmax())
        max_val = float(valid_recip.max())
        if max_val > best_recip_window['score']:
            best_recip_window = {'size': w, 'start': max_idx, 'score': round(max_val, 4)}

    if best_recip_window['size'] is not None:
        lbl = (f"Best window: size={best_recip_window['size']}bp, "
               f"start={best_recip_window['start']}, "
               f"Σ(1/rank)={best_recip_window['score']}")
        highlight_window(ax3a, ax3b, best_recip_window['start'], best_recip_window['size'], lbl)
        ax3a_score.axvline(best_recip_window['start'], color='gold', linewidth=1.5, linestyle='--')
        print(f"[Recip-rank]  {lbl}")

    ax3a.set_title(f'{gene_name} — Best Window by Σ(1/rank) of GOOD siRNAs')
    ax3a.set_ylabel('Rank (scatter)', color='gray')
    ax3a.tick_params(axis='y', labelcolor='gray')
    ax3a_score.set_ylabel('Σ(1/rank) score', color='steelblue')
    ax3a_score.tick_params(axis='y', labelcolor='steelblue')
    handles_l, labels_l = ax3a.get_legend_handles_labels()
    handles_r, labels_r = ax3a_score.get_legend_handles_labels()
    ax3a.legend(handles_l + handles_r, labels_l + labels_r,
                loc='upper right', fontsize='small', ncol=2)
    ax3a.grid(True, linestyle='--', alpha=0.5)
    ax3b.set_title('mRNA Target Accessibility (Higher is Better)')
    ax3b.set_ylabel('Avg Unpaired Probability')
    ax3b.set_xlabel('mRNA Position')
    ax3b.set_ylim(0, 1)
    ax3b.legend(loc='upper right', fontsize='small', ncol=2)
    ax3b.grid(True, linestyle='--', alpha=0.5)

    plt.tight_layout()
    out_plot3 = os.path.join(out_dir, f'{gene_name}_window_by_combined_score.pdf')
    plt.savefig(out_plot3)
    plt.close()

    # Save CSVs
    if rank_results:
        pd.concat(rank_results).to_csv(
            os.path.join(out_dir, f'{gene_name}_window_by_rank.csv'), index=False)
    if count_results:
        pd.concat(count_results).to_csv(
            os.path.join(out_dir, f'{gene_name}_window_by_good_count.csv'), index=False)
    if recip_results:
        pd.concat(recip_results).to_csv(
            os.path.join(out_dir, f'{gene_name}_window_by_combined_score.csv'), index=False)

    print(f"Plots saved to {out_plot1}, {out_plot2}, and {out_plot3}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: analyze_windows.py <gene_name_output.csv>")
        sys.exit(1)

    input_path = sys.argv[1]
    base_dir = os.path.dirname(os.path.abspath(input_path))
    base_name = os.path.basename(input_path)
    gene_name = base_name.replace('_output.csv', '') if base_name.endswith('_output.csv') else base_name.replace('.csv', '')

    lunp_path = os.path.join(base_dir, 'sequence_lunp')
    if not os.path.exists(lunp_path):
        lunp_path = 'sequence_lunp'
    if not os.path.exists(lunp_path):
        print(f"Warning: {lunp_path} not found.")

    analyze_windows(input_path, lunp_path, gene_name, base_dir)
