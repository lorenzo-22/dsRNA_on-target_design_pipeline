#!/usr/bin/env python3
"""Read a multi-FASTA file and write only the longest sequence to stdout."""
import sys


def main():
    if len(sys.argv) < 2:
        print("Usage: select_longest_sequence.py <input.fasta>", file=sys.stderr)
        sys.exit(1)

    best_header = None
    best_seq = ""
    current_header = None
    current_seq = ""

    with open(sys.argv[1]) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith('>'):
                if current_header and len(current_seq) > len(best_seq):
                    best_header = current_header
                    best_seq = current_seq
                current_header = line
                current_seq = ""
            else:
                current_seq += line

    # Handle last entry
    if current_header and len(current_seq) > len(best_seq):
        best_header = current_header
        best_seq = current_seq

    if best_header:
        print(best_header)
        for i in range(0, len(best_seq), 80):
            print(best_seq[i:i+80])


if __name__ == "__main__":
    main()
