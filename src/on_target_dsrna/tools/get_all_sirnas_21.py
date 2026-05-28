#!/usr/bin/env python3
# Usage: ... | get_all_sirnas_21.py [name_override]
# If name_override is provided it is used as the gene name for all output files/headers
# instead of the name extracted from the FASTA header.

import sys
import json

D = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

def revcomp(s):
    return ''.join([D.get(x, 'N') for x in reversed(s.upper())])

def process_sirnas(t, s, fs, ft):
    if not t or not s:
        return
    print(t)
    sr = revcomp(s)
    # Length of siRNA is 21
    for i in range(len(sr)-20):
        # Position label: start position 1-based
        print('>%s_%d\n%s' % (t, len(sr)-i-20, sr[i:i+21]), file=fs)
    print('>%s\n%s' % (t, s), file=ft)

def extract_name(header):
    # Try to find JSON metadata
    start_idx = header.find('{')
    if start_idx != -1:
        json_str = header[start_idx:]
        try:
            data = json.loads(json_str)
            if 'pub_gene_id' in data:
                return str(data['pub_gene_id']).strip()
        except:
            pass
    # Fallback to the first word (accession)
    return header.split()[0]

name_override = sys.argv[1] if len(sys.argv) > 1 else None

s=''
t=''
fs=None
ft=None

for l in sys.stdin:
    if l.startswith('>'):
        if s:
            process_sirnas(t, s, fs, ft)
            if fs: fs.close()
            if ft: ft.close()

        # Header starts after '>'
        full_header = l[1:].strip()
        t = name_override if name_override else extract_name(full_header)

        fs = open('%s.all.sirnas.fa' % t, 'wt')
        ft = open('%s.transcript.fa' % t, 'wt')
        s=''
    else:
        s = s + l.strip()

if s:
    process_sirnas(t, s, fs, ft)
    if fs: fs.close()
    if ft: ft.close()
