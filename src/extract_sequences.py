import gzip
import re
import os

input_file = "data/raw/GCF_907164935.1_iOsmBic2.1_cds_from_genomic.fna.gz"
ids_file = "data/raw/gene_ids.txt"
output_dir = "data/processed/"

os.makedirs(output_dir, exist_ok=True)

# 1. Read gene names from column 3
queries = set()
with open(ids_file, "r", encoding="utf-8") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        parts = line.split(",", 2)
        if len(parts) >= 3:
            raw_name = parts[2].strip()
            # Remove trailing ranges like ",300-506", ",300-387"
            raw_name = re.sub(r',\s*\d+-\d+$', '', raw_name)
            queries.add(raw_name)

def normalize(name):
    # Strip trailing punctuation, replace thin spaces and en-dashes
    return name.replace('\u2009', ' ').replace('–', '-').lower().strip()

def is_match(query, target):
    norm_q = normalize(query)
    norm_t = normalize(target)
    
    if norm_q == norm_t:
        return True
    
    if norm_q in norm_t or norm_t in norm_q:
        return True
        
    if " short" in norm_q:
        base_q = norm_q.split(" short")[0].strip()
        if base_q and (base_q in norm_t or norm_t in base_q):
            return True
            
    if norm_q == "transport sec23a" and "sec23a" in norm_t:
        return True
        
    # E.g. "40s ribosomal s3a" -> "40s ribosomal protein s3a"
    if "ribosomal" in norm_q and "protein" not in norm_q:
        q_with_protein = norm_q.replace("ribosomal", "ribosomal protein")
        if q_with_protein in norm_t or norm_t in q_with_protein:
            return True

    return False

def parse_fasta(file_path):
    with gzip.open(file_path, "rt", encoding="utf-8") as f_in:
        current_header = ""
        current_seq = []
        for line in f_in:
            line = line.strip()
            if line.startswith(">"):
                if current_header:
                    yield current_header, "\n".join(current_seq)
                current_header = line
                current_seq = []
            else:
                current_seq.append(line)
        if current_header:
            yield current_header, "\n".join(current_seq)

grouped_results = {q: [] for q in queries}
found_queries = set()

print(f"Reading FASTA and matching against {len(queries)} queries...")

for header, seq in parse_fasta(input_file):
    match = re.search(r"\[protein=([^\]]+)\]", header)
    if match:
        protein_name = match.group(1)
        for q in queries:
            if is_match(q, protein_name):
                grouped_results[q].append(header + "\n" + seq + "\n")
                found_queries.add(q)

for q, fasta_entries in grouped_results.items():
    if fasta_entries:
        # Create a safe filename without special characters and spaces
        safe_name = re.sub(r'[^a-zA-Z0-9_\-]', '_', q.replace(' ', '_'))
        output_file = os.path.join(output_dir, f"{safe_name}.fasta")
        with open(output_file, "w", encoding="utf-8") as f_out:
            f_out.write("".join(fasta_entries))

print("Extraction complete.")
print(f"Successfully found sequences for {len(found_queries)} out of {len(queries)} genes.")

not_found = queries - found_queries
if not_found:
    print("\nGenes not found:")
    for nf in sorted(not_found):
        print(f" - {nf}")
