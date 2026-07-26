#!/usr/bin/env python3
"""Combine query 16S sequences with SILVA matched references for phylogenetic analysis."""
import sys
import os

query_fasta = sys.argv[1]   # AF5 16S sequences
refs_fasta  = sys.argv[2]   # SILVA matched sequences
output_fasta = sys.argv[3]  # combined output
sample = sys.argv[4]        # sample name

def read_fasta(path):
    seqs = []
    if not os.path.exists(path):
        return seqs
    current_header = None
    current_seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_header:
                    seqs.append((current_header, "".join(current_seq)))
                current_header = line
                current_seq = []
            else:
                current_seq.append(line)
    if current_header:
        seqs.append((current_header, "".join(current_seq)))
    return seqs

# Read and rename query sequences
query_seqs = read_fasta(query_fasta)
renamed_query = []
for i, (header, seq) in enumerate(query_seqs):
    locus = header.lstrip(">").split()[0]
    new_header = f">{sample}_16S_{i+1}_{locus}"
    renamed_query.append((new_header, seq))

# Read and rename reference sequences (deduplicated)
ref_seqs = read_fasta(refs_fasta)
seen = set()
renamed_refs = []
for header, seq in ref_seqs:
    parts = header.lstrip(">").split(" ", 1)
    accession = parts[0]
    if accession in seen:
        continue
    seen.add(accession)
    taxonomy = parts[1] if len(parts) > 1 else ""
    tax_parts = [t.strip() for t in taxonomy.split(";")]
    genus   = tax_parts[-2] if len(tax_parts) >= 2 else "Unknown"
    species = tax_parts[-1] if tax_parts else "sp"
    label = f">{genus}_{species}_{accession}"
    # Clean for newick compatibility
    for ch in [" ", "(", ")", ",", ":", ";"]:
        label = label.replace(ch, "_")
    renamed_refs.append((label, seq))

# Write combined FASTA
with open(output_fasta, "w") as out:
    for header, seq in renamed_query:
        out.write(f"{header}\n{seq}\n")
    for header, seq in renamed_refs:
        out.write(f"{header}\n{seq}\n")

print(f"Combined: {len(renamed_query)} query + {len(renamed_refs)} reference sequences -> {output_fasta}")
