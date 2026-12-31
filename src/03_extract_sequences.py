# ==============================================================================
# Step 2: Transcript Sequence Extraction (Debug & Robust Version)
# Goal: Fetch 3' UTR sequences, handle ID mismatches, and select representative transcripts.
# ==============================================================================

import pandas as pd
import requests
import numpy as np
import os
import time
import re

# Paths
labels_path = "data/processed/labels.csv"
output_path = "data/processed/transcript_sequences.csv"
cache_path = "data/raw/biomart_3utr_v87.tsv"
cache_query_path = "data/raw/biomart_3utr_v87.queried.txt"

os.makedirs(os.path.dirname(output_path), exist_ok=True)
os.makedirs(os.path.dirname(cache_path), exist_ok=True)

# 1. Load target genes
print("Loading labels.csv...")
df_labels = pd.read_csv(labels_path)

# Ensure gene_id is string and strip version numbers (e.g., ENSG00000141510.15 -> ENSG00000141510)
# This ensures compatibility with BioMart which typically returns unversioned IDs.
df_labels['gene_id_clean'] = df_labels['gene_id'].astype(str).str.replace(r'\.\d+$', '', regex=True)
gene_ids = df_labels['gene_id_clean'].dropna().unique()
gene_ids = [gid for gid in gene_ids if gid.startswith("ENSG")]

print(f"Found {len(gene_ids)} valid, unversioned Ensembl gene IDs.")

# 2. BioMart Query Function (GRCh38 Release 87 Archive)
BIOMART_URL = "https://dec2016.archive.ensembl.org/biomart/martservice"

def fetch_biomart(gene_list):
    attributes = [
        "ensembl_gene_id",
        "ensembl_transcript_id",
        "3_utr_start",
        "3_utr_end",
        "3_utr",          # Sequence
        "strand"
    ]
    
    xml_query = f'<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="0" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl"><Filter name="ensembl_gene_id" value="{",".join(gene_list)}"/>'
    xml_query += "".join([f'<Attribute name="{attr}"/>' for attr in attributes])
    xml_query += "</Dataset></Query>"
    
    response = requests.post(BIOMART_URL, data={'query': xml_query}, timeout=60)
    
    if response.status_code == 200 and len(response.text.strip()) > 0:
        from io import StringIO
        df = pd.read_csv(StringIO(response.text), sep='\t', header=None, dtype=str)
        # Assign column names dynamically in case BioMart changes order
        df.columns = attributes
        return df
    if response.status_code == 200:
        return pd.DataFrame(columns=attributes)
    else:
        raise RuntimeError(f"BioMart request failed with status {response.status_code}")

# 3. Load saved BioMart data or fetch only missing genes
cache_columns = [
    "ensembl_gene_id", "ensembl_transcript_id", "3_utr_start",
    "3_utr_end", "3_utr", "strand"
]
cache_exists = os.path.isfile(cache_path) and os.path.getsize(cache_path) > 0
queried_genes = set()
df_cache = pd.DataFrame(columns=cache_columns)

if cache_exists:
    df_cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    if not all(column in df_cache.columns for column in cache_columns):
        raise RuntimeError(f"Invalid BioMart cache format: {cache_path}")
    print(f"✅ Found saved BioMart data: {cache_path} ({len(df_cache)} records)")

    if os.path.isfile(cache_query_path) and os.path.getsize(cache_query_path) > 0:
        with open(cache_query_path, "r", encoding="utf-8") as query_file:
            queried_genes = {
                line.strip() for line in query_file
                if line.strip().startswith("ENSG")
            }
else:
    print("No saved BioMart data found. Data will be fetched and saved.")

missing_gene_ids = [gid for gid in gene_ids if gid not in queried_genes]

if missing_gene_ids:
    print(f"Fetching {len(missing_gene_ids)} missing gene(s) from Ensembl BioMart (v87)...")
    all_new_results = []
    chunk_size = 500

    for i in range(0, len(missing_gene_ids), chunk_size):
        chunk = missing_gene_ids[i:i + chunk_size]
        chunk_number = i // chunk_size + 1
        chunk_count = (len(missing_gene_ids) - 1) // chunk_size + 1
        print(f"  Processing chunk {chunk_number}/{chunk_count}...")
        df_chunk = fetch_biomart(chunk)
        if not df_chunk.empty:
            all_new_results.append(df_chunk)
        time.sleep(0.3)  # Be polite to the server

    if all_new_results:
        df_new = pd.concat(all_new_results, ignore_index=True)
        df_utr = pd.concat([df_cache, df_new], ignore_index=True).drop_duplicates()
    else:
        df_utr = df_cache.copy()

    queried_genes.update(missing_gene_ids)
    df_utr.to_csv(cache_path, sep="\t", index=False)
    with open(cache_query_path, "w", encoding="utf-8") as query_file:
        query_file.write("\n".join(sorted(queried_genes)))
    print(f"✅ Saved/updated BioMart data: {cache_path}")
    print(f"✅ Saved queried gene list: {cache_query_path}")
else:
    df_utr = df_cache.copy()
    print("No missing genes: using the saved BioMart data.")

if df_utr.empty:
    raise RuntimeError("No 3' UTR records are available in the cache or from BioMart.")

print(f"\n🔍 DEBUG: Retrieved {len(df_utr)} total transcript records from BioMart.")
print("🔍 DEBUG: Columns returned:", df_utr.columns.tolist())
print("🔍 DEBUG: Sample of first 2 rows:\n", df_utr.head(2))

# 4. Process Sequences
print("\nProcessing sequences...")
# BioMart returns DNA (T), we convert to RNA (U) for consistency
# Fill NaNs with empty string to prevent errors
df_utr['utr_sequence'] = df_utr['3_utr'].fillna("").str.upper().str.replace('T', 'U', regex=False)

# Calculate length
df_utr['utr_length'] = df_utr['utr_sequence'].str.len()

print(f"🔍 DEBUG: Records with utr_length > 0: {(df_utr['utr_length'] > 0).sum()}")

# Filter out genes with no 3' UTR annotation
df_utr_valid = df_utr[df_utr['utr_length'] > 0].copy()

if df_utr_valid.empty:
    raise RuntimeError("All retrieved records have 0 length 3' UTR. Check BioMart attribute names.")

# 5. Select Representative Transcript (Longest 3' UTR per gene)
print("Selecting longest representative transcript per gene...")
df_rep = df_utr_valid.sort_values('utr_length', ascending=False).drop_duplicates(subset=['ensembl_gene_id'], keep='first')

# Calculate composition on the representative set
df_rep['gc_content'] = df_rep['utr_sequence'].apply(lambda seq: (seq.count('G') + seq.count('C')) / len(seq) if len(seq) > 0 else 0.0)
df_rep['count_A'] = df_rep['utr_sequence'].str.count('A')
df_rep['count_U'] = df_rep['utr_sequence'].str.count('U')
df_rep['count_G'] = df_rep['utr_sequence'].str.count('G')
df_rep['count_C'] = df_rep['utr_sequence'].str.count('C')

# 6. Merge back with labels
print("Merging with labels.csv...")
# Ensure we use the cleaned (unversioned) ID for merging
df_labels_clean = df_labels[['gene_id', 'gene_id_clean']].drop_duplicates()
df_merged = pd.merge(df_labels_clean, df_rep, left_on='gene_id_clean', right_on='ensembl_gene_id', how='inner')

# Clean up temporary columns
df_merged = df_merged.drop(columns=['gene_id_clean', '3_utr'])

print(f"\n✅ Success: Saved {len(df_merged)} representative 3' UTR sequences to {output_path}")
print("Sample output:")
print(df_merged[['gene_id', 'ensembl_transcript_id', 'utr_length', 'gc_content']].head())

# Save
df_merged.to_csv(output_path, index=False)