#!/usr/bin/env python3

'''Build a QC summary table from collected pipeline QC outputs'''

import argparse
import pandas as pd
import sys

parser = argparse.ArgumentParser(description="Build the per-sample QC summary table")
parser.add_argument("--qc",   nargs="+", required=True, help="per-sample *.qc.tsv files")
parser.add_argument("--frip", nargs="+", required=True, help="per-sample *_frip.tsv files")
parser.add_argument("--fraglen", nargs="+", required=True, help="per-sample *_fragment_summary.tsv files")
parser.add_argument("--tss",  required=True, help="tss_enrichment.tsv (all samples)")
parser.add_argument("--out",  required=True, help="output table path")
args = parser.parse_args()

# required columns
# Must match EXPECTED_HEADER in tests/scripts/check_qc_summary.sh
COLUMNS = [
    "sample_id", "total_reads", "mapped_reads", "alignment_rate_pct",
    "duplicate_reads", "duplicate_pct", "chrm_reads", "chrm_pct",
    "reads_kept", "fragment_pairs_kept", "n_peaks", "total_fragments",
    "fragments_in_peaks", "frip", "n_tss", "tss_enrichment",
    "mean_fragment_length", "median_fragment_length", "percent_below_100bp",
]

# read every qc.tsv into one table
qc_dfs = []
for t in args.qc:
    t_df = pd.read_csv(t, sep='\t')
    qc_dfs.append(t_df)

qc_table = pd.concat(qc_dfs, ignore_index=True)

# read every frip tsv into one table
frip_dfs = []
for f in args.frip:
    f_df = pd.read_csv(f, sep='\t')
    frip_dfs.append(f_df)

frip_table = pd.concat(frip_dfs, ignore_index=True)

# read every fragment summary into a single table
fraglen_dfs = []
for frag in args.fraglen:
    frag_df = pd.read_csv(frag, sep='\t')
    fraglen_dfs.append(frag_df)

fraglen_table = pd.concat(fraglen_dfs, ignore_index=True)
fraglen_table = fraglen_table.drop(columns=["total_fragments"])

# read tss_enrichment.tsv
tss_enrichment = pd.read_csv(args.tss, sep='\t')

# join all three on sample_id
combined_table = qc_table.merge(frip_table, on='sample_id', how='outer', validate='one_to_one').merge(fraglen_table, on='sample_id', how='outer', validate='one_to_one').merge(tss_enrichment, on='sample_id', how='outer', validate='one_to_one')

# fix names to match schema
combined_table = combined_table.rename(columns={
    "chrM_reads": "chrm_reads",
    "chrM_pct": "chrm_pct",
    "mean_length": "mean_fragment_length",
    "median_length": "median_fragment_length",
})

# keep columns defined by schema
combined_table = combined_table[COLUMNS]

# fail if any sample is missing from any table or any value is empty
if len(combined_table) != len(args.qc):
    sys.exit(f"Unexpected number of rows in combined_table. Had {len(combined_table)} rows, expected {len(args.qc)} rows")

missing_vals = combined_table.columns[combined_table.isna().any()].tolist()
if len(missing_vals) > 0:
    sys.exit(f"{len(missing_vals)} columns have empty values. The columns are: {missing_vals}")

# check that percent columns are between 0 and 100
for col in combined_table.filter(like="pct"):
    if (combined_table[col] < 0).any() or (combined_table[col] > 100).any():
        sys.exit(f"Column: {col} has non-percentage values")

if (combined_table["percent_below_100bp"] < 0).any() or (combined_table["percent_below_100bp"] > 100).any():
    sys.exit("Column: percent_below_100bp has non-percentage values")

# check that frip values are between 0 and 1
if (combined_table["frip"] < 0).any() or (combined_table["frip"] > 1).any():
    sys.exit("Column: frip value(s) are not between 0 and 1")

# check that tss enrichment values are positive
if (combined_table["tss_enrichment"] < 0).any():
    sys.exit("Column: tss_enrichment value(s) are negative")

# check that counts are positive
count_columns = ['total_reads', 'mapped_reads', 'duplicate_reads', 'chrm_reads', 'reads_kept',
                 'fragment_pairs_kept', 'n_peaks', 'total_fragments', 'fragments_in_peaks',
                 'n_tss']
for col in count_columns:
    if (combined_table[col] < 0).any():
        sys.exit(f"Count column: {col} has one or more negative count values")

# check that fragment lengths are greater than 0
for col in ['mean_fragment_length', 'median_fragment_length']:
    if (combined_table[col] <= 0).any():
        sys.exit(f"Fragment length column: {col} has one or more zero/negative length values")

# Export combined dataframe as a tsv file
combined_table.to_csv(args.out, sep="\t", index=False)