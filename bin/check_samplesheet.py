#!/usr/bin/env python3

import pandas as pd
import sys
from pathlib import Path
import argparse

# argparse logic
parser = argparse.ArgumentParser(description="Base path and samplesheet")

parser.add_argument("base_path", help="base path string for fastq samples")
parser.add_argument("samplesheet", help="path to samplesheet")

args = parser.parse_args()

df = pd.read_csv(args.samplesheet)

# check that all necessary columns exist and there are no extra or missing columns
labels = ['sample_id', 'run', 'fastq_1', 'fastq_2', 'condition', 'replicate']
cols = df.columns.tolist()
# check that the number of columns is correct
if len(cols) < len(labels):
    sys.exit(f"{len(cols)} is not the expected number of columns. Expepected {len(labels)} columns")
# check that each label is expected
for colu in cols:
    if colu not in labels:
        sys.exit(f"Column label {colu} is not a valid column")


# check all cells for missing data, fail if any
is_full = df.notna().all(axis=None)
if not is_full:
    sys.exit("Missing values in dataframe")

# check paths for fastq_1 and fastq_2 are valid
path_string = Path(args.base_path)
for col in ["fastq_1", "fastq_2"]:
    for fastq in df[col]:
        location = path_string.joinpath(fastq)
        if location.is_file():
            continue
        else:
            sys.exit(f"{col}: {location} cannot be found or accessed")

# check that condition is "vehicle" or "E2", only valid options.
options = ['vehicle', 'E2']
for con in df['condition']:
    if con not in options:
        sys.exit(f"{con} is not a valid condition. Must be vehicle or E2")

print(f'{args.samplesheet} is full and fastq paths are valid.')
