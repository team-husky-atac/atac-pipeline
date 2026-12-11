# dashboard

The platform's Dash app: a list of runs, and a results page for each finished ATAC run (ATAC-49).

## What's here

| File | What it is |
|---|---|
| `app.py` | the Dash app; reads everything from the platform's SQLite database |
| `load_results.py` | loads one run's pipeline output folder into the database, so the results page shows real numbers |
| `requirements.txt` | Python packages the app needs |
| `../db/schema.sql` | platform tables: pipelines, versions, runs, settings, samples, metrics (ATAC-48) |
| `../db/results_tables.sql` | tables behind the results page: regions, fragment lengths, PCA, TSS profile, motifs |

## Run it on your laptop

```bash
python3 -m venv ~/.venvs/atac-dashboard          # once
source ~/.venvs/atac-dashboard/bin/activate
pip install -r dashboard/requirements.txt         # once
```

Copy the run's results folder (its S3 output prefix, e.g. `s3://atac-platform-husky/runs/<run_id>/results/`) to your laptop, then load it. The file names and columns follow the pipeline output manifest.

```bash
# run already in the database (made by the New run form)
python3 dashboard/load_results.py <db file> <results folder> --run <run_id>

# no run yet (e.g. a smoke run done by hand): make one, then load
python3 dashboard/load_results.py dashboard/real_runs.db <results folder> \
    --version v1.1.0 --submitted-by <name> --input s3://atac-platform-husky/smoke/ --setting min_samples=2

python3 dashboard/app.py dashboard/real_runs.db   # open http://127.0.0.1:8050
```

A new database gets its tables and the two atac-seq versions on first load. Loading the same run again replaces its rows. A missing value stays missing (blank on the page), never 0. Database files are ignored by git.

## The results page

One section per question in section 5 of the request:

1. **Run info**: pipeline, version, settings (`min_samples` from v1.1 on) and regions kept
2. **Library QC**: one row per sample (reads in, % aligned, % chrM, % duplicates, pairs kept, median fragment length, peaks called, FRiP, TSS enrichment)
3. **Fragment lengths**: one plot per sample, to see the nucleosome ladder
4. **Regions that open or close**: counts, a volcano plot and the full table (nearest gene, distance to TSS, log2 fold change, padj)
5. **PCA**: the six samples by condition
6. **Accessibility around TSSs**: one line per sample
7. **Named genes**: does a region open within 50 kb of GREB1, TFF1, PGR, NRIP1, XBP1, MYC, CA12, IGFBP4, PDZK1, SIAH2, RET or GAPDH
8. **Motifs**: SEA's table, lowest log E-value first

It also carries the two notes the request asks for: veh_r3 shows no nucleosome ladder, and PCA axis 2 separates replicate 3.

## Still to do

- Move this page into `platform/app/pages/` and read the `atac_*` tables from the ATAC-48 schema; the ATAC-60 loader then fills them.
- Run history: pipeline, settings, input and finished-time columns plus filters (ATAC-58).
