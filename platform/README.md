# ATAC Platform

Dash app for submitting pipeline runs (ATAC-56) and viewing results.

## Running locally

cd platform/app
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
python app.py

Then open http://127.0.0.1:8050.

## Pages

- `/` New run form: pick pipeline, version and settings, submit to AWS Batch.
- `/results` Run history: every run with pipeline, version, settings, input, status, submitted and finished time. Status updates from AWS Batch every 5 seconds. Sort by clicking a header; filter by typing in the box under it.
- `/results?run=<id>` Results for one finished run: run info, library QC, fragment lengths, regions that open or close (volcano plot and table), PCA, accessibility around TSSs, named genes within 50 kb, motifs, and the run's output files.

## Viewing a loaded run

The results page reads the atac_* tables, which `platform/db/load_run.py` fills from a run's results folder (S3 or local). To look at a database other than `platform/db/atac_platform.db`:

    ATAC_DB=/path/to/loaded.db python app.py

