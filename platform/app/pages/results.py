"""
Results page (ATAC-56, part 2): shows submitted runs and, per run, the
settings used, QC metrics, and links to result files on S3 -- without
parsing any pipeline output files directly (that's the point of the
run_metrics / results tables in the schema).
"""

import dash
from dash import dcc, html, Input, Output, dash_table, callback
import boto3
import db

dash.register_page(__name__, path="/results", name="Results")


def run_rows():
    rows = []
    for r in db.list_runs():
        rows.append(
            {
                "run_id": r["run_id"],
                "pipeline_version": r["tag"],
                "submitted_by": r["submitted_by"],
                "status": r["status"],
                "submitted_at": r["submitted_at"],
                "batch_job_id": r["batch_job_id"] or "",
            }
        )
    return rows


layout = html.Div(
    style={"maxWidth": "900px", "margin": "40px auto", "fontFamily": "sans-serif"},
    children=[
        html.H2("Pipeline runs"),
        html.Div(dcc.Link("← Submit a new run", href="/"), style={"marginBottom": "16px"}),
        dash_table.DataTable(
            id="runs-table",
            columns=[
                {"name": "Run ID", "id": "run_id"},
                {"name": "Version", "id": "pipeline_version"},
                {"name": "Submitted by", "id": "submitted_by"},
                {"name": "Status", "id": "status"},
                {"name": "Submitted at", "id": "submitted_at"},
                {"name": "Batch job ID", "id": "batch_job_id"},
            ],
            data=run_rows(),
            row_selectable="single",
            style_cell={"textAlign": "left", "padding": "6px"},
            style_header={"fontWeight": "bold"},
            page_size=10,
        ),
        html.H3("Run detail", style={"marginTop": "32px"}),
        html.Div(id="run-detail"),
        dcc.Interval(id="refresh-interval", interval=5000, n_intervals=0),
    ],
)


def sync_batch_statuses():
    active = db.list_active_batch_jobs()
    if not active:
        return
    try:
        client = boto3.client("batch", region_name="us-east-2")
        job_ids = [r["batch_job_id"] for r in active]
        response = client.describe_jobs(jobs=job_ids)
    except Exception as e:
        print(f"Skipping Batch status sync: {e}")
        return
    status_by_id = {j["jobId"]: j["status"] for j in response["jobs"]}
    for r in active:
        new_status = status_by_id.get(r["batch_job_id"])
        if new_status:
            db.update_run_status(r["run_id"], new_status)


@callback(Output("runs-table", "data"), Input("refresh-interval", "n_intervals"))
def refresh_runs(_):
    sync_batch_statuses()
    return run_rows()


@callback(
    Output("run-detail", "children"),
    Input("runs-table", "selected_rows"),
    Input("runs-table", "data"),
)
def show_run_detail(selected_rows, table_data):
    if not selected_rows or not table_data:
        return html.P("Select a run above to see its settings, metrics, and results.", style={"color": "#777"})

    run_id = table_data[selected_rows[0]]["run_id"]
    detail = db.get_run(run_id)
    run = detail["run"]

    settings_children = [
        html.Li(f"{s['name']} = {s['value']}") for s in detail["settings"]
    ] or [html.Li("Using version defaults (no overrides).", style={"color": "#777"})]

    metrics_children = [
        html.Li(f"{m['metric_name']}: {m['metric_value']}" + (f" (sample {m['sample_id']})" if m["sample_id"] else ""))
        for m in detail["metrics"]
    ] or [html.Li("No metrics yet.", style={"color": "#777"})]

    results_children = [
        html.Li(html.A(f"{r['result_type']}: {r['s3_path']}", href="#"))
        for r in detail["results"]
    ] or [html.Li("No result files yet.", style={"color": "#777"})]

    return html.Div(
        [
            html.P(f"Pipeline: {run['pipeline_name']}  |  Version: {run['tag']}  |  Status: {run['status']}"),
            html.P(f"Input: {run['s3_input_path']}"),
            html.P(f"Output: {run['s3_output_path']}"),
            html.H4("Settings used"),
            html.Ul(settings_children),
            html.H4("Metrics"),
            html.Ul(metrics_children),
            html.H4("Result files"),
            html.Ul(results_children),
        ]
    )
