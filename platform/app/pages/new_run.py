"""
ATAC-56: New run form.
Lets a user pick a pipeline + version, configure the version's settings
(e.g. min_samples for atac-seq v1.1.0), point at an S3 input path, and
submit a run. Writes to the local SQLite platform DB; AWS Batch submission
is wired in separately via batch_submit.py.
"""

import dash
from dash import dcc, html, Input, Output, State, callback
import db
import batch_submit

dash.register_page(__name__, path="/", name="New run")


def pipeline_options():
    return [{"label": p["name"], "value": p["pipeline_id"]} for p in db.list_pipelines()]


def tn5_hero():
    """
    Small self-contained SVG + CSS animation of Tn5 tagmentation: the
    transposase drifting toward an accessible (open) chromatin region and
    cutting/inserting, which is the actual first step of ATAC-seq. Pure
    inline SVG so it has no external assets and nothing to fetch at demo
    time.
    """
    return html.Div(
        className="hero",
        children=[
            html.Img(src="/assets/tn5_hero.svg", alt="Tn5 tagmentation of open chromatin"),
        ],
    )


layout = html.Div(
    className="page-wrap",
    children=[
        tn5_hero(),
        html.Div(
            className="card",
            children=[
                html.H2("Submit a new pipeline run"),

                html.Label("Pipeline", className="field-label"),
                dcc.Dropdown(id="pipeline-dropdown", options=pipeline_options(), placeholder="Select pipeline"),

                html.Label("Version", className="field-label"),
                dcc.Dropdown(id="version-dropdown", placeholder="Select version"),

                html.Div(id="settings-container", style={"marginTop": "4px"}),

                html.Label("Submitted by", className="field-label"),
                dcc.Input(id="submitted-by", type="text", placeholder="your name", style={"width": "100%"}),

                html.Label("S3 input path", className="field-label"),
                dcc.Input(
                    id="s3-input-path", type="text",
                    placeholder="s3://atac-platform-husky/input/...",
                    list="s3-input-history",
                    style={"width": "100%"},
                ),
                html.Datalist(
                    id="s3-input-history",
                    children=[html.Option(value=p) for p in db.list_recent_s3_input_paths()],
                ),

                html.Label("S3 output path", className="field-label"),
                dcc.Input(
                    id="s3-output-path", type="text",
                    placeholder="s3://atac-platform-husky/results/...",
                    list="s3-output-history",
                    style={"width": "100%"},
                ),
                html.Datalist(
                    id="s3-output-history",
                    children=[html.Option(value=p) for p in db.list_recent_s3_output_paths()],
                ),

                html.Button("Submit run", id="submit-btn", n_clicks=0, className="submit-btn"),

                html.Div(id="submit-status", style={"marginTop": "16px", "fontWeight": "bold"}),
                html.Div(dcc.Link("View all runs / results →", href="/results", className="view-link")),
            ],
        ),
    ],
)


@callback(Output("version-dropdown", "options"), Input("pipeline-dropdown", "value"))
def update_versions(pipeline_id):
    if not pipeline_id:
        return []
    return [{"label": v["tag"], "value": v["version_id"]} for v in db.list_versions(pipeline_id)]


@callback(Output("settings-container", "children"), Input("version-dropdown", "value"))
def render_settings(version_id):
    if not version_id:
        return []
    settings = db.get_version_settings(version_id)
    if not settings:
        return [html.P("No configurable settings for this version.", style={"color": "#777"})]

    fields = []
    for s in settings:
        allowed = [v.strip() for v in (s["allowed_values"] or "").split(",") if v.strip()]
        fields.append(html.Label(s["name"], style={"display": "block", "marginTop": "8px"}))
        if allowed:
            fields.append(
                dcc.Dropdown(
                    id={"type": "setting-input", "name": s["name"]},
                    options=[{"label": v, "value": v} for v in allowed],
                    value=s["default_value"],
                )
            )
        else:
            fields.append(
                dcc.Input(
                    id={"type": "setting-input", "name": s["name"]},
                    type="text",
                    value=s["default_value"],
                    style={"width": "100%"},
                )
            )
    return fields


@callback(
    Output("submit-status", "children"),
    Input("submit-btn", "n_clicks"),
    State("version-dropdown", "value"),
    State("submitted-by", "value"),
    State("s3-input-path", "value"),
    State("s3-output-path", "value"),
    State({"type": "setting-input", "name": dash.ALL}, "value"),
    State({"type": "setting-input", "name": dash.ALL}, "id"),
    prevent_initial_call=True,
)
def submit_run(n_clicks, version_id, submitted_by, s3_in, s3_out, setting_values, setting_ids):
    if not version_id or not submitted_by or not s3_in or not s3_out:
        return html.Span("Please fill in all fields before submitting.", style={"color": "crimson"})

    overrides = {sid["name"]: val for sid, val in zip(setting_ids, setting_values)}

    run_id = db.create_run(
        version_id=version_id,
        submitted_by=submitted_by,
        s3_input_path=s3_in,
        s3_output_path=s3_out,
        setting_overrides=overrides,
    )

    # Stubbed until AWS Batch credentials are sorted for the team (see batch_submit.py).
    # Swap for batch_submit.submit_run(...) once `aws sts get-caller-identity` works.
    run_detail = db.get_run(run_id)
    job_definition_arn = run_detail["run"]["job_definition_arn"]
    fake_job_id = batch_submit.submit_run_stub(
        run_id=run_id,
        job_definition_arn=job_definition_arn,
        s3_input_path=s3_in,
        s3_output_path=s3_out,
        settings=overrides,
    )
    db.set_run_batch_job(run_id, fake_job_id, status="RUNNING")

    return html.Span(f"Run #{run_id} submitted (job {fake_job_id[:8]}...).", style={"color": "green"})
