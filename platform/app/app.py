"""
ATAC platform web app entry point. Combines the New run form (ATAC-56)
and the Results page into one multi-page Dash app so the Sprint 2 demo
can go form -> submit -> results in a single running app.
"""

import os

import dash
from dash import html, page_container

app = dash.Dash(__name__, use_pages=True, pages_folder="pages")
app.title = "ATAC Platform"

app.layout = html.Div(
    [
        html.Div(
            className="app-header",
            children=[
                html.Span("🧬", style={"fontSize": "1.3rem"}),
                html.Div(
                    [
                        html.Div("ATAC Platform", className="title"),
                        html.Div("Estradiol / MCF-7 ATAC-seq pipeline runs", className="subtitle"),
                    ]
                ),
            ],
        ),
        page_container,
    ]
)

if __name__ == "__main__":
    # Debug mode serves the Werkzeug debugger, which runs Python for anyone
    # who can reach the port. So it is off unless ATAC_DEBUG=1 asks for it:
    # ATAC_DEBUG=1 python app.py
    debug = os.environ.get("ATAC_DEBUG") == "1"
    # The app has no login, and the Files page can hand out a download link
    # for any object in the bucket, so it listens on this machine only.
    # To reach it from another machine: ATAC_HOST=0.0.0.0 python app.py
    host = os.environ.get("ATAC_HOST", "127.0.0.1")
    app.run(debug=debug, host=host, port=8050)
