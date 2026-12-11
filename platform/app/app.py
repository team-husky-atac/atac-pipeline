"""
ATAC platform web app entry point. Combines the New run form (ATAC-56)
and the Results page into one multi-page Dash app so the Sprint 2 demo
can go form -> submit -> results in a single running app.
"""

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
    app.run(debug=True, host="0.0.0.0", port=8050)
