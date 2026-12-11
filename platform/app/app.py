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
            style={
                "padding": "12px 24px",
                "background": "#222",
                "color": "white",
                "fontFamily": "sans-serif",
            },
            children=[html.Strong("ATAC Platform")],
        ),
        page_container,
    ]
)

if __name__ == "__main__":
    app.run(debug=True, host="0.0.0.0", port=8050)
