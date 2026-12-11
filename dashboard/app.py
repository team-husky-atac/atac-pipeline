# app.py: platform dash app; runs list + ATAC results page (ATAC-49); built from A10's app
# python3 dashboard/app.py <db file> [port]
# opens http://127.0.0.1:8050 ; db filled by dashboard/load_results.py from a run's output folder
import math
import os
import sqlite3
import sys
from urllib.parse import parse_qs

import dash_ag_grid as dag
import pandas as pd
import plotly.express as px
from dash import Dash, Input, Output, callback, dcc, html

HERE = os.path.dirname(os.path.abspath(__file__))
DB = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "real_runs.db")
PORT = int(sys.argv[2]) if len(sys.argv) > 2 else 8050

# genes the research group asks about (request section 5); GAPDH should not respond
NAMED_GENES = ["GREB1", "TFF1", "PGR", "NRIP1", "XBP1", "MYC", "CA12", "IGFBP4", "PDZK1", "SIAH2", "RET", "GAPDH"]
WINDOW_BP = 50000   # "within 50 kb"

# QC table: metric name in run_metrics (atac_sample_qc names, ATAC-48) --> column header on page; order = order on page
QC_COLUMNS = {
    "total_reads": "reads in",
    "alignment_rate_pct": "% aligned",
    "chrm_pct": "% chrM",
    "duplicate_pct": "% duplicates",
    "fragment_pairs_kept": "pairs kept",
    "median_fragment_length": "median fragment (bp)",
    "n_peaks": "peaks called",
    "frip": "FRiP",
    "tss_enrichment": "TSS enrichment",
}
SAMPLE_ORDER = ["veh_r1", "veh_r2", "veh_r3", "e2_r1", "e2_r2", "e2_r3"]


def query(sql, params=()):
    # new connection per call; dash runs each callback in its own thread --> can't share one connection
    # foreign keys on, as the course asks of the app
    con = sqlite3.connect(DB)
    try:
        con.execute("PRAGMA foreign_keys = ON")
        return pd.read_sql_query(sql, con, params=params)
    finally:
        con.close()


def records(df):
    # dataframe --> list of dicts for AG Grid; NaN --> None so it turns into JSON null
    return df.astype(object).where(df.notna(), None).to_dict("records")


def grid(grid_id, df, height=None):
    # AG Grid with sorting + filter on every column; height for long tables
    return dag.AgGrid(
        id=grid_id,
        rowData=records(df),
        columnDefs=[{"field": c, "headerName": c} for c in df.columns],
        defaultColDef={"sortable": True, "filter": True, "resizable": True},
        columnSize="sizeToFit",
        style={"height": height} if height else None,
        dashGridOptions={} if height else {"domLayout": "autoHeight"},
    )


def sig(x, digits=3):
    # round to 3 significant figures; keeps tiny padj readable; None stays None
    return None if pd.isna(x) else float(f"{x:.{digits}g}")


def note(text):
    # one-line note under a section (request section 6 asks for two)
    return html.P(text, style={"fontStyle": "italic", "color": "#555"})


# ---------- runs list ----------

def runs_page():
    # every run, newest first; finished runs link to their results page
    # (full run history with filters + auto-updating status is its own ticket)
    runs = query(
        "SELECT r.run_id, p.name AS pipeline, v.tag AS version, "
        "       COALESCE((SELECT GROUP_CONCAT(name || '=' || value, ', ') FROM run_settings s WHERE s.run_id = r.run_id), '') AS settings, "
        "       r.s3_input_path AS input, r.status, r.submitted_at, r.finished_at "
        "FROM runs AS r JOIN versions AS v ON v.version_id = r.version_id "
        "JOIN pipelines AS p ON p.pipeline_id = v.pipeline_id "
        "ORDER BY r.run_id DESC"
    )
    links = [
        html.Li(dcc.Link(f"run {r.run_id}: {r.pipeline} {r.version} {r.settings}".strip(), href=f"/results?run={r.run_id}"))
        for r in runs.itertuples() if r.status == "SUCCEEDED"
    ]
    return html.Div([
        html.H1("Runs"),
        html.P("Click a finished run to see its results."),
        html.Ul(links),
        grid("runs-table", runs),
    ])


# ---------- results page, one function per section ----------

def run_info(run_id):
    # version + settings the run used; for 1.1.0 also how many regions stayed
    run = query(
        "SELECT r.run_id, p.name AS pipeline, v.tag AS version, v.version_id, r.status, r.submitted_at, "
        "       r.finished_at, r.s3_input_path, r.s3_output_path "
        "FROM runs AS r JOIN versions AS v ON v.version_id = r.version_id "
        "JOIN pipelines AS p ON p.pipeline_id = v.pipeline_id WHERE r.run_id = ?",
        (run_id,),
    )
    if run.empty:
        return None, html.P(f"No run {run_id}.")
    r = run.iloc[0]
    settings = query("SELECT name, value FROM run_settings WHERE run_id = ?", (run_id,))
    kept = query(
        "SELECT metric_value FROM run_metrics WHERE run_id = ? AND sample_id IS NULL AND metric_name = 'regions_kept'",
        (run_id,),
    )
    if settings.empty:
        # run stored no settings --> show the version's defaults, if it declares any
        defaults = query("SELECT name, default_value FROM version_settings WHERE version_id = ?", (int(r.version_id),))
        if defaults.empty:
            setting_text = "none (this version has no settings)"
        else:
            setting_text = ", ".join(f"{d.name} = {d.default_value} (default)" for d in defaults.itertuples())
    else:
        setting_text = ", ".join(f"{s.name} = {s.value}" for s in settings.itertuples())
    lines = [
        f"Pipeline: {r.pipeline} {r.version}",
        f"Status: {r.status}   submitted {r.submitted_at}, finished {'-' if pd.isna(r.finished_at) else r.finished_at}",
        f"Settings: {setting_text}",
        f"Input: {r.s3_input_path}",
        f"Output: {r.s3_output_path}",
    ]
    if not kept.empty:
        lines.append(f"Regions kept in the consensus set: {int(kept['metric_value'][0])}")
    return r, html.Div([html.H1(f"Run {run_id}"), *[html.P(line) for line in lines]])


def qc_section(run_id):
    # Q1: is each library good? one row per sample, one column per QC number
    long = query(
        "SELECT s.sample_name AS sample, s.condition, m.metric_name, m.metric_value "
        "FROM run_metrics AS m JOIN samples AS s ON s.sample_id = m.sample_id WHERE m.run_id = ?",
        (run_id,),
    )
    if long.empty:
        return html.Div([html.H2("Library QC"), html.P("No QC numbers for this run.")])
    wide = long.pivot_table(index=["sample", "condition"], columns="metric_name", values="metric_value").reset_index()
    wide = wide[["sample", "condition"] + [m for m in QC_COLUMNS if m in wide.columns]].rename(columns=QC_COLUMNS)
    wide["order"] = wide["sample"].map({s: i for i, s in enumerate(SAMPLE_ORDER)})
    wide = wide.sort_values("order").drop(columns="order")
    for col in ["reads in", "pairs kept", "median fragment (bp)", "peaks called"]:
        if col in wide:
            wide[col] = wide[col].round().astype("Int64")   # missing number --> blank, not a crash
    parts = [html.H2("Library QC"), grid("qc-table", wide)]
    if "% chrM" in wide and (wide["% chrM"] == 0).all():
        # test set has no window on chrM (section 6) --> 0 is expected there
        parts.append(note("No reads on chrM: the test set has no window on chrM, so 0 is expected and not a fault."))
    return html.Div(parts)


def fragment_section(run_id):
    # Q2: does each library show the ladder? one small plot per sample
    df = query(
        "SELECT s.sample_name AS sample, s.condition, f.length, f.count "
        "FROM fragment_lengths AS f JOIN samples AS s ON s.sample_id = f.sample_id WHERE f.run_id = ? "
        "ORDER BY s.sample_id, f.length",
        (run_id,),
    )
    if df.empty:
        return html.Div([html.H2("Fragment lengths"), html.P("No fragment lengths for this run.")])
    fig = px.line(df, x="length", y="count", color="condition", facet_col="sample", facet_col_wrap=3,
                  category_orders={"sample": SAMPLE_ORDER}, facet_row_spacing=0.15, height=550,
                  title="Fragment lengths: open DNA, then steps at 1 and 2 nucleosomes")
    fig.update_xaxes(title="fragment length (bp)")
    return html.Div([
        html.H2("Fragment lengths"),
        dcc.Graph(id="plot-fragments", figure=fig),
        note("veh_r3 has short fragments and shows no nucleosome ladder; the cause is unknown, and it stays in the comparison."),
    ])


def regions(run_id):
    # every tested region of the run; padj NULL stays None --> never counted as significant
    df = query(
        "SELECT region_id, chrom, start, end, support, nearest_gene, tss_distance, base_mean, "
        "       log2_fold_change, pvalue, padj, status "
        "FROM region_results WHERE run_id = ? ORDER BY padj IS NULL, padj",
        (run_id,),
    )
    return df


def regions_section(df):
    # Q3: which regions open or close, and by how much? counts, volcano, full table
    if df.empty:
        return html.Div([html.H2("Regions that open or close"), html.P("No tested regions for this run.")])
    n_open = int((df["status"] == "opening").sum())
    n_close = int((df["status"] == "closing").sum())
    volcano = df.dropna(subset=["padj"]).copy()
    volcano["-log10 padj"] = -volcano["padj"].clip(lower=1e-300).apply(math.log10)
    fig = px.scatter(volcano, x="log2_fold_change", y="-log10 padj", color="status",
                     color_discrete_map={"opening": "#d62728", "closing": "#1f77b4", "not_significant": "#bbbbbb"},
                     hover_data=["region_id", "nearest_gene", "tss_distance"],
                     title="Each tested region: change with estradiol vs significance")
    fig.update_xaxes(title="log2 fold change (E2 / vehicle)")
    table = df.copy()
    for col in ["base_mean", "log2_fold_change", "pvalue", "padj"]:
        table[col] = table[col].apply(sig)
    return html.Div([
        html.H2("Regions that open or close"),
        html.P(f"{len(df)} regions tested: {n_open} open and {n_close} close with estradiol "
               f"(padj < 0.05 and more than 1.5 times higher or lower)."),
        dcc.Graph(id="plot-volcano", figure=fig),
        html.P("Sort or filter any column; filter status to 'opening' to see only the regions that open."),
        grid("regions-table", table, height="400px"),
    ])


def gene_section(df):
    # Q6: does a region open within 50 kb of each named gene? (by each region's nearest TSS)
    rows = []
    for gene in NAMED_GENES:
        near = df[(df["nearest_gene"] == gene) & (df["tss_distance"].abs() <= WINDOW_BP)] if not df.empty else df
        opened = near[near["status"] == "opening"].sort_values("padj") if not near.empty else near
        if not opened.empty:
            best = opened.iloc[0]
            rows.append({"gene": gene, "opens within 50 kb?": "yes", "regions that open": len(opened),
                         "best region": f"{best.region_id} {best.chrom}:{best.start}-{best.end}",
                         "distance to TSS": int(best.tss_distance), "log2 fold change": sig(best.log2_fold_change),
                         "padj": sig(best.padj)})
        else:
            rows.append({"gene": gene, "opens within 50 kb?": "no", "regions that open": 0,
                         "best region": f"{len(near)} tested region(s) within 50 kb, none open" if len(near) else "no tested region within 50 kb",
                         "distance to TSS": None, "log2 fold change": None, "padj": None})
    table = pd.DataFrame(rows)
    table["distance to TSS"] = table["distance to TSS"].astype("Int64")   # whole bp, blank when none
    return html.Div([
        html.H2("Named genes: does a region open within 50 kb?"),
        grid("genes-table", table),
        note("A region counts for a gene when that gene's TSS is the region's nearest TSS (GENCODE)."),
    ])


def pca_section(run_id):
    # Q4: do samples separate by condition?
    df = query(
        "SELECT s.sample_name AS sample, s.condition, s.replicate, p.pc1, p.pc2 "
        "FROM pca_scores AS p JOIN samples AS s ON s.sample_id = p.sample_id WHERE p.run_id = ?",
        (run_id,),
    )
    if df.empty:
        return html.Div([html.H2("Samples by condition (PCA)"), html.P("No PCA for this run.")])
    var = query(
        "SELECT metric_name, metric_value FROM run_metrics WHERE run_id = ? AND sample_id IS NULL "
        "AND metric_name IN ('pc1_variance_pct', 'pc2_variance_pct')",
        (run_id,),
    ).set_index("metric_name")["metric_value"]
    fig = px.scatter(df, x="pc1", y="pc2", color="condition", symbol="replicate", text="sample",
                     title="PCA of the six samples")
    fig.update_traces(textposition="top center", marker={"size": 12})
    fig.update_xaxes(title=f"PC1 ({var.get('pc1_variance_pct', float('nan')):.0f}% of variance)")
    fig.update_yaxes(title=f"PC2 ({var.get('pc2_variance_pct', float('nan')):.0f}% of variance)")
    return html.Div([
        html.H2("Samples by condition (PCA)"),
        dcc.Graph(id="plot-pca", figure=fig),
        note("PC1 separates the conditions; PC2 separates the third replicate of each condition from the first two, as a batch would."),
    ])


def tss_section(run_id):
    # Q5: accessibility around TSSs in each sample
    df = query(
        "SELECT s.sample_name AS sample, t.position, t.signal "
        "FROM tss_profile AS t JOIN samples AS s ON s.sample_id = t.sample_id WHERE t.run_id = ? "
        "ORDER BY s.sample_id, t.position",
        (run_id,),
    )
    if df.empty:
        return html.Div([html.H2("Accessibility around TSSs"), html.P("No TSS profile for this run.")])
    fig = px.line(df, x="position", y="signal", color="sample", category_orders={"sample": SAMPLE_ORDER},
                  title="Accessibility around transcription start sites")
    fig.update_xaxes(title="distance from TSS (bp)")
    fig.update_yaxes(title="signal (CPM)")
    return html.Div([
        html.H2("Accessibility around TSSs"),
        dcc.Graph(id="plot-tss", figure=fig),
        html.P("Each sample's TSS enrichment is in the Library QC table."),
    ])


def motif_section(run_id):
    # Q7: which motif do the regions that open share? SEA table, lowest log E-value first
    df = query(
        "SELECT motif_rank AS rank, motif_name, motif_id, consensus, foreground_percent AS '% opened regions', "
        "       background_percent AS '% unchanged regions', log_evalue AS 'log E-value' "
        "FROM motif_results WHERE run_id = ? ORDER BY log_evalue",
        (run_id,),
    )
    if df.empty:
        return html.Div([html.H2("Motifs in the regions that open"),
                         html.P("No motif table: SEA runs only with at least 10 opened and 10 unchanged regions.")])
    top = df.iloc[0]
    return html.Div([
        html.H2("Motifs in the regions that open"),
        html.P(f"Top motif: {top.motif_name} ({top.motif_id}), log E-value {top['log E-value']:.1f}."),
        grid("motif-table", df),
        note("Ranked by SEA's log E-value; the order of close motifs can change between runs, so read ranks loosely."),
    ])


def results_page(run_id):
    # one run: info, then one section per question in request section 5
    r, info = run_info(run_id)
    parts = [dcc.Link("< all runs", href="/"), info]
    if r is None:
        return html.Div(parts)
    if r.status != "SUCCEEDED":
        message = "No results: this run failed." if r.status == "FAILED" else f"No results yet: this run is {r.status}."
        parts.append(html.P(message))
        return html.Div(parts)
    df = regions(run_id)
    parts += [
        qc_section(run_id),
        fragment_section(run_id),
        regions_section(df),
        pca_section(run_id),
        tss_section(run_id),
        gene_section(df),
        motif_section(run_id),
    ]
    return html.Div(parts)


# suppress_callback_exceptions: results page's components exist only after page callback draws them
app = Dash(__name__, suppress_callback_exceptions=True)
app.layout = html.Div([dcc.Location(id="url"), html.Div(id="page")], style={"margin": "0 24px"})


@callback(Output("page", "children"), Input("url", "pathname"), Input("url", "search"))
def show_page(pathname, search):
    # address bar is the input: /results?run=<run_id> --> results page; anything else --> runs list
    if pathname == "/results":
        run = parse_qs((search or "").lstrip("?")).get("run", [None])[0]
        if run and run.isdigit():
            return results_page(int(run))
    return runs_page()


if __name__ == "__main__":
    if not os.path.exists(DB):
        sys.exit(f"no database at {DB}; load a run first: python3 dashboard/load_results.py (see dashboard/README.md)")
    app.run(port=PORT, debug=True)
