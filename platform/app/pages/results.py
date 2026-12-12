# results.py: run history + per-run results page (ATAC-49, ATAC-58)
# /results            --> every run, newest first; status refreshes from AWS Batch every 5 s; sort + filter any column
# /results?run=<id>   --> one run: run info, then one section per question in request section 5
# reads platform db through db.py (schema: platform/db/schema.sql, atac_* tables filled by the ATAC-60 loader)
import math

import boto3
import dash
import pandas as pd
import plotly.express as px
from dash import Input, Output, callback, dash_table, dcc, html

import db

dash.register_page(__name__, path="/results", name="Results")

# genes the research group asks about (request section 5); GAPDH should not respond
# gene --> (chrom, TSS, strand) from GENCODE GTF; TSS 0-based --> compares directly against atac_regions start/end (BED)
# minus-strand genes start at their end coordinate
TSS = {
    "GREB1":  ("chr2",   11482340, "+"),
    "TFF1":   ("chr21",  42366540, "-"),
    "PGR":    ("chr11", 101129816, "-"),
    "NRIP1":  ("chr21",  15065935, "-"),
    "XBP1":   ("chr22",  28800596, "-"),
    "MYC":    ("chr8",  127735433, "+"),
    "CA12":   ("chr15",  63382251, "-"),
    "IGFBP4": ("chr17",  40442912, "+"),
    "PDZK1":  ("chr1",  145721614, "-"),
    "SIAH2":  ("chr3",  150763495, "-"),
    "RET":    ("chr10",  43077025, "+"),
    "GAPDH":  ("chr12",   6534011, "+"),
}
NAMED_GENES = list(TSS)
WINDOW_BP = 50000   # "within 50 kb"

# runs off the smoke samplesheet --> test data, not findings (same rule as platform/db/build_db.sh)
TEST_DATA_MARK = "/smoke/"

# QC table: atac_sample_qc column --> header on page; order = order on page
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
WHOLE_NUMBERS = ["reads in", "pairs kept", "peaks called"]

PAGE_STYLE = {"maxWidth": "1200px", "margin": "32px auto", "fontFamily": "sans-serif"}
TABLE_STYLE = {
    "style_cell": {"textAlign": "left", "padding": "6px", "fontFamily": "sans-serif", "fontSize": "14px"},
    "style_header": {"fontWeight": "bold"},
    "style_table": {"overflowX": "auto"},
}


def query(sql, params=()):
    # new connection per call (db.get_conn: foreign keys on); dash callbacks run in their own threads
    with db.get_conn() as conn:
        return pd.read_sql_query(sql, conn, params=params)


def has_table(name):
    # older databases (before ATAC-48) have no atac_* tables --> say so instead of crashing
    return not query("SELECT name FROM sqlite_master WHERE type = 'table' AND name = ?", (name,)).empty


def table(table_id, df, page_size=None):
    # sortable + filterable table; long tables get pages
    return dash_table.DataTable(
        id=table_id,
        columns=[{"name": c, "id": c} for c in df.columns],
        data=df.astype(object).where(df.notna(), None).to_dict("records"),   # NaN --> blank cell
        sort_action="native",
        filter_action="native",
        page_size=page_size or max(len(df), 1),
        **TABLE_STYLE,
    )


def sig(x, digits=3):
    # round to 3 significant figures; keeps tiny padj readable; missing stays missing
    return None if pd.isna(x) else float(f"{x:.{digits}g}")


def note(text):
    # one-line note under a section (request section 6 asks for two)
    return html.P(text, style={"fontStyle": "italic", "color": "#555"})


def section(title, *children):
    return html.Div([html.H3(title, style={"marginTop": "32px"}), *children])


# ---------- run history (ATAC-58) ----------

def is_test_data(run_id, input_path):
    # samplesheet setting if the run has one, else the input path; smoke samplesheet --> test data
    sheet = query("SELECT value FROM run_settings WHERE run_id = ? AND name = 'samplesheet'", (run_id,))
    return TEST_DATA_MARK in str(sheet["value"][0] if not sheet.empty else input_path)


def run_history():
    # every run with what was run, on what, with which settings, and when; newest first
    runs = query(
        "SELECT r.run_id AS run, p.name AS pipeline, v.tag AS version, "
        "       COALESCE((SELECT GROUP_CONCAT(name || '=' || value, ', ') FROM run_settings AS s "
        "                 WHERE s.run_id = r.run_id), '') AS settings, "
        "       r.s3_input_path AS input, r.status, r.submitted_by AS 'submitted by', "
        # every time in the database is UTC --> say so in the header, or they read as local
        "       r.submitted_at AS 'submitted (UTC)', r.started_at AS 'started (UTC)', "
        "       r.finished_at AS 'finished (UTC)', "
        "       r.batch_job_id AS 'batch job', "
        # samplesheet setting if the run has one, else the input path; smoke samplesheet --> test data
        "       CASE WHEN COALESCE((SELECT value FROM run_settings AS s "
        "                           WHERE s.run_id = r.run_id AND s.name = 'samplesheet'), r.s3_input_path) "
        "                 LIKE ? THEN 'test data' ELSE 'full data' END AS data "
        "FROM runs AS r JOIN versions AS v ON v.version_id = r.version_id "
        "JOIN pipelines AS p ON p.pipeline_id = v.pipeline_id "
        # full-data runs first, then test runs; newest first within each
        "ORDER BY data = 'test data', r.run_id DESC",
        (f"%{TEST_DATA_MARK}%",),
    )
    # data label right after run number --> test runs stand out at a glance
    runs.insert(1, "data", runs.pop("data"))
    # finished runs link to their results; markdown cell --> clickable link
    runs.insert(2, "results", [f"[view](/results?run={r.run})" if r.status == "SUCCEEDED" else ""
                               for r in runs.itertuples()])
    return runs


def history_rows():
    return run_history().astype(object).where(lambda d: d.notna(), None).to_dict("records")


def tooltips(rows):
    # full text of the cut cells, shown on hover; same order as the rows
    return [{c: {"value": str(row[c]), "type": "text"} for c in ("input", "settings", "batch job") if row.get(c)}
            for row in rows]


def history_layout():
    runs = run_history()
    columns = [{"name": c, "id": c, "presentation": "markdown"} if c == "results" else {"name": c, "id": c}
               for c in runs.columns]
    return html.Div(style=PAGE_STYLE, children=[
        html.H2("Pipeline runs"),
        html.Div(dcc.Link("← Submit a new run", href="/"), style={"marginBottom": "16px"}),
        html.P("Status updates by itself while a run is on AWS Batch. Click a column header to sort; "
               "type in the box under a header to filter (e.g. SUCCEEDED, atac-seq, min_samples=3).",
               style={"color": "#555"}),
        html.P("Full-data runs are listed first. Runs marked test data used the smoke samplesheet; "
               "they check that the pipeline works and are not findings.", style={"color": "#555"}),
        dash_table.DataTable(
            id="runs-table",
            columns=columns,
            data=history_rows(),
            sort_action="native",
            filter_action="native",
            page_size=15,
            markdown_options={"link_target": "_self"},
            # long paths + job ids --> cut with "..." so every column fits; hover shows the full text
            style_cell={**TABLE_STYLE["style_cell"], "maxWidth": "220px", "overflow": "hidden",
                        "textOverflow": "ellipsis", "whiteSpace": "nowrap"},
            tooltip_data=tooltips(history_rows()),
            tooltip_duration=None,
            style_header=TABLE_STYLE["style_header"],
            style_table=TABLE_STYLE["style_table"],
            # test-data rows greyed --> not mixed up with full-data runs
            style_data_conditional=[{"if": {"filter_query": '{data} = "test data"'},
                                     "backgroundColor": "#f3f3f3", "color": "#777"}],
        ),
        dcc.Interval(id="refresh-interval", interval=5000, n_intervals=0),
    ])


def sync_batch_statuses():
    # unfinished runs --> ask Batch for their status; no AWS access --> skip, page still works
    active = db.list_active_batch_jobs()
    if not active:
        return
    try:
        client = boto3.client("batch", region_name="us-east-2")
        response = client.describe_jobs(jobs=[r["batch_job_id"] for r in active])
    except Exception as e:
        print(f"Skipping Batch status sync: {e}")
        return
    status_by_id = {j["jobId"]: j["status"] for j in response["jobs"]}
    for r in active:
        new_status = status_by_id.get(r["batch_job_id"])
        if new_status:
            db.update_run_status(r["run_id"], new_status)


@callback(Output("runs-table", "data"), Output("runs-table", "tooltip_data"), Input("refresh-interval", "n_intervals"))
def refresh_runs(_):
    sync_batch_statuses()
    rows = history_rows()
    return rows, tooltips(rows)


# ---------- one run's results (ATAC-49), one function per section ----------

def samples(run_id):
    # this run's samples, vehicle first, then by replicate --> plot + table order
    df = query("SELECT sample_id AS sample, condition, replicate FROM samples WHERE run_id = ?", (run_id,))
    df["first"] = df["condition"].str.lower() != "vehicle"
    return df.sort_values(["first", "condition", "replicate", "sample"]).drop(columns="first")


def run_info(run_id):
    # version + settings the run used, and how many regions the consensus set kept
    run = query(
        "SELECT r.*, p.name AS pipeline, v.tag AS version FROM runs AS r "
        "JOIN versions AS v ON v.version_id = r.version_id "
        "JOIN pipelines AS p ON p.pipeline_id = v.pipeline_id WHERE r.run_id = ?",
        (run_id,),
    )
    if run.empty:
        return None, html.P(f"No run {run_id}.")
    r = run.iloc[0]
    settings = query("SELECT name, value FROM run_settings WHERE run_id = ?", (run_id,))
    if settings.empty:
        # run stored no settings --> show the version's defaults, if it declares any
        defaults = query("SELECT name, default_value FROM version_settings WHERE version_id = ?", (int(r.version_id),))
        setting_text = (", ".join(f"{d.name} = {d.default_value} (default)" for d in defaults.itertuples())
                        or "none (this version has no settings)")
    else:
        setting_text = ", ".join(f"{s.name} = {s.value}" for s in settings.itertuples())
    finished = "-" if pd.isna(r.get("finished_at")) else r["finished_at"]
    started = "-" if pd.isna(r.get("started_at")) else r["started_at"]
    lines = [
        f"Pipeline: {r.pipeline} {r.version}",
        # times stored UTC --> labelled once at the end, since started/finished may be "-"
        f"Status: {r.status}; submitted {r.submitted_at} by {r.submitted_by}, "
        f"started {started}, finished {finished} (times UTC)",
        f"Settings: {setting_text}",
        f"Input: {r.s3_input_path}",
        f"Output: {r.s3_output_path}",
    ]
    if not pd.isna(r.get("batch_job_id")):
        lines.append(f"Batch job: {r.batch_job_id}")
    if is_test_data(run_id, r.s3_input_path):
        lines.append("Test data: this run used the smoke samplesheet, so its results check the pipeline "
                     "and are not findings.")
    if has_table("atac_regions"):
        kept = query("SELECT COUNT(*) AS n FROM atac_regions WHERE run_id = ?", (run_id,))["n"][0]
        if kept:
            lines.append(f"Regions kept in the consensus set: {kept}")
    return r, html.Div([html.H2(f"Run {run_id}"), *[html.P(line, style={"margin": "4px 0"}) for line in lines]])


def qc_section(run_id, order):
    # Q1: is each library good? one row per sample, one column per QC number
    df = query("SELECT q.*, s.condition FROM atac_sample_qc AS q JOIN samples AS s USING (run_id, sample_id) "
               "WHERE q.run_id = ?", (run_id,))
    if df.empty:
        return section("Library QC", html.P("No QC numbers for this run."))
    df = df.rename(columns={"sample_id": "sample"})
    df = df[["sample", "condition"] + [c for c in QC_COLUMNS if c in df.columns]].rename(columns=QC_COLUMNS)
    df = df.set_index("sample").reindex([s for s in order if s in set(df["sample"])]).reset_index()
    for col in WHOLE_NUMBERS:
        if col in df:
            df[col] = df[col].round().astype("Int64")   # missing number --> blank, not a crash
    for col in ["% aligned", "% chrM", "% duplicates", "median fragment (bp)"]:
        if col in df:
            df[col] = df[col].apply(lambda x: sig(x, 4))   # 99.99 stays 99.99, not 100
    for col in ["FRiP", "TSS enrichment"]:
        if col in df:
            df[col] = df[col].apply(sig)
    parts = [table("qc-table", df)]
    if "% chrM" in df and df["% chrM"].notna().all() and (df["% chrM"] == 0).all():
        # test set has no window on chrM (section 6) --> 0 is expected there
        parts.append(note("No reads on chrM: the test set has no window on chrM, so 0 is expected and not a fault."))
    return section("Library QC", *parts)


def fragment_section(run_id, order):
    # Q2: does each library show the ladder? one small plot per sample
    df = query(
        "SELECT f.sample_id AS sample, s.condition, f.fragment_length, f.count "
        "FROM atac_fragment_lengths AS f JOIN samples AS s USING (run_id, sample_id) "
        "WHERE f.run_id = ? ORDER BY f.sample_id, f.fragment_length",
        (run_id,),
    )
    if df.empty:
        return section("Fragment lengths", html.P("No fragment lengths for this run."))
    n_rows = math.ceil(df["sample"].nunique() / 3)
    spacing = min(0.15, 0.5 / (n_rows - 1)) if n_rows > 1 else 0.05   # plotly refuses spacing * (rows - 1) >= 1
    fig = px.line(df, x="fragment_length", y="count", color="condition", facet_col="sample", facet_col_wrap=3,
                  category_orders={"sample": order}, facet_row_spacing=spacing,
                  height=250 * n_rows + 120, title="Fragment lengths: open DNA, then steps at 1 and 2 nucleosomes")
    fig.update_xaxes(title="fragment length (bp)")
    parts = [dcc.Graph(id="plot-fragments", figure=fig)]
    if "veh_r3" in order:
        parts.append(note("veh_r3 has short fragments and shows no nucleosome ladder; the cause is unknown, "
                          "and it stays in the comparison."))
    return section("Fragment lengths", *parts)


def regions(run_id):
    # every tested region: consensus region + nearest gene (atac_regions) and its DESeq2 result (atac_differential)
    return query(
        'SELECT r.region_id, r.chrom, r."start", r."end", r.n_samples AS support, r.gene_name AS nearest_gene, '
        "       r.tss_distance, d.base_mean, d.log2fc AS log2_fold_change, d.pvalue, d.padj, d.status "
        "FROM atac_regions AS r JOIN atac_differential AS d USING (run_id, region_id) "
        "WHERE r.run_id = ? ORDER BY d.padj",
        (run_id,),
    )


def regions_section(df):
    # Q3: which regions open or close, and by how much? counts, volcano, full table
    if df.empty:
        return section("Regions that open or close", html.P("No tested regions for this run."))
    n_open = int((df["status"] == "opening").sum())
    n_close = int((df["status"] == "closing").sum())
    volcano = df.dropna(subset=["padj"]).copy()
    volcano["-log10 padj"] = -volcano["padj"].clip(lower=1e-300).apply(math.log10)
    fig = px.scatter(volcano, x="log2_fold_change", y="-log10 padj", color="status",
                     color_discrete_map={"opening": "#d62728", "closing": "#1f77b4", "not_significant": "#bbbbbb"},
                     hover_data=["region_id", "nearest_gene", "tss_distance"],
                     title="Each tested region: change with estradiol vs significance")
    fig.update_xaxes(title="log2 fold change (E2 / vehicle)")
    shown = df.copy()
    for col in ["base_mean", "log2_fold_change", "pvalue", "padj"]:
        shown[col] = shown[col].apply(sig)
    return section(
        "Regions that open or close",
        html.P(f"{len(df)} regions tested: {n_open} open and {n_close} close with estradiol "
               f"(padj < 0.05 and more than 1.5 times higher or lower)."),
        dcc.Graph(id="plot-volcano", figure=fig),
        html.P("Sort or filter any column; type opening under status to see only the regions that open."),
        table("regions-table", shown, page_size=15),
    )


def interval_distance(start, end, position):
    # distance from a BED interval to a 0-based TSS; same rule as bin/annotate_tss.py
    if position < start:
        return start - position
    if position >= end:
        return position - end + 1
    return 0


def gene_section(df, test_data=False):
    # Q6: does a region open within 50 kb of each named gene's own TSS?
    # measured from the gene's TSS, not the region's nearest gene --> a closer lncRNA/antisense TSS can't hide it
    rows = []
    for gene, (chrom, tss, strand) in TSS.items():
        near = df[df["chrom"] == chrom].copy() if not df.empty else df
        if not near.empty:
            near["distance"] = [interval_distance(s, e, tss) for s, e in zip(near["start"], near["end"])]
            near = near[near["distance"] <= WINDOW_BP]
        opened = near[near["status"] == "opening"].sort_values("padj") if not near.empty else near
        # stored 0-based to compare against BED intervals; shown 1-based so the
        # position matches the GTF and the Confluence results page
        row = {"gene": gene, "TSS": f"{chrom}:{tss + 1} ({strand})"}
        if not opened.empty:
            best = opened.iloc[0]
            row.update({"opens within 50 kb?": "yes", "regions that open": len(opened),
                        "best region": f"{best.region_id} {best.chrom}:{best.start}-{best.end}",
                        "distance to TSS": int(best.distance), "log2 fold change": sig(best.log2_fold_change),
                        "padj": sig(best.padj)})
        else:
            row.update({"opens within 50 kb?": "no", "regions that open": 0,
                        "best region": (f"{len(near)} tested region(s) within 50 kb, none open" if len(near)
                                        else "no tested region within 50 kb"),
                        "distance to TSS": None, "log2 fold change": None, "padj": None})
        rows.append(row)
    shown = pd.DataFrame(rows)
    shown["distance to TSS"] = shown["distance to TSS"].astype("Int64")   # whole bp, blank when none
    return section(
        "Named genes: does a region open within 50 kb?",
        table("genes-table", shown),
        note("TSS positions are 1-based, the same as the GTF. Distance is measured from each gene's own TSS "
             "(GENCODE; minus-strand genes from their end coordinate), with the same rule as "
             "bin/annotate_tss.py. A region counts for a gene even when another gene's TSS is closer to it. "
             "GAPDH is the control and should be no."),
        # smoke runs use a small test genome with shifted coordinates --> real TSS positions don't land on it
        note("Test data: this run's small test genome uses different coordinates from GENCODE, so the TSS "
             "positions above do not land on it; this table only means something for full-data runs.") if test_data else None,
    )


def pca_section(run_id):
    # Q4: do samples separate by condition?
    df = query(
        "SELECT p.sample_id AS sample, s.condition, s.replicate, p.pc1, p.pc2 "
        "FROM atac_pca AS p JOIN samples AS s USING (run_id, sample_id) WHERE p.run_id = ?",
        (run_id,),
    )
    if df.empty:
        return section("Samples by condition (PCA)", html.P("No PCA for this run."))
    var = query("SELECT component, explained_variance_ratio FROM atac_pca_variance WHERE run_id = ?", (run_id,))
    pct = {c.upper(): 100 * v for c, v in zip(var["component"], var["explained_variance_ratio"])}
    df["replicate"] = df["replicate"].astype(str)   # symbol per replicate, not a colour scale
    fig = px.scatter(df, x="pc1", y="pc2", color="condition", symbol="replicate", text="sample",
                     title=f"PCA of the {len(df)} samples")
    fig.update_traces(textposition="top center", marker={"size": 12})
    fig.update_xaxes(title=f"PC1 ({pct['PC1']:.1f}% of variance)" if "PC1" in pct else "PC1")
    fig.update_yaxes(title=f"PC2 ({pct['PC2']:.1f}% of variance)" if "PC2" in pct else "PC2")
    return section(
        "Samples by condition (PCA)",
        dcc.Graph(id="plot-pca", figure=fig),
        note("PC1 separates the conditions; PC2 separates the third replicate of each condition from the first two, "
             "as a batch would."),
    )


def tss_section(run_id, order):
    # Q5: accessibility around TSSs in each sample
    df = query(
        "SELECT sample_id AS sample, distance_bp, mean_cpm FROM atac_tss_profile "
        "WHERE run_id = ? ORDER BY sample_id, distance_bp",
        (run_id,),
    )
    if df.empty:
        return section("Accessibility around TSSs", html.P("No TSS profile for this run."))
    fig = px.line(df, x="distance_bp", y="mean_cpm", color="sample", category_orders={"sample": order},
                  title="Accessibility around transcription start sites")
    fig.update_xaxes(title="distance from TSS (bp)")
    fig.update_yaxes(title="signal (CPM)")
    return section(
        "Accessibility around TSSs",
        dcc.Graph(id="plot-tss", figure=fig),
        html.P("Each sample's TSS enrichment is in the Library QC table."),
    )


def motif_section(run_id):
    # Q7: which motif do the regions that open share? SEA table, lowest log E-value first
    df = query(
        'SELECT "rank", motif_name, motif_id, consensus, tp_pct AS "% opened regions", '
        '       fp_pct AS "% background regions", log_evalue AS "log E-value" '
        "FROM atac_motifs WHERE run_id = ? ORDER BY log_evalue",
        (run_id,),
    )
    if df.empty:
        return section("Motifs in the regions that open",
                       html.P("No motif table: SEA runs only with at least 10 opened and 10 unchanged regions."))
    top = df.iloc[0]
    for col in ["% opened regions", "% background regions", "log E-value"]:
        df[col] = df[col].apply(sig)
    return section(
        "Motifs in the regions that open",
        html.P(f"Top motif: {top.motif_name} ({top.motif_id}), log E-value {top['log E-value']:.1f}."),
        table("motif-table", df, page_size=15),
        note("Ranked by SEA's log E-value; the order of close motifs can change between runs, so read ranks loosely."),
    )


def files_section(run_id):
    # where the run's files are; MultiQC + fastp reports first
    df = query("SELECT result_type AS type, sample_id AS sample, s3_path AS path FROM results WHERE run_id = ? "
               "ORDER BY path LIKE '%multiqc%' DESC, type = 'fastp_report' DESC, path", (run_id,))
    if df.empty:
        return section("Output files", html.P("No files listed for this run."))
    return section("Output files", table("files-table", df, page_size=10))


def variant_section(run_id):
    # variant-call runs: counts by type + filter, then every variant (full page is its own ticket)
    if not has_table("variants"):
        return section("Variants", html.P("This database has no variants table."))
    df = query("SELECT chrom, pos, ref, alt, qual, filter, var_type AS type FROM variants WHERE run_id = ? "
               "ORDER BY chrom, pos", (run_id,))
    if df.empty:
        return section("Variants", html.P("No variants loaded for this run."))
    counts = df.groupby(["type", "filter"], dropna=False).size().reset_index(name="variants")
    return section("Variants", table("variant-counts", counts), table("variants-table", df, page_size=15))


def results_layout(run_id):
    # one run: info, then one section per question in request section 5
    r, info = run_info(run_id)
    parts = [dcc.Link("← all runs", href="/results"), info]
    if r is None:
        return html.Div(style=PAGE_STYLE, children=parts)
    if r.status != "SUCCEEDED":
        message = ("No results: this run failed." if r.status == "FAILED"
                   else f"No results yet: this run is {r.status}. The run list updates by itself.")
        parts.append(html.P(message))
    elif r.pipeline != "atac-seq":
        parts.append(variant_section(run_id))
    elif not has_table("atac_sample_qc"):
        parts.append(html.P("This database has no ATAC results tables; build it from platform/db/schema.sql "
                            "and load the run with platform/db/load_run.py."))
    elif samples(run_id).empty:
        parts.append(html.P("This run finished, but its results are not loaded into the database yet "
                            "(platform/db/load_run.py loads them from the run's output folder)."))
    else:
        order = samples(run_id)["sample"].tolist()
        df = regions(run_id)
        parts += [
            qc_section(run_id, order),
            fragment_section(run_id, order),
            regions_section(df),
            pca_section(run_id),
            tss_section(run_id, order),
            gene_section(df, is_test_data(run_id, r.s3_input_path)),
            motif_section(run_id),
            files_section(run_id),
        ]
    return html.Div(style=PAGE_STYLE, children=parts)


def layout(run=None, **_):
    # dash pages passes ?run=<id> as an argument --> results for that run; no run --> run history
    if run and str(run).isdigit():
        return results_layout(int(run))
    return history_layout()
