"""ATAC-50: the S3 page.

Browse the platform bucket, upload a samplesheet with its FASTQ files, and
download results. Folder navigation uses a ?prefix= query parameter, so every
folder is an ordinary link: no navigation state to keep in sync.

Downloads use presigned URLs generated when the listing renders, so the bucket
stays private and no credentials reach the browser.
"""

import base64
import os
from datetime import timezone
from urllib.parse import urlencode

import boto3
from botocore.exceptions import BotoCoreError, ClientError

import dash
from datetime import datetime, timezone

from dash import Input, Output, State, callback, dcc, html

BUCKET = os.environ.get("ATAC_BUCKET", "atac-platform-husky")
REGION = os.environ.get("AWS_REGION", "us-east-2")
PAGE_PATH = "/s3"

# dcc.Upload base64-encodes the file in the browser, so a very large file
# exhausts memory before it reaches S3. Fine for a samplesheet and the smoke
# FASTQs; the full 2.7 GB dataset is copied with the AWS CLI instead.
MAX_UPLOAD_BYTES = 256 * 1024 * 1024
DOWNLOAD_TTL_SECONDS = 3600

# Uploads never land in the folder being browsed: a samplesheet dropped
# while looking at data/ would overwrite the real one. Every upload goes
# under here instead, so nothing can touch data/, runs/ or results/.
UPLOAD_PREFIX = "uploads/"

s3 = boto3.client("s3", region_name=REGION)

dash.register_page(__name__, path=PAGE_PATH, name="Files")


def normalise(prefix):
    prefix = (prefix or "").lstrip("/")
    if prefix and not prefix.endswith("/"):
        prefix += "/"
    return prefix


def human_size(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024


def page_url(prefix):
    return PAGE_PATH if not prefix else f"{PAGE_PATH}?{urlencode({'prefix': prefix})}"


def list_prefix(prefix):
    """Folders and files directly under prefix.

    Delimiter='/' makes S3 collapse deeper keys into CommonPrefixes, which is
    what gives the illusion of folders. The paginator matters: without it only
    the first 1000 keys come back, and runs/ will pass that.
    """
    folders, files = [], []
    paginator = s3.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=BUCKET, Prefix=prefix, Delimiter="/"):
        for cp in page.get("CommonPrefixes", []):
            folders.append(cp["Prefix"])
        for obj in page.get("Contents", []):
            if obj["Key"] == prefix:
                continue
            files.append(obj)
    folders.sort()
    files.sort(key=lambda o: o["Key"])
    return folders, files


def presigned_url(key):
    return s3.generate_presigned_url(
        "get_object",
        Params={"Bucket": BUCKET, "Key": key},
        ExpiresIn=DOWNLOAD_TTL_SECONDS,
    )


def breadcrumb(prefix):
    crumbs = [dcc.Link(BUCKET, href=page_url(""))]
    running = ""
    for part in [p for p in prefix.split("/") if p]:
        running += part + "/"
        crumbs.append(html.Span(" / "))
        crumbs.append(dcc.Link(part, href=page_url(running)))
    return html.Div(crumbs, style={"margin": "0.5rem 0 1rem", "fontSize": "1.05rem"})


def listing(prefix):
    try:
        folders, files = list_prefix(prefix)
    except (ClientError, BotoCoreError) as exc:
        return html.Div(f"Could not read s3://{BUCKET}/{prefix} - {exc}",
                        style={"color": "#b91c1c"})

    rows = []

    if prefix:
        parent = "/".join(prefix.rstrip("/").split("/")[:-1])
        parent = normalise(parent) if parent else ""
        rows.append(html.Tr([html.Td(dcc.Link("..", href=page_url(parent))),
                             html.Td(""), html.Td(""), html.Td("")]))

    for folder in folders:
        name = folder[len(prefix):].rstrip("/")
        rows.append(html.Tr([
            html.Td(dcc.Link(f"{name}/", href=page_url(folder))),
            html.Td("folder"), html.Td(""), html.Td(""),
        ]))

    for obj in files:
        rows.append(html.Tr([
            html.Td(obj["Key"][len(prefix):]),
            html.Td("file"),
            html.Td(human_size(obj["Size"]), style={"textAlign": "right"}),
            html.Td(html.A("download", href=presigned_url(obj["Key"]), target="_blank"),
                    style={"paddingLeft": "1.5rem"}),
        ]))

    if not rows:
        return html.Div("This folder is empty.", style={"color": "#6b7280"})

    header = html.Tr([
        html.Th("Name", style={"textAlign": "left"}),
        html.Th("Type", style={"textAlign": "left"}),
        html.Th("Size", style={"textAlign": "right"}),
        html.Th(""),
    ])

    return html.Div([
        html.Table([html.Thead(header), html.Tbody(rows)],
                   style={"width": "100%", "borderCollapse": "collapse"}),
        html.Div(f"{len(folders)} folder(s), {len(files)} file(s)",
                 style={"color": "#6b7280", "fontSize": "0.9rem", "marginTop": "0.5rem"}),
    ])


def layout(prefix="", **_):
    prefix = normalise(prefix)
    return html.Div(
        [
            html.H2("Files"),
            html.P("Browse the platform's S3 bucket, upload a samplesheet with "
                   "its FASTQ files, and download a run's results.",
                   style={"color": "#4b5563"}),
            dcc.Store(id="s3-prefix", data=prefix),
            breadcrumb(prefix),
            dcc.Upload(
                id="s3-upload",
                multiple=True,
                children=html.Div([
                    "Drag files here, or ",
                    html.A("choose files", style={"textDecoration": "underline"}),
                    html.Div("They go to their own timestamped folder under uploads/, never to the folder shown above.",
                             style={"fontSize": "0.85rem", "color": "#6b7280"}),
                ]),
                style={"border": "1px dashed #9ca3af", "borderRadius": "6px",
                       "padding": "1.25rem", "textAlign": "center",
                       "marginBottom": "0.75rem"},
            ),
            dcc.Loading(html.Div(id="s3-upload-status")),
            html.Div(listing(prefix), id="s3-listing"),
        ],
        style={"maxWidth": "900px", "margin": "0 auto", "padding": "1rem"},
    )


@callback(
    Output("s3-upload-status", "children"),
    Output("s3-listing", "children"),
    Input("s3-upload", "contents"),
    State("s3-upload", "filename"),
    State("s3-prefix", "data"),
    prevent_initial_call=True,
)
def upload_files(contents, filenames, prefix):
    if not contents:
        raise dash.exceptions.PreventUpdate

    prefix = normalise(prefix)
    # One timestamped folder per upload, so files that arrive together
    # stay together and a samplesheet's relative paths still resolve,
    # and two uploads of the same name cannot collide.
    destination = UPLOAD_PREFIX + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "/"
    uploaded, failed = [], []

    for content, filename in zip(contents, filenames):
        try:
            _, payload = content.split(",", 1)
            body = base64.b64decode(payload)
            if len(body) > MAX_UPLOAD_BYTES:
                failed.append(f"{filename}: {human_size(len(body))} is over the "
                              f"{human_size(MAX_UPLOAD_BYTES)} browser upload limit")
                continue
            s3.put_object(Bucket=BUCKET, Key=destination + os.path.basename(filename), Body=body)
            uploaded.append(f"{filename} ({human_size(len(body))})")
        except (ClientError, BotoCoreError, ValueError) as exc:
            failed.append(f"{filename}: {exc}")

    messages = []
    if uploaded:
        messages.append(html.Div(
            f"Uploaded to s3://{BUCKET}/{destination}: " + ", ".join(uploaded),
            style={"color": "#15803d", "marginBottom": "0.5rem"}))
        messages.append(dcc.Link("Open the uploads folder",
                                 href=f"{PAGE_PATH}?prefix={destination}"))
    for message in failed:
        messages.append(html.Div(message, style={"color": "#b91c1c"}))

    return messages, listing(prefix)
