"""Report writers shared by the outlier workflows.

Mirrors prepare's report: a dict of numbers already counted during the run,
written as JSON plus a self-contained page. No external assets -- these open
from a results directory on a machine with no network.
"""
from pathlib import Path

from msgspec import json

from ..utils.core import logv

# A losing contig at least this fraction of the winner's length is a paralog
# alternative rather than noise: it competed over comparable extent and lost on
# sequence, not on being a fragment.
PARALOG_LENGTH_RATIO = 0.8

# Two contigs at least this identical over the columns they share are alleles
# of one locus, not separate genes. Matches reads_resolve's MERGE_MISMATCH_RATE
# so the report calls "same sequence" what the pipeline itself would have
# merged, rather than applying a second, stricter definition.
HETEROZYGOUS_IDENTITY = 0.98

# can_merge needs >15nt of overlap before it will even compare two contigs, so
# below that an identity is measured over a handful of columns and says nothing.
# Such a pair is not a paralog signal -- it is one locus the assembler could not
# join, surfacing as competition.
MIN_COMPARABLE_OVERLAP_NT = 15


def write_json(report: dict, path: Path) -> None:
    try:
        path.write_bytes(json.format(json.encode(report), indent=1))
        logv(f"Wrote report to {path}")
    except OSError as e:
        logv(f"WARNING: could not write report to {path}: {e}", level=0)


def _table(headers, rows):
    head = "".join(f"<th>{h}</th>" for h in headers)
    body = "".join(
        "<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows
    )
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def write_html(report: dict, path: Path, title: str, sections) -> None:
    """Render ``report`` as a page. ``sections`` yields (heading, html) pairs."""
    css = (
        "body{font:14px system-ui,sans-serif;margin:2rem;max-width:64rem}"
        "h1{font-size:1.4rem}h2{font-size:1.05rem;margin-top:2rem}"
        "table{border-collapse:collapse;width:100%;margin:.5rem 0}"
        "th,td{border-bottom:1px solid #ddd;padding:.35rem .6rem;text-align:right}"
        "th:first-child,td:first-child{text-align:left}"
        "th{background:#f6f6f6;font-weight:600}"
        "dl{display:grid;grid-template-columns:auto 1fr;gap:.2rem 1rem;margin:.5rem 0}"
        "dt{color:#555}dd{margin:0;font-variant-numeric:tabular-nums}"
    )
    parts = [f"<style>{css}</style><h1>{title}</h1>"]
    for heading, html in sections:
        parts.append(f"<h2>{heading}</h2>{html}")
    try:
        path.write_text("".join(parts))
        logv(f"Wrote report to {path}")
    except OSError as e:
        logv(f"WARNING: could not write report to {path}: {e}", level=0)


def summary_list(pairs):
    """Render (label, value) pairs as a definition list.

    Keys arrive as the field names the JSON uses; underscores read badly to
    someone who just wants to know whether their data is sound, so soften them
    for the page while the JSON keeps the machine-readable form.
    """
    items = "".join(
        f"<dt>{str(k).replace('_', ' ')}</dt><dd>{v:,}</dd>" if isinstance(v, int)
        else f"<dt>{str(k).replace('_', ' ')}</dt><dd>{v}</dd>"
        for k, v in pairs
    )
    return f"<dl>{items}</dl>"


def table(headers, rows):
    return _table(headers, rows)
