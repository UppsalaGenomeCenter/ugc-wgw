"""`ugc-wgw report`: a self-contained HTML summary of a project's runs (technical metrics, not analysis results).

Sources: the state DB (runs, events), each attempt's run_manifest.json and accounting.json (SLURM accounting,
usage.py), and miniwdl's workflow.log.json, whose NOTICE lines pair `task setup` with `done` / `done (cached)`
per task logger and carry the `runtime.cpu adjusted to host limit` warnings. No external assets: inline CSS,
inline SVG, a few lines of inline JavaScript for sortable tables. See docs/guide/07-results.md ("Run report").
"""
from __future__ import annotations

import html
import json
import re
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from . import page_style
from .config import Config
from .db import DB, RunRecord
from .layout import run_files
from .manifest import CodeInfo
from .stages import mode_stages
from .util import parse_utc, read_json, utc_now
from . import usage as usage_mod
from .resources import Effective, GpuChoice, read_engine_cfg
from .usage import Prices
from .wdllog import TaskStat, parse_workflow_log  # noqa: F401  (re-exported for the tests)

STATUS_COLOR = {"success": "#2e7d32", "failed": "#c62828", "cancelled": "#ef6c00",
                "running": "#1565c0", "submitted": "#5c6bc0", "pending": "#9e9e9e"}


# ---- data ----------------------------------------------------------------------

@dataclass
class RunReport:
    run: RunRecord
    tasks: list[TaskStat] = field(default_factory=list)
    ignored_keys: Counter = field(default_factory=Counter)
    manifest: dict[str, object] = field(default_factory=dict)
    out_bytes: int | None = None
    usage: usage_mod.AttemptUsage | None = None

    @property
    def duration(self) -> float | None:
        if not self.run.started_at or not self.run.finished_at:
            return None
        return (parse_utc(self.run.finished_at) - parse_utc(self.run.started_at)).total_seconds()


def collect(cfg: Config, db: DB, *, mode: str | None, cohort: str | None, ugc_wgw_version: str | None,
            sizes: bool = False, inv: dict[str, Effective] | None = None, gpu: GpuChoice | None = None) -> list[RunReport]:
    members: set[str] | None = None
    if cohort:
        c = db.get_cohort(cohort)
        members = set(c.members) if c else set()
    if inv is None or gpu is None:
        inv, gpu, _ = usage_mod.inventory(cfg)
    cohorts = {c.cohort_id: list(c.members) for c in db.list_cohorts()}
    out: list[RunReport] = []
    for run in db.all_runs(ugc_wgw_version):
        if mode and run.mode != mode:
            continue
        if cohort and not (run.cohort_id == cohort or run.subject_id == cohort or run.subject_id in (members or set())):
            continue
        rr = RunReport(run)
        files = run_files(run.run_path)
        rr.tasks, rr.ignored_keys = parse_workflow_log(files.workflow_log_json)
        if files.manifest.exists():
            try:
                doc = read_json(files.manifest)
                rr.manifest = doc if isinstance(doc, dict) else {}
            except (OSError, ValueError):
                rr.manifest = {}
        rr.usage = usage_mod.attempt_usage(cfg, run, inv=inv, gpu=gpu, sizes=sizes,
                                           members=cohorts.get(run.subject_id) if run.subject_type == "cohort" else None)
        if sizes:
            rr.out_bytes = rr.usage.usage.out_bytes
        out.append(rr)
    return out


# ---- formatting helpers ----------------------------------------------------------

def _esc(v: object) -> str:
    return html.escape("" if v is None else str(v))


def _dur(seconds: float | None) -> str:
    if seconds is None:
        return "–"
    s = int(round(seconds))
    if s < 60:
        return f"{s}s"
    if s < 3600:
        return f"{s // 60}m {s % 60:02d}s"
    return f"{s // 3600}h {(s % 3600) // 60:02d}m"


def _bytes(n: int | None) -> str:
    if n is None:
        return "–"
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024  # type: ignore[assignment]
    return str(n)


def _ids(ids: list[object]) -> str:
    if not ids:
        return ""
    shown = ", ".join(str(i) for i in ids[:4])
    return shown if len(ids) <= 4 else f"{len(ids)}: {shown}, …"


def _epoch(ts: str | None) -> float | None:
    return parse_utc(ts).timestamp() if ts else None


def _stats(values: list[float]) -> tuple[str, str, str, str]:
    if not values:
        return ("–", "–", "–", "–")
    return (_dur(statistics.median(values)), _dur(statistics.fmean(values)), _dur(max(values)), _dur(sum(values)))


_TAG = re.compile(r"<[^>]+>")
_NUM_CELL = re.compile(r"^[-+]?\d[\d,]*(\.\d+)?(e[-+]?\d+)?\s*(%|x|bp|B|[kMGT]i?(b|B|bp))?(\s*/\s*[-+]?\d[\d,]*(\.\d+)?\s*(%|x|bp|B|[kMGT]i?(b|B|bp))?)*(\s*\(.*\))?$"
                       r"|^(\d+d ?)?(\d+h ?)?(\d+m ?)?(\d+(\.\d+)?s)?$")
_EMPTY_CELLS = {"", "–", "-", "NA"}


def _cell_text(cell: object) -> str:
    return html.unescape(_TAG.sub("", cell)).strip() if isinstance(cell, Raw) else ("" if cell is None else str(cell).strip())


def _number_columns(rows: list[list[object]]) -> set[int]:
    """The columns whose cells are numbers as the pages write them ("3,971,501", "2.0 Mb", "99.93%", "17m 27s",
    "31.6 / 31.2"): at least four in five of the cells that hold anything. They are right-aligned (class num); the
    page script reads the same forms when it sorts."""
    seen: dict[int, list[int]] = {}
    for r in rows:
        for i, c in enumerate(r):
            text = _cell_text(c)
            if text in _EMPTY_CELLS:
                continue
            n = seen.setdefault(i, [0, 0])
            n[0] += 1
            n[1] += 1 if _NUM_CELL.match(text) else 0
    return {i for i, (n, k) in seen.items() if k * 5 >= n * 4}


def _table(headers: list[str], rows: list[list[object]], cls: str = "sortable", *, row_status: list[str] | None = None) -> str:
    """A table. `row_status` gives a row its QC status ("warn", "fail"; anything else: none), drawn as an edge on
    its first cell."""
    num = _number_columns(rows)
    num_attr = ' class="num"'
    th = "".join(f"<th{num_attr if i in num else ''}>{_esc(h)}</th>" for i, h in enumerate(headers))
    body = []
    for j, r in enumerate(rows):
        status = row_status[j] if row_status and j < len(row_status) and row_status[j] in ("warn", "fail") else ""
        row_attr = f' data-status="{status}"' if status else ""
        body.append(f"<tr{row_attr}>" + "".join(f"<td{num_attr if i in num else ''}>{c if isinstance(c, Raw) else _esc(c)}</td>" for i, c in enumerate(r)) + "</tr>")
    # in a box of its own that scrolls sideways: a table wider than the page does not push the page wider
    return f'<div class="wrap"><table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'


class Raw(str):
    """A cell whose HTML is already escaped/built."""


BIG_TABLE_FROM = 100   # rows from which big_table() collapses a table and adds a filter box


def big_table(headers: list[str], rows: list[list[object]], *, what: str, open_below: int = BIG_TABLE_FROM,
              row_status: list[str] | None = None) -> str:
    """A sortable table that stays inline below `open_below` rows and otherwise folds into <details> with a
    type-to-filter box (JS: rows whose text does not contain the typed text are hidden). `what` names the rows
    in the summary line ("800 members (400 with a QC warning)")."""
    table = _table(headers, rows, row_status=row_status)
    if len(rows) < open_below:
        return table
    return (f"<details><summary>{_esc(what)}: click to open; sortable, type to filter</summary>"
            f'<input class="filter" type="search" placeholder="filter rows (id, stage, status, flag...)" aria-label="filter rows">'
            f'{table}</details>')


def _nice_tick(span: float) -> float:
    for step in (60, 300, 900, 1800, 3600, 7200, 21600, 43200, 86400, 172800, 604800):
        if span / step <= 12:
            return float(step)
    return 604800.0


def _time_axis(t0: float, t1: float, x0: float, width: float, y: float) -> str:
    span = max(1.0, t1 - t0)
    step = _nice_tick(span)
    parts = []
    t = t0 - (t0 % step) + step
    while t <= t1:
        x = x0 + (t - t0) / span * width
        label = _dur(t - t0)
        parts.append(f'<line x1="{x:.1f}" y1="0" x2="{x:.1f}" y2="{y:.1f}" stroke="#ddd"/>'
                     f'<text x="{x:.1f}" y="{y + 12:.1f}" font-size="10" text-anchor="middle">+{label}</text>')
        t += step
    return "".join(parts)


# ---- charts --------------------------------------------------------------------------

TIMELINE_ROWS = 200   # one row per run up to here; lanes per stage above


def _step_series(iv: list[tuple[float, float]], t0: float, t1: float) -> tuple[list[tuple[float, int]], int]:
    """Count in flight over time from (start, end) intervals: a step series and its peak."""
    events: list[tuple[float, int]] = []
    for s, e in iv:
        events.append((s, 1))
        events.append((e, -1))
    events.sort(key=lambda e: (e[0], -e[1]))
    pts, level, peak = [(t0, 0)], 0, 0
    for t, d in events:
        pts.append((t, level))
        level += d
        peak = max(peak, level)
        pts.append((t, level))
    pts.append((t1, level))
    return pts, peak


def _per_pixel(pts: list[tuple[float, int]], t0: float, span: float, width: float) -> list[tuple[float, int]]:
    """Keep at most the first, lowest, highest and last point of every pixel column: the drawn shape is the same
    and 160,000 points (the tasks of a run of several hundred samples) become about 3,000."""
    out: list[tuple[float, int]] = []
    col: list[tuple[float, int]] = []
    cur = None
    for t, v in pts:
        c = int((t - t0) / span * width)
        if c != cur and col:
            lo, hi = min(col, key=lambda p: p[1]), max(col, key=lambda p: p[1])
            keep = [col[0]] + sorted({lo, hi}, key=lambda p: p[0]) + [col[-1]]
            out.extend(k for i, k in enumerate(keep) if i == 0 or k != keep[i - 1])
            col = []
        cur = c
        col.append((t, v))
    if col:
        lo, hi = min(col, key=lambda p: p[1]), max(col, key=lambda p: p[1])
        keep = [col[0]] + sorted({lo, hi}, key=lambda p: p[0]) + [col[-1]]
        out.extend(k for i, k in enumerate(keep) if i == 0 or k != keep[i - 1])
    return out


def lanes_svg(rows: list[RunReport], now: str) -> str:
    """The timeline above TIMELINE_ROWS runs: one lane per stage with the runs in flight over time as a filled
    step area (peak labelled), failures and cancellations as red and grey ticks at their start."""
    t0 = min(_epoch(r.run.started_at) or 0 for r in rows)
    t1 = max((_epoch(r.run.finished_at or now) or 0) for r in rows)
    span = max(1.0, t1 - t0)
    label_w, width, lane_h, gap = 260, 700, 56, 10
    stages: dict[str, list[RunReport]] = {}
    for r in rows:
        stages.setdefault(r.run.stage, []).append(r)
    order = sorted(stages, key=lambda s: min(_epoch(r.run.started_at) or 0 for r in stages[s]))
    height = len(order) * (lane_h + gap) + 24
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{label_w + width + 10}" height="{height}" font-family="sans-serif">',
             _time_axis(t0, t1, label_w, width, len(order) * (lane_h + gap))]
    for i, stage in enumerate(order):
        y0 = i * (lane_h + gap)
        rs = stages[stage]
        iv = [(_epoch(r.run.started_at) or t0, _epoch(r.run.finished_at or now) or t0) for r in rs]
        pts, peak = _step_series(iv, t0, t1)
        pts = _per_pixel(pts, t0, span, width)
        base = y0 + lane_h - 2
        coords = [f"{label_w:.1f},{base:.1f}"] + [f"{label_w + (t - t0) / span * width:.1f},{base - v / max(peak, 1) * (lane_h - 14):.1f}" for t, v in pts] + [f"{label_w + width:.1f},{base:.1f}"]
        n_ok = sum(1 for r in rs if r.run.status == "success")
        n_bad = sum(1 for r in rs if r.run.status in ("failed", "cancelled"))
        first, last = min(s for s, _ in iv), max(e for _, e in iv)
        parts.append(f'<text x="{label_w - 6}" y="{y0 + 12}" font-size="10" text-anchor="end">{_esc(stage)}</text>'
                     f'<text x="{label_w - 6}" y="{y0 + 25}" font-size="9" text-anchor="end" fill="#888">{len(rs)} runs, {n_ok} ok, {n_bad} failed/cancelled</text>'
                     f'<text x="{label_w - 6}" y="{y0 + 38}" font-size="9" text-anchor="end" fill="#888">peak {peak} in flight, {_dur(last - first)}</text>'
                     f'<polygon points="{" ".join(coords)}" fill="{STATUS_COLOR["running"]}" fill-opacity="0.35" stroke="{STATUS_COLOR["running"]}" stroke-width="1">'
                     f'<title>{_esc(stage)}: runs in flight over time (peak {peak})</title></polygon>')
        for r in rs:
            if r.run.status in ("failed", "cancelled"):
                x = label_w + ((_epoch(r.run.started_at) or t0) - t0) / span * width
                parts.append(f'<line x1="{x:.1f}" y1="{y0 + 2}" x2="{x:.1f}" y2="{y0 + 12}" stroke="{STATUS_COLOR.get(r.run.status, "#999")}" stroke-width="1.5">'
                             f'<title>{_esc(r.run.subject_id)} / {_esc(stage)} #{r.run.attempt}: {_esc(r.run.status)}, {_dur(r.duration)}, {_esc(r.run.started_at)}</title></line>')
    parts.append("</svg>")
    return "".join(parts)


def timeline_svg(reports: list[RunReport]) -> str:
    rows = [r for r in reports if r.run.started_at]
    if not rows:
        return "<p>No started runs.</p>"
    now = utc_now()
    if len(rows) > TIMELINE_ROWS:
        return lanes_svg(rows, now)
    rows.sort(key=lambda r: (r.run.started_at or ""))
    t0 = min(_epoch(r.run.started_at) or 0 for r in rows)
    t1 = max((_epoch(r.run.finished_at or now) or 0) for r in rows)
    span = max(1.0, t1 - t0)
    label_w, width, row_h = 260, 700, 14
    height = len(rows) * row_h + 24
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{label_w + width + 10}" height="{height}" '
             f'font-family="sans-serif">', _time_axis(t0, t1, label_w, width, len(rows) * row_h)]
    for i, r in enumerate(rows):
        y = i * row_h
        s = _epoch(r.run.started_at) or t0
        e = _epoch(r.run.finished_at or now) or s
        x = label_w + (s - t0) / span * width
        w = max(2.0, (e - s) / span * width)
        color = STATUS_COLOR.get(r.run.status, "#999")
        label = f"{r.run.subject_id} / {r.run.stage} #{r.run.attempt}"
        title = f"{label}: {r.run.status}, {_dur(r.duration)}, {r.run.started_at} → {r.run.finished_at or 'running'}"
        parts.append(f'<text x="{label_w - 6}" y="{y + 11}" font-size="10" text-anchor="end">{_esc(label)}</text>'
                     f'<rect x="{x:.1f}" y="{y + 2}" width="{w:.1f}" height="{row_h - 4}" fill="{color}"><title>{_esc(title)}</title></rect>')
    parts.append("</svg>")
    return "".join(parts)


def concurrency_svg(reports: list[RunReport]) -> str:
    """Runs and tasks in flight over time (step charts)."""
    now = utc_now()
    run_iv = [(_epoch(r.run.started_at), _epoch(r.run.finished_at or now)) for r in reports if r.run.started_at]
    task_iv = [(t.start, t.end if t.end is not None else (_epoch(now) or t.start)) for r in reports for t in r.tasks]
    if not run_iv:
        return "<p>No started runs.</p>"
    t0 = min(s for s, _ in run_iv if s is not None)
    t1 = max(e for _, e in run_iv if e is not None)
    span = max(1.0, t1 - t0)
    label_w, width, height = 40, 920, 120

    def series(iv: list[tuple[float | None, float | None]], color: str) -> tuple[str, int]:
        pts, peak = _step_series([(s, e) for s, e in iv if s is not None and e is not None], t0, t1)
        return (_per_pixel(pts, t0, span, width), color), peak  # type: ignore[return-value]

    (run_pts, _), run_peak = series(run_iv, STATUS_COLOR["running"])
    (task_pts, _), task_peak = series(task_iv, "#8e24aa")
    peak = max(1, run_peak, task_peak)

    def poly(pts: list[tuple[float, int]], color: str) -> str:
        coords = " ".join(f"{label_w + (t - t0) / span * width:.1f},{height - v / peak * (height - 20):.1f}" for t, v in pts)
        return f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="1.5"/>'

    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{label_w + width + 10}" height="{height + 16}" font-family="sans-serif">'
            f'{_time_axis(t0, t1, label_w, width, height)}'
            f'<text x="2" y="12" font-size="10">{peak}</text><text x="2" y="{height}" font-size="10">0</text>'
            f'{poly(run_pts, STATUS_COLOR["running"])}{poly(task_pts, "#8e24aa")}'
            f'<text x="{label_w + 8}" y="12" font-size="10" fill="{STATUS_COLOR["running"]}">runs in flight (peak {run_peak})</text>'
            f'<text x="{label_w + 180}" y="12" font-size="10" fill="#8e24aa">tasks in flight (peak {task_peak})</text></svg>')


def bars_svg(items: list[tuple[str, float, str]], fmt=None) -> str:
    """Horizontal bars: (label, value, note); values are seconds unless `fmt` says otherwise."""
    fmt = fmt or _dur
    if not items:
        return "<p>No finished tasks.</p>"
    top = max(v for _, v, _ in items) or 1.0
    label_w, width, row_h = 260, 600, 16
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{label_w + width + 120}" height="{len(items) * row_h + 4}" font-family="sans-serif">']
    for i, (label, v, note) in enumerate(items):
        y = i * row_h
        w = v / top * width
        parts.append(f'<text x="{label_w - 6}" y="{y + 12}" font-size="10" text-anchor="end">{_esc(label)}</text>'
                     f'<rect x="{label_w}" y="{y + 2}" width="{w:.1f}" height="{row_h - 4}" fill="#607d8b"/>'
                     f'<text x="{label_w + w + 4:.1f}" y="{y + 12}" font-size="10">{_esc(fmt(v))} {_esc(note)}</text>')
    parts.append("</svg>")
    return "".join(parts)


def progress_svg(events: list[dict[str, object]]) -> str:
    """done/total over time from submit.progress events."""
    pts = []
    for e in events:
        if e["event"] != "submit.progress":
            continue
        d = e["detail"]
        if isinstance(d, dict) and d.get("total"):
            pts.append((_epoch(str(e["ts"])) or 0.0, 100.0 * float(d["done"]) / float(d["total"]), d.get("eta_seconds")))
    if len(pts) < 2:
        return "<p>No progress samples (the driver emits submit.progress while it runs).</p>"
    t0, t1 = pts[0][0], pts[-1][0]
    span = max(1.0, t1 - t0)
    label_w, width, height = 40, 920, 120
    coords = " ".join(f"{label_w + (t - t0) / span * width:.1f},{height - v / 100.0 * (height - 20):.1f}" for t, v, _ in pts)
    last = pts[-1]
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{label_w + width + 10}" height="{height + 16}" font-family="sans-serif">'
            f'{_time_axis(t0, t1, label_w, width, height)}'
            f'<text x="2" y="12" font-size="10">100%</text><text x="2" y="{height}" font-size="10">0%</text>'
            f'<polyline points="{coords}" fill="none" stroke="#2e7d32" stroke-width="1.5"/>'
            f'<text x="{label_w + 8}" y="12" font-size="10" fill="#2e7d32">done, last {last[1]:.0f}% (eta then {_dur(last[2]) if last[2] is not None else "–"})</text></svg>')


# ---- the page --------------------------------------------------------------------------

QUEUE_WAIT_NOTE = 3600.0   # a task whose jobs wait this long in the queue at the median is named under "Needs attention"

# the stylesheet, the script and the theme switch are shared with the summary pages
CSS, JS = page_style.CSS, page_style.JS


def _dict_table(rows: list[dict[str, object]]) -> str:
    if not rows:
        return "<p>None.</p>"
    cols: list[str] = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    return _table(cols, [[r.get(c, "") for c in cols] for r in rows])


def _dict_big_table(rows: list[dict[str, object]], *, what: str) -> str:
    """_dict_table with big_table's folding; the trailing summary rows ("mean per sample, ...") stay visible."""
    if not rows:
        return "<p>None.</p>"
    cols: list[str] = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    body = [r for r in rows if not str(r.get(cols[0], "")).startswith("mean ")]
    tail = [r for r in rows if str(r.get(cols[0], "")).startswith("mean ")]
    if len(body) < BIG_TABLE_FROM:
        return '<div class="wrap">' + _dict_table(rows) + "</div>"
    return (big_table(cols, [[r.get(c, "") for c in cols] for r in body], what=f"{len(body)} {what}")
            + (_table(cols, [[r.get(c, "") for c in cols] for r in tail], cls="") if tail else ""))


def usage_section(summary: usage_mod.Summary, prices: Prices, basis: str, *, mode: str | None, sizes: bool) -> str:
    """Cards, bars and tables of core-hours, GPU-hours, memory, queue wait, disk and cost (usage.py)."""
    t = summary.totals
    src = summary.sources
    source = f"SLURM accounting (sacct) for {src.get('sacct', 0)} of {t.attempts} attempt(s)"
    if src.get("estimate"):
        source += (f"; {src['estimate']} estimated from workflow.log wall time × requested cpu "
                   "(wall time includes the SLURM queue wait)")
    if src.get("none"):
        source += f"; {src['none']} without task logs"
    source += f"; basis: {basis} CPUs"
    source += f"; prices: {prices.describe()}" if prices.any() else "; no prices given (--price KEY=VALUE or config.json prices)"
    fmt_h, fmt_dur, fmt_bytes = usage_mod.fmt_h, usage_mod.fmt_dur, usage_mod.fmt_bytes
    cards: list[tuple[str, str]] = [
        ("core-hours allocated", fmt_h(t.core_h_alloc)), ("core-hours requested", fmt_h(t.core_h_req)),
        ("cpu-hours used", (fmt_h(t.cpu_h_used) + f" ({usage_mod.fmt_pct(t.efficiency)})") if t.core_h_with_used else "–"),
        ("gpu-hours", fmt_h(t.gpu_h)), ("memory GB-hours", fmt_h(t.mem_gb_h)),
        ("queue wait median / max", f"{fmt_dur(t.queue_median)} / {fmt_dur(t.queue_max)}" if t.queue_s else "–"),
        ("jobs", f"{t.jobs} ({t.failed_jobs} failed, {fmt_h(t.wasted_core_h)} core-h wasted)"),
    ]
    if t.out_bytes is not None:
        cards.append(("results on disk, all attempts", fmt_bytes(t.out_bytes)))
        cards.append(("results on disk, latest successful", fmt_bytes(summary.clean.out_bytes)))
    if summary.n_samples:
        pc, pr = summary.per_sample_clean, summary.per_sample_as_run
        cards.append(("per sample, clean", f"{fmt_h(pc.core_h(basis))} core-h, {fmt_h(pc.gpu_h)} gpu-h"))  # type: ignore[union-attr]
        cards.append(("per sample, as run", f"{fmt_h(pr.core_h(basis))} core-h, {fmt_h(pr.gpu_h)} gpu-h"))  # type: ignore[union-attr]
    if prices.any():
        cards.append(("estimated compute cost", prices.money(t.cost(prices, basis))))
        if summary.n_samples:
            cards.append(("cost per sample, clean", prices.money(summary.per_sample_clean.cost(prices, basis))))  # type: ignore[union-attr]
        if prices.storage_gb_month is not None and t.out_bytes is not None:
            cards.append(("storage per month, all attempts", prices.money(t.storage_per_month(prices))))
    cards_html = '<div class="cards">' + "".join(
        f'<div class="card"><span class="muted">{_esc(k)}</span><b>{_esc(v)}</b></div>' for k, v in cards) + "</div>"
    bars = [(task, u.core_h(basis), f"{u.jobs} jobs") for task, u in
            sorted(summary.by_task.items(), key=lambda kv: -kv[1].core_h(basis))[:20] if u.core_h(basis) > 0]
    notes = "".join(f"<p class='muted'>{_esc(n)}</p>" for n in summary.notes)
    return (f"<p class='muted'>{_esc(source)}</p>{cards_html}{notes}"
            f"<h3>Core-hours per task</h3><div class='wrap'>{bars_svg(bars, fmt=lambda v: f'{fmt_h(v)} core-h')}</div>"
            f"<h3>Per stage</h3><div class='wrap'>{_dict_table(usage_mod.rows_stage(summary, prices, basis, mode=mode, sizes=sizes))}</div>"
            f"<h3>Per task</h3><div class='wrap'>{_dict_table(usage_mod.rows_task(summary, prices, basis, top=20))}</div>"
            f"<h3>Per subject</h3>{_dict_big_table(usage_mod.rows_subject(summary, prices, basis, sizes=sizes), what='per-subject rows')}")


def render(cfg: Config, code: CodeInfo, reports: list[RunReport], *, ugc_wgw_version: str, mode: str | None,
           cohort: str | None, events: list[dict[str, object]], n_samples: int, n_cohorts: int,
           prices: Prices | None = None, basis: str = "allocated", sizes: bool = False,
           usage_notes: list[str] | None = None, cohort_links: list[tuple[str, str]] | None = None) -> str:
    """The run report as one page: the side list of its sections (the summary pages' layout), "Needs attention"
    first, then how the runs went. `cohort_links`: (cohort id, address) of the cohort pages that lie beside the
    report, for the side list."""
    from . import summary as pages  # noqa: PLC0415 - summary imports this module for its tables

    prices = prices or Prices()
    runs = [r.run for r in reports]
    summary = usage_mod.aggregate([r.usage for r in reports if r.usage is not None])
    summary.notes = list(usage_notes or []) + summary.notes
    by_status = Counter(r.status for r in runs)
    kinds = Counter(r.error_kind for r in runs if r.status in ("failed", "cancelled"))
    all_tasks = [t for r in reports for t in r.tasks]
    finished_tasks = [t for t in all_tasks if t.duration is not None]
    cached = sum(1 for t in all_tasks if t.cached)
    auto_retries = sum(1 for e in events if e["event"] == "run.auto_retry")
    escalations = sum(1 for e in events if e["event"] == "run.auto_retry"
                      and str((e.get("detail") or {}).get("reason", "")).startswith("escalation"))
    durations = [r.duration for r in reports if r.duration is not None]
    starts = [r.started_at for r in runs if r.started_at]
    ends = [r.finished_at for r in runs if r.finished_at]
    span = None
    if starts and ends:
        span = (parse_utc(max(ends)) - parse_utc(min(starts))).total_seconds()
    engine = next((r.manifest.get("engine") for r in reversed(reports) if r.manifest.get("engine")), {}) or {}
    hosts = sorted({r.host for r in runs if r.host})

    # stage table
    stage_rows = []
    stages = [s for s in (mode_stages(mode) if mode else sorted({r.stage for r in runs}))]
    for stage in stages:
        rs = [r for r in reports if r.run.stage == stage]
        if not rs:
            continue
        st = Counter(r.run.status for r in rs)
        subjects_done = len({r.run.subject_id for r in rs if r.run.status == "success"})
        d = [r.duration for r in rs if r.duration is not None and r.run.status == "success"]
        med, mean, mx, total = _stats(d)  # type: ignore[arg-type]
        n_tasks = sum(len(r.tasks) for r in rs)
        n_cached = sum(1 for r in rs for t in r.tasks if t.cached)
        stage_rows.append([stage, len(rs), subjects_done, st["success"], st["failed"], st["cancelled"],
                           st["running"] + st["submitted"] + st["pending"], sum(1 for r in rs if r.run.attempt > 1),
                           med, mean, mx, total, n_tasks, n_cached])

    # task table
    per_task: dict[str, list[TaskStat]] = defaultdict(list)
    for t in all_tasks:
        per_task[t.name].append(t)
    task_rows = []
    for name, ts in sorted(per_task.items(), key=lambda kv: -sum(t.duration or 0 for t in kv[1] if not t.cached)):
        d = [t.duration for t in ts if t.duration is not None and not t.cached]
        med, mean, mx, total = _stats(d)  # type: ignore[arg-type]
        adj = [t for t in ts if t.cpu_granted is not None]
        cpu = f"{adj[0].cpu_requested}→{adj[0].cpu_granted} ({len(adj)})" if adj else ""
        pol = [t for t in ts if t.policy]
        policy = f"{pol[0].policy} ({len(pol)})" if pol else ""
        task_rows.append([name, len(ts), sum(1 for t in ts if t.cached), sum(t.retries for t in ts),
                          sum(1 for t in ts if t.failed), med, mean, mx, total, cpu, policy])
    slowest = []
    for name, ts in per_task.items():
        d = [t.duration for t in ts if t.duration is not None and not t.cached]
        if d:
            slowest.append((name, statistics.median(d), f"median of {len(d)}"))
    slowest.sort(key=lambda x: -x[1])

    # runs table
    run_rows = []
    for r in sorted(reports, key=lambda r: (r.run.status not in ("failed", "cancelled"), r.run.subject_id, r.run.stage, r.run.attempt)):
        manifest_link = ""
        files = run_files(r.run.run_path)
        if files.manifest.exists():
            manifest_link = f'<a href="file://{_esc(files.manifest)}">manifest</a>'
        kind = r.run.error_kind or ""
        run_rows.append([r.run.subject_id, r.run.subject_type, r.run.stage, r.run.mode, r.run.attempt,
                         Raw(f'<span class="run-{_esc(r.run.status)}">{_esc(r.run.status)}</span>'),
                         Raw(f'<span class="kind-{_esc(kind)}">{_esc(kind)}</span>'), r.run.started_at or "", _dur(r.duration),
                         "" if r.run.exit_code is None else r.run.exit_code,
                         f"{len(r.tasks)} ({sum(1 for t in r.tasks if t.cached)} cached)",
                         _ids(list(r.manifest.get("slurm_job_ids", []) or [])),
                         (r.usage.source + (f" ({r.usage.status}), {r.usage.usage.jobs} jobs" if r.usage.source == "sacct" else "")) if r.usage else "",
                         _bytes(r.out_bytes) if r.out_bytes is not None else "",
                         Raw(manifest_link), r.run.error_message or ""])

    # failures
    fail_rows = []
    for r in reports:
        if r.run.status not in ("failed", "cancelled"):
            continue
        err = r.manifest.get("error") or {}
        ev = err.get("evidence") or {}
        fail_rows.append([r.run.subject_id, r.run.stage, r.run.attempt, r.run.status, r.run.error_kind or "",
                          r.run.error_class or "", err.get("node") or "", err.get("exit_status") if isinstance(err, dict) else "",
                          Raw(f"<code>{_esc(ev.get('line') or '')}</code>"), err.get("task_dir") or "", r.run.not_before or ""])

    # resource adjustments: miniwdl's caps and the ugc_wgw_resources policy
    cpu_adj = Counter((t.name, t.cpu_requested, t.cpu_granted) for t in all_tasks if t.cpu_granted is not None)
    adjust_rows = [[n, "cap (cpu_max)", f"{a}→{b}", c] for (n, a, b), c in sorted(cpu_adj.items())]
    adjust_rows += [[n, "policy", summ, c] for (n, summ), c in sorted(Counter((t.name, t.policy) for t in all_tasks if t.policy).items())]
    adjust_rows += [[n, "escalation", summ, c] for (n, summ), c in
                    sorted(Counter((t.name, t.escalation) for t in all_tasks if t.escalation).items())]
    ignored: Counter = Counter()
    for r in reports:
        ignored.update(r.ignored_keys)

    # driver sessions and notable events
    session_rows = []
    for e in events:
        if e["event"] in ("submit.start", "submit.stop"):
            d = e["detail"]
            session_rows.append([e["ts"], e["event"], d.get("mode", ""), d.get("cohort", "") or "", d.get("max_inflight", ""),
                                 d.get("launched", ""), d.get("failures", ""), d.get("interrupted", "")])
    notable = [e for e in events if e["event"] in ("run.reconciled", "run.scancel", "run.auto_retry", "run.rerun", "sample.removed",
                                                   "resources.learned")
               or e["level"] in ("warning", "error")]

    cards = [("samples", n_samples), ("cohorts", n_cohorts), ("runs", len(runs)), ("success", by_status["success"]),
             ("failed", by_status["failed"]), ("cancelled", by_status["cancelled"]),
             ("active", by_status["running"] + by_status["submitted"] + by_status["pending"]),
             ("automatic retries", auto_retries), ("resource escalations", escalations), ("tasks", len(all_tasks)),
             ("cache hits", f"{cached} ({(100 * cached // len(all_tasks)) if all_tasks else 0}%)"),
             ("run time, summed", _dur(sum(durations)) if durations else "–"), ("campaign span", _dur(span))]
    cards_html = '<div class="cards">' + "".join(f'<div class="card"><span class="muted">{_esc(k)}</span><b>{_esc(v)}</b></div>' for k, v in cards) + "</div>"
    scope = f"mode {mode or 'all'}, cohort {cohort or 'all'}, version {ugc_wgw_version or 'any'}"
    name = cfg.project_dir.name or "project"
    header = (f"<h1>{_esc(name)} run report</h1><p class='muted'>{_esc(cfg.project_dir)} · results {_esc(cfg.results_dir)} · "
              f"{_esc(scope)} · generated {utc_now()}</p>")
    prov_rows = [["ugc-pacbio-wgw", f"{code.version} ({code.git_commit})"]]
    for up_name, src in sorted(code.upstream.items()):
        if isinstance(src, dict):
            prov_rows.append([f"upstream {up_name}", f"{src.get('tag', '')} ({str(src.get('commit', ''))[:12]})"])
    for ref_name, b in sorted(code.references.items()):
        if isinstance(b, dict):
            prov_rows.append([f"reference bundle {ref_name}", str(b.get("version", ""))])
    for k, v in sorted(engine.items()):
        prov_rows.append([f"engine {k}", str(v)])
    # what the install's miniwdl.cfg says about where tasks run: the container backend, the node-local scratch
    # (guide chapter 04) and the resource policy file; sacct cannot tell local-disk writes from shared ones
    if cfg.miniwdl_cfg.exists():
        eng = read_engine_cfg(cfg.miniwdl_cfg)
        prov_rows.append(["container backend", eng.backend or "(miniwdl default)"])
        prov_rows.append(["node-local scratch", f"{eng.scratch_env} (bound at {eng.scratch_mount}, TMPDIR inside every task)"
                          if eng.scratch_env else "off (temporaries in the task's work directory)"])
        prov_rows.append(["resource policy", eng.policy_path or "none"])
    else:
        prov_rows.append(["container backend", f"unknown ({cfg.miniwdl_cfg} is missing)"])
    prov_rows.append(["hosts", ", ".join(hosts)])
    if cfg.profile:
        prov_rows.append(["profile", f"{cfg.profile.get('name')} ({str(cfg.profile.get('sha256', ''))[:12]}) from {cfg.profile.get('path')}"])
    prov_rows.append(["containers", f"{len(code.containers)} image digests (see the manifests)"])

    # ---- needs attention: what an operator should look at, the worst first -------------------------------------
    latest: dict[tuple[str, str, str], RunReport] = {}
    for r in reports:
        key = (r.run.subject_type, r.run.subject_id, r.run.stage)
        if key not in latest or (r.run.started_at or "", r.run.attempt) >= (latest[key].run.started_at or "", latest[key].run.attempt):
            latest[key] = r
    still = [r for r in latest.values() if r.run.status in ("failed", "cancelled")]
    recovered = len({key for key, last in latest.items() if last.run.status == "success"
                     and any(r.run.status in ("failed", "cancelled") and (r.run.subject_type, r.run.subject_id, r.run.stage) == key for r in reports)})
    retried = sorted(((name, sum(t.retries for t in ts), len(ts)) for name, ts in per_task.items()), key=lambda x: -x[1])
    retried = [x for x in retried if x[1]]
    escalated = Counter(t.name for t in all_tasks if t.escalation or t.in_run)
    lost = sum(1 for e in events if e["event"] == "run.reconciled")
    interrupted = sum(1 for e in events if e["event"] == "submit.stop" and (e.get("detail") or {}).get("interrupted"))
    waits = sorted(((name, u.queue_median, u.queue_max, u.jobs) for name, u in summary.by_task.items()
                    if u.queue_median is not None and u.queue_median >= QUEUE_WAIT_NOTE), key=lambda x: -x[1])
    active = by_status["running"] + by_status["submitted"] + by_status["pending"]

    def where(sec: str, text: str) -> Raw:
        return Raw(f'<a href="#{sec}">{_esc(text)}</a>')

    def some(items: list[str], n: int = 5) -> str:
        return ", ".join(items[:n]) + (f" and {len(items) - n} more" if len(items) > n else "")

    attention: list[tuple[str, list[object]]] = []
    if still:
        by = Counter((r.run.stage, r.run.error_kind or "unknown") for r in still)
        attention.append(("fail", ["failed and not run again with success", len(still),
                                   some([f"{n} {stage} ({kind})" for (stage, kind), n in by.most_common()]),
                                   Raw("<code>ugc-wgw status --failed</code> names each with its message; <code>retry --stage &lt;stage&gt;</code> "
                                       "when the cause is outside the data (guide chapter 09)."), where("sec-failures", "Failures")]))
    if retried:
        tries = sum(n for _, n, _ in retried)
        attention.append(("warn", ["task tries that failed and were run again inside their run", tries,
                                   some([f"{n} of {calls} {name}" for name, n, calls in retried]),
                                   "The runs went on, so nothing is missing. A few percent of one task's tries, or many tasks at once, points at "
                                   "the cluster (a node, the file system, the scheduler when many runs start together): read one task's "
                                   "stderr.txt and slurm-*.out in its call directory.", where("sec-tasks", "Tasks")]))
    if escalated:
        attention.append(("warn", ["tasks killed for time or memory and run again with more", sum(escalated.values()),
                                   some([f"{n} {name}" for name, n in escalated.most_common()]),
                                   Raw("<code>ugc-wgw resources --learned</code> lists what the project asks for now; make a row permanent in the "
                                       "policy file when it holds for the cohort (guide chapter 12)."), where("sec-adjust", "Resource adjustments")]))
    if lost:
        attention.append(("warn", ["runs settled after their driver was lost", lost, "",
                                   "The driver stopped while they ran (a closed session, a reboot); the same submit line again carries on.",
                                   where("sec-events", "Notable events")]))
    if recovered:
        attention.append(("info", ["samples or cohorts whose stage failed and succeeded at a later attempt", recovered, "",
                                   "Retried by the driver or by hand; their cost is in the usage.", where("sec-runs", "Runs")]))
    if waits:
        attention.append(("info", ["tasks that wait long in the queue", len(waits),
                                   some([f"{name} (median {_dur(med)}, longest {_dur(mx)})" for name, med, mx, _ in waits], 3),
                                   "The queue, not the task, sets the pace of their stage: fewer or other resources a job, or another partition "
                                   "in the policy file, where the site allows.", where("sec-usage", "Resource usage")]))
    if interrupted:
        attention.append(("info", ["driver sessions that were interrupted", interrupted, "",
                                   "Stopped by a signal (Ctrl-C, a closed session); runs under way were ended and are run again by the next submit.",
                                   where("sec-sessions", "Driver sessions")]))
    if active:
        attention.append(("info", ["runs under way when this report was made", active, "", "The report is of a project in progress.",
                                   where("sec-runs", "Runs")]))
    if attention:
        attention_html = (_table(["", "what", "how many", "which", "what it means and what to do", "see"],
                                 [[Raw(f'<span class="status status-{_esc(sev)}">{_esc(sev)}</span>')] + row for sev, row in attention],
                                 cls="", row_status=[sev if sev in ("fail", "warn") else "" for sev, _ in attention])
                          + "<p class='small muted'>The worst first. A count is over the runs of this report "
                            f"({_esc(scope)}).</p>")
    elif runs:
        attention_html = f"<p>Nothing: {len(runs)} runs, every one succeeded at its first attempt, no task was run twice.</p>"
    else:
        attention_html = "<p>No runs yet.</p>"

    # ---- the page: the summary pages' layout ---------------------------------------------------------------------
    sections: list[tuple[str, str]] = []
    parts: list[str] = []

    def add(sec_id: str, title: str, body: str, *, wide: bool = False, flags: list[tuple[str, str]] | None = None) -> None:
        sections.append((sec_id, title))
        parts.append(pages._sec(sec_id, title, body, wide=wide, flags=flags))

    n_fail_att = sum(1 for sev, _ in attention if sev == "fail")
    n_warn_att = sum(1 for sev, _ in attention if sev == "warn")
    add("sec-attention", "Needs attention", attention_html, wide=bool(attention), flags=pages.status_notes(n_fail_att, n_warn_att))
    add("sec-overview", "Overview", cards_html)
    add("sec-stages", "Stages", _table(["stage", "runs", "subjects done", "success", "failed", "cancelled", "active",
                                        "re-attempts", "median", "mean", "max", "total", "tasks", "cached"], stage_rows), wide=True)
    add("sec-usage", "Resource usage", usage_section(summary, prices, basis, mode=mode, sizes=sizes), wide=True)
    add("sec-timeline", "Timeline", '<div class="wrap">' + timeline_svg(reports) + "</div>", wide=True)
    add("sec-concurrency", "Concurrency", '<div class="wrap">' + concurrency_svg(reports) + "</div>", wide=True)
    add("sec-progress", "Progress over time", '<div class="wrap">' + progress_svg(events) + "</div>", wide=True)
    add("sec-slowest", "Slowest tasks", "<p class='small muted'>Median wall time, cache hits excluded.</p>"
        '<div class="wrap">' + bars_svg(slowest[:20]) + "</div>", wide=True)
    add("sec-tasks", "Tasks", _table(["task", "calls", "cached", "tries run again", "failed", "median", "mean",
                                      "max", "total", "cpu requested→granted (n)", "policy (n)"], task_rows), wide=True,
        flags=[("warn", f"{sum(n for _, n, _ in retried)} tries run again")] if retried else None)
    add("sec-runs", "Runs", big_table(["subject", "type", "stage", "mode", "attempt", "status", "kind", "started",
                                       "duration", "exit", "tasks", "slurm jobs", "accounting", "out size", "manifest", "message"], run_rows,
                                      what=f"{len(run_rows)} runs ({sum(1 for r in reports if r.run.status in ('failed', 'cancelled'))} failed or cancelled)"),
        wide=True)
    add("sec-failures", "Failures", '<div class="wrap">' + (_table(["subject", "stage", "attempt", "status", "kind", "class", "node",
                                                                 "exit status", "evidence", "task dir", "not before"], fail_rows)
                                                         if fail_rows else "<p>None.</p>") + "</div>", wide=bool(fail_rows),
        flags=pages.status_notes(len(still), 0) + ([("note", f"{recovered} got through later")] if recovered else []))
    add("sec-adjust", "Resource adjustments",
        (_table(["task", "by", "change", "occurrences"], adjust_rows)
         if adjust_rows else "<p>None: no request exceeded the site caps and no policy row matched.</p>"
         if all_tasks else "<p>No task logs.</p>")
        + (f"<p class='muted'>ignored runtime keys: {_esc(', '.join(f'{k} ({v})' for k, v in ignored.most_common()))}</p>" if ignored else ""),
        flags=[("warn", f"{sum(escalated.values())} escalated")] if escalated else None)
    add("sec-sessions", "Driver sessions", _table(["time", "event", "mode", "cohort", "max_inflight", "launched", "failures", "interrupted"], session_rows)
        if session_rows else "<p>None.</p>", wide=bool(session_rows))
    add("sec-events", "Notable events", "<details><summary>" + f"{len(notable)} events (reconciliations, cancellations, automatic retries, warnings, errors)" + "</summary>"
        + _table(["time", "level", "event", "run", "detail"], [[e["ts"], e["level"], e["event"], e["run_id"] or "",
                                                               Raw(f"<code>{_esc(json.dumps(e['detail'], sort_keys=True))[:400]}</code>")] for e in notable])
        + "</details>", wide=True)
    add("sec-provenance", "Provenance", _table(["what", "value"], prov_rows, cls=""))

    marks: dict[str, tuple[str, int, str]] = {}
    if still:
        marks["sec-failures"] = ("fail", len(still), "failed and not run again with success")
    if retried:
        marks["sec-tasks"] = ("warn", sum(n for _, n, _ in retried), "task tries that failed and were run again")
    if escalated:
        marks["sec-adjust"] = ("warn", sum(escalated.values()), "tasks run again with more time or memory")
    if n_fail_att or n_warn_att:
        marks["sec-attention"] = ("fail" if n_fail_att else "warn", n_fail_att + n_warn_att, "what to look at first")
    extra = ("<div class='sub'>cohort pages</div>" + "".join(f'<a href="{_esc(href)}">{_esc(label)}</a>' for label, href in cohort_links)
             if cohort_links else "")
    nav = pages._nav(f"run report · {name}", sections, extra, marks)
    return pages._page(f"{name} run report", nav, header + "".join(parts))


def cohort_pages_beside(db: DB, directory: Path) -> list[tuple[str, str]]:
    """(cohort id, file name) of the cohort summary pages that lie in `directory`: what a run report written there
    links to."""
    return [(c.cohort_id, f"{c.cohort_id}.summary.html") for c in db.list_cohorts() if (Path(directory) / f"{c.cohort_id}.summary.html").is_file()]


def build(cfg: Config, db: DB, code: CodeInfo, *, ugc_wgw_version: str | None, mode: str | None = None,
          cohort: str | None = None, sizes: bool = False, prices: Prices | None = None, basis: str = "allocated",
          cohort_links: list[tuple[str, str]] | None = None) -> str:
    inv, gpu, notes = usage_mod.inventory(cfg)
    reports = collect(cfg, db, mode=mode, cohort=cohort, ugc_wgw_version=ugc_wgw_version, sizes=sizes, inv=inv, gpu=gpu)
    events = db.all_events()
    return render(cfg, code, reports, ugc_wgw_version=ugc_wgw_version or "", mode=mode, cohort=cohort, events=events,
                  n_samples=len(db.list_sample_ids()), n_cohorts=len(db.list_cohorts()), prices=prices, basis=basis,
                  sizes=sizes, usage_notes=notes, cohort_links=cohort_links)
