"""Parsers for the result files `ugc-wgw summary` reads (docs/guide/07-results.md, "Analysis summary").

Every parser takes an iterable of lines (text, or bytes for the big files), skips malformed rows and returns
plain JSON-able dicts; JSON files are passed in already loaded. Nothing here opens the state DB or renders HTML:
`summary.py` decides which files to read and turns the results into the per-sample digest. Formats were taken
from the real files (the smoke results of 2026-09-22).
"""
from __future__ import annotations

import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import IO, Iterable, Iterator

PRIMARY_CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
AUTOSOMES = frozenset(f"chr{i}" for i in range(1, 23))
AUTOSOME_RE = re.compile(r"^(chr)?\d{1,2}$")
CHRX_RE = re.compile(r"^(chr)?X$")
CHRY_RE = re.compile(r"^(chr)?Y$")

SV_SIZE_BINS = ["<100", "100-1k", "1k-10k", "10k-100k", "100k-1M", ">1M"]
SV_SIZE_EDGES = [100, 1_000, 10_000, 100_000, 1_000_000]
ROH_BINS = ["<100k", "100k-500k", "500k-1M", "1M-5M", ">5M"]
ROH_EDGES = [100_000, 500_000, 1_000_000, 5_000_000]
BLOCK_BINS = ["<10k", "10k-100k", "100k-1M", "1M-10M", ">10M"]
BLOCK_EDGES = [10_000, 100_000, 1_000_000, 10_000_000]


# ---- reading -----------------------------------------------------------------------


def _is_gzip(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text(path: Path) -> IO[str]:
    """Open a text file, gzip-transparently (by magic bytes), decoding errors replaced."""
    if _is_gzip(path):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def open_binary(path: Path) -> IO[bytes]:
    if _is_gzip(path):
        return gzip.open(path, "rb")  # type: ignore[return-value]
    return open(path, "rb")


def read_lines(path: Path) -> Iterator[str]:
    with open_text(path) as fh:
        for line in fh:
            yield line.rstrip("\n")


def read_binary_lines(path: Path) -> Iterator[bytes]:
    with open_binary(path) as fh:
        for line in fh:
            yield line


def load_json(path: Path) -> object:
    with open_text(path) as fh:
        return json.load(fh)


def _float(v: object) -> float | None:
    if isinstance(v, bytes):
        v = v.decode("ascii", "replace")
    try:
        x = float(str(v).strip())
    except (TypeError, ValueError):
        return None
    if x != x or x in (float("inf"), float("-inf")):
        return None
    return x


def _int(v: object) -> int | None:
    if isinstance(v, bytes):
        v = v.decode("ascii", "replace")
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        x = _float(v)
        return int(x) if x is not None else None


def _num(v: object) -> object:
    """int, float or the stripped string, for header-driven tables."""
    s = str(v).strip()
    i = _int(s) if re.fullmatch(r"-?\d+", s) else None
    if i is not None:
        return i
    f = _float(s)
    return f if f is not None and re.fullmatch(r"-?\d*\.?\d+(e[-+]?\d+)?", s, re.I) else s


def _bin_label(value: float, edges: list[float], labels: list[str]) -> str:
    for edge, label in zip(edges, labels):
        if value < edge:
            return label
    return labels[-1]


def contig_class(chrom: str) -> str:
    """autosome, chrX, chrY, chrM or other (the rule of workflows/ugc_wgw/cohort/freq.wdl)."""
    c = chrom[3:] if chrom.startswith("chr") else chrom
    if c.isdigit():
        return "autosome"
    if c == "X":
        return "chrX"
    if c == "Y":
        return "chrY"
    if c in ("M", "MT"):
        return "chrM"
    return "other"


def _rows(lines: Iterable[str]) -> Iterator[list[str]]:
    for line in lines:
        s = line.rstrip("\n")
        if not s or s.startswith("#"):
            continue
        yield s.split("\t")


def table(lines: Iterable[str]) -> tuple[list[str], list[dict[str, str]]]:
    """A header-driven TSV: (columns, rows as dicts). `##` lines are skipped, a `#` on the header is stripped."""
    cols: list[str] = []
    rows: list[dict[str, str]] = []
    for line in lines:
        s = line.rstrip("\n")
        if not s or s.startswith("##"):
            continue
        parts = s.split("\t")
        if not cols:
            cols = [c.lstrip("#") for c in parts]
            continue
        if s.startswith("#"):
            continue
        rows.append({c: parts[i] if i < len(parts) else "" for i, c in enumerate(cols)})
    return cols, rows


# ---- per-sample files ----------------------------------------------------------------


def parse_two_line_tsv(lines: Iterable[str]) -> dict[str, str]:
    """stats_file: one header line and one value line (consolidate_stats writes it transposed)."""
    cols, rows = table(lines)
    return dict(rows[0]) if rows else {}


def parse_bcftools_stats(lines: Iterable[str]) -> dict[str, object]:
    """bcftools stats: SN, TSTV, ST, IDD, QUAL, DP and PSC sections (the `# CODE` header lines are comments).
    `psc` is the first sample's row (one-sample files), `psc_all` every PSC row in file order."""
    sn: dict[str, int] = {}
    tstv: dict[str, float] = {}
    st: dict[str, int] = {}
    idd: list[list[int]] = []
    qual: list[list[float]] = []
    dp: list[list[object]] = []
    psc: dict[str, object] = {}
    psc_all: list[dict[str, object]] = []
    for p in _rows(lines):
        code = p[0]
        try:
            if code == "SN" and len(p) >= 4:
                sn[p[2].rstrip(":").strip()] = int(p[3])
            elif code == "TSTV" and len(p) >= 5:
                tstv = {"ts": int(p[2]), "tv": int(p[3]), "ratio": float(p[4])}
            elif code == "ST" and len(p) >= 4:
                st[p[2]] = int(p[3])
            elif code == "IDD" and len(p) >= 4:
                idd.append([int(p[2]), int(p[3])])
            elif code == "QUAL" and len(p) >= 7:
                qual.append([float(p[2]), int(p[3]), int(p[4]), int(p[5]), int(p[6])])
            elif code == "DP" and len(p) >= 6:
                dp.append([p[2], int(p[3]), int(p[5])])
            elif code == "PSC" and len(p) >= 14:
                psc = {"sample": p[2], "n_ref_hom": int(p[3]), "n_nonref_hom": int(p[4]), "n_hets": int(p[5]),
                       "n_transitions": int(p[6]), "n_transversions": int(p[7]), "n_indels": int(p[8]),
                       "average_depth": float(p[9]), "n_singletons": int(p[10]), "n_missing": int(p[13])}
                psc_all.append(psc)
        except ValueError:
            continue
    return {"sn": sn, "tstv": tstv, "st": st, "idd": idd, "qual": qual, "dp": dp, "psc": psc_all[0] if psc_all else {}, "psc_all": psc_all}


def parse_kv_table(lines: Iterable[str]) -> dict[str, object]:
    """A two-column metric<TAB>value table (the reliable-region summary, the concordance TSV); numbers become numbers."""
    out: dict[str, object] = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0] and not f[0].startswith("#"):
            out[f[0]] = _num(f[1])
    return out


FLAGGER_LABELS = ("Err", "Dup", "Hap", "Col", "Unk")


def parse_flagger_summary(lines: Iterable[str]) -> dict[str, object]:
    """HMM-Flagger's prediction_summary_final.tsv, whole_genome annotation (v1.2.0 writes no per-contig row):
    the base_level percentage row gives each label's share of the assembly (`err_pct` ... `unk_pct`, non_hap_pct =
    Err + Dup + Col), the base_level count row the bases (`bp`), the overlap_based count row the flagged blocks
    (`blocks`); Err, Dup, Hap, Col, Unk in --labelNames order."""
    out: dict[str, object] = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or f[0] != "PREDICTION" or "whole_genome" not in f[4].lower():
            continue
        values = [_float(v) for v in f[7:12]]
        if f[1] == "base_level" and f[2] == "percentage":
            pct = {label.lower() + "_pct": v for label, v in zip(FLAGGER_LABELS, values)}
            known = [v for v in pct.values() if v is not None]
            hap = pct.get("hap_pct")
            out.update(pct)
            out["non_hap_pct"] = round(sum(v for k, v in pct.items() if k not in ("hap_pct", "unk_pct") and v is not None), 2) if known else None
            out["hap_fraction"] = round(hap / 100.0, 4) if hap is not None else None
        elif f[1] == "base_level" and f[2] == "count":
            out["bp"] = {label.lower(): (int(v) if v is not None else None) for label, v in zip(FLAGGER_LABELS, values)}
        elif f[1] == "overlap_based" and f[2] == "count":
            out["blocks"] = {label.lower(): (int(v) if v is not None else None) for label, v in zip(FLAGGER_LABELS, values)}
    return out


def parse_trioeval(lines: Iterable[str], top: int = 20) -> dict[str, object]:
    """yak trioeval: the W line (switch errors, evaluated sites, rate), the H line (Hamming), and the per-contig S
    lines (`S name d0 d1 c0 c1 c2 c3`, trioeval.c: d0/d1 paternal and maternal k-mer blocks, c1 + c2 the switches
    between them, min(d0, d1) the Hamming errors): `n_contigs` evaluated (d0 + d1 >= 2) and the `top` contigs by
    switches as {name, pat_blocks, mat_blocks, switches, hamming}."""
    out: dict[str, object] = {}
    contigs: list[dict[str, object]] = []
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 4 and f[0] in ("W", "H"):
            key = "switch" if f[0] == "W" else "hamming"
            out[key + "_errors"], out[key + "_sites"], out[key + "_rate"] = _int(f[1]), _int(f[2]), _float(f[3])
        elif len(f) >= 8 and f[0] == "S":
            d0, d1, c0, c1, c2, c3 = (_int(x) or 0 for x in f[2:8])
            if d0 + d1 >= 2:
                contigs.append({"name": f[1], "pat_blocks": d0, "mat_blocks": d1, "switches": c1 + c2, "hamming": min(d0, d1), "blocks": d0 + d1})
    if contigs:
        out["n_contigs"] = len(contigs)
        out["contigs"] = sorted(contigs, key=lambda c: (-int(c["switches"]), -int(c["hamming"]), str(c["name"])))[:top]  # type: ignore[call-overload]
    return out


def parse_mosdepth_summary(lines: Iterable[str]) -> dict[str, object]:
    """mosdepth summary: per-contig rows, their `<contig>_region` twins and the `total` rows."""
    chrom: list[dict[str, object]] = []
    region: dict[str, float] = {}
    total: dict[str, object] = {}
    cols, rows = table(lines)
    for r in rows:
        name = r.get("chrom", "")
        mean = _float(r.get("mean"))
        if name.endswith("_region"):
            base = name[: -len("_region")]
            if base != "total" and mean is not None:
                region[base] = mean
            continue
        rec = {"chrom": name, "length": _int(r.get("length")), "bases": _int(r.get("bases")), "mean": mean,
               "min": _float(r.get("min")), "max": _float(r.get("max"))}
        if name == "total":
            total = rec
        else:
            chrom.append(rec)
    return {"chrom": chrom, "region": region, "total": total}


def coverage_ratios(chrom_rows: list[dict[str, object]], y_threshold: float) -> dict[str, object]:
    """chrX and chrY mean depth over the mean of the autosome means, and the sex upstream's rule would infer."""
    auto = [float(r["mean"]) for r in chrom_rows if AUTOSOME_RE.match(str(r.get("chrom", ""))) and r.get("mean") is not None]
    x = [float(r["mean"]) for r in chrom_rows if CHRX_RE.match(str(r.get("chrom", ""))) and r.get("mean") is not None]
    y = [float(r["mean"]) for r in chrom_rows if CHRY_RE.match(str(r.get("chrom", ""))) and r.get("mean") is not None]
    auto_mean = sum(auto) / len(auto) if auto else 0.0
    out: dict[str, object] = {"auto_mean": auto_mean, "chrX_ratio": None, "chrY_ratio": None,
                              "sex_from_ratio": None, "y_threshold": y_threshold}
    if auto_mean > 0:
        if x:
            out["chrX_ratio"] = (sum(x) / len(x)) / auto_mean
        if y:
            yr = (sum(y) / len(y)) / auto_mean
            out["chrY_ratio"] = yr
            out["sex_from_ratio"] = "MALE" if yr > y_threshold else "FEMALE"
    return out


GENE_BUCKET = 100_000      # genes are found per window through buckets of this size
GENE_MIN_DEPTH = 10.0      # a 500 bp window counts as covered from this depth


RUN_GAP_HOURS = 4.0     # movies of one instrument that start within this of the one before belong to one run


def movie_start(movie: str) -> tuple[str, float] | None:
    """(instrument, start as a timestamp) of a PacBio movie name, None for another kind of name."""
    import datetime  # noqa: PLC0415
    m = MOVIE.match(str(movie))
    if not m:
        return None
    try:
        when = datetime.datetime(2000 + int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5)[0:2]), int(m.group(5)[2:4]),
                                 int(m.group(5)[4:6]), tzinfo=datetime.timezone.utc)
    except ValueError:
        return None
    return m.group(1), when.timestamp()


def sequencing_runs(movies: Iterable[str]) -> dict[str, str]:
    """movie -> load: the SMRT cells an instrument started together. They start one after the other (on a Revio,
    four cells half an hour apart, each a movie with its own time), so a load is the movies of one instrument whose
    starts follow each other within RUN_GAP_HOURS, named after its first movie without the position
    (m84999_261113_101058). It is the unit a pool of samples shares. An instrument run (the RUNID of a read group)
    can hold several loads: a cell that is used again is started again a day or more later, in the same run or a new one.
    A name that is not a movie's is a load of its own."""
    by_instrument: dict[str, list[tuple[float, str]]] = defaultdict(list)
    out: dict[str, str] = {}
    for movie in set(movies):
        parsed = movie_start(movie)
        if parsed is None:
            out[movie] = movie
        else:
            by_instrument[parsed[0]].append((parsed[1], movie))
    for rows in by_instrument.values():
        rows.sort()
        run, last = "", 0.0
        for start, movie in rows:
            if not run or start - last > RUN_GAP_HOURS * 3600:
                run = MOVIE_CELL.sub("", movie)
            out[movie] = run
            last = start
    return out


def input_yields(paths: Iterable[str], input_info: dict[str, dict[str, object]]) -> list[dict[str, object]]:
    """What the project recorded about a sample's read files at registration (bam.inspect; `samples check` reads
    them again), one row per file: its movie (None when the file holds several: its reads cannot be told apart
    then), reads, bases, the read N50 and the median read quality. With a .pbi beside the file the reads are exact
    (`reads_exact`), and where the index holds every read's length and quality so are the bases, the N50 and the
    quality (`bases_exact`); otherwise the reads are estimated from the file's size, the bases are the reads times
    the mean length of the file's first records, the quality is the median of those records and there is no N50.
    The file's name is not kept."""
    out: list[dict[str, object]] = []
    for path in paths:
        info = input_info.get(path) or {}
        if not info.get("reads") or not info.get("bases"):
            continue
        movies = [str(m) for m in info.get("movies") or []]  # type: ignore[union-attr]
        exact = bool(info.get("bases_exact"))
        out.append({"movie": movies[0] if len(movies) == 1 else None, "reads": int(info["reads"]), "bases": int(info["bases"]),  # type: ignore[call-overload]
                    "reads_exact": bool(info.get("reads_exact")), "bases_exact": exact, "n50": info.get("read_n50") if exact else None,
                    "quality": info.get("quality_median") if exact and info.get("quality_median") is not None else info.get("quality_sampled")})
    return out


def pool_yields(rows: Iterable[dict[str, object]]) -> dict[str, object] | None:
    """Rows of input_yields (or of this function) as one: reads, bases, the mean read length, the read N50 and the
    read quality as the means of the rows' values weighted by their reads, and whether every read count and every
    base count is exact."""
    reads = bases = q_reads = n50_reads = 0
    q_sum = n50_sum = 0.0
    exact = bases_exact = True
    n = 0
    for r in rows:
        n += 1
        reads += int(r["reads"])  # type: ignore[call-overload]
        bases += int(r["bases"])  # type: ignore[call-overload]
        exact = exact and bool(r.get("reads_exact"))
        bases_exact = bases_exact and bool(r.get("bases_exact"))
        if r.get("quality") is not None:
            q_sum += float(r["quality"]) * int(r["reads"])  # type: ignore[arg-type, call-overload]
            q_reads += int(r["reads"])  # type: ignore[call-overload]
        if r.get("n50") is not None:
            n50_sum += float(r["n50"]) * int(r["reads"])  # type: ignore[arg-type, call-overload]
            n50_reads += int(r["reads"])  # type: ignore[call-overload]
    if not n or not reads:
        return None
    return {"reads": reads, "bases": bases, "mean_read_length": round(bases / reads), "reads_exact": exact, "bases_exact": bases_exact,
            "n50": round(n50_sum / n50_reads) if n50_reads else None, "quality": round(q_sum / q_reads, 2) if q_reads else None}


def registered_cells(files: Iterable[tuple[str, dict[str, object]]]) -> dict[str, dict[str, object]]:
    """movie -> {cell_id, run_id, cell_kit, samples} over every registered read file of a project ((sample, record)
    pairs: DB.read_file_infos), for the movies whose read group names its SMRT cell. `samples` is the number of
    registered samples with a file of that movie. With it a cell's uses are counted over everything the project
    knows of, not only over the members that have results."""
    out: dict[str, dict[str, object]] = {}
    seen: dict[str, set[str]] = defaultdict(set)
    for sample, info in files:
        for c in info.get("cells") or []:  # type: ignore[union-attr]
            if isinstance(c, dict) and c.get("movie") and c.get("cell_id"):
                movie = str(c["movie"])
                out.setdefault(movie, {"cell_id": str(c["cell_id"]), "run_id": str(c.get("run_id") or ""), "cell_kit": str(c.get("cell_kit") or "")})
                seen[movie].add(sample)
    for movie, samples in seen.items():
        out[movie]["samples"] = len(samples)
    return out


def cell_uses(cell_of: dict[str, str]) -> dict[str, int]:
    """movie -> which load of its SMRT cell it is, counted among the movies given: a cell that is loaded again keeps
    its id, so the movies of one cell in the order of their start are its first, second, third use. Counted from
    what is seen: a first use that went to another project is not in the count. Movies without a cell id are left out."""
    by_cell: dict[str, list[tuple[float, str]]] = defaultdict(list)
    for movie, cell in cell_of.items():
        if cell:
            parsed = movie_start(movie)
            by_cell[cell].append((parsed[1] if parsed else float("inf"), movie))
    return {movie: n for rows in by_cell.values() for n, (_start, movie) in enumerate(sorted(rows), 1)}


def paraphase_absent(region: dict[str, object]) -> bool:
    """A Paraphase region that failed for coverage because the sample has no such chromosome: a region on chrY in
    a sample Paraphase took for female (every region carries its `sample_sex`). No reads there is what an XX
    genome gives; it is not a failure of the caller. On a whole genome five of the 166 regions are on chrY (BPY2,
    CDY1, CDY2A, HSFY1, PRY), so every XX sample had five 'failed' regions and a warning for them."""
    return (bool(region.get("failed")) and str(region.get("sample_sex") or "").lower() == "female"
            and ":chrY:" in str(region.get("phase_region") or ""))


def paraphase_failed(para: dict[str, object]) -> list[str]:
    """The regions that failed for coverage and should not have: every failed region but the absent ones."""
    regions = para.get("regions") if isinstance(para.get("regions"), list) else []
    return [str(r.get("region")) for r in regions if isinstance(r, dict) and r.get("failed") and not paraphase_absent(r)]  # type: ignore[union-attr]


MOVIE_CELL = re.compile(r"_s\d+$")
MOVIE = re.compile(r"^(m\d+[a-zA-Z]?)_(\d{2})(\d{2})(\d{2})_(\d{6})(?:_(s\d+))?")


def sequencing_block(read_groups: list[dict[str, str]]) -> dict[str, object]:
    """Where and when a sample was sequenced, from the read groups of its BAM: per PacBio movie (the PU tag,
    m<instrument>_<yymmdd>_<hhmmss>[_s<position>]) the instrument and the date; the instrument model (PM), the
    binding and sequencing kits and the basecaller (DS) and the chemistry (CM); and, where the instrument software
    writes them into DS (SMRT Link 26), per movie the run (RUNID), the SMRT cell's own id (SMRTCELLID: a cell that is
    loaded again keeps it) and its kit (SMRTCELLKIT), as `cells`: [{movie, run_id, cell_id, cell_kit}]. `runs` is
    each movie without its position, kept for digests read by older code. Lists hold each value once, in the
    header's order. The library and sample names of the header are not kept."""
    out: dict[str, list[str]] = {k: [] for k in ("movies", "runs", "instruments", "dates", "models", "binding_kits", "sequencing_kits",
                                                  "basecallers", "chemistry", "run_ids", "cell_ids", "cell_kits")}
    cells: dict[str, dict[str, str]] = {}

    def add(key: str, value: str | None) -> None:
        if value and value not in out[key]:
            out[key].append(value)

    for rg in read_groups:
        movie = rg.get("PU", "")
        add("movies", movie)
        m = MOVIE.match(movie)
        if m:
            add("instruments", m.group(1))
            add("runs", f"{m.group(1)}_{m.group(2)}{m.group(3)}{m.group(4)}_{m.group(5)}")
            add("dates", f"20{m.group(2)}-{m.group(3)}-{m.group(4)}")
        add("models", rg.get("PM"))
        add("chemistry", rg.get("CM"))
        fields = dict(item.split("=", 1) for item in rg.get("DS", "").split(";") if "=" in item)
        add("binding_kits", fields.get("BINDINGKIT"))
        add("sequencing_kits", fields.get("SEQUENCINGKIT"))
        add("basecallers", fields.get("BASECALLERVERSION"))
        add("run_ids", fields.get("RUNID"))
        add("cell_ids", fields.get("SMRTCELLID"))
        add("cell_kits", fields.get("SMRTCELLKIT"))
        if movie and movie not in cells:
            cells[movie] = {"movie": movie, "run_id": fields.get("RUNID", ""), "cell_id": fields.get("SMRTCELLID", ""), "cell_kit": fields.get("SMRTCELLKIT", "")}
    out["dates"].sort()
    return {"read_groups": len(read_groups), **out, "cells": list(cells.values())}


def read_genes_bed(lines: Iterable[str]) -> dict[str, list[tuple[int, int, str]]]:
    """A gene list as BED (chrom, start, end, name; # lines are comments): per contig, sorted by start."""
    out: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for line in lines:
        p = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(p) < 4:
            continue
        try:
            out[p[0]].append((int(p[1]), int(p[2]), p[3]))
        except ValueError:
            continue
    return {c: sorted(v) for c, v in out.items()}


def _gene_buckets(genes: dict[str, list[tuple[int, int, str]]]) -> dict[str, dict[int, list[tuple[int, int, str]]]]:
    out: dict[str, dict[int, list[tuple[int, int, str]]]] = {}
    for chrom, rows in genes.items():
        b: dict[int, list[tuple[int, int, str]]] = defaultdict(list)
        for g in rows:
            for k in range(g[0] // GENE_BUCKET, (g[1] - 1) // GENE_BUCKET + 1):
                b[k].append(g)
        out[chrom] = dict(b)
    return out


def overlap_bp(intervals: list[tuple[int, int]], start: int, end: int) -> int:
    """Bases of [start, end) inside the sorted, non-overlapping intervals."""
    import bisect  # noqa: PLC0415
    i = bisect.bisect_right(intervals, (start, 1 << 62)) - 1
    total = 0
    for s, e in intervals[max(i, 0):]:
        if s >= end:
            break
        total += max(0, min(e, end) - max(s, start))
    return total


def aggregate_region_bed(lines: Iterable[bytes], bin_bp: int = 1_000_000,
                         contigs: Iterable[str] | None = PRIMARY_CONTIGS,
                         genes: dict[str, list[tuple[int, int, str]]] | None = None) -> dict[str, object]:
    """mosdepth regions bed (500 bp windows): mean depth per `bin_bp` bin per contig, one pass, exact. With
    `genes` (read_genes_bed), also per gene the windows that overlap it: their number, their mean depth, the share
    at GENE_MIN_DEPTH or more, and the lowest."""
    contig_list = list(contigs) if contigs is not None else None
    keep = set(contig_list) if contig_list is not None else None
    sums: dict[str, dict[int, float]] = defaultdict(dict)
    counts: dict[str, dict[int, int]] = defaultdict(dict)
    ends: dict[str, int] = {}
    buckets = _gene_buckets(genes) if genes else {}
    acc: dict[str, list[float]] = {}                # gene -> [windows, depth sum, windows covered, lowest]
    for line in lines:
        parts = line.split(b"\t", 3)
        if len(parts) < 4:
            continue
        chrom = parts[0].decode("ascii", "replace")
        if keep is not None and chrom not in keep:
            continue
        try:
            start, end, depth = int(parts[1]), int(parts[2]), float(parts[3])
        except ValueError:
            continue
        b = start // bin_bp
        s = sums[chrom]
        s[b] = s.get(b, 0.0) + depth
        c = counts[chrom]
        c[b] = c.get(b, 0) + 1
        if end > ends.get(chrom, 0):
            ends[chrom] = end
        if buckets:
            for gs, ge, name in buckets.get(chrom, {}).get(start // GENE_BUCKET, ()):
                if gs < end and ge > start:
                    a = acc.get(name)
                    if a is None:
                        acc[name] = [1.0, depth, 1.0 if depth >= GENE_MIN_DEPTH else 0.0, depth]
                    else:
                        a[0] += 1
                        a[1] += depth
                        a[2] += 1 if depth >= GENE_MIN_DEPTH else 0
                        a[3] = min(a[3], depth)
    order = [c for c in contig_list if c in ends] if contig_list is not None else sorted(ends)
    chroms: dict[str, object] = {}
    for chrom in order:
        n = (ends[chrom] + bin_bp - 1) // bin_bp
        s, c = sums[chrom], counts[chrom]
        chroms[chrom] = {"len": ends[chrom],
                         "bins": [round(s[i] / c[i], 3) if c.get(i) else None for i in range(n)]}
    out: dict[str, object] = {"bin_bp": bin_bp, "chroms": chroms}
    if genes is not None:
        out["genes"] = {name: {"windows": int(a[0]), "mean": round(a[1] / a[0], 2), "covered": round(a[2] / a[0], 4), "min": round(a[3], 2)}
                        for name, a in acc.items()}
    return out


def parse_copynum_summary(doc: object) -> dict[str, object]:
    """sawfish copy-number summary: haploid coverage and per-contig most common copy number."""
    if not isinstance(doc, dict):
        return {}
    chrom_doc = doc.get("chromosomes")
    rows: list[dict[str, object]] = []
    if isinstance(chrom_doc, dict):
        names = [c for c in PRIMARY_CONTIGS if c in chrom_doc] + sorted(c for c in chrom_doc if c not in PRIMARY_CONTIGS)
        for name in names:
            d = chrom_doc.get(name)
            if not isinstance(d, dict):
                continue
            per_cn = d.get("bases_per_copy_number") if isinstance(d.get("bases_per_copy_number"), dict) else {}
            rows.append({"chrom": name, "most_common_cn": _int(d.get("most_common_copy_number")),
                         "total_bases": _int(d.get("total_copy_number_bases")),
                         "cn_bases": {str(k): _int(v) for k, v in per_cn.items()}})
    return {"haploid_coverage": _float(doc.get("gc_bias_corrected_haploid_coverage")),
            "sample": doc.get("sample_name"), "chrom": rows}


def parse_bedgraph(lines: Iterable[str], contigs: Iterable[str] | None = PRIMARY_CONTIGS) -> dict[str, list[list[float]]]:
    """A 4-column bedgraph (the sawfish copy-number segments) as {contig: [[start, end, value], ...]}."""
    keep = set(contigs) if contigs is not None else None
    out: dict[str, list[list[float]]] = defaultdict(list)
    for p in _rows(lines):
        if len(p) < 4 or (keep is not None and p[0] not in keep):
            continue
        try:
            out[p[0]].append([int(p[1]), int(p[2]), float(p[3])])
        except ValueError:
            continue
    return dict(out)


GENOME_MIN_SEGMENT = 250_000   # a run of homozygosity or a phase block is kept with its place from this length (the genome picture)
GENOME_LARGE_SV = 10_000       # a PASS structural variant is kept with its place from this length
GENOME_MAX_SVS = 500


def parse_roh_out(lines: Iterable[bytes]) -> dict[str, object]:
    """bcftools roh output: the RG (region) lines only; ST (per-site state) lines are skipped. `segments`: the runs
    of GENOME_MIN_SEGMENT and more with their place, per contig."""
    n = 0
    total = 0
    longest = 0
    by_chrom: Counter = Counter()
    hist: Counter = Counter()
    segments: dict[str, list[list[int]]] = defaultdict(list)
    for line in lines:
        if not line.startswith(b"RG\t"):
            continue
        p = line.rstrip(b"\n").split(b"\t")
        if len(p) < 6:
            continue
        try:
            length = int(p[5])
        except ValueError:
            continue
        n += 1
        total += length
        longest = max(longest, length)
        chrom = p[2].decode("ascii", "replace")
        by_chrom[chrom] += length
        hist[_bin_label(length, ROH_EDGES, ROH_BINS)] += 1
        if length >= GENOME_MIN_SEGMENT:
            try:
                segments[chrom].append([int(p[3]), int(p[4])])
            except ValueError:
                pass
    return {"n": n, "total_bp": total, "longest_bp": longest, "by_chrom": dict(by_chrom),
            "hist": [[label, hist.get(label, 0)] for label in ROH_BINS], "segments": {c: sorted(v) for c, v in segments.items()}}


def read_bed_intervals(lines: Iterable[str], contigs: Iterable[str] | None = PRIMARY_CONTIGS) -> dict[str, list[tuple[int, int]]]:
    """A BED's intervals per contig, sorted and merged."""
    keep = set(contigs) if contigs is not None else None
    raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for line in lines:
        p = line.split("\t")
        if len(p) < 3 or line.startswith(("#", "track", "browser")) or (keep is not None and p[0] not in keep):
            continue
        try:
            raw[p[0]].append((int(p[1]), int(p[2])))
        except ValueError:
            continue
    out: dict[str, list[tuple[int, int]]] = {}
    for chrom, rows in raw.items():
        merged: list[tuple[int, int]] = []
        for s, e in sorted(rows):
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        out[chrom] = merged
    return out


def _info(field: bytes) -> dict[bytes, bytes]:
    out: dict[bytes, bytes] = {}
    for item in field.split(b";"):
        k, _, v = item.partition(b"=")
        out[k] = v
    return out


def parse_sv_vcf(lines: Iterable[bytes]) -> dict[str, object]:
    """A sawfish (or svx-merged) SV VCF: records by SVTYPE, SVLEN size bins, filters, SUPP and samples; `large`: the
    PASS records of GENOME_LARGE_SV and more with their place (contig, start, end, type), longest first."""
    counts: Counter = Counter()
    sizes: dict[str, Counter] = defaultdict(Counter)
    filters: Counter = Counter()
    supp: Counter = Counter()
    samples: list[str] = []
    n = 0
    spans: dict[str, list[tuple[int, int, str]]] = defaultdict(list)   # PASS records with a length: (start, end, type)
    for line in lines:
        if line.startswith(b"#"):
            if line.startswith(b"#CHROM"):
                samples = [s.decode("ascii", "replace") for s in line.rstrip(b"\n").split(b"\t")[9:]]
            continue
        p = line.split(b"\t", 8)
        if len(p) < 8:
            continue
        n += 1
        info = _info(p[7].rstrip(b"\n"))
        svtype = info.get(b"SVTYPE", b"?").decode("ascii", "replace") or "?"
        counts[svtype] += 1
        filters[p[6].decode("ascii", "replace")] += 1
        svlen = info.get(b"SVLEN")
        if svlen is not None:
            try:
                size = abs(int(svlen.split(b",")[0]))
                sizes[svtype][_bin_label(size, SV_SIZE_EDGES, SV_SIZE_BINS)] += 1
                if p[6] == b"PASS":
                    pos = int(p[1])
                    end = int(info[b"END"]) if b"END" in info else pos + (size if svtype != "INS" else 1)
                    spans[p[0].decode("ascii", "replace")].append((pos, max(end, pos + 1), svtype))
            except ValueError:
                pass
        s = info.get(b"SUPP")
        if s is not None:
            try:
                supp[int(s)] += 1
            except ValueError:
                pass
    large = sorted(((c, s, e, t) for c, rows in spans.items() for s, e, t in rows if e - s >= GENOME_LARGE_SV), key=lambda r: -(r[2] - r[1]))
    return {"n": n, "counts": dict(counts), "sizes": {t: dict(c) for t, c in sizes.items()},
            "size_bins": SV_SIZE_BINS, "filters": dict(filters),
            "supp": {str(k): v for k, v in sorted(supp.items())}, "samples": samples,
            "large": [[c, s, e, t] for c, s, e, t in large[:GENOME_MAX_SVS]], "n_large": len(large),
            "_spans": {c: sorted(rows) for c, rows in spans.items()}}   # every PASS record's place: for the caller, not kept in a digest


def parse_phase_stats(lines: Iterable[str]) -> dict[str, object]:
    """HiPhase stats: per-chromosome rows and the `all` roll-up."""
    cols, rows = table(lines)
    out_rows: list[dict[str, object]] = []
    all_row: dict[str, object] = {}
    for r in rows:
        rec = {c: _num(v) for c, v in r.items()}
        if r.get("chromosome") == "all":
            all_row = rec
        else:
            out_rows.append(rec)
    return {"all": all_row, "chrom": out_rows}


def parse_phase_blocks(lines: Iterable[str]) -> dict[str, object]:
    """HiPhase blocks: count, N50 by block length and a length histogram; `segments`: the blocks of
    GENOME_MIN_SEGMENT and more with their place, per contig."""
    cols, rows = table(lines)
    lengths: list[int] = []
    blocks: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for r in rows:
        s, e = _int(r.get("start")), _int(r.get("end"))
        if s is not None and e is not None and e >= s:
            lengths.append(e - s)
            blocks[str(r.get("chrom") or "")].append((s, e))
    hist: Counter = Counter(_bin_label(x, BLOCK_EDGES, BLOCK_BINS) for x in lengths)
    n50 = 0
    if lengths:
        half = sum(lengths) / 2
        acc = 0
        for x in sorted(lengths, reverse=True):
            acc += x
            if acc >= half:
                n50 = x
                break
    return {"n": len(lengths), "n50": n50, "total_bp": sum(lengths),
            "hist": [[label, hist.get(label, 0)] for label in BLOCK_BINS],
            "segments": {c: [[s, e] for s, e in sorted(v) if e - s >= GENOME_MIN_SEGMENT] for c, v in blocks.items() if c},
            "_blocks": {c: sorted(v) for c, v in blocks.items() if c}}   # every block: for the caller, not kept in a digest


POSITIONAL_TRID_RE = re.compile(rb"TRID=[^;_\t]+_\d+_\d+_")


def parse_trgt_vcf(lines: Iterable[bytes], fail_reads_trids: Iterable[str] = ()) -> dict[str, object]:
    """TRGT VCF: the named (disease) loci with their genotype fields; positional loci are counted only."""
    fail = set(fail_reads_trids)
    loci: list[dict[str, object]] = []
    n = 0
    for line in lines:
        if line.startswith(b"#"):
            continue
        n += 1
        if b"TRID=chr" in line and POSITIONAL_TRID_RE.search(line):
            continue
        p = line.rstrip(b"\n").split(b"\t")
        if len(p) < 10:
            continue
        info = _info(p[7])
        trid = info.get(b"TRID", b"").decode("ascii", "replace")
        if not trid or POSITIONAL_TRID_RE.match(b"TRID=" + trid.encode()):
            continue
        keys = p[8].decode("ascii", "replace").split(":")
        vals = p[9].decode("ascii", "replace").split(":")
        fmt = {k: (vals[i] if i < len(vals) else ".") for i, k in enumerate(keys)}
        disease, _, gene = trid.partition("_")
        loci.append({"trid": trid, "disease": disease, "gene": gene or trid,
                     "chrom": p[0].decode("ascii", "replace"), "pos": _int(p[1]),
                     "end": _int(info.get(b"END", b"")), "motifs": info.get(b"MOTIFS", b"").decode("ascii", "replace"),
                     "gt": fmt.get("GT", "."), "al": fmt.get("AL", "."), "mc": fmt.get("MC", "."),
                     "sd": fmt.get("SD", "."), "ap": fmt.get("AP", "."), "am": fmt.get("AM", "."),
                     "called": fmt.get("GT", ".") not in (".", "./.", ".|."),
                     "fail_reads": trid in fail})
    loci.sort(key=lambda d: (str(d["gene"]).upper(), str(d["trid"])))
    return {"n_records": n, "n_named": len(loci), "n_named_called": sum(1 for d in loci if d["called"]), "loci": loci}


def parse_trgt_dropouts(lines: Iterable[bytes]) -> dict[str, object]:
    """TRGT coverage dropouts: counts per dropout class, and the class of every named locus."""
    by_class: Counter = Counter()
    named: dict[str, str] = {}
    col = -1
    trid_col = 3
    first = True
    n = 0
    for line in lines:
        p = line.rstrip(b"\n").split(b"\t")
        if first:
            first = False
            if b"dropout" in p:
                col = p.index(b"dropout")
                trid_col = p.index(b"trid") if b"trid" in p else 3
                continue
        if len(p) <= max(col, trid_col, 0) and col >= 0:
            continue
        n += 1
        label = p[col].decode("ascii", "replace")
        by_class[label] += 1
        t = p[trid_col]
        if b"STRUC=<TR>" in t or (t.startswith(b"ID=") and not t.startswith(b"ID=chr")
                                  and not POSITIONAL_TRID_RE.match(b"TRID=" + t[3:])):
            trid = t.split(b";", 1)[0]
            if trid.startswith(b"ID="):
                named[trid[3:].decode("ascii", "replace")] = label
    return {"n": n, "by_class": dict(by_class), "named": named}


def parse_methbat_profile(lines: Iterable[str]) -> dict[str, object]:
    """MethBat profile: summary_label counts and a histogram of the combined methylation per region."""
    cols, rows = table(lines)
    labels: Counter = Counter()
    hist = [0] * 10
    with_value = 0
    for r in rows:
        labels[r.get("summary_label", "") or "?"] += 1
        m = _float(r.get("mean_combined_methyl"))
        if m is not None:
            with_value += 1
            hist[min(int(m // 10), 9)] += 1
    return {"n_regions": len(rows), "n_with_value": with_value, "labels": dict(labels),
            "hist": [[f"{i * 10}-{i * 10 + 10}", hist[i]] for i in range(10)]}


PARAPHASE_HAP_RE = re.compile(r"[_-]?hap\d+$", re.IGNORECASE)   # "smn1hap1", "CYP2D6_hap2" -> the gene


def _paraphase_hap_names(haps: object, two_copy: object) -> list[str]:
    """Haplotype names of a Paraphase region: `final_haplotypes` maps the encoded haplotype to its name (older
    files map the other way round); a haplotype in `two_copy_haplotypes` is present twice and counted twice."""
    names: list[str] = []
    by_key: dict[str, str] = {}
    if isinstance(haps, dict):
        for k, v in haps.items():
            name = str(v) if PARAPHASE_HAP_RE.search(str(v)) else (str(k) if PARAPHASE_HAP_RE.search(str(k)) else str(v))
            by_key[str(k)] = name
            names.append(name)
    elif isinstance(haps, list):
        names = [str(v) for v in haps]
    for x in (two_copy if isinstance(two_copy, list) else list(two_copy) if isinstance(two_copy, dict) else []):
        names.append(by_key.get(str(x), str(x)))
    return names


def parse_paraphase(doc: object) -> dict[str, object]:
    """Paraphase summary: one row per region (copy number, haplotypes per gene, fusions, coverage failure)."""
    regions: list[dict[str, object]] = []
    if isinstance(doc, dict):
        for name in sorted(doc, key=lambda s: str(s).upper()):
            d = doc[name]
            if not isinstance(d, dict):
                continue
            depth = d.get("region_depth") if isinstance(d.get("region_depth"), dict) else {}
            haps = d.get("final_haplotypes")
            rsi = d.get("region_specific_info") if isinstance(d.get("region_specific_info"), dict) else {}
            two_copy = d.get("two_copy_haplotypes")
            gene_cn = rsi.get("gene_cn", d.get("gene_cn"))
            by_gene: Counter[str] = Counter(PARAPHASE_HAP_RE.sub("", n) for n in _paraphase_hap_names(haps, two_copy))
            fusions_raw = rsi.get("fusions_called")
            fusions = [str(x) for x in fusions_raw] if isinstance(fusions_raw, (list, tuple)) else ([str(fusions_raw)] if fusions_raw else [])
            regions.append({"region": str(name), "genes": str(d.get("genes_in_region") or ""),
                            "phase_region": str(d.get("phase_region") or ""),
                            "depth_median": _float(depth.get("median")) if depth else None,
                            "depth_p80": _float(depth.get("percentile80")) if depth else None,
                            "genome_depth": _float(d.get("genome_depth")),
                            "sample_sex": str(d.get("sample_sex") or ""),
                            "total_cn": _int(d.get("total_cn")) if d.get("total_cn") is not None else None,
                            "gene_cn": _int(gene_cn) if gene_cn is not None else None,
                            "n_haplotypes": len(haps) if isinstance(haps, (dict, list)) else 0,
                            "two_copy": len(two_copy) if isinstance(two_copy, (list, dict)) else 0,
                            "haplotypes_by_gene": dict(sorted(by_gene.items())),
                            "fusions": fusions,
                            "failed": bool(d.get("failed_for_coverage"))})
    return {"n_regions": len(regions), "n_failed": sum(1 for r in regions if r["failed"]),
            "n_with_cn": sum(1 for r in regions if r["total_cn"] is not None),
            "n_with_gene_cn": sum(1 for r in regions if r["gene_cn"] is not None), "regions": regions}


def parse_mitorsaw(doc: object) -> dict[str, object]:
    """mitorsaw haplotype statistics."""
    haps: list[dict[str, object]] = []
    stats: dict[str, object] = {}
    if isinstance(doc, dict):
        for h in doc.get("haplotypes") or []:
            if isinstance(h, dict):
                haps.append({"label": str(h.get("label", "")), "seq_len": _int(h.get("seq_len")),
                             "num_ref_variants": _int(h.get("num_ref_variants")),
                             "estimated_abundance": _float(h.get("estimated_abundance"))})
        fs = doc.get("fingerprint_stats")
        if isinstance(fs, dict):
            stats = {"passing_explanation": fs.get("passing_explanation"),
                     "unexplained_fraction": _float(fs.get("unexplained_fraction"))}
    return {"haplotypes": haps, "fingerprint": stats}


def parse_starphase_tsv(lines: Iterable[str]) -> list[dict[str, str]]:
    """StarPhase TSV (`#gene\\tdiplotype`)."""
    cols, rows = table(lines)
    return [{"gene": r.get("gene", ""), "diplotype": r.get("diplotype", "")} for r in rows if r.get("gene")]


STARPHASE_UNCALLED = ("NO_READS", "NO_MATCH", ".", "Multiple")   # a haplotype StarPhase could not type


def starphase_called(hap1: object, hap2: object) -> bool:
    """Both haplotypes typed: neither empty nor one of StarPhase's no-call forms."""
    def ok(h: object) -> bool:
        s = str(h or "")
        return bool(s) and s not in STARPHASE_UNCALLED and not s.startswith("NO_")
    return ok(hap1) and ok(hap2)


def parse_starphase_json(doc: object) -> dict[str, object]:
    """StarPhase JSON: the tool and database versions, and one row per gene (the first diplotype's haplotype
    pair, the core-allele form, ambiguity, whether it was called; HLA genes are those named `HLA-*`)."""
    if not isinstance(doc, dict):
        return {}
    details = doc.get("gene_details") if isinstance(doc.get("gene_details"), dict) else {}
    genes: dict[str, dict[str, object]] = {}
    for gene in sorted(details, key=str):
        d = details[gene]
        if not isinstance(d, dict):
            continue
        dips = [x for x in (d.get("diplotypes") or []) if isinstance(x, dict)] if isinstance(d.get("diplotypes"), list) else []
        first = dips[0] if dips else {}
        simple = [x for x in (d.get("simple_diplotypes") or []) if isinstance(x, dict)] if isinstance(d.get("simple_diplotypes"), list) else []
        hap1, hap2 = str(first.get("hap1") or ""), str(first.get("hap2") or "")
        diplotype = str(first.get("diplotype") or (f"{hap1}/{hap2}" if hap1 or hap2 else ""))
        if not (hap1 or hap2) and "/" in diplotype:   # older records carry the diplotype string only
            hap1, hap2 = (diplotype.split("/", 1) + [""])[:2]
        genes[str(gene)] = {"hap1": hap1, "hap2": hap2, "diplotype": diplotype,
                            "simple_diplotype": str(simple[0].get("diplotype") or diplotype) if simple else diplotype,
                            "n_diplotypes": len(dips),
                            "inexact": bool(d.get("inexact_diplotypes")),
                            "called": bool(dips) and starphase_called(hap1, hap2),
                            "hla": str(gene).upper().startswith("HLA-")}
    meta = doc.get("database_metadata") if isinstance(doc.get("database_metadata"), dict) else {}
    return {"version": doc.get("pbstarphase_version"), "database": {k: str(v) for k, v in meta.items()},
            "n_genes": len(genes), "n_called": sum(1 for g in genes.values() if g["called"]),
            "n_hla": sum(1 for g in genes.values() if g["hla"]),
            "n_hla_called": sum(1 for g in genes.values() if g["hla"] and g["called"]), "genes": genes}


def parse_kivvi(doc: object) -> dict[str, object]:
    """kivvi JSON: copy number (a number or "NA") and the call status."""
    if not isinstance(doc, dict):
        return {}
    cn = doc.get("allele_cn")
    depth = doc.get("depth_summary") if isinstance(doc.get("depth_summary"), dict) else {}
    extra = doc.get("additional") if isinstance(doc.get("additional"), dict) else {}
    alleles = doc.get("complete_alleles")
    return {"allele_cn": _float(cn) if _float(cn) is not None else (str(cn) if cn is not None else None),
            "genome_depth": _float(depth.get("genome_depth")), "repeat_depth": _float(depth.get("repeat_depth")),
            "n_complete_alleles": len(alleles) if isinstance(alleles, list) else 0,
            "call_status": str(extra.get("call_status")) if extra.get("call_status") is not None else None}


def fail_reads_trids(messages: Iterable[str]) -> list[str]:
    """The loci genotyped with fail reads, from the `INCLUDE_FAIL_READS regions: A,B,C` workflow message."""
    out: list[str] = []
    for m in messages:
        if m.startswith("INCLUDE_FAIL_READS regions:"):
            out.extend(x.strip() for x in m.split(":", 1)[1].split(",") if x.strip())
    return out


# ---- cohort and assembly files ---------------------------------------------------------


def parse_freq_summary(lines: Iterable[str]) -> dict[str, dict[str, dict[str, object]]]:
    """cohort_freq summary (resource, metric, key, value) as nested dicts; numbers converted."""
    out: dict[str, dict[str, dict[str, object]]] = {}
    for p in _rows(lines):
        if len(p) < 4 or p[0] == "resource":
            continue
        out.setdefault(p[0], {}).setdefault(p[1], {})[p[2]] = _num(p[3])
    return out


def parse_freq_samples(lines: Iterable[str]) -> list[dict[str, str]]:
    cols, rows = table(lines)
    return rows


def parse_caln50(lines: Iterable[str]) -> dict[str, object]:
    """calN50.js output (the assembly stage runs it with -L3.1g, so Nx and auN are NGx and auNG against 3.1 Gb):
    GS (genome size used), SZ (total length), NN (sequences), NL rows (x, NGx, LGx), AU (auNG)."""
    out: dict[str, object] = {"genome_size": None, "total_length": None, "n_sequences": None, "aun": None, "nl": [], "n50": None, "l50": None}
    nl: list[list[int]] = []
    for p in _rows(lines):
        if p[0] == "CC":
            continue
        try:
            if p[0] == "GS":
                out["genome_size"] = int(p[1])
            elif p[0] == "SZ":
                out["total_length"] = int(p[1])
            elif p[0] == "NN":
                out["n_sequences"] = int(p[1])
            elif p[0] == "AU":
                out["aun"] = int(float(p[1]))
            elif p[0] == "NL" and len(p) >= 4:
                nl.append([int(p[1]), int(p[2]), int(p[3])])
        except (ValueError, IndexError):
            continue
    out["nl"] = nl
    for x, nx, lx in nl:
        if x == 50:
            out["n50"], out["l50"] = nx, lx
    return out


parse_gfatools_stats = parse_caln50   # the older name of the same parser


def parse_chrom_coverage(lines: Iterable[str], contigs: Iterable[str] = PRIMARY_CONTIGS) -> dict[str, object]:
    """assembly_call's chrom_coverage.tsv (haplotype, chrom, aligned_bases, contigs, chrom_length, fraction): the rows
    of the primary contigs in reference order per haplotype, plus one `other` row per haplotype that sums the rest;
    `haplotypes` in file order and `lengths` {chrom: chrom_length} for the primary contigs."""
    keep = list(contigs)
    order = {c: i for i, c in enumerate(keep)}
    _cols, rows = table(lines)
    haps: list[str] = []
    primary: list[dict[str, object]] = []
    other: dict[str, dict[str, object]] = {}
    lengths: dict[str, int] = {}
    for r in rows:
        hap = r.get("haplotype", "")
        if hap and hap not in haps:
            haps.append(hap)
        chrom = r.get("chrom", "")
        bases, n, length, frac = _int(r.get("aligned_bases")) or 0, _int(r.get("contigs")) or 0, _int(r.get("chrom_length")) or 0, _float(r.get("fraction"))
        if chrom in order:
            primary.append({"haplotype": hap, "chrom": chrom, "aligned_bases": bases, "contigs": n, "chrom_length": length, "fraction": frac})
            if length:
                lengths[chrom] = length
        else:
            o = other.setdefault(hap, {"haplotype": hap, "chrom": "other", "aligned_bases": 0, "contigs": 0, "chrom_length": 0, "fraction": None})
            o["aligned_bases"] = int(o["aligned_bases"]) + bases  # type: ignore[arg-type]
            o["contigs"] = int(o["contigs"]) + n  # type: ignore[arg-type]
            o["chrom_length"] = int(o["chrom_length"]) + length  # type: ignore[arg-type]
    primary.sort(key=lambda r: (haps.index(str(r["haplotype"])), order.get(str(r["chrom"]), 99)))
    out_rows = primary + [other[h] for h in haps if h in other]
    return {"haplotypes": haps, "rows": out_rows, "lengths": lengths}


def _bed_intervals(lines: Iterable[bytes]) -> Iterator[tuple[str, int, int]]:
    for line in lines:
        if line.startswith(b"#") or line.startswith(b"track"):
            continue
        parts = line.split(b"\t", 3)
        if len(parts) < 3:
            continue
        try:
            start, end = int(parts[1]), int(parts[2])
        except ValueError:
            continue
        if end > start:
            yield parts[0].decode("ascii", "replace"), start, end


def bed_bp_by_chrom(lines: Iterable[bytes]) -> dict[str, int]:
    """Bases covered per contig by a BED (intervals assumed non-overlapping, as dipcall and bedtools write them)."""
    out: dict[str, int] = {}
    for chrom, start, end in _bed_intervals(lines):
        out[chrom] = out.get(chrom, 0) + (end - start)
    return out


def bed_bins(lines: Iterable[bytes], lengths: dict[str, int], bin_bp: int = 1_000_000,
             contigs: Iterable[str] = PRIMARY_CONTIGS) -> dict[str, object]:
    """Covered fraction per `bin_bp` bin per contig for a BED of non-overlapping intervals (dip.bed, reliable.bed):
    an interval spanning several bins is split at the bin edges; the last bin is scaled by its real width. Contigs
    without a known length take their last interval's end. Same shape as aggregate_region_bed: {bin_bp, chroms:
    {chrom: {len, bins, bp}}}, bins in contig order."""
    keep = list(contigs)
    covered: dict[str, dict[int, int]] = defaultdict(dict)
    total: dict[str, int] = {}
    ends: dict[str, int] = {}
    keep_set = set(keep)
    for chrom, start, end in _bed_intervals(lines):
        if chrom not in keep_set:
            continue
        total[chrom] = total.get(chrom, 0) + (end - start)
        ends[chrom] = max(ends.get(chrom, 0), end)
        c = covered[chrom]
        for b in range(start // bin_bp, (end - 1) // bin_bp + 1):
            lo, hi = max(start, b * bin_bp), min(end, (b + 1) * bin_bp)
            if hi > lo:
                c[b] = c.get(b, 0) + (hi - lo)
    chroms: dict[str, object] = {}
    for chrom in keep:
        length = lengths.get(chrom) or ends.get(chrom)
        if not length:
            continue
        n = (length + bin_bp - 1) // bin_bp
        c = covered.get(chrom, {})
        bins = [round(c.get(i, 0) / min(bin_bp, length - i * bin_bp), 3) for i in range(n)]
        chroms[chrom] = {"len": length, "bins": bins, "bp": total.get(chrom, 0)}
    return {"bin_bp": bin_bp, "chroms": chroms}


def parse_regroup_log(lines: Iterable[str]) -> list[dict[str, object]]:
    """assembly_call's regroup log: the contigs moved between dipcall's haplotype copies (header only when none)."""
    _cols, rows = table(lines)
    return [{k: _num(v) for k, v in r.items()} for r in rows]


TRUVARI_KEYS = ("TP-base", "TP-comp", "FP", "FN", "precision", "recall", "f1", "gt_concordance", "base cnt", "comp cnt",
                "TP-base_TP-gt", "TP-base_FP-gt", "TP-comp_TP-gt", "TP-comp_FP-gt")


def parse_truvari_summary(doc: object) -> dict[str, object]:
    """truvari bench summary.json: the scalar figures (TRUVARI_KEYS), the `weighted` precision/recall/f1 and the bench
    parameters that matter for reading them (sizemin, sizefilt, sizemax, pctseq); gt_matrix is dropped."""
    if not isinstance(doc, dict):
        return {}
    out: dict[str, object] = {k: doc.get(k) for k in TRUVARI_KEYS if k in doc}
    w = doc.get("weighted")
    if isinstance(w, dict):
        out["weighted"] = {k: w.get(k) for k in ("precision", "recall", "f1")}
    params = doc.get("params")
    if isinstance(params, dict):
        out["params"] = {k: params.get(k) for k in ("sizemin", "sizefilt", "sizemax", "pctseq", "pctsize", "refdist") if k in params}
    return out


def parse_contig_sizes(lines: Iterable[str]) -> dict[str, object]:
    """cactus-graphmap-split's contig_sizes.tsv: rows per reference contig (plus `_AMBIGUOUS_`), columns the reference,
    every genome (haplotype), `_MINIGRAPH_`, min, max, avg. Per chromosome: the reference length and the haplotypes'
    min/avg/max bp; per genome: the total assigned bp and the bp left ambiguous."""
    cols, rows = table(lines)
    if not cols:
        return {}
    skip = {cols[0], "_MINIGRAPH_", "min", "max", "avg"}
    ref_col = cols[1] if len(cols) > 1 else ""
    genomes = [c for c in cols[2:] if c not in skip]
    chroms: dict[str, dict[str, object]] = {}
    totals = {g: 0 for g in genomes}
    ambiguous = {g: 0 for g in genomes}
    for r in rows:
        name = r.get(cols[0], "")
        vals = {g: (_int(r.get(g)) or 0) for g in genomes}
        if name == "_AMBIGUOUS_":
            ambiguous = vals
            continue
        for g, v in vals.items():
            totals[g] += v
        present = [v for v in vals.values()]
        chroms[name] = {"ref_bp": _int(r.get(ref_col)) or 0, "hap_bp_min": min(present) if present else 0,
                        "hap_bp_max": max(present) if present else 0,
                        "hap_bp_avg": round(sum(present) / len(present)) if present else 0, "hap_bp_total": sum(present)}
    return {"genomes": genomes, "chromosomes": chroms, "assigned_bp": totals, "ambiguous_bp": ambiguous}


def parse_name_map(lines: Iterable[str]) -> dict[str, dict[str, object]]:
    """cohort_pangenome's name_map.tsv: {sample_id: {safe_name, trio}}."""
    _cols, rows = table(lines)
    return {r["sample_id"]: {"safe_name": r.get("safe_name", ""), "trio": r.get("trio", "").lower() == "true"} for r in rows if r.get("sample_id")}


def parse_rdna_mask(lines: Iterable[str]) -> dict[str, object]:
    """cohort_pangenome's rdna_mask.tsv (mask_rdna): the totals over the haplotypes of the reference's rDNA chromosome,
    and how many of them had a contig masked or left out."""
    _cols, rows = table(lines)

    def total(col: str) -> int:
        return sum(int(v) for v in (_num(r.get(col, "")) for r in rows) if isinstance(v, (int, float)))

    touched = sum(1 for r in rows if (_num(r.get("contigs_masked", "")) or 0) or (_num(r.get("contigs_left_out", "")) or 0))
    return {"haplotypes": len(rows), "haplotypes_masked": touched, "rdna_copies": total("rdna_copies"), "contigs_masked": total("contigs_masked"),
            "bp_masked": total("bp_masked"), "contigs_left_out": total("contigs_left_out"), "bp_left_out": total("bp_left_out"),
            "kept_as_was": sum(1 for r in rows if r.get("note"))}


def tsv_dims(path: Path) -> tuple[list[str], int]:
    """(header columns, data rows) of a TSV, counting newlines in binary chunks; fine for multi-GB files."""
    cols: list[str] = []
    n = 0
    with open_binary(path) as fh:
        first = fh.readline()
        cols = first.rstrip(b"\n").decode("utf-8", "replace").split("\t") if first else []
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            n += chunk.count(b"\n")
    return cols, n


def vcf_samples(path: Path) -> list[str]:
    """The sample columns of a VCF, reading only its header."""
    with open_binary(path) as fh:
        for line in fh:
            if line.startswith(b"#CHROM"):
                return [s.decode("ascii", "replace") for s in line.rstrip(b"\n").split(b"\t")[9:]]
            if not line.startswith(b"#"):
                break
    return []


# ---- software versions from the WDL ---------------------------------------------------------

DOCKER_RE = re.compile(r'docker:\s*"(?P<image>[^"]+)"\s*(?:#\s*(?P<comment>.*?))?\s*$')
VERSION_STRING_RE = re.compile(r'String\s+(?P<tool>\w+?)_version\s*=\s*"(?P<version>[^"]+)"')
DIGEST_RE = re.compile(r"@sha256:([0-9a-f]{64})")


def _split_comment(comment: str) -> tuple[str, str]:
    """`1.7.0_build2` -> (1.7.0, build2); `pb_wdl_base:build4` -> (build4, ""); a trailing parenthetical is dropped."""
    c = re.sub(r"\s*\(.*\)\s*$", "", comment).strip()
    if ":" in c and " " not in c:
        c = c.split(":", 1)[1]
    m = re.match(r"^(?P<version>.*?)_(?P<build>build\d+)$", c)
    if m:
        return m.group("version"), m.group("build")
    return c, ""


def scan_tool_versions(code_dir: Path, roots: Iterable[str] = ("vendor/hifi-human-wgs-wdl/workflows", "workflows")) -> list[dict[str, object]]:
    """Tools, versions and image digests from the `docker:` pins (and `String <tool>_version`) in the WDL files."""
    found: dict[tuple[str, str], dict[str, object]] = {}
    for root in roots:
        base = code_dir / root
        if not base.is_dir():
            continue
        for path in sorted(base.rglob("*.wdl")):
            rel = str(path.relative_to(code_dir))
            try:
                text = path.read_text(errors="replace")
            except OSError:
                continue
            for line in text.splitlines():
                m = DOCKER_RE.search(line)
                if m:
                    image = m.group("image")
                    if "~{" in image and "@sha256" not in image and ":" not in image.split("/")[-1]:
                        continue  # docker: "~{docker_image}" or docker: docker_image: the version is elsewhere
                    name = image.split("/")[-1]
                    tool = re.split(r"[@:]", name)[0]
                    d = DIGEST_RE.search(image)
                    digest = d.group(1) if d else ""
                    version, build = _split_comment(m.group("comment") or "")
                    if not version and not digest:
                        version = name.split(":", 1)[1] if ":" in name else ""
                    key = (tool, digest or version)
                    rec = found.setdefault(key, {"tool": tool, "version": version, "build": build, "digest": digest,
                                                 "image": image.split("}/")[-1] if "~{" in image else image, "files": []})
                    if rel not in rec["files"]:  # type: ignore[operator]
                        rec["files"].append(rel)  # type: ignore[union-attr]
                    continue
                m = VERSION_STRING_RE.search(line)
                if m and m.group("tool") not in ("workflow", "ugc_wgw"):
                    tool, version = m.group("tool"), m.group("version")
                    key = (tool, version)
                    rec = found.setdefault(key, {"tool": tool, "version": version, "build": "", "digest": "",
                                                 "image": "", "files": []})
                    if rel not in rec["files"]:  # type: ignore[operator]
                        rec["files"].append(rel)  # type: ignore[union-attr]
    return sorted(found.values(), key=lambda r: (str(r["tool"]).lower(), str(r["version"])))


def parse_contig_qc(lines: Iterable[str], top: int = 30) -> dict[str, object]:
    """The assembly stage's contig_qc.tsv (haplotype, contig, length, gc_pct, n_bp, gaps, telo_5p_bp, telo_3p_bp, err_bp,
    dup_bp, hap_bp, col_bp): per haplotype the totals (contigs, bp, GC %, N bp, gaps, contigs with 0/1/2 telomeric ends,
    telomere bp, Flagger bp per label) and the `top` contigs by non-Hap bp."""
    _cols, rows = table(lines)
    per_hap: dict[str, dict[str, object]] = {}
    contigs: list[dict[str, object]] = []
    for r in rows:
        hap = r.get("haplotype", "")
        if not hap:
            continue
        g = per_hap.setdefault(hap, {"haplotype": hap, "contigs": 0, "bp": 0, "gc_weighted": 0.0, "n_bp": 0, "gaps": 0, "telo_ends": {"0": 0, "1": 0, "2": 0},
                                     "telo_bp": 0, "flagger_bp": {"err": 0, "dup": 0, "hap": 0, "col": 0}})
        length = _int(r.get("length")) or 0
        t5, t3 = _int(r.get("telo_5p_bp")) or 0, _int(r.get("telo_3p_bp")) or 0
        fl = {k: (_int(r.get(k + "_bp")) or 0) for k in ("err", "dup", "hap", "col")}
        g["contigs"] = int(g["contigs"]) + 1  # type: ignore[arg-type]
        g["bp"] = int(g["bp"]) + length  # type: ignore[arg-type]
        g["gc_weighted"] = float(g["gc_weighted"]) + (_float(r.get("gc_pct")) or 0.0) * length  # type: ignore[arg-type]
        g["n_bp"] = int(g["n_bp"]) + (_int(r.get("n_bp")) or 0)  # type: ignore[arg-type]
        g["gaps"] = int(g["gaps"]) + (_int(r.get("gaps")) or 0)  # type: ignore[arg-type]
        g["telo_ends"][str((t5 > 0) + (t3 > 0))] += 1  # type: ignore[index]
        g["telo_bp"] = int(g["telo_bp"]) + t5 + t3  # type: ignore[arg-type]
        for k, v in fl.items():
            g["flagger_bp"][k] += v  # type: ignore[index]
        contigs.append({"haplotype": hap, "contig": r.get("contig"), "length": length, "gc_pct": _float(r.get("gc_pct")), "n_bp": _int(r.get("n_bp")) or 0,
                        "telo_ends": (t5 > 0) + (t3 > 0), "non_hap_bp": fl["err"] + fl["dup"] + fl["col"], **{k + "_bp": v for k, v in fl.items()}})
    for g in per_hap.values():
        bp = int(g["bp"])  # type: ignore[arg-type]
        g["gc_pct"] = round(float(g["gc_weighted"]) / bp, 2) if bp else None  # type: ignore[arg-type]
        del g["gc_weighted"]
        fbp: dict[str, int] = g["flagger_bp"]  # type: ignore[assignment]
        labelled = sum(fbp.values())
        g["non_hap_pct"] = round((fbp["err"] + fbp["dup"] + fbp["col"]) / labelled * 100, 2) if labelled else None
    contigs.sort(key=lambda c: (-int(c["non_hap_bp"]), -int(c["length"])))  # type: ignore[call-overload]
    return {"haplotypes": list(per_hap.values()), "top_contigs": contigs[:top]}


def parse_call_spectra(lines: Iterable[str]) -> dict[str, object]:
    """The assembly_call stage's call_spectra.tsv (caller, filter_class, type, size_bin, contig_class, count) as nested counts:
    per caller {by_filter: {class: n}, by_type: {type: {filter_class: n}}, sv_sizes: {type: {size_bin: n}} (PASS, 50 bp and
    longer), pass_total, total}."""
    _cols, rows = table(lines)
    out: dict[str, dict[str, object]] = {}
    for r in rows:
        caller = r.get("caller", "")
        n = _int(r.get("count")) or 0
        if not caller or not n:
            continue
        c = out.setdefault(caller, {"by_filter": {}, "by_type": {}, "sv_sizes": {}, "pass_total": 0, "total": 0})
        fc, kind, size_bin = r.get("filter_class", ""), r.get("type", ""), r.get("size_bin", "")
        c["by_filter"][fc] = c["by_filter"].get(fc, 0) + n  # type: ignore[index]
        c["by_type"].setdefault(kind, {})  # type: ignore[union-attr]
        c["by_type"][kind][fc] = c["by_type"][kind].get(fc, 0) + n  # type: ignore[index]
        c["total"] = int(c["total"]) + n  # type: ignore[arg-type]
        if fc == "PASS":
            c["pass_total"] = int(c["pass_total"]) + n  # type: ignore[arg-type]
            if kind in ("INS", "DEL", "INV", "OTHER"):
                c["sv_sizes"].setdefault(kind, {})  # type: ignore[union-attr]
                c["sv_sizes"][kind][size_bin] = c["sv_sizes"][kind].get(size_bin, 0) + n  # type: ignore[index]
    return out


def parse_member_stats(lines: Iterable[str]) -> list[dict[str, object]]:
    """cohort_pangenome's members.tsv: one row per member, numbers converted."""
    _cols, rows = table(lines)
    return [{k: _num(v) for k, v in r.items()} for r in rows if r.get("sample_id")]


def parse_genome_bp(lines: Iterable[str]) -> dict[str, object]:
    """A chromosome's genome-bp.tsv (genome sample#haplotype, paths, bp): the reference row apart, the haplotypes' bp
    min/avg/max and the number of haplotypes with any sequence in the graph."""
    _cols, rows = table(lines)
    ref_bp = None
    haps: dict[str, int] = {}
    for r in rows:
        g = r.get("genome", "")
        bp = _int(r.get("bp")) or 0
        if g.startswith("GRCh38") or g.startswith("_"):
            ref_bp = bp
        elif g:
            haps[g] = bp
    vals = list(haps.values())
    return {"ref_bp": ref_bp, "haplotypes": len(haps), "bp_min": min(vals) if vals else None, "bp_max": max(vals) if vals else None,
            "bp_avg": round(sum(vals) / len(vals)) if vals else None, "bp_total": sum(vals)}


def parse_growth(lines: Iterable[str]) -> dict[str, object]:
    """One chromosome's growth table (ugc_wgw_pangenome_growth): `cohort` and `present` (members of the cohort, and
    of them with a path here), `hist[(set, count)][coverage] = amount carried by exactly that many members`, and
    `ordered[set] = [(sample_id, cumulative bp)]` in the cohort's order."""
    _cols, rows = table(lines)
    out: dict[str, object] = {"cohort": None, "present": None, "hist": {}, "ordered": {}}
    hist: dict[tuple[str, str], dict[int, float]] = out["hist"]  # type: ignore[assignment]
    ordered: dict[str, list[tuple[str, float]]] = out["ordered"]  # type: ignore[assignment]
    for r in rows:
        kind, key, value = r.get("table"), r.get("key", ""), _float(r.get("value"))
        if value is None:
            continue
        if kind == "info" and key in ("cohort", "present"):
            out[key] = int(value)
        elif kind == "hist" and key.isdigit():
            hist.setdefault((r.get("set", ""), r.get("count", "")), {})[int(key)] = value
        elif kind == "ordered":
            ordered.setdefault(r.get("set", ""), []).append((key, value))
    return out


def parse_degree_stats(lines: Iterable[str]) -> dict[str, int]:
    """vg stats -D: {degree: node sides} (the Degree and Sides columns), degrees of 8 and above summed as `8+`."""
    _cols, rows = table(lines)
    out: dict[str, int] = {}
    for r in rows:
        d, sides = _int(r.get("Degree")), _int(r.get("Sides"))
        if d is None or sides is None:
            continue
        key = str(d) if d < 8 else "8+"
        out[key] = out.get(key, 0) + sides
    return out


def parse_refgaps(lines: Iterable[bytes]) -> dict[str, dict[str, int]]:
    """A refgaps BED (chrom start end refgap): per chromosome the gaps and their bp."""
    out: dict[str, dict[str, int]] = {}
    for chrom, start, end in _bed_intervals(lines):
        g = out.setdefault(chrom, {"n": 0, "bp": 0})
        g["n"] += 1
        g["bp"] += end - start
    return out


# ---- identity (cohort_qc, the sex resolution) --------------------------------------------------


def parse_sex_tsv(lines: Iterable[str]) -> dict[str, object]:
    """ugc_wgw_resolve_sex's table (one row): every source, the resolved value and its reason, the X/Y statistics."""
    cols, rows = table(lines)
    if not rows:
        return {}
    r = rows[0]
    return {"declared": r.get("declared", ""), "coverage": r.get("coverage", ""), "somalier": r.get("somalier", ""),
            "resolved": r.get("resolved", ""), "source": r.get("source", ""), "x_n": _int(r.get("x_n")),
            "x_het": _int(r.get("x_het")), "x_hom_alt": _int(r.get("x_hom_alt")), "x_het_ratio": _float(r.get("x_het_ratio")),
            "x_depth_mean": _float(r.get("x_depth_mean")), "y_depth_norm": _float(r.get("y_depth_norm")), "reason": r.get("reason", "")}


def parse_qc_summary(lines: Iterable[str]) -> dict[str, dict[str, dict[str, object]]]:
    """cohort_qc's long-format summary (section, metric, key, value) as nested dicts; numbers converted."""
    out: dict[str, dict[str, dict[str, object]]] = {}
    for p in _rows(lines):
        if len(p) < 4 or p[0] == "section":
            continue
        out.setdefault(p[0], {}).setdefault(p[1], {})[p[2]] = _num(p[3])
    return out


def parse_qc_members(lines: Iterable[str]) -> list[dict[str, object]]:
    """cohort_qc's members table: one row per member, numbers converted."""
    cols, rows = table(lines)
    numeric = ("x_n", "x_het_ratio", "het_ratio", "depth_mean", "closest_relatedness", "closest_ibs0", "closest_expected", "ancestry_prob")
    out = []
    for r in rows:
        d: dict[str, object] = dict(r)
        for k in numeric:
            if k in d:
                d[k] = _num(str(d[k])) if str(d[k]) != "" else None
        out.append(d)
    return out


def parse_somalier_pairs(lines: Iterable[str]) -> list[dict[str, object]]:
    """somalier's pairs table (or cohort_qc's related_pairs): sample_a, sample_b, relatedness, ibs0, ibs2 and the
    pedigree's expectation (`expected`, else `expected_relatedness`; None when the pedigree said nothing)."""
    cols, rows = table(lines)
    out = []
    for r in rows:
        exp_raw = r.get("expected", r.get("expected_relatedness", ""))
        exp = _float(exp_raw) if exp_raw not in ("", None) else None
        if exp is not None and exp < 0:
            exp = None
        out.append({"sample_a": r.get("sample_a", ""), "sample_b": r.get("sample_b", ""), "relatedness": _float(r.get("relatedness")),
                    "ibs0": _int(r.get("ibs0")), "ibs2": _int(r.get("ibs2")), "expected": exp})
    return out


def related_hubs(pairs: Iterable[dict[str, object]], *, lo: float, hi: float, hub_min: int,
                 among: set[str] | None = None) -> dict[str, int]:
    """Members "related" to hub_min members or more, with how many: a contaminated or mixed sample shares
    heterozygous sites with everybody, so somalier's relatedness to the whole population rises (seen in a large
    cohort: one sample at 0.1 to 0.35 with nearly every other member). Counted over the pairs with lo <= relatedness < hi that
    the sheet's pedigree does not explain, both members in `among` when given. The hubs are taken out one by one,
    the most connected first, until nobody reaches hub_min: a hub's pairs count against nobody else."""
    undeclared: list[tuple[str, str]] = []
    for p in pairs:
        a, b, r = str(p.get("sample_a") or ""), str(p.get("sample_b") or ""), p.get("relatedness")
        expected = p.get("expected")
        if among is not None and (a not in among or b not in among):
            continue
        if isinstance(r, (int, float)) and lo <= r < hi and not (isinstance(expected, (int, float)) and expected > 0):
            undeclared.append((a, b))
    hubs: dict[str, int] = {}
    while undeclared:
        degree: dict[str, int] = {}
        for a, b in undeclared:
            degree[a] = degree.get(a, 0) + 1
            degree[b] = degree.get(b, 0) + 1
        sid, n = max(degree.items(), key=lambda kv: (kv[1], kv[0]))
        if n < hub_min:
            break
        hubs[sid] = n
        undeclared = [t for t in undeclared if sid not in t]
    return hubs


def parse_ancestry(lines: Iterable[str]) -> list[dict[str, object]]:
    """somalier ancestry's table: sample_id, predicted_ancestry, given_ancestry (empty for a query sample), the
    superpopulation probabilities as `probs`, and the principal components as `pcs`."""
    cols, rows = table(lines)
    out = []
    for r in rows:
        probs = {k[:-5]: _float(v) for k, v in r.items() if k.endswith("_prob")}
        pcs = [_float(r[k]) for k in cols if k.startswith("PC") and k[2:].isdigit()]
        out.append({"sample_id": r.get("sample_id", ""), "predicted": r.get("predicted_ancestry", ""),
                    "given": r.get("given_ancestry", ""), "probs": probs, "pcs": pcs})
    return out


# ---- mitochondria (ugc_wgw_mito_collapse, ugc_wgw_haplogrep, cohort_merge's mt sets) -------------------------


def parse_mt_summary(lines: Iterable[str]) -> dict[str, object]:
    """ugc_wgw_mito_collapse's one-row summary: counts as ints, VAF statistics as floats, the major haplotype."""
    cols, rows = table(lines)
    if not rows:
        return {}
    r = rows[0]
    return {"haplotypes": _int(r.get("haplotypes")), "records": _int(r.get("records")), "homoplasmic": _int(r.get("homoplasmic")),
            "heteroplasmic": _int(r.get("heteroplasmic")), "svs": _int(r.get("svs")), "het_vaf_mean": _float(r.get("het_vaf_mean")),
            "het_vaf_max": _float(r.get("het_vaf_max")), "major_haplotype": r.get("major_haplotype", ""),
            "major_abundance": _float(r.get("major_abundance"))}


def parse_haplogroups(lines: Iterable[str]) -> list[dict[str, object]]:
    """ugc_wgw_haplogrep's table (or cohort_merge's gathered one, with sample_id and made_in_stage): one row per haplotype."""
    cols, rows = table(lines)
    out = []
    for r in rows:
        d: dict[str, object] = dict(r)
        d["abundance"] = _float(r.get("abundance"))
        d["quality"] = _float(r.get("quality"))
        out.append(d)
    return out


def parse_mt_vcf(lines: Iterable[bytes]) -> dict[str, object]:
    """A collapsed (or merged) chrM VCF: records, the members, and per member the homoplasmic (a/a) and
    heteroplasmic (0/a or a/b) genotypes with the VAF of the heteroplasmic ones (FORMAT/VAF, the ALT's index)."""
    samples: list[str] = []
    records = 0
    hom: dict[str, int] = {}
    het: dict[str, int] = {}
    vafs: dict[str, list[float]] = {}
    for line in lines:
        if line.startswith(b"#"):
            if line.startswith(b"#CHROM"):
                samples = [c.decode("ascii", "replace") for c in line.rstrip(b"\n").split(b"\t")[9:]]
                for sid in samples:
                    hom[sid], het[sid], vafs[sid] = 0, 0, []
            continue
        f = line.rstrip(b"\n").split(b"\t")
        if len(f) < 10:
            continue
        records += 1
        keys = f[8].split(b":")
        gt_i = keys.index(b"GT") if b"GT" in keys else None
        vaf_i = keys.index(b"VAF") if b"VAF" in keys else None
        if gt_i is None:
            continue
        for sid, col in zip(samples, f[9:]):
            vals = col.split(b":")
            if gt_i >= len(vals):
                continue
            alleles = vals[gt_i].replace(b"|", b"/").split(b"/")
            if len(alleles) != 2 or b"." in alleles:
                continue
            a, b = alleles
            if a == b and a != b"0":
                hom[sid] += 1
            elif a != b:
                het[sid] += 1
                k = b if a == b"0" else a
                if vaf_i is not None and vaf_i < len(vals) and k.isdigit() and int(k) >= 1:
                    parts = vals[vaf_i].split(b",")
                    v = _float(parts[int(k) - 1]) if int(k) - 1 < len(parts) else None
                    if v is not None:
                        vafs[sid].append(v)
    return {"records": records, "samples": samples,
            "members": {sid: {"homoplasmic": hom[sid], "heteroplasmic": het[sid],
                              "het_vaf_max": max(vafs[sid]) if vafs[sid] else None} for sid in samples}}


def parse_methbat_report(lines: Iterable[str]) -> dict[str, object]:
    """methbat report (the imprinting regions): counts per report_summary, the regions with their result and QC
    warnings, and the anomalous ones (a loss of imprinting without a QC warning)."""
    cols, rows = table(lines)
    counts = {"pass": 0, "inconclusive": 0, "anomalous": 0, "anomalous_qc": 0}
    key = {"PASS": "pass", "Inconclusive": "inconclusive", "Anomalous": "anomalous", "AnomalousQcWarning": "anomalous_qc"}
    regions: list[dict[str, object]] = []
    for r in rows:
        summary = r.get("report_summary", "")
        if summary in key:
            counts[key[summary]] += 1
        regions.append({"region": r.get("region_label", ""), "summary": summary, "warnings": r.get("qc_warnings", ""),
                        "expected": r.get("expected_category", ""), "observed": r.get("summary_label", ""),
                        "combined": _float(r.get("mean_combined_methyl")), "delta": _float(r.get("mean_meth_delta")),
                        "phased_sites": _int(r.get("num_phased_sites")), "coverage": _int(r.get("median_total_coverage"))})
    return {"n": len(rows), **counts, "regions": regions,
            "anomalous_regions": [str(x["region"]) for x in regions if x["summary"] in ("Anomalous", "AnomalousQcWarning")]}


def parse_methyl_summary(lines: Iterable[str]) -> dict[str, dict[str, dict[str, object]]]:
    """cohort_methyl's long-format summary (resource, metric, key, value) as nested dicts; numbers converted."""
    out: dict[str, dict[str, dict[str, object]]] = {}
    for p in _rows(lines):
        if len(p) < 4 or p[0] == "resource":
            continue
        out.setdefault(p[0], {}).setdefault(p[1], {})[p[2]] = _num(p[3])
    return out


TR_SCREEN_KEEP = ("sample_id", "sex", "trid", "gene", "disease", "inheritance", "chrom", "start", "end", "gt", "ploidy", "class",
                  "n_alleles_pathogenic", "mode_match", "measure", "borderline", "a1_copies", "a1_class", "a1_al", "a1_lps", "a1_sd", "a1_am",
                  "a2_copies", "a2_class", "a2_al", "a2_lps", "a2_sd", "a2_am", "twin_al", "notes")
TR_SCREEN_SEVERITY = ("pathogenic", "intermediate", "above_benign", "below_benign", "below_pathogenic", "not_assessable")
# notes that put the call itself in doubt, whatever its class: listed on the page with the pathogenic and intermediate rows
TR_SCREEN_DOUBT = ("al_seq_mismatch", "ploidy_sex_mismatch", "catalog_motifs_changed")
TR_OUTLIER_KEEP = ("trid", "chrom", "start", "end", "motifs", "named_locus", "al", "al_other", "sd", "excess_bp", "excess_units", "z", "cohort_median",
                   "n_called", "n_carriers", "both_alleles")


def parse_tr_summary(lines: Iterable[str]) -> dict[str, dict[str, dict[str, object]]]:
    """cohort_tr's long-format summary (resource, metric, key, value) as nested dicts, numbers converted; the `source`
    rows (the reference table's header: attribution, inputs) keep every value, in order, under one list per metric."""
    out: dict[str, dict[str, dict[str, object]]] = {}
    for p in _rows(lines):
        if len(p) < 4 or p[0] == "resource":
            continue
        if p[0] == "source":
            out.setdefault("source", {}).setdefault(p[1], {}).setdefault("values", []).append(p[3])  # type: ignore[union-attr]
        else:
            out.setdefault(p[0], {}).setdefault(p[1], {})[p[2]] = _num(p[3])
    return out


def parse_tr_samples(lines: Iterable[str]) -> list[dict[str, object]]:
    """cohort_tr's samples table: one row per member, the counts as numbers."""
    cols, rows = table(lines)
    return [{c: (_num(r.get(c, "")) if c.startswith("n_") else r.get(c, "")) for c in cols} for r in rows]


def parse_tr_screen(lines: Iterable[str]) -> dict[str, object]:
    """cohort_tr's screen, streamed: the rows worth a look, the worst first, and the member counts per class. Worth a
    look: a `pathogenic` or `intermediate` class, or a note that says the call itself is in doubt (TR_SCREEN_DOUBT).
    The other classes are counted and summarised per locus by the stage's own table: on a large cohort the
    earlier rule (any class but normal, any note, any borderline value) listed about half of the rows, one in
    a hundred of them pathogenic or intermediate. The table has members x 73 rows."""
    cols: list[str] = []
    findings: list[dict[str, object]] = []
    by_class: dict[str, int] = {}
    n = 0
    for line in lines:
        if not line or line.startswith("##"):
            continue
        p = line.split("\t")
        if not cols:
            cols = p
            continue
        r = dict(zip(cols, p))
        n += 1
        cls = r.get("class", "")
        by_class[cls] = by_class.get(cls, 0) + 1
        notes = [x for x in r.get("notes", "").split(";") if x and x != "lps_missing"]
        if cls not in ("pathogenic", "intermediate") and not any(x in TR_SCREEN_DOUBT for x in notes):
            continue
        row: dict[str, object] = {k: r.get(k, "") for k in TR_SCREEN_KEEP}
        for k in ("start", "end", "ploidy", "n_alleles_pathogenic", "a1_copies", "a2_copies", "a1_al", "a2_al", "a1_lps", "a2_lps"):
            row[k] = _num(row[k]) if row[k] != "" else None
        row["notes"] = ";".join(notes)
        findings.append(row)
    rank = {c: i for i, c in enumerate(TR_SCREEN_SEVERITY)}
    findings.sort(key=lambda r: (rank.get(str(r["class"]), len(rank)), str(r["gene"]).upper(), str(r["sample_id"])))
    return {"n_rows": n, "by_class": by_class, "findings": findings}


def parse_tr_screen_loci(lines: Iterable[str]) -> list[dict[str, object]]:
    """cohort_tr's per-locus screen table: thresholds, call rate, the copies distribution, members per class."""
    cols, rows = table(lines)
    text = {"trid", "gene", "disease", "inheritance", "chrom", "motifs", "pathogenic_motifs", "measure", "twin_trid", "call_note"}
    return [{c: (r.get(c, "") if c in text else (_num(r[c]) if r.get(c, "") != "" else None)) for c in cols} for r in rows]


def parse_tr_outliers_top(lines: Iterable[str], per_member: int = 10) -> dict[str, list[dict[str, object]]]:
    """The strongest expansion outliers per member (the stage writes them ranked): at most `per_member` rows each."""
    cols, rows = table(lines)
    out: dict[str, list[dict[str, object]]] = {}
    for r in rows:
        mine = out.setdefault(r.get("sample_id", ""), [])
        if len(mine) < per_member:
            mine.append({k: (_num(r.get(k, "")) if k not in ("trid", "chrom", "motifs", "named_locus", "sd", "both_alleles") else r.get(k, "")) for k in TR_OUTLIER_KEEP})
    return out


def parse_methyl_deconvolution(lines: Iterable[str]) -> dict[str, object]:
    """cohort_methyl's deconvolution table: per member the normalised fraction of every cell type of the atlas, the
    fit (residual_error, raw_fraction_sum) and the atlas's md5. Empty when the stage did not deconvolve."""
    cols, rows = table(lines)
    fixed = ("sample_id", "atlas_md5", "methbat_version", "residual_error", "raw_fraction_sum", "top_cell_type", "top_fraction")
    cell_types = [c for c in cols if c not in fixed]
    members: dict[str, dict[str, object]] = {}
    for r in rows:
        members[r.get("sample_id", "")] = {
            "fractions": {c: float(_num(r.get(c, "")) or 0.0) for c in cell_types},
            "residual_error": _num(r.get("residual_error", "")), "raw_fraction_sum": _num(r.get("raw_fraction_sum", "")),
            "top_cell_type": r.get("top_cell_type", ""), "atlas_md5": r.get("atlas_md5", "")}
    return {"cell_types": cell_types, "members": members}


def parse_methyl_samples(lines: Iterable[str]) -> list[dict[str, object]]:
    """cohort_methyl's samples table: one row per member, the counts as numbers."""
    cols, rows = table(lines)
    out: list[dict[str, object]] = []
    for r in rows:
        row: dict[str, object] = dict(r)
        for c in cols:
            if c.startswith(("n_", "imprinting_")) or c == "deconvolution_top_fraction":
                row[c] = _num(r.get(c, ""))
        out.append(row)
    return out


def parse_methyl_regions(lines: Iterable[str], top: int = 25, label: str = "ALL") -> dict[str, object]:
    """cohort_methyl's per-region table, streamed: the regions with the most members carrying an event under `label`
    (n_hypo + n_hyper + n_hypo_asm + n_hyper_asm), the totals per label, and the region count."""
    cols: list[str] = []
    best: list[tuple[int, dict[str, object]]] = []
    totals: dict[str, dict[str, int]] = {}
    n_regions = 0
    for parts in _rows(lines):
        if not cols:
            cols = parts
            continue
        r = dict(zip(cols, parts))
        lab = r.get("label", "")
        events = sum(int(r.get(k) or 0) for k in ("n_hypo", "n_hyper", "n_hypo_asm", "n_hyper_asm"))
        t = totals.setdefault(lab, {"regions": 0, "events": 0, "regions_with_event": 0})
        t["regions"] += 1
        t["events"] += events
        if events:
            t["regions_with_event"] += 1
        if lab == label:
            n_regions += 1
            if events:
                row = {"chrom": r.get("chrom"), "start": _int(r.get("start")), "end": _int(r.get("end")), "region": r.get("region_label"),
                       "n_datasets": _int(r.get("n_datasets")), "n_hypo": _int(r.get("n_hypo")), "n_hyper": _int(r.get("n_hyper")),
                       "n_hypo_asm": _int(r.get("n_hypo_asm")), "n_hyper_asm": _int(r.get("n_hyper_asm")), "events": events,
                       "gene_symbol": r.get("gene_symbol", ""), "hgnc_id": r.get("hgnc_id", ""), "region_type": r.get("region_type", "")}
                best.append((events, row))
                if len(best) > top * 4:
                    best.sort(key=lambda t: -t[0])
                    del best[top:]
    best.sort(key=lambda t: (-t[0], str(t[1].get("chrom")), t[1].get("start") or 0))
    return {"n_regions": n_regions, "top": [r for _n, r in best[:top]], "totals": totals}


def parse_methyl_events(lines: Iterable[str], genes: Iterable[str] = (), top: int = 200) -> dict[str, object]:
    """cohort_methyl's events file, streamed: the row count, the members with an event, the events in the genes of
    interest (HGNC ids or symbols, case-insensitive; every row when `genes` is empty, capped at `top`)."""
    wanted = {g.strip().upper() for g in genes if g.strip()}
    cols: list[str] = []
    n = 0
    members: set[str] = set()
    hits: list[dict[str, object]] = []
    for parts in _rows(lines):
        if not cols:
            cols = parts
            continue
        r = dict(zip(cols, parts))
        n += 1
        members.add(r.get("sample_id", ""))
        symbols = {x.upper() for x in (r.get("gene_symbol", "") + ";" + r.get("hgnc_id", "")).split(";") if x}
        if (not wanted or symbols & wanted) and len(hits) < top:
            hits.append({"sample_id": r.get("sample_id"), "chrom": r.get("chrom"), "start": _int(r.get("start")), "end": _int(r.get("end")),
                         "region": r.get("region_label"), "label": r.get("background_category"), "compare": r.get("compare_label"),
                         "zscore": _float(r.get("mean_combined_methyl_zscore")), "delta": _float(r.get("mean_combined_methyl_delta")),
                         "asm_zscore": _float(r.get("mean_abs_meth_delta_zscore")), "gene_symbol": r.get("gene_symbol", ""),
                         "hgnc_id": r.get("hgnc_id", ""), "region_type": r.get("region_type", "")})
    return {"n": n, "n_members": len(members), "rows": hits}
