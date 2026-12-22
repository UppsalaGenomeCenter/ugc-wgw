"""The cohort page of `ugc-wgw summary`: rendered from the members' per-sample digests (never from their files) plus
the cohort stages' own small outputs (merged SV VCF header and INFO, trgt-lps dimensions, cohort_freq summary).
See docs/guide/07-results.md ("Analysis summary")."""
from __future__ import annotations

import bisect
import json
import math
import re
import statistics
from pathlib import Path

from . import export, page_help
from . import summary_parsers as sp
from . import summary_svg as sv
from .db import Cohort, RunRecord
from .inputs import SEX_TO_GROUP
from .layout import run_files
from .outputs import Outputs
from .report import Raw, _bytes, _esc, _table, big_table
from .summary import (DIGEST_SCHEMA, GENE_ASM_MIN, GENE_COVERED_MIN, GENE_PHASED_MIN, GENES_NOTE, _cards, _clip, _has_read_data, _kv, _nav, _page,
                      _sec, _software_sections, _status_badge, flag_section, gene_dicts, gene_state, member_nav, status_notes)
from .util import UgcError, read_json, utc_now

# (key, label, digits, unit, path into the sample digest, threshold key or None)
# (key, label, digits, unit, digest path, threshold key, direction): direction "min" means values below the threshold fail,
# "max" values above it; the assembly metrics read the flat `assembly.summary` block of the sample digest
MEMBER_METRICS: list[tuple[str, str, int, str, tuple[str, ...], str | None, str]] = [
    ("depth_mean", "mean depth", 1, "x", ("coverage", "mean"), "depth_mean_min", "min"),
    ("mapped_pct", "mapped reads %", 2, "%", ("reads", "mapped_read_percent"), "mapped_read_percent_min", "min"),
    ("read_q_median", "read quality (median)", 1, "", ("reads", "read_quality_median"), "read_quality_median_min", "min"),
    ("read_n50", "read N50 (bp)", 0, "", ("reads", "read_length_n50"), None, "min"),
    ("snv", "SNVs", 0, "", ("small_variants", "snv"), None, "min"),
    ("indel", "indels", 0, "", ("small_variants", "indel"), None, "min"),
    ("tstv", "Ts/Tv", 2, "", ("small_variants", "tstv"), None, "min"),
    ("hethom", "het/hom", 2, "", ("small_variants", "hethom"), None, "min"),
    ("sv_total", "SVs", 0, "", ("sv", "_total"), None, "min"),
    ("phased_bp", "phased bases", 0, "", ("phasing", "phased_bp"), None, "min"),
    ("block_ng50", "phase block NG50", 0, "", ("phasing", "block_ng50"), None, "min"),
    ("trgt_genotyped", "TRGT loci genotyped", 0, "", ("tandem_repeats", "genotyped"), None, "min"),
    ("cpg", "CpG sites", 0, "", ("methylation", "cpg", "combined"), None, "min"),
    ("roh_total", "ROH total, autosomes (bp)", 0, "", ("small_variants", "roh", "by_chrom", "_autosomes"), None, "min"),
    ("chrx_ratio", "chrX / autosomes", 2, "", ("coverage", "ratios", "chrX_ratio"), None, "min"),
    ("chry_ratio", "chrY / autosomes", 3, "", ("coverage", "ratios", "chrY_ratio"), None, "min"),
    ("mito_unexplained", "mitorsaw unexplained fraction", 3, "", ("targeted", "mitorsaw", "fingerprint", "unexplained_fraction"), "mito_unexplained_max", "max"),
    ("mt_heteroplasmic", "chrM heteroplasmic sites", 0, "", ("targeted", "mitorsaw", "collapsed", "heteroplasmic"), None, "max"),
    ("asm_hap_length_min", "assembly: shorter haplotype (bp)", 0, "", ("assembly", "summary", "hap_length_min"), "asm_hap_length_min", "min"),
    ("asm_hap_length_max", "assembly: longer haplotype (bp)", 0, "", ("assembly", "summary", "hap_length_max"), "asm_hap_length_max", "max"),
    ("asm_ng50_min", "assembly: NG50, smaller haplotype (bp)", 0, "", ("assembly", "summary", "ng50_min"), None, "min"),
    ("asm_contigs", "assembly: contigs (both haplotypes)", 0, "", ("assembly", "summary", "contigs"), None, "max"),
    ("asm_flagger_non_hap", "assembly: Flagger non-Hap %", 2, "%", ("assembly", "summary", "flagger_non_hap_pct"), "asm_flagger_err_pct_max", "max"),
    ("asm_reliable_fraction", "assembly: reliable fraction of the reference", 3, "", ("assembly", "summary", "reliable_fraction"), "asm_reliable_fraction_min", "min"),
    ("asm_concordance", "assembly: genotype concordance with reads", 4, "", ("assembly", "summary", "genotype_concordance"), "asm_genotype_concordance_min", "min"),
    ("asm_het_loss", "assembly: het loss rate", 4, "", ("assembly", "summary", "het_loss"), "asm_het_loss_max", "max"),
    ("asm_switch_max", "assembly: switch error (trio, worse haplotype)", 4, "", ("assembly", "summary", "switch_max"), "asm_switch_error_max", "max"),
    ("asm_dipcall_snvs", "assembly: dipcall SNVs", 0, "", ("assembly", "summary", "dipcall_snvs"), None, "min"),
    ("asm_dipcall_hethom", "assembly: dipcall het/hom", 2, "", ("assembly", "summary", "dipcall_hethom"), None, "min"),
    ("asm_pav_records", "assembly: PAV records", 0, "", ("assembly", "summary", "pav_records"), None, "min"),
    ("asm_pav_sv_pass", "assembly: PAV PASS SVs (50 bp+)", 0, "", ("assembly", "summary", "pav_sv_pass"), None, "min"),
    ("asm_dipcall_pass_fraction", "assembly: dipcall PASS fraction", 3, "", ("assembly", "summary", "dipcall_pass_fraction"), None, "min"),
    ("asm_telo_contigs", "assembly: contigs telomeric at both ends (max over haplotypes)", 0, "", ("assembly", "summary", "telo_ends_max"), None, "min"),
    ("asm_chrx_fraction", "assembly: non-PAR chrX fraction", 3, "", ("assembly", "summary", "chrx_fraction"), None, "min"),
    ("asm_chry_fraction", "assembly: non-PAR chrY fraction", 3, "", ("assembly", "summary", "chry_fraction"), None, "min"),
]


# the metrics that follow the sex chromosomes: outliers are looked for within each sex
SEX_METRICS = ("chrx_ratio", "chry_ratio", "asm_chrx_fraction", "asm_chry_fraction")


def _dig(doc: object, path: tuple[str, ...]) -> object:
    cur = doc
    for key in path:
        if key == "_total" and isinstance(cur, dict):
            vals = [sv.finite(v) for v in cur.get("counts", {}).values()]
            return sum(vals) if vals else None
        if key == "_autosomes" and isinstance(cur, dict):
            # a per-chromosome table summed over chr1 to chr22: with one X, all of chrX (150 Mb) is a run of
            # homozygosity, and a total over every chromosome is 100 to 150 Mb larger in an XY sample
            vals = [sv.finite(v) for k, v in cur.items() if k in sp.AUTOSOMES]
            return sum(vals) if vals else None
        if not isinstance(cur, dict):
            return None
        cur = cur.get(key)
    return cur


def _num(v: object) -> float | None:
    if v is None or isinstance(v, bool):
        return None
    try:
        x = float(v)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return x if x == x else None


def supp_bins(supp: dict[str, object], n_samples: int) -> list[tuple[str, float]]:
    """The svx SUPP counts (samples carrying a merged SV -> records) in bins that read at any cohort size:
    1, 2, 3-5, 6-10, then shares of the cohort up to 1 %, 5 %, 10 %, 50 %, below all, and all members.
    Degenerate bins (equal edges at small cohorts) are dropped."""
    counts = {int(k): float(v) for k, v in supp.items() if str(k).isdigit()}
    if not counts:
        return []
    n = max(n_samples, max(counts))
    edges = [1, 2, 5, 10]
    for frac in (0.01, 0.05, 0.10, 0.50):
        edges.append(int(n * frac))
    edges.append(n - 1)
    uniq: list[int] = []
    for e in edges:
        if e >= 1 and (not uniq or e > uniq[-1]) and e < n:
            uniq.append(e)
    out: list[tuple[str, float]] = []
    lo = 1
    for hi in uniq:
        label = str(lo) if lo == hi else f"{lo}-{hi}"
        if hi > 10 and lo > 10:
            label += f" (≤{100 * hi / n:.0f}%)" if hi < n - 1 else " (<all)"
        out.append((label, sum(v for k, v in counts.items() if lo <= k <= hi)))
        lo = hi + 1
    out.append((f"all {n}", sum(v for k, v in counts.items() if k >= max(lo, n))))
    return [b for b in out if b[1] > 0 or b[0].startswith("1") or b[0].startswith("all")]


def _outliers(values: dict[str, float]) -> tuple[float | None, float | None, list[str]]:
    """Median, MAD and the ids beyond median ± 3 × 1.4826 × MAD (needs at least 4 values, a non-zero MAD)."""
    if len(values) < 4:
        return (statistics.median(values.values()) if values else None), None, []
    med = statistics.median(values.values())
    mad = statistics.median(abs(v - med) for v in values.values())
    if mad <= 0:
        return med, mad, []
    lim = 3 * 1.4826 * mad
    return med, mad, sorted(k for k, v in values.items() if abs(v - med) > lim)


def _outliers_by_sex(values: dict[str, float], sex_of: dict[str, str]) -> tuple[list[str], dict[str, dict[str, object]], dict[str, float | None]]:
    """_outliers() within each sex, for a metric that follows the sex chromosomes (chrX and chrY depth ratios, the
    assembly's chrX and chrY fractions): two populations in one row, where a median over all members lies between
    the two or in the larger group and marks every member of the smaller one. Returns the outliers, the groups
    (n, median, MAD; a member without a sex under "unknown") and, per outlier, the median it was compared with."""
    outliers: list[str] = []
    groups: dict[str, dict[str, object]] = {}
    reference: dict[str, float | None] = {}
    for sex in sorted({sex_of.get(k, "") for k in values}):
        mine = {k: v for k, v in values.items() if sex_of.get(k, "") == sex}
        med, mad, out = _outliers(mine)
        groups[sex or "unknown"] = {"n": len(mine), "median": med, "mad": mad}
        outliers += out
        reference.update({k: med for k in out})
    return sorted(outliers), groups, reference


def member_context(cdigest: dict[str, object]) -> dict[str, list[dict[str, object]]]:
    """Per member, its value in each metric of the cohort's distributions with where it stands among the others:
    the percentile (the share of members with a lower value, ties counted half), the cohort's 5th, 25th, 50th, 75th
    and 95th percentile and its extremes, the threshold, and whether the member is an outlier or past the threshold.
    For a metric that follows the sex chromosomes the others are the members of the same sex (the sex the run
    used), as in the cohort's own outliers. The rows of a sample page's "Among cohort" section."""
    dist: dict[str, dict[str, object]] = cdigest.get("distributions") or {}  # type: ignore[assignment]
    sex_of = {str(r["id"]): str(r.get("sex_used") or r.get("sex_inferred") or "") for r in cdigest.get("members", []) if r.get("present")}  # type: ignore[union-attr]
    out: dict[str, list[dict[str, object]]] = {}
    for key, label, digits, unit, _path, _tkey, _direction in MEMBER_METRICS:
        g = dist.get(key)
        if not g or not g.get("values"):
            continue
        values: dict[str, float] = g["values"]  # type: ignore[assignment]
        groups: dict[str, dict[str, float]] = {}
        for sid, v in values.items():
            groups.setdefault(sex_of.get(sid, "") if key in SEX_METRICS else "", {})[sid] = v
        flagged = set(g.get("outliers") or []) | set(g.get("beyond_threshold") or [])  # type: ignore[arg-type]
        for group, mine in groups.items():
            ordered = sorted(mine.values())
            n = len(ordered)
            q = lambda f: ordered[min(n - 1, int(f * n))]  # noqa: E731
            base = {"key": key, "label": label, "digits": digits, "unit": unit, "n": n, "p5": q(0.05), "q1": q(0.25), "med": q(0.5), "q3": q(0.75),
                    "p95": q(0.95), "lo": ordered[0], "hi": ordered[-1], "threshold": g.get("threshold"), "help": page_help.METRIC_HELP.get(key, ""),
                    "of": (f"{n} {group.lower()} members" if group else f"{n} members of unknown sex") if key in SEX_METRICS else f"{n} members"}
            for sid, v in mine.items():
                below, upto = bisect.bisect_left(ordered, v), bisect.bisect_right(ordered, v)
                pct = 100.0 * (below + (upto - below - 1) / 2) / (n - 1) if n > 1 else None
                out.setdefault(sid, []).append({**base, "value": v, "pct": pct, "flagged": sid in flagged})
    return out


def _run_facts(run: str) -> dict[str, object]:
    """The instrument and the date of a load from its name, a movie without its position (m84999_261113_101058)."""
    inst, _, stamp = run.partition("_")
    return {"instrument": inst, "date": f"20{stamp[0:2]}-{stamp[2:4]}-{stamp[4:6]}" if len(stamp) >= 6 and stamp[:6].isdigit() else None}


BATCH_METRICS = ("depth_mean", "read_n50", "read_q_median", "block_ng50")   # what a sequencing run is looked at by
BATCH_MIN_MEMBERS = 3                                                        # a run's median counts among the runs' from this many members


def cohort_batches(present: list[dict[str, object]], registered: dict[str, dict[str, object]] | None = None) -> dict[str, object]:
    """The members by load: the SMRT cells an instrument started together (the read groups of each member's BAM give
    its movies; sp.sequencing_runs puts the movies of the cohort into loads). Each member's `runs` is set to its
    loads. Per load (`runs`): its date, instrument, the instrument's run id where the read groups have it, the cells
    with each cell's id and use (sp.cell_uses), its members and the median of each BATCH_METRICS among them; `odd`
    names the metrics in which the load's median lies beyond the other loads' (median ± 3 scaled MADs over the loads
    of BATCH_MIN_MEMBERS members and more, from four such loads): a batch to look at, not a flag. A member
    sequenced on several loads is in each. `cells`: every SMRT cell with an id and its uses. Per instrument:
    members and loads.

    Where the project has each member's read files per movie (`seq_inputs`: sp.input_yields), the reads are followed
    through: every load and every use of a cell gets the bases, the mean read length and the read quality of the
    cohort's members there; `by_use` compares the first, second and third uses over all cells; each member gets
    `use_share` (its reads or bases by use, see `yield_basis`) and its `cell_use_mean` weighted the same way
    (`cell_use_weighted`). `by_use`: per use the cells, the reads and bases, `reads_per_sample` and
    `bases_per_sample` (what one sample got from one use of a cell, the mean over samples and cells) and
    `ratio_first` over `pairs` (below). `yield_basis`: "bases" when every file's index gave its bases exactly
    (`yield_bases_exact`), "reads" when only the read counts are exact, "bases" (estimated) otherwise;
    `yield_basis_exact` says whether what is compared is exact.

    `registered` (sp.registered_cells): the SMRT cell of every movie among the project's registered read files. With
    it a cell's uses are counted over all of them (`uses_over` "registered"), so a member's use numbers do not wait
    for the other members to finish; without it, over the present members' movies ("present")."""
    runs: dict[str, dict[str, object]] = {}
    instruments: dict[str, dict[str, object]] = {}
    without = []
    records = [c for r in present for c in r.get("seq_cells") or [] if isinstance(c, dict)]  # type: ignore[union-attr]
    run_ids = {str(c.get("movie")): str(c.get("run_id")) for c in records if c.get("run_id")}
    cell_of = {str(c.get("movie")): str(c.get("cell_id")) for c in records if c.get("cell_id")}
    kit_of = {str(c.get("cell_id")): str(c.get("cell_kit") or "") for c in records if c.get("cell_id")}
    run_of = sp.sequencing_runs(str(m) for r in present for m in r.get("movies") or [])  # type: ignore[union-attr]
    known = {m: str(v["cell_id"]) for m, v in (registered or {}).items() if v.get("cell_id")}
    every_use = sp.cell_uses({**known, **cell_of})
    use_of = {m: every_use[m] for m in cell_of}       # the present members' movies, numbered among all that is known
    # what each member's read files hold per movie
    held: dict[str, dict[str, dict[str, object]]] = {}
    for r in present:
        files = [f for f in r.get("seq_inputs") or [] if isinstance(f, dict) and f.get("movie")]  # type: ignore[union-attr]
        for movie in {str(f["movie"]) for f in files}:
            pooled = sp.pool_yields(f for f in files if f["movie"] == movie)
            if pooled:
                held.setdefault(str(r["id"]), {})[movie] = pooled
    movie_yield = {m: sp.pool_yields(h[m] for h in held.values() if m in h) for m in {m for h in held.values() for m in h}}
    # What the uses are compared by. With a .pbi that holds every read's length the bases are exact: by bases. With
    # only the read count exact, by reads: the bases are then an estimate from each file's first reads, which on the
    # first whole genomes ran 7 to 20 % long, differently from file to file. With neither, by the estimated bases.
    every = [y for own_files in held.values() for y in own_files.values()]
    if every and all(bool(y.get("bases_exact")) for y in every):
        basis, basis_exact = "bases", True
    elif every and all(bool(y.get("reads_exact")) for y in every):
        basis, basis_exact = "reads", True
    else:
        basis, basis_exact = "bases", False
    for r in present:
        mine: list[str] = []
        for movie in r.get("movies") or []:  # type: ignore[union-attr]
            if run_of[str(movie)] not in mine:
                mine.append(run_of[str(movie)])
        if r.get("movies") is not None:
            r["runs"] = mine
        uses = [use_of[str(m)] for m in r.get("movies") or [] if str(m) in use_of]  # type: ignore[union-attr]
        r["cell_use_mean"] = round(sum(uses) / len(uses), 3) if uses else None
        own = held.get(str(r["id"])) or {}
        if uses and all(str(m) in own for m in r.get("movies") or [] if str(m) in use_of):  # type: ignore[union-attr]
            by: dict[int, int] = {}
            for m in own:
                if m in use_of:
                    by[use_of[m]] = by.get(use_of[m], 0) + int(own[m][basis])  # type: ignore[call-overload]
            total = sum(by.values())
            if total:
                r["use_share"] = {str(u): round(b / total, 4) for u, b in sorted(by.items())}
                r["cell_use_mean"], r["cell_use_weighted"] = round(sum(u * b for u, b in by.items()) / total, 3), True
        if not mine and not r.get("runs"):
            without.append(str(r["id"]))
            continue
        for run in r["runs"]:  # type: ignore[union-attr]
            b = runs.setdefault(str(run), {"run": run, **_run_facts(str(run)), "cells": set(), "members": []})
            b["members"].append(str(r["id"]))  # type: ignore[union-attr]
            b["cells"].update(str(m) for m in r.get("movies") or [] if run_of.get(str(m)) == run)  # type: ignore[union-attr]
        for inst in str(r.get("instrument") or "").split(", "):
            i = instruments.setdefault(inst, {"instrument": inst, "members": 0, "runs": set()})
            i["members"] += 1  # type: ignore[operator]
            i["runs"].update(x for x in r["runs"] if str(x).startswith(inst + "_"))  # type: ignore[union-attr]
    by_id = {str(r["id"]): r for r in present}
    out_runs = []
    for b in runs.values():
        meds = {}
        for key in BATCH_METRICS:
            vals = [float(by_id[m][key]) for m in b["members"] if by_id[m].get(key) is not None]  # type: ignore[union-attr, arg-type]
            meds[key] = statistics.median(vals) if vals else None
        out_runs.append({**b, "cells": sorted(b["cells"]), "n": len(b["members"]), "medians": meds, "odd": [],  # type: ignore[arg-type, call-overload]
                         "held": sp.pool_yields(movie_yield[m] for m in b["cells"] if movie_yield.get(m)),  # type: ignore[union-attr, misc]
                         "cell_uses": [[cell_of[m], use_of[m]] for m in sorted(b["cells"]) if m in cell_of],  # type: ignore[arg-type]
                         "run_ids": sorted({run_ids[m] for m in b["cells"] if m in run_ids})})  # type: ignore[union-attr]
    for key in BATCH_METRICS:
        full = {str(b["run"]): float(b["medians"][key]) for b in out_runs if b["n"] >= BATCH_MIN_MEMBERS and b["medians"][key] is not None}  # type: ignore[index, arg-type]
        _med, _mad, odd = _outliers(full)
        for b in out_runs:
            if b["run"] in odd:
                b["odd"].append(key)  # type: ignore[union-attr]
    out_runs.sort(key=lambda b: (str(b["date"]), str(b["run"])))
    # the SMRT cells that carry an id: each load of a cell with its movie, run and members
    by_run = {m: str(b["run"]) for b in out_runs for m in b["cells"]}  # type: ignore[union-attr]
    members_of: dict[str, list[str]] = {}
    for r in present:
        for m in r.get("movies") or []:  # type: ignore[union-attr]
            members_of.setdefault(str(m), []).append(str(r["id"]))
    cells: dict[str, dict[str, object]] = {}
    here = set(cell_of.values())                        # the cells with a present member; their uses elsewhere are listed too
    for movie, cell in {**known, **cell_of}.items():
        if cell not in here:
            continue
        c = cells.setdefault(cell, {"cell": cell, "kit": kit_of.get(cell, ""), "uses": []})
        c["uses"].append({"use": every_use[movie], "movie": movie, "run": by_run.get(movie), "date": _run_facts(sp.MOVIE_CELL.sub("", movie))["date"],  # type: ignore[union-attr]
                          "members": len(members_of.get(movie, [])), "registered": ((registered or {}).get(movie) or {}).get("samples"),
                          "held": movie_yield.get(movie)})
    for c in cells.values():
        c["uses"].sort(key=lambda u: u["use"])  # type: ignore[union-attr]
    # the uses compared over all cells: what the cohort's members hold of the first, second and third loads
    # A cell's bases here depend on how many of its samples are in the cohort, so the uses are compared within a
    # sample: what one sample got from one use of a cell, and for the samples with reads from the first and from a
    # later use of the same cell the later over the first (`ratio_first`, the median over those pairs).
    by_use: list[dict[str, object]] = []
    got: dict[tuple[str, str], dict[int, dict[str, object]]] = {}   # (member, cell) -> use -> what the member holds
    for member, own in held.items():
        for m, y in own.items():
            if m in use_of:
                got.setdefault((member, cell_of[m]), {})[use_of[m]] = y
    for use in sorted({u for u in use_of.values()}):
        rows = [movie_yield[m] for m, u in use_of.items() if u == use and movie_yield.get(m)]
        pooled = sp.pool_yields(rows)  # type: ignore[arg-type]
        if pooled:
            shares = [g[use] for g in got.values() if use in g]
            ratios = [int(g[use][basis]) / int(g[1][basis]) for g in got.values() if use in g and g.get(1) and int(g[1][basis])]  # type: ignore[call-overload]
            by_use.append({"use": use, "cells": len(rows), **pooled, "samples": len(shares),
                           "reads_per_sample": round(sum(int(s["reads"]) for s in shares) / len(shares)) if shares else None,  # type: ignore[call-overload]
                           "bases_per_sample": round(sum(int(s["bases"]) for s in shares) / len(shares)) if shares else None,  # type: ignore[call-overload]
                           "pairs": len(ratios) if use > 1 else None,
                           "ratio_first": round(statistics.median(ratios), 4) if ratios and use > 1 else None})
    return {"available": bool(out_runs), "runs": out_runs, "without": without, "movie_use": use_of,
            "uses_over": "registered" if known else "present",
            "by_use": by_use, "yield_members": len(held), "yield_basis": basis, "yield_basis_exact": basis_exact,
            "yield_bases_exact": bool(every) and all(bool(y.get("bases_exact")) for y in every), "yield_exact": all(bool(y and y.get("reads_exact")) for y in movie_yield.values()),
            "cells": sorted(cells.values(), key=lambda c: (str(c["uses"][0]["date"]), str(c["cell"]))),  # type: ignore[index]
            "instruments": [{**i, "runs": len(i["runs"])} for i in sorted(instruments.values(), key=lambda i: str(i["instrument"]))]}  # type: ignore[arg-type]


def _batches_html(block: dict[str, object], present: list[dict[str, object]], dist: dict[str, dict[str, object]], link) -> str:  # type: ignore[no-untyped-def]
    """The cohort page's "Sequencing batches": the metrics a load is looked at by against the sequencing date, the
    loads with their members' medians (a median beyond the other loads' is marked) and a button that marks a load's
    members in every chart of the page, and the SMRT cells with their uses."""
    runs: list[dict[str, object]] = block.get("runs") or []  # type: ignore[assignment]
    labels = {key: (label, digits, unit) for key, label, digits, unit, _p, _t, _d in MEMBER_METRICS}
    dates = sorted(str(b["date"]) for b in runs if b.get("date"))
    charts = ""
    for key in BATCH_METRICS:
        label, digits, unit = labels[key]
        pts = [(str(r["id"]), str(r["run_date"]), float(r[key])) for r in present if r.get("run_date") and r.get(key) is not None]  # type: ignore[arg-type]
        flagged = set((dist.get(key) or {}).get("outliers") or []) | set((dist.get(key) or {}).get("beyond_threshold") or [])  # type: ignore[arg-type]
        charts += "<div>" + sv.over_time(pts, title=label, digits=digits, unit=unit, flagged=flagged) + "</div>"

    def med(b: dict[str, object], key: str) -> object:
        _label, digits, unit = labels[key]
        text = sv.fmt(b["medians"].get(key), digits, unit)  # type: ignore[union-attr]
        return Raw(f'<span class="flag-warn" title="beyond the other loads\' medians">{_esc(text)}</span>') if key in (b.get("odd") or []) else text  # type: ignore[operator]

    have_cells = bool(block.get("cells"))

    def uses(b: dict[str, object]) -> Raw:
        return Raw("<br>".join(f'<span class="nw">{_esc(cell)} ({_esc(use)})</span>' for cell, use in b.get("cell_uses") or []))  # type: ignore[union-attr, misc]

    have_ids = any(b.get("run_ids") for b in runs)
    have_yield = bool(block.get("yield_members"))

    def gb(y: object) -> object:
        return Raw(f'<span data-v="{int(y["bases"])}">{int(y["bases"]) / 1e9:.1f}</span>') if isinstance(y, dict) and y.get("bases") else ""  # type: ignore[call-overload]

    rows = [[Raw(f'<span class="nw">{_esc(b.get("date") or "–")}</span>'), b["run"]] + ([", ".join(b.get("run_ids") or [])] if have_ids else [])  # type: ignore[arg-type]
            + ([] if have_ids else [b["instrument"]]) + [len(b.get("cells") or []), b["n"]] + ([gb(b.get("held"))] if have_yield else [])  # type: ignore[arg-type]
            + ([uses(b)] if have_cells else []) + [med(b, k) for k in BATCH_METRICS]
            + [Raw(f'<div class="who"><button type="button" class="dl mark" data-ids="{_esc(" ".join(b["members"]))}">mark</button> '  # type: ignore[arg-type]
                   + ", ".join(str(link(x)) for x in b["members"][:12]) + (f" and {b['n'] - 12} more" if b["n"] > 12 else "") + "</div>")]  # type: ignore[index, operator]
            for b in runs]
    n_odd = sum(1 for b in runs if b.get("odd"))
    instruments: list[dict[str, object]] = block.get("instruments") or []  # type: ignore[assignment]
    without: list[str] = block.get("without") or []  # type: ignore[assignment]
    all_cells: list[dict[str, object]] = block.get("cells") or []  # type: ignore[assignment]
    cards = ([("loads", sv.fmt(len(runs))), ("instruments", sv.fmt(len(instruments))), ("first load", dates[0] if dates else "–"),
              ("last load", dates[-1] if dates else "–")]
             + ([("instrument runs", sv.fmt(len({i for b in runs for i in b.get("run_ids") or []})))] if any(b.get("run_ids") for b in runs) else [])  # type: ignore[union-attr]
             + ([("SMRT cells", sv.fmt(len(all_cells))), ("cells used more than once", sv.fmt(sum(1 for c in all_cells if len(c["uses"]) > 1)))]  # type: ignore[arg-type]
                if all_cells else [])
             + [("loads with a median apart from the others", sv.fmt(n_odd))])
    return (_cards(cards)
            + "<p class='small muted'>From the read groups of each member's BAM. A load is the SMRT cells an instrument started together (within "
              f"{sp.RUN_GAP_HOURS:g} hours of each other): the unit a pool of samples shares. One run of the instrument can hold several loads, when "
              "its cells are used again a day or more later. A member is drawn at its first load's date. What to look for: a step or a drift over "
              "time, or one load apart from the others, in a metric that should not depend on the day (read quality and length are the "
              "sequencing's; depth and phasing follow them). Click a point, or a load's <b>mark</b> button, to ring its members in every chart of "
              "the page.</p>"
            + f'<div class="grid">{charts}</div>'
            + "<h3>Loads</h3>"
            + big_table(["date", "load (its first movie)"] + (["instrument run"] if have_ids else ["instrument"]) + ["cells", "members"]
                        + (["bases (Gb)"] if have_yield else [])
                        + (["SMRT cell (use)"] if have_cells else [])
                        + ["median " + labels[k][0] for k in BATCH_METRICS] + ["who"], rows, what=f"{len(runs)} loads")
            + (f"<p class='small muted'>A median in orange lies beyond the other loads' medians (median ± 3 scaled MADs over the loads with "
               f"{BATCH_MIN_MEMBERS} members or more, from four such loads): a batch to look at, not a flag.</p>")
            + ("<h3>Instruments</h3>" + _table(["instrument", "members", "loads"], [[i["instrument"], i["members"], i["runs"]] for i in instruments], cls="")
               if len(instruments) > 1 else "")
            + (_cells_html(block.get("cells") or [], block) if have_cells else "")  # type: ignore[arg-type]
            + (f"<p class='small muted'>Without read groups (an input that came as calls, or a header without them): {', '.join(_esc(x) for x in without[:30])}"
               + (f" and {len(without) - 30} more" if len(without) > 30 else "") + ".</p>" if without else ""))


def explorer_data(d: dict[str, object]) -> dict[str, object]:
    """What the explorer page plots: the members' ids, every metric of the cohort digest's distributions with a
    value per member (None where a member has none), and the groupings a point can be coloured by (QC status, sex,
    predicted ancestry, instrument, sequencing run, chemistry, the aligner and caller, and each flag as carried or
    not), each with a label per member. A grouping that says the same of every member is left out."""
    present = [r for r in d.get("members", []) if r.get("present")]  # type: ignore[union-attr]
    ids = [str(r["id"]) for r in present]
    dist: dict[str, dict[str, object]] = d.get("distributions") or {}  # type: ignore[assignment]
    metrics = []
    for key, g in dist.items():
        values: dict[str, float] = g.get("values") or {}  # type: ignore[assignment]
        if g.get("label") and len(values) >= 2:
            metrics.append({"key": key, "label": g["label"], "digits": int(sv.finite(g.get("digits"))), "unit": g.get("unit") or "",
                            "v": [values.get(m) for m in ids]})
    use_mean = [r.get("cell_use_mean") for r in present]
    basis = str((d.get("batches") or {}).get("yield_basis") or "bases")  # type: ignore[union-attr]
    if sum(1 for v in use_mean if v is not None) >= 2:
        weighted = any(r.get("cell_use_weighted") for r in present)
        metrics.append({"key": "cell_use_mean", "label": f"mean use of the member's {basis}" if weighted else "mean use of the member's SMRT cells",
                        "digits": 2, "unit": "", "v": use_mean})
    for use in sorted({u for r in present for u in (r.get("use_share") or {})}):  # type: ignore[union-attr]
        share = [round(100 * float(r["use_share"][use]), 2) if use in (r.get("use_share") or {}) else (0.0 if r.get("use_share") else None)  # type: ignore[index, operator]
                 for r in present]
        if sum(1 for v in share if v is not None) >= 2:
            metrics.append({"key": f"use_share_{use}", "label": f"{basis} from use {use} of a SMRT cell (%)", "digits": 1, "unit": "%", "v": share})
    ancestry: dict[str, str] = ((d.get("callsets") or {}).get("cohort_qc") or {}).get("ancestry") or {}  # type: ignore[union-attr, assignment]
    groups: list[dict[str, object]] = [
        {"key": "status", "label": "QC status", "v": [str(r.get("qc_status") or "") for r in present]},
        {"key": "sex", "label": "sex (the one the run used)", "v": [str(r.get("sex_used") or r.get("sex_inferred") or "") for r in present]},
        {"key": "ancestry", "label": "predicted ancestry (cohort_qc)", "v": [ancestry.get(m, "") for m in ids]},
        {"key": "instrument", "label": "instrument", "v": [str(r.get("instrument") or "") for r in present]},
        {"key": "run", "label": "load (the member's first)", "v": [str((r.get("runs") or [""])[0]) for r in present]},  # type: ignore[index]
        {"key": "chemistry", "label": "chemistry", "v": [str(r.get("chemistry") or "") for r in present]},
        {"key": "tools", "label": "aligner and caller", "v": [str(r.get("tools") or "") for r in present]}]
    flags = sorted({str(f) for r in present for f in r.get("flags") or []})  # type: ignore[union-attr]
    groups += [{"key": f"flag:{f}", "label": f"flag {f}", "v": ["flagged" if f in (r.get("flags") or []) else "not flagged" for r in present]} for f in flags]  # type: ignore[operator]
    return {"ids": ids, "metrics": metrics, "groups": [g for g in groups if len(set(g["v"])) > 1]}  # type: ignore[arg-type]


def render_explorer(d: dict[str, object], *, project_name: str) -> str:
    """The explorer page of a cohort (<cohort>.explore.html): two metrics against each other, coloured by a grouping."""
    cid = str(d["cohort"]["id"])  # type: ignore[index]
    data = explorer_data(d)
    back = f'<div class="sub">cohort</div><a href="{_esc(cid)}.summary.html">{_esc(cid)} summary</a>'
    if len(data["metrics"]) < 2:  # type: ignore[arg-type]
        body = "<p class='muted'>Fewer than two metrics have values for two members or more: nothing to plot.</p>"
        return _page(f"{cid} explorer", _nav(f"{cid} · {project_name}", [("sec-plot", "Two metrics")], back),
                     f"<h1>{_esc(cid)}: explore the members</h1>" + _sec("sec-plot", "Two metrics", body))
    body = ('<div id="ugc-explore"><div class="controls">'
            '<label>across <select name="x" aria-label="the metric across"></select></label>'
            '<label><input type="checkbox" name="logx"> log</label>'
            '<label>up <select name="y" aria-label="the metric up"></select></label>'
            '<label><input type="checkbox" name="logy"> log</label>'
            '<label>colour by <select name="c" aria-label="colour the points by"></select></label></div>'
            '<svg class="plot" viewBox="0 0 780 520" role="img" aria-label="scatter plot of two metrics, a point per member"></svg>'
            '<div class="legend"></div><p class="rho small muted"></p></div>'
            "<p class='small muted'>A point per member; hover for its id and values, click to open its page. The choice is in the address of the page, "
            "so a view can be bookmarked or sent. What it is for: seeing what goes with what before reading a difference as biology. Depth against "
            "almost anything, read length against phasing and assembly contiguity, a metric against itself coloured by instrument or run. The rank "
            "correlation says how strongly two metrics go together in this cohort, not why. The first five groups of a colouring have a colour of "
            "their own; a failing member is a ring when the colouring is the QC status.</p>"
            "<noscript><p class='callout warn'>This page draws its chart with a script; the cohort summary shows the same members without one.</p></noscript>")
    data_block = '<script type="application/json" id="ugc-data">' + json.dumps(data, separators=(",", ":")).replace("</", "<\\/") + "</script>"
    nav = _nav(f"{cid} · {project_name}", [("sec-plot", "Two metrics")], back)
    return _page(f"{cid} explorer", nav, f"<h1>{_esc(cid)}: explore the members</h1>" + _sec("sec-plot", "Two metrics", body, wide=True),
                 before_script=data_block)


def _cells_html(cells: list[dict[str, object]], block: dict[str, object] | None = None) -> str:
    """The SMRT cells by their own id: a cell that is loaded again keeps it, so its movies in order are its uses; and,
    where the project has the members' read files per movie, the uses compared."""
    n_uses = max((len(c["uses"]) for c in cells), default=0)  # type: ignore[arg-type]
    reused = sum(1 for c in cells if len(c["uses"]) > 1)  # type: ignore[arg-type]
    by_use: list[dict[str, object]] = (block or {}).get("by_use") or []  # type: ignore[assignment]

    def use(c: dict[str, object], n: int) -> object:
        u = next((u for u in c["uses"] if u["use"] == n), None)  # type: ignore[union-attr, index]
        if not u:
            return ""
        y = u.get("held")
        who = (f'{_esc(u["members"])} of {_esc(u["registered"])} samples' if u.get("registered") else
               f'{_esc(u["members"])} member{"s" if u["members"] != 1 else ""}')
        return Raw(f'<span class="nw">{_esc(u["date"])}</span> · <span class="nw">{who}</span>'
                   + (f' · <span class="nw">{"" if y.get("bases_exact") else "≈ "}{int(y["bases"]) / 1e9:.1f} Gb</span>' if y else ""))

    compared = ""
    if by_use:
        def ratio(u: dict[str, object]) -> str:
            if u["use"] == 1:
                return "–"
            return f"{100 * float(u['ratio_first']):.0f} % ({u['pairs']})" if u.get("ratio_first") is not None else "no sample with both"  # type: ignore[arg-type]

        basis = str((block or {}).get("yield_basis") or "bases")
        all_exact = bool((block or {}).get("yield_bases_exact"))
        est = "" if all_exact else ", estimated"
        compared = ("<h3>The uses compared</h3>"
                    + _table(["use", "cells", "reads in all", "reads a sample and cell", f"bases a sample and cell (Gb{est})",
                              f"same sample and cell, {basis} against its first use (pairs)", f"mean read length{est}"]
                             + (["read N50"] if all_exact else []) + [f"read quality{est}"],
                             [[u["use"], u["cells"], sv.fmt(u["reads"]), sv.fmt(u.get("reads_per_sample")),
                               f"{int(u['bases_per_sample']) / 1e9:.2f}" if u.get("bases_per_sample") else "–", ratio(u),  # type: ignore[call-overload]
                               sv.fmt(u["mean_read_length"])] + ([sv.fmt(u.get("n50"))] if all_exact else []) + [sv.fmt(u.get("quality"), 1)]
                              for u in by_use], cls="")
                    + f"<p class='small muted'>What the read files of this cohort's members hold, from the project's record of {_esc((block or {}).get('yield_members'))} "
                      "members' inputs. Reads that belong to nobody here (a sample of the pool that is not in the cohort, reads without a barcode) are not counted, "
                      "so a cell's figures are those of its samples in this cohort and not its output, and the uses are compared within a sample: "
                      "<b>a sample and cell</b> is what one sample got from one use of a cell (the mean), and the comparison takes every sample with reads "
                      "from the first and from this use of the same cell and gives the later over the first, the median over those pairs. "
                    + ("<b>Every figure is exact</b>: each file's index (.pbi) holds the length and the quality of every read, so the bases are counted, "
                       "the read N50 and the read quality (the median) are each file's own, here averaged over the files by their reads, and the comparison "
                       "and the members' shares are by bases. "
                       if all_exact else
                       ("<b>The read counts are exact</b> (from each file's index), so the comparison and the members' shares are by reads. "
                        if basis == "reads" else
                        "A file's read count is exact where a .pbi index lies beside it and estimated from its size where not; here some are estimated, "
                        "so the comparison and the members' shares are by bases. ")
                       + "<b>Bases, read length and read quality are estimates</b> from each file's first 1,000 reads, which are not typical of the file "
                         "(on the first whole genomes they ran 7 to 20 % long, differently from file to file): read them as a hint. Where the files have "
                         "a .pbi index, <code>ugc-wgw samples check</code> of this version reads every read's length and quality from it and they become exact. ")
                    + f"The explorer has each member's share of {basis} from every use as a metric.</p>")
    elif block is not None and not block.get("yield_members"):
        compared = ("<p class='small muted'>The uses cannot be compared yet: the project has no record of what the members' read files hold "
                    "(they were registered without being read). <code>ugc-wgw samples check</code> reads the head of every file and its index, "
                    "a second or two a file, and the next summary follows each sample's reads through the uses.</p>")

    return ("<h3>SMRT cells</h3>"
            + big_table(["SMRT cell", "kit", "uses known"] + [f"use {n}" for n in range(1, n_uses + 1)],
                        [[c["cell"], c.get("kit") or "–", len(c["uses"])] + [use(c, n) for n in range(1, n_uses + 1)] for c in cells],  # type: ignore[arg-type]
                        what=f"{len(cells)} SMRT cells")
            + compared
            + f"<p class='small muted'>{len(cells)} cells by the id in the read groups, {reused} of them loaded more than once. "
            + ("A use is counted over every read file registered in the project, so it does not wait for the other members to finish: "
               "\"3 of 24 samples\" is the members with results of the samples registered for that load. A load none of whose samples is in the "
               "project is still not seen, and the count starts later for that cell. "
               if (block or {}).get("uses_over") == "registered" else
               "A use is counted among the movies of the members that have results: a load whose samples are not finished, or not in the project, is not "
               "seen, and the count starts later for that cell. <code>ugc-wgw samples check</code> records the cell of every registered file, and the "
               "count is then over all of them. ")
            + "A member's metrics are those of all its reads together: when a sample's reads come from several uses, a difference between uses shows "
              "only as far as the members differ in their mix (the explorer has each member's mean use as a metric).</p>")


def cohort_genes(members: dict[str, dict[str, object]]) -> dict[str, object]:
    """The gene table of a cohort, from the members' own gene tables: per gene of the list, the members that have a
    row, how many are covered, in one phase block, assembled on both haplotypes (of those with such a result), how
    many have a structural variant in it or another copy number than 2, the median of the gene's depth over the
    member's mean depth, and the members that are not covered (the first 30)."""
    genes: dict[str, dict[str, object]] = {}
    lists: set[str] = set()
    for sid, m in members.items():
        block: dict[str, object] = m.get("genes") or {}  # type: ignore[assignment]
        if not block:
            continue
        lists.add(str(block.get("list") or ""))
        mean = float(((m.get("coverage") or {}).get("mean") or 0) or 0)  # type: ignore[union-attr]
        for r in gene_dicts(block):
            g = genes.setdefault(str(r["gene"]), {"gene": r["gene"], "chrom": r["chrom"], "start": r["start"], "end": r["end"], "n": 0, "covered": 0,
                                                  "phased_n": 0, "phased": 0, "asm_n": 0, "assembled": 0, "sv": 0, "cn": 0, "rel": [], "not_covered": []})
            s = gene_state(r)
            g["n"] += 1  # type: ignore[operator]
            g["covered"] += 1 if s["covered"] else 0  # type: ignore[operator]
            if s["covered"] is False:
                g["not_covered"].append(sid)  # type: ignore[union-attr]
            if s["phased"] is not None:
                g["phased_n"] += 1  # type: ignore[operator]
                g["phased"] += 1 if s["phased"] else 0  # type: ignore[operator]
            if s["assembled"] is not None:
                g["asm_n"] += 1  # type: ignore[operator]
                g["assembled"] += 1 if s["assembled"] else 0  # type: ignore[operator]
            g["sv"] += 1 if s["sv"] else 0  # type: ignore[operator]
            g["cn"] += 1 if s["cn"] else 0  # type: ignore[operator]
            if mean and isinstance(r.get("depth"), (int, float)):
                g["rel"].append(float(r["depth"]) / mean)  # type: ignore[union-attr, arg-type]
    rows = []
    for g in genes.values():
        rel: list[float] = g.pop("rel")  # type: ignore[assignment]
        missing: list[str] = g["not_covered"]  # type: ignore[assignment]
        rows.append({**g, "depth_rel_median": round(statistics.median(rel), 3) if rel else None, "n_not_covered": len(missing), "not_covered": missing[:30]})
    return {"available": bool(rows), "lists": sorted(lists), "members": sum(1 for m in members.values() if m.get("genes")), "genes": rows}


def _genes_html(block: dict[str, object], link) -> str:  # type: ignore[no-untyped-def]
    """The cohort page's gene table: the genes not covered in every member first, then every gene folded."""
    rows: list[dict[str, object]] = block.get("genes") or []  # type: ignore[assignment]
    have_phase = any(r.get("phased_n") for r in rows)
    have_asm = any(r.get("asm_n") for r in rows)

    def share(k: object, n: object) -> str:
        return f"{100 * sv.finite(k) / sv.finite(n):.1f}%" if sv.finite(n) else "–"

    def line(r: dict[str, object]) -> list[object]:
        missing: list[str] = r.get("not_covered") or []  # type: ignore[assignment]
        n_missing = int(sv.finite(r.get("n_not_covered")))
        # a gene most members lack is a property of the gene: the count says it; a few members are named
        who = (f"{n_missing} of {sv.fmt(r['n'])} members" if n_missing > max(5, sv.finite(r["n"]) / 2) else
               ", ".join(str(link(x)) for x in missing) + (f" and {n_missing - len(missing)} more" if n_missing > len(missing) else ""))
        return ([r["gene"], f"{r['chrom']}:{sv.fmt(r['start'])}", sv.fmt(r["n"]), share(r["covered"], r["n"]), sv.fmt(r.get("depth_rel_median"), 2)]
                + ([share(r["phased"], r["phased_n"])] if have_phase else []) + [sv.fmt(r["sv"]), sv.fmt(r["cn"])]
                + ([share(r["assembled"], r["asm_n"])] if have_asm else []) + [Raw(who)])

    head = (["gene", "position", "members", "covered", "depth over the member's mean (median)"] + (["in one phase block"] if have_phase else [])
            + [f"with a structural variant of {sv.fmt_bp(sp.GENOME_LARGE_SV)} or more", "with a copy number other than expected"]
            + (["assembled on both haplotypes"] if have_asm else []) + ["not covered in"])
    ordered = sorted(rows, key=lambda r: (sv.finite(r["covered"]) / max(sv.finite(r["n"]), 1), str(r["gene"])))
    poor = [r for r in ordered if sv.finite(r["covered"]) < sv.finite(r["n"])]
    n_all = sum(1 for r in rows if sv.finite(r["covered"]) == sv.finite(r["n"]))
    cards = [("genes in the list", sv.fmt(len(rows))), ("members with a gene table", sv.fmt(block.get("members"))),
             ("genes covered in every member", sv.fmt(n_all)), ("genes not covered in some member", sv.fmt(len(poor)))]
    return (f"<p class='small muted'>{_esc(GENES_NOTE)} The list: <code>{_esc(', '.join(block.get('lists') or []))}</code>. "  # type: ignore[arg-type]
            f"A gene is covered in a member when {100 * GENE_COVERED_MIN:g}% of its 500 bp windows have {sp.GENE_MIN_DEPTH:g}x or more, in one phase block when "
            f"one block spans {100 * GENE_PHASED_MIN:g}% of it, assembled when both haplotypes cover {100 * GENE_ASM_MIN:g}% of it.</p>"
            + _cards(cards) + "<h3>Genes not covered in every member</h3>"
            + (_table(head, [line(r) for r in poor[:60]]) + (f"<p class='small muted'>The {len(poor) - 60} others are in the full table.</p>" if len(poor) > 60 else "")
               if poor else "<p>None.</p>")
            + f"<details><summary>all {len(rows)} genes</summary>" + _table(head, [line(r) for r in ordered]) + "</details>"
            + "<p class='small muted'>A gene that is poorly covered in many members is a property of the gene (its sequence, the capture of the library); "
              "one that is poorly covered in a few is a property of those members: their pages have the gene's row.</p>")


def _attention_html(present: list[dict[str, object]], link, cid: str) -> str:  # type: ignore[no-untyped-def]
    """The cohort page's "Needs attention": every flag that fails or warns, the failures first, with what it means,
    what to do about it (the words of guide chapter 13) and the members that carry it; and the ids of the members
    that do not fail, to save."""
    by_flag: dict[str, dict[str, list[str]]] = {}
    for r in present:
        levels: dict[str, str] = r.get("flag_levels") or {}  # type: ignore[assignment]
        for code in r.get("flags", []):  # type: ignore[union-attr]
            severity = levels.get(str(code), "warn")
            if severity in ("warn", "fail"):
                by_flag.setdefault(str(code), {}).setdefault(severity, []).append(str(r["id"]))
    not_failing = [str(r["id"]) for r in present if r.get("qc_status") != "fail"]
    keep = (f'<p class="small muted">{len(not_failing)} of {len(present)} members do not fail: '
            f'<button type="button" class="dl" data-file="{_esc(cid)}.not-failing.txt" data-text="{_esc(chr(10).join(not_failing) + chr(10))}">save their ids</button> '
            "(one a line; a member with a warning is among them). For a list that also keeps one of each undeclared related pair: "
            f"<code>ugc-wgw summary --cohort {_esc(cid)} --pass-list FILE --pass-on all</code>.</p>") if present else ""
    if not by_flag:
        return "<p>Nothing: no member fails or warns.</p>" + keep
    rows, status = [], []
    order = sorted(by_flag.items(), key=lambda kv: (0 if "fail" in kv[1] else 1, -sum(len(v) for v in kv[1].values()), kv[0]))
    for code, by_level in order:
        for severity in ("fail", "warn"):
            ids = by_level.get(severity)
            if not ids:
                continue
            shown = ", ".join(str(link(x)) for x in ids[:40]) + (f" and {len(ids) - 40} more (type <code>{_esc(code)}</code> in the member finder)" if len(ids) > 40 else "")
            rows.append([_status_badge(severity), Raw(f"<code>{_esc(code)}</code>"), len(ids), Raw(page_help.inline(page_help.flag_meaning(code))),
                         Raw(page_help.inline(page_help.flag_action(code))), Raw(shown)])
            status.append(severity)
    return (_table(["severity", "flag", "members", "what it means", "what to do", "who"], rows, cls="", row_status=status)
            + "<p class='small muted'>One row per flag, the failures first; a member with several flags is in several rows. The words are those of "
              "the guide's chapter on QC flags, which also has the thresholds. To go through the members of a row one by one, type the flag in "
              "the member finder on the left, open the first, and step with the keys j and k.</p>" + keep)


def low_call_rate(values: dict[str, float]) -> dict[str, object]:
    """The members whose call rate in the graph VCF is low for their own cohort: below the median by more than three
    scaled MADs (`low_outliers`, with the bound as `low_bound`). The rate has no absolute scale: it falls as a cohort
    grows (the same twenty members: 0.949 in a chr20 graph of 20, 0.914 in one of 100), so a fixed limit
    lists nobody in a small cohort and half of a large one (DESIGN §18, 2026-11-26)."""
    med, mad, outliers = _outliers(values)
    if med is None or not mad:
        return {"low_outliers": [], "low_bound": None}
    return {"low_outliers": sorted(k for k in outliers if values[k] < med), "low_bound": round(med - 3 * 1.4826 * mad, 4)}


# The atlas's cell types by lineage, for reading a composition at a glance (nanomix's 39 bisulfite cell types; a type the
# map does not know is `other`). The fractions themselves are never regrouped: the flag and the tables use the cell types.
CELL_GROUPS: dict[str, tuple[str, ...]] = {
    "blood": ("granulocyte", "monocyte", "T-cell", "B-cell", "NK-cell", "erythrocyte_progenitor"),
    "epithelial": ("kidney_epithelial", "thyroid_epithelial", "fallopian_epithelial", "ovary_epithelial", "epiderminal_keratinocyte",
                   "head_neck_epithelial", "lung_epithelial", "prostate_epithelial", "bladder_epithelial", "breast_luminal", "breast_basal",
                   "lung_alveolar_epithelial", "gallbladder", "gastric_epithelial", "colon_epithelial", "small_int_epithelial"),
    "mesenchymal": ("adipocyte", "endothelial_cell", "colon_fibroblasts", "heart_fibroblasts", "dermal_fibroblast", "skeletal_muscle",
                    "smooth_muscle", "heart_cardiomyocyte", "bone_osteoblast"),
    "neural": ("oligodendrocyte", "neuron"),
    "liver and pancreas": ("hepatocyte", "pancreas_duct", "pancreas_acinar", "pancreas_delta", "pancreas_beta", "pancreas_alpha"),
}
CELL_GROUP_OF = {cell: group for group, cells in CELL_GROUPS.items() for cell in cells}


def _cell_composition(parsed: dict[str, object] | None, present: dict[str, dict[str, object]], thr: dict[str, float]) -> dict[str, object]:
    """The cohort's cell-type composition from cohort_methyl's deconvolution table: per cell type the median, 5th and
    95th percentile and maximum over the members; per member its fractions (above 0.1%), its lineage sums, and its
    distance from the cohort's median composition (total variation distance: half the summed absolute differences,
    0 = the median, 1 = nothing shared). `cell_composition_outlier` (warn): a distance beyond the cohort's median +
    `cell_composition_mad_max` scaled MADs and at least `cell_composition_distance_min`: another tissue or sample
    type, a cell line, contamination, or an unusual blood picture. Cohort-relative, so a saliva cohort is judged
    against saliva."""
    members: dict[str, dict[str, object]] = {sid: m for sid, m in ((parsed or {}).get("members") or {}).items() if sid in present}  # type: ignore[union-attr]
    if not members:
        return {"available": False}
    cell_types: list[str] = list((parsed or {}).get("cell_types") or [])  # type: ignore[arg-type]
    fr = {sid: m["fractions"] for sid, m in members.items()}  # type: ignore[index]
    stats: dict[str, dict[str, float]] = {}
    for cell in cell_types:
        vals = sorted(float(f.get(cell, 0.0)) for f in fr.values())  # type: ignore[union-attr]
        n = len(vals)
        stats[cell] = {"median": statistics.median(vals), "p5": vals[max(0, math.ceil(0.05 * n) - 1)], "p95": vals[max(0, math.ceil(0.95 * n) - 1)],
                       "max": vals[-1], "n_above_5pct": sum(1 for v in vals if v >= 0.05)}
    distance = {sid: 0.5 * sum(abs(float(f.get(c, 0.0)) - stats[c]["median"]) for c in cell_types) for sid, f in fr.items()}  # type: ignore[union-attr]
    med, mad, _ = _outliers(distance)
    floor = float(thr.get("cell_composition_distance_min", 0.25))
    k = float(thr.get("cell_composition_mad_max", 4.0))
    limit = max(floor, med + k * 1.4826 * mad) if (med is not None and mad is not None and len(distance) >= 4) else None
    flags: dict[str, list[dict[str, object]]] = {}
    out_members: dict[str, dict[str, object]] = {}
    for sid, m in members.items():
        f: dict[str, float] = fr[sid]  # type: ignore[assignment]
        groups: dict[str, float] = {}
        for cell, v in f.items():
            g = CELL_GROUP_OF.get(cell, "other")
            groups[g] = groups.get(g, 0.0) + float(v)
        out_members[sid] = {"fractions": {c: round(float(v), 4) for c, v in f.items() if float(v) >= 0.001},
                            "groups": {g: round(v, 4) for g, v in sorted(groups.items(), key=lambda kv: -kv[1]) if v >= 0.001},
                            "distance": round(distance[sid], 4), "top_cell_type": m.get("top_cell_type"),
                            "residual_error": m.get("residual_error"), "raw_fraction_sum": m.get("raw_fraction_sum")}
        if limit is not None and distance[sid] > limit:
            diffs = sorted(cell_types, key=lambda c: -abs(float(f.get(c, 0.0)) - stats[c]["median"]))[:3]
            shown = ", ".join(f"{c} {float(f.get(c, 0.0)):.0%} against {stats[c]['median']:.0%}" for c in diffs)
            flags[sid] = [{"code": "cell_composition_outlier", "severity": "warn",
                           "message": f"cell-type composition far from the cohort's (distance {distance[sid]:.2f}, limit {limit:.2f}; {shown}): another "
                                      "tissue or sample type, a cell line, contamination or an unusual blood picture; read the member's methylation "
                                      "events with it", "value": round(distance[sid], 4), "threshold": round(limit, 4)}]
    order = sorted(cell_types, key=lambda c: (-stats[c]["median"], -stats[c]["max"], c))
    atlas = next((str(m.get("atlas_md5")) for m in members.values() if m.get("atlas_md5")), "")
    return {"available": True, "n_members": len(members), "cell_types": order, "stats": {c: {k2: round(v, 4) for k2, v in stats[c].items()} for c in order},
            "members": out_members, "distance": {"median": med, "mad": mad, "limit": limit}, "flags": flags, "atlas_md5": atlas,
            "group_of": {c: CELL_GROUP_OF.get(c, "other") for c in order}}


def _manifest_of(run: RunRecord | None) -> dict[str, object]:
    if run is None:
        return {}
    p = run_files(run.run_path).manifest
    if p.exists():
        doc = read_json(p)
        if isinstance(doc, dict):
            return doc
    return {}


def _provenance(man: dict[str, object]) -> dict[str, object]:
    upstream = man.get("upstream") if isinstance(man.get("upstream"), dict) else {}
    references = man.get("references") if isinstance(man.get("references"), dict) else {}
    ugc_wgw_man = man.get("ugc_wgw_manifest") if isinstance(man.get("ugc_wgw_manifest"), dict) else {}
    return {"ugc_wgw": man.get("ugc_pacbio_wgw", {}), "engine": man.get("engine", {}), "host": man.get("host"),
            "upstream": {k: {"tag": v.get("tag"), "commit": v.get("commit")} for k, v in upstream.items() if isinstance(v, dict)},
            "workflow": ugc_wgw_man.get("upstream", {}) if isinstance(ugc_wgw_man, dict) else {},
            "references": {k: {"version": v.get("version"), "build": v.get("build"), "source": v.get("source"), "files": v.get("files", [])}
                           for k, v in references.items() if isinstance(v, dict)},
            "containers": sorted({str(c.get("image")) for c in man.get("containers", []) if isinstance(c, dict)})}


def growth_from_hist(hist: dict[int, float], n: int) -> tuple[list[float], list[float]]:
    """From `hist[c]` = the amount carried by exactly c of n members: for k = 1..n, the expected amount carried by at
    least one of k members drawn at random (the growth curve) and by all k of them (the core). An amount with c
    carriers is missed by a draw of k with probability C(n-c, k) / C(n, k) and is in all of them with C(c, k) / C(n, k)."""
    lg = [math.lgamma(i + 1) for i in range(n + 1)]

    def log_choose(a: int, b: int) -> float:
        return lg[a] - lg[b] - lg[a - b]

    levels = [(min(c, n), v) for c, v in hist.items() if c > 0 and v]
    union, core = [], []
    for k in range(1, n + 1):
        u = co = 0.0
        denom = log_choose(n, k)
        for c, v in levels:
            u += v if k > n - c else v * (1.0 - math.exp(log_choose(n - c, k) - denom))
            if c >= k:
                co += v * math.exp(log_choose(c, k) - denom)
        union.append(u)
        core.append(co)
    return union, core


GROWTH_CHECKPOINTS = (1, 2, 5, 10, 20, 50, 100, 200, 400, 800)
MQTL_TOP_ROWS = 500   # islands of cohort_mqtl's result kept in the digest and on the page; the files have them all
MQTL_CELL_TYPES = ("granulocyte", "monocyte", "T-cell", "B-cell", "NK-cell")


def _growth_html(growth: dict[str, object]) -> str:
    """The cohort page's growth block: the sequence the reference lacks against the number of members (expected for
    members at random, and in the cohort's own order), everything the members carry with its core, and the same at a
    few sizes as a table with what one more member adds there."""
    n = int(growth.get("members") or 0)
    nonref: list[float] = growth.get("nonref_bp") or []  # type: ignore[assignment]
    ordered: list[float] = growth.get("ordered_nonref_bp") or []  # type: ignore[assignment]
    allbp: list[float] = growth.get("all_bp") or []  # type: ignore[assignment]
    core: list[float] = growth.get("core_bp") or []  # type: ignore[assignment]
    nodes: list[float] = growth.get("nonref_node") or []  # type: ignore[assignment]
    series = [("members at random (expected)", "ln2", [(i + 1, v) for i, v in enumerate(nonref)])]
    if ordered and len(ordered) == len(nonref):
        series.append(("in the cohort's order", "ln3", [(i + 1, v) for i, v in enumerate(ordered)]))
    body = ("<h3>Growth: what each further member adds</h3>"
            + sv.lines(series, x_label="members in the graph", y_label="sequence the reference lacks", y_format=sv.fmt_bp))
    if allbp and core:
        body += sv.lines([("carried by at least one", "ln2", [(i + 1, v) for i, v in enumerate(allbp)]),
                          ("carried by all (core)", "ln1", [(i + 1, v) for i, v in enumerate(core)])],
                         x_label="members in the graph", y_label="sequence the members carry", y_format=sv.fmt_bp)
    marks = [k for k in GROWTH_CHECKPOINTS if k < n] + [n]
    rows = []
    for k in marks:
        gain = (nonref[k - 1] - nonref[k - 2]) if k >= 2 else nonref[0]
        rows.append([k, sv.fmt_bp(nonref[k - 1]), sv.fmt_bp(gain), f"{nonref[k - 1] / nonref[-1] * 100:.1f}%" if nonref[-1] else "–",
                     sv.fmt(nodes[k - 1]) if len(nodes) >= k else "–", sv.fmt_bp(core[k - 1]) if len(core) >= k else "–"])
    body += _table(["members", "non-reference sequence", "added by the last one", "share of the cohort's", "non-reference nodes", "core"], rows, cls="")
    body += ("<p class='small muted'>From panacus's coverage histograms of the chromosome graphs, the members' paths grouped per sample and the "
             "reference's path left out: the expected amount for that many members drawn at random from the cohort. Non-reference means "
             "not on the reference's path; the core is what every one of them carries. A curve that still climbs at the right edge "
             "says the next member brings new sequence; satellite arrays and other poorly aligned regions keep it from ever going flat.</p>")
    return body


def pangenome_growth(tables: list[dict[str, object]], members: list[str]) -> dict[str, object]:
    """The chromosomes' growth tables as genome-wide curves over the cohort's members: the histograms add up because
    every chromosome is counted against the whole cohort (a member without sequence in one carries nothing there).
    `nonref_bp` and `all_bp` are expected values for k members drawn at random, `core_bp` what all k share,
    `ordered_nonref_bp` the cumulative amount in the cohort's own order (the ranking's, when frozen from one)."""
    n = max([int(t.get("cohort") or 0) for t in tables] + [0]) or len(members)
    if n <= 0 or not tables:
        return {}
    summed: dict[tuple[str, str], dict[int, float]] = {}
    for t in tables:
        for key, h in (t.get("hist") or {}).items():  # type: ignore[union-attr]
            acc = summed.setdefault(key, {})
            for c, v in h.items():
                acc[c] = acc.get(c, 0.0) + v
    out: dict[str, object] = {"members": n, "chromosomes": len(tables)}
    for name, key in (("nonref_bp", ("nonref", "bp")), ("nonref_node", ("nonref", "node")), ("all_bp", ("all", "bp"))):
        if key in summed:
            union, core = growth_from_hist(summed[key], n)
            out[name] = [round(v) for v in union]
            if name == "all_bp":
                out["core_bp"] = [round(v) for v in core]
    order = [m for m in members] or []
    pos = {m: i for i, m in enumerate(order)}
    for name, which in (("ordered_nonref_bp", "nonref"), ("ordered_all_bp", "all")):
        total = [0.0] * len(order)
        seen = False
        for t in tables:
            rows = [(pos[m], v) for m, v in (t.get("ordered") or {}).get(which, []) if m in pos]  # type: ignore[union-attr]
            if not rows:
                continue
            seen = True
            rows.sort()
            cur, j = 0.0, 0
            for i in range(len(order)):       # a chromosome without this member keeps its last value
                while j < len(rows) and rows[j][0] <= i:
                    cur = rows[j][1]
                    j += 1
                total[i] += cur
        if seen:
            out[name] = [round(v) for v in total]
    return out


def mqtl_islands(top_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """cohort_mqtl's top table (pairs in order of p) as one row per island: the lead pair and `n_pairs`, how many
    pairs of the island stand. What the stage's islands table holds since 0.23.1; a run of 0.23.0 has the pairs alone."""
    lead: dict[tuple[str, str], dict[str, str]] = {}
    for r in top_rows:
        k = (str(r.get("chrom")), str(r.get("start")))
        if k not in lead:
            lead[k] = dict(r, n_pairs="0")
        lead[k]["n_pairs"] = str(int(lead[k]["n_pairs"]) + 1)
    return list(lead.values())


GRAPH_GT_CONTEXTS = {"other": "elsewhere", "tandem_repeat": "in a tandem repeat (TRGT catalogue)",
                     "excluded_region": "in a region of the SV caller's exclusion list"}


def _pct(v: float) -> str:
    return f"{v:.1f}%"


def graph_gt_members(rows: list[dict[str, str]], thr: dict[str, float]) -> dict[str, object]:
    """cohort_graph_gt's member table for the digest: every member's row, the cohort's median call rate, and the
    members whose share of uncalled sites is more than `graph_gt_missing_excess_max` above the median's
    (`graph_gt_missing_rate`, advisory: low depth, another sample type, or a member far from the graph's members)."""
    excess = float(thr.get("graph_gt_missing_excess_max", 0.03))
    kept: list[dict[str, object]] = []
    rates: list[float] = []
    for r in rows:
        rate = sp._num(r.get("call_rate"))
        row: dict[str, object] = {"sample_id": r.get("sample_id"), "sex": r.get("sex") or "", "reads": r.get("reads") == "yes",
                                  "in_graph": r.get("in_graph") == "yes", "sites": sp._num(r.get("sites")),
                                  "call_rate": rate if isinstance(rate, (int, float)) else None, "het": sp._num(r.get("het")),
                                  "hom_alt": sp._num(r.get("hom_alt")), "mean_dp": sp._num(r.get("mean_dp"))}
        kept.append(row)
        if row["reads"] and isinstance(rate, (int, float)):
            rates.append(float(rate))
    median = statistics.median(rates) if rates else None
    flagged = [str(r["sample_id"]) for r in kept
               if median is not None and r["reads"] and isinstance(r["call_rate"], (int, float)) and (1 - float(r["call_rate"])) > (1 - median) + excess]  # type: ignore[arg-type]
    return {"rows": kept, "median_call_rate": median, "flagged": flagged}


def _graph_gt_html(entry: dict[str, object], thr: dict[str, float], link) -> str:  # type: ignore[no-untyped-def]
    """The cohort page's cohort_graph_gt section: which graph, how many of its SV alleles were genotyped and in how
    many members, how the genotypes from the reads agree with the assemblies of the graph's own members, the sites by
    type and size, and the members."""
    s: dict[str, dict[str, object]] = entry.get("summary") or {}  # type: ignore[assignment]

    def g(metric: str, key: str) -> object:
        return (s.get(metric) or {}).get(key)

    def n(v: object) -> float:
        return float(v) if isinstance(v, (int, float)) else 0.0

    members: dict[str, object] = entry.get("members") or {}  # type: ignore[assignment]
    flagged: list[str] = list(members.get("flagged") or [])  # type: ignore[call-overload]
    listed, in_shards = g("sites", "listed"), g("sites", "in_region_shards")
    genotyped = (s.get("sites_genotyped") or {}).get("ALL:ALL")
    too_long = (s.get("site_list_not_genotyped") or {}).get("too_long", 0)
    share = g("concordance", "share")
    body = ("<p class='small muted'>The structural variants of the graph of cohort <strong>" + _esc(g("graph", "cohort")) + "</strong> ("
            + _esc(sv.fmt(g("graph", "members"))) + " assembled members) as a fixed list of sites, genotyped in every member of this cohort "
            "from its reads' alignment to the reference (kanpig). Genotyping, not discovery: a variant no assembly of the graph carries is "
            "not here. A genotype table with a measured error, not a truth set.</p>")
    body += _cards([("SV alleles in the list", sv.fmt(listed)), ("genotyped", sv.fmt(genotyped)),
                    (f"not genotyped: longer than {sv.fmt_bp(g('parameter', 'size_max'))}", sv.fmt(too_long)),
                    ("members genotyped", f"{sv.fmt(g('members', 'with_reads'))} of {sv.fmt(g('members', 'cohort'))}"),
                    ("genotypes called", _pct(n(g("genotypes", "call_rate")) * 100) if g("genotypes", "call_rate") not in (None, "") else "–"),
                    ("variable in this cohort", sv.fmt((s.get("sites_variable") or {}).get("ALL:ALL"))),
                    ("carried by the graph's members only", sv.fmt((s.get("sites_graph_only") or {}).get("ALL:ALL"))),
                    ("reads agree with the assembly, outside repeats and excluded regions",
                     (_pct(n(g("concordance_other", "share")) * 100) + f" of {sv.fmt(g('concordance_other', 'compared'))} genotypes")
                     if isinstance(g("concordance_other", "share"), (int, float)) else
                     ((_pct(n(share) * 100) + f" of {sv.fmt(g('concordance', 'compared'))} genotypes, everywhere") if isinstance(share, (int, float))
                      else "no member of the graph in this cohort")),
                    ("members flagged graph_gt_missing_rate", len(flagged))])
    if n(g("members", "without_reads")):
        body += (f"<p class='small'>{_esc(sv.fmt(g('members', 'without_reads')))} member(s) have no alignment (entry kind vcf) and are "
                 "uncalled at every site.</p>")
    if n(g("sites", "outside_region_shards")):
        body += (f"<p class='callout warn'>{_esc(sv.fmt(g('sites', 'outside_region_shards')))} listed allele(s) lie outside the reference map's "
                 "scatter regions and are not in the cohort VCF.</p>")
    classes: list[list[object]] = []
    for key in sorted(k for k in (s.get("sites_sites") or {}) if not k.endswith(":ALL")):
        svtype, cls = key.split(":", 1)
        classes.append([svtype, cls] + [sv.fmt((s.get("sites_" + f) or {}).get(key))
                                        for f in ("sites", "genotyped", "variable", "graph_only", "no_call", "in_tandem_repeat", "in_excluded_region")])
    if classes:
        body += ("<h3>Sites by type and length</h3>"
                 + _table(["type", "length (bp)", "alleles", "genotyped", "variable in this cohort", "in the graph's members only", "called in nobody",
                           "in a tandem repeat", "in an excluded region"],
                          classes, cls="")
                 + "<p class='small muted'>Variable: at least one member of this cohort carries the allele by its reads. In the graph's members "
                 "only: an assembly carries it and no member's reads do, which is either a rare allele of a member outside this cohort or a "
                 "genotype the reads miss.</p>")
    conc: list[dict[str, str]] = entry.get("concordance") or []  # type: ignore[assignment]
    by_class = [r for r in conc if r.get("sample_id") == "ALL" and r.get("svtype") != "ALL"]
    by_context = {r.get("context"): r for r in conc if r.get("sample_id") == "ALL" and r.get("svtype") == "ALL" and r.get("size_class") == "ALL"
                  and r.get("context") not in (None, "ALL")}
    if by_class:
        def crow(r: dict[str, str], first: list[object]) -> list[object]:
            return first + [sv.fmt(sp._num(r.get(k))) for k in ("compared", "concordant", "carrier_missed", "carrier_added", "zygosity", "read_missing")] + [
                _pct(float(r["concordance"]) * 100) if r.get("concordance") else "–"]

        heads = ["compared", "same genotype", "carrier missed by the reads", "carrier added by the reads", "other zygosity", "uncalled from the reads", "agreement"]
        body += ("<h3>Reads against assemblies</h3><p class='small muted'>For the members that are in the graph: the genotype from the reads "
                 "against the genotype from the member's own assembly, at the genotyped sites where both are called with the same ploidy. "
                 "It flatters: these members' own alleles are in the list. A member outside the graph has no such check.</p>")
        if by_context:
            body += (_table(["where the allele starts"] + heads,
                            [crow(by_context[c], [GRAPH_GT_CONTEXTS[c]]) for c in ("other", "tandem_repeat", "excluded_region") if c in by_context], cls="")
                     + "<p class='small muted'>Read the first row as the genotyper's error. Inside a tandem repeat an assembly and a read "
                     "alignment often write the same allele differently, so the two disagree without either being wrong: those loci are "
                     "TRGT's. In the regions of the SV caller's exclusion list (gaps, centromeres, common copy-number regions) neither the "
                     "assembly nor the alignment is to be trusted.</p>")
        body += ("<details><summary>by type and length</summary>"
                 + _table(["type", "length (bp)"] + heads, [crow(r, [r.get("svtype"), r.get("size_class")]) for r in by_class], cls="") + "</details>")
        per_member = [r for r in conc if r.get("sample_id") != "ALL" and r.get("svtype") == "ALL" and r.get("context") in (None, "ALL")]
        if per_member:
            body += ("<details><summary>per member of the graph</summary>"
                     + big_table(["member"] + heads, [crow(r, [link(str(r.get("sample_id")))]) for r in per_member], what="members") + "</details>")
    rows: list[dict[str, object]] = list(members.get("rows") or [])  # type: ignore[call-overload]
    if rows:
        med = members.get("median_call_rate")
        if flagged:
            body += ("<p class='callout warn'><code>graph_gt_missing_rate</code>: " + ", ".join(link(sid) for sid in flagged[:30])
                     + (f" and {len(flagged) - 30} more" if len(flagged) > 30 else "") + ". Their share of uncalled sites is more than "
                     + _esc(sv.fmt(float(thr.get('graph_gt_missing_excess_max', 0.03)) * 100, 0)) + " points above the cohort's median: low depth, "
                     "another kind of sample, or a genome far from the graph's members. Advisory; no pass list reads it.</p>")
        trows = [[link(str(r.get("sample_id"))), r.get("sex") or "–", "yes" if r.get("reads") else "no", "yes" if r.get("in_graph") else "no",
                  _pct(float(r["call_rate"]) * 100) if isinstance(r.get("call_rate"), (int, float)) else "–",  # type: ignore[arg-type]
                  sv.fmt(r.get("het")), sv.fmt(r.get("hom_alt")), sv.fmt(r.get("mean_dp"), 1),
                  "graph_gt_missing_rate" if r.get("sample_id") in flagged else ""] for r in rows]
        body += ("<h3>Members</h3><p class='small muted'>Median call rate "
                 + (_pct(float(med) * 100) if isinstance(med, (int, float)) else "–") + ".</p>"
                 + big_table(["member", "sex", "reads", "in the graph", "sites called", "heterozygous", "homozygous or hemizygous alternate",
                              "mean reads per site", "flag"], trows, what="members"))  # type: ignore[arg-type]
    body += ("<p class='small muted'>Genotypes are in the cohort VCF of the stage (unphased; per member GQ, DP, AD), allele frequencies over "
             "the whole cohort and per sex group beside the graph's own (GRAPH_AC, GRAPH_AN). kanpig reads pileups of the alignment to the "
             "reference: alleles longer than the size limit, and alleles in sequence where the reads align badly, are where it is weakest.</p>")
    return body


def _mqtl_html(entry: dict[str, object]) -> str:
    """The cohort page's cohort_mqtl section: what was tested, how many pairs and islands stand at the false-discovery
    rate, the two inflation factors and how to read them, the covariates that are missing, and the islands with
    their lead pairs."""
    s: dict[str, dict[str, object]] = entry.get("summary") or {}  # type: ignore[assignment]

    def g(metric: str, key: str) -> object:
        return (s.get(metric) or {}).get(key)

    islands: dict[str, object] = s.get("islands") or {}
    variants: dict[str, object] = s.get("variants_tested") or {}
    notes = list((s.get("note") or {}).keys())
    fdr = g("parameters", "fdr")
    lam, lam_far = g("inflation", "lambda"), g("inflation", "lambda_far")
    body = ("<p class='small muted'>A research screen, not a diagnostic result: does carrying a structural variant, or a longer tandem repeat, go "
            "with a different methylation of a CpG island within "
            f"{_esc(sv.fmt_bp(g('parameters', 'window_bp')))}? One tissue, CpG islands only, autosomes only. An association is not a mechanism: "
            "small variants are not tested, so the variant named here is often the best marker of a haplotype, not its cause.</p>")
    body += _cards([("members in the model", sv.fmt(g("members", "used"))), ("islands tested", sv.fmt(islands.get("tested"))),
                    (f"islands with a pair at q ≤ {fdr}", sv.fmt(g("hits", "islands"))),
                    ("variants tested", ", ".join(f"{sv.fmt(v)} {k}" for k, v in sorted(variants.items())) or "0"),
                    ("pairs tested", sv.fmt(g("pairs", "total"))), (f"pairs at q ≤ {fdr}", sv.fmt(g("hits", "total"))),
                    ("inflation, far pairs (the null)", sv.fmt(lam_far, 2) if lam_far is not None else "–"),
                    ("inflation, tested pairs", sv.fmt(lam, 2) if lam is not None else "–")])
    for note in notes:
        body += f"<p class='callout warn'>{_esc(note)}.</p>"
    covs = [k for k in (s.get("covariate") or {}) if k != "intercept"]
    body += ("<p class='small'>Covariates in the model: " + (_esc(", ".join(covs)) if covs else "none besides the intercept")
             + ". Sex is there when both are present; the ancestry components and the blood cell fractions only when every member has them.</p>")
    if not notes:
        if not any(c in covs for c in MQTL_CELL_TYPES):
            body += ("<p class='callout warn'>The blood cell fractions are not in the model: cohort_methyl's run has no cell-type table with every "
                     "member (a run from before 0.20.0 has none). Rerun cohort_methyl, then this stage.</p>")
        if not any(c.startswith("PC") for c in covs):
            body += ("<p class='callout warn'>The ancestry components are not in the model: no cohort_qc run has them for every member. "
                     "Population structure is then free to make associations; read the far pairs' inflation factor.</p>")
    left = {k: v for k, v in islands.items() if k.startswith("not tested")}
    if left:
        body += ("<details><summary>islands not tested</summary>"
                 + _table(["why", "islands"], [[k.replace("not tested: ", ""), sv.fmt(v)] for k, v in sorted(left.items())], cls="") + "</details>")
    isl: list[dict[str, str]] = entry.get("islands") or []  # type: ignore[assignment]
    if isl:
        def effect(r: dict[str, str]) -> str:
            # a run of 0.23.0 gave repeats per 100 bp, which extrapolates a repeat that varies by a base pair or two
            v, unit = sp._num(r.get("effect")), str(r.get("effect_unit") or "")
            if unit == "points per 100 bp" and isinstance(v, (int, float)):
                v, unit = v / 100.0, "points per bp"
            return f"{v:.3g} {unit.replace('points ', '')}" if isinstance(v, (int, float)) else "–"

        rows = [[f"{r.get('chrom')}:{r.get('start')}-{r.get('end')}", r.get("gene_symbol") or "–", r.get("region_type") or "–", r.get("variant_type"),
                 _clip(str(r.get("variant_id")), 40), sv.fmt(sp._num(r.get("variant_len"))), sv.fmt(sp._num(r.get("distance"))), r.get("n_minor"),
                 effect(r), r.get("p"), r.get("q"), r.get("n_pairs")] for r in isl]
        n_isl = int(entry.get("n_islands") or len(isl))
        body += (f"<h3>Islands with a pair at q ≤ {_esc(fdr)}" + (f" (the first {len(isl)} of {n_isl}, by the lead pair's p-value)" if n_isl > len(isl) else "")
                 + "</h3><p class='small muted'>One row per island: its lead pair, and how many of its pairs stand. Variants on one "
                 "haplotype are in linkage, so an island counts once however many of them reach the rate.</p>"
                 + big_table(["island", "gene", "region", "lead variant", "id", "length (bp)", "distance (bp)", "members off the commonest genotype",
                              "effect (methylation points)", "p", "q", "pairs at the rate"], rows, what="islands"))  # type: ignore[arg-type]
    elif not notes:
        body += "<p class='muted'>No pair at that false-discovery rate.</p>"
    body += ("<p class='small muted'>Methylation is rank-normalised across the members before the test; the effect is the slope on the "
             "original scale, per copy of a structural variant or per base pair of the member's mean repeat length. An inflation factor is "
             "the median test statistic over its expectation. Among the far pairs (an island against variants megabases away on its "
             "chromosome, where no cis effect reaches) it should be about 1; above that, relatives, population structure or a batch run "
             "through the cohort (the exclude_ids input leaves members out). Among the tested pairs it is also raised by real "
             "associations and is no measure of trouble by itself. Every tested pair is in the pairs table of the export.</p>")
    return body


def _pangenome_entry(outs: Outputs, thr: dict[str, float] | None = None) -> dict[str, object]:
    """cohort_pangenome's small outputs: the chromosomes built with their graph sizes, the split's contig binning per
    genome, the frequency summary, the members table, truvari's figures, and the sizes of the VCFs."""
    entry: dict[str, object] = {}
    chroms = outs.opt("chromosomes_built")
    entry["chromosomes"] = [str(c) for c in chroms] if isinstance(chroms, list) else []
    per_chrom: dict[str, dict[str, object]] = {}
    stats = outs.opt("chrom_graph_stats")
    for p in (stats if isinstance(stats, list) else []):
        if not (isinstance(p, str) and Path(p).exists()):
            continue
        _cols, rows = sp.table(sp.read_lines(Path(p)))
        for r in rows:
            per_chrom[r.get("ref_chrom", "?")] = {k: sp._num(r.get(k, "")) for k in ("nodes", "edges", "length")}
    totals = {k: sum(float(c.get(k) or 0) for c in per_chrom.values()) for k in ("nodes", "edges", "length")}
    entry["graph"] = {"chromosomes": per_chrom, "nodes": int(totals["nodes"]), "edges": int(totals["edges"]), "length": int(totals["length"])}
    p = outs.opt("ambiguous_contigs")
    if isinstance(p, str) and Path(p).exists():
        _cols, rows = sp.table(sp.read_lines(Path(p)))
        contigs = [{k: (sp._num(v) if k != "genome" else v) for k, v in r.items()} for r in rows]
        entry["split"] = {"genomes": contigs,
                          "assigned_bp": sum(int(float(r.get("assigned_bp") or 0)) for r in contigs),  # type: ignore[arg-type]
                          "ambiguous_bp": sum(int(float(r.get("ambiguous_bp") or 0)) for r in contigs),  # type: ignore[arg-type]
                          "ambiguous_contigs": sum(int(float(r.get("ambiguous") or 0)) for r in contigs)}  # type: ignore[arg-type]
    p = outs.opt("freq_summary")
    if isinstance(p, str) and Path(p).exists():
        entry["summary"] = sp.parse_freq_summary(sp.read_lines(Path(p)))
    p = outs.opt("freq_samples")
    if isinstance(p, str) and Path(p).exists():
        entry["samples"] = sp.parse_freq_samples(sp.read_lines(Path(p)))
    p = outs.opt("truvari_summary")
    if isinstance(p, str) and Path(p).exists():
        tv = sp.parse_truvari_summary(read_json(Path(p)))
        if tv:
            entry["truvari"] = tv
    p = outs.opt("contig_sizes")
    if isinstance(p, str) and Path(p).exists():
        cs = sp.parse_contig_sizes(sp.read_lines(Path(p)))
        if cs:
            for chrom, g in per_chrom.items():
                c = cs["chromosomes"].get(chrom) if isinstance(cs.get("chromosomes"), dict) else None  # type: ignore[union-attr]
                if c:
                    g.update({"ref_length": c["ref_bp"], "hap_bp_min": c["hap_bp_min"], "hap_bp_avg": c["hap_bp_avg"], "hap_bp_max": c["hap_bp_max"]})
            entry["contig_sizes"] = {"genomes": cs.get("genomes", []), "assigned_bp": cs.get("assigned_bp", {}), "ambiguous_bp": cs.get("ambiguous_bp", {})}
    p = outs.opt("name_map")
    if isinstance(p, str) and Path(p).exists():
        entry["name_map"] = sp.parse_name_map(sp.read_lines(Path(p)))
    # 0.26.0: how many of the cohort's first members built minigraph's SV graph (construct_members), and the haplotypes
    # in each chromosome's construct; a run before 0.26.0 has neither output and every member built it
    built = outs.opt("construct_members_built")
    lists = outs.opt("chrom_construct_genomes")
    if built is not None or isinstance(lists, list):
        haplotypes: dict[str, int] = {}
        chroms_named: list[str] = entry["chromosomes"]  # type: ignore[assignment]
        for i, q in enumerate(lists if isinstance(lists, list) else []):
            if isinstance(q, str) and Path(q).exists():
                haplotypes[chroms_named[i] if i < len(chroms_named) else Path(q).name] = sum(1 for line in sp.read_lines(Path(q)) if line.strip())
        n_built = sp._num(str(built)) if built is not None else None
        entry["construct"] = {"members": int(n_built) if isinstance(n_built, (int, float)) else None,
                              "of": len(entry.get("name_map") or {}) or None, "haplotypes": haplotypes}  # type: ignore[arg-type]
    # mask_rdna: what was taken out of the contigs of the reference's rDNA chromosome before its graph was built
    p = outs.opt("rdna_mask_table")
    if isinstance(p, str) and Path(p).exists():
        mask = sp.parse_rdna_mask(sp.read_lines(Path(p)))
        m = re.search(r"\.([^.]+)\.rdna_mask\.tsv$", Path(p).name)
        mask["chromosome"] = m.group(1) if m else ""
        entry["rdna_mask"] = mask
    for name in ("pangenome_vcf", "pangenome_wave_vcf", "freq_vcf"):
        p = outs.opt(name)
        if isinstance(p, str) and Path(p).exists():
            entry[name] = {"bytes": Path(p).stat().st_size}
    # Tier 2 (0.12.0): per-member genotypes, the graph's per-chromosome genome sequence, degrees and reference gaps
    p = outs.opt("member_stats")
    if isinstance(p, str) and Path(p).exists():
        members = sp.parse_member_stats(sp.read_lines(Path(p)))
        entry["members"] = members
        limit = (thr or {}).get("pg_member_call_rate_min") or None   # 0, the default: no absolute floor
        dists: dict[str, object] = {}
        for key, label, digits in (("call_rate", "call rate in the graph VCF", 4), ("n_singletons", "singleton alleles", 0), ("n_hets", "het genotypes", 0),
                                   ("n_nonref_hom", "hom-alt genotypes", 0), ("n_missing", "missing genotypes", 0)):
            values = {str(m["sample_id"]): float(m[key]) for m in members if isinstance(m.get(key), (int, float))}
            if not values:
                continue
            med, mad, outliers = _outliers(values)
            beyond = sorted(k for k, v in values.items() if key == "call_rate" and limit is not None and v < limit)
            dists[key] = {"label": label, "digits": digits, "values": values, "median": med, "mad": mad, "outliers": outliers,
                          "threshold": limit if key == "call_rate" else None, "direction": "min", "beyond_threshold": beyond}
            if key == "call_rate":
                dists[key].update(low_call_rate(values))
        entry["member_distributions"] = dists
    chroms_built: list[str] = entry.get("chromosomes") or []  # type: ignore[assignment]
    for name, parser, key in (("chrom_genome_bp", lambda q: sp.parse_genome_bp(sp.read_lines(q)), "genome_bp"),
                              ("chrom_refgaps", lambda q: sp.parse_refgaps(sp.read_binary_lines(q)), "refgaps")):
        paths = outs.opt(name)
        if isinstance(paths, list):
            for i, q in enumerate(paths):
                if not (isinstance(q, str) and Path(q).exists()):
                    continue
                chrom = chroms_built[i] if i < len(chroms_built) else Path(q).name
                parsed = parser(Path(q))
                if key == "refgaps":
                    g = per_chrom.setdefault(chrom, {})
                    tot = {"n": sum(v["n"] for v in parsed.values()), "bp": sum(v["bp"] for v in parsed.values())}  # type: ignore[index]
                    g["refgaps"] = tot
                else:
                    per_chrom.setdefault(chrom, {}).update({"genome_" + k: v for k, v in parsed.items()})  # type: ignore[union-attr]
    # the optional full graph (full_graph): its size and the haplotypes' sequence in it, beside the clip graph's that
    # everything else on the page is read from; absent unless the run asked for it
    full: dict[str, dict[str, object]] = {}
    full_stats, full_bp = outs.opt("chrom_full_graph_stats"), outs.opt("chrom_full_genome_bp")
    for i, q in enumerate(full_stats if isinstance(full_stats, list) else []):
        if not (isinstance(q, str) and Path(q).exists()):
            continue
        _cols, rows = sp.table(sp.read_lines(Path(q)))
        for r in rows:
            # one file per built chromosome, in their order (as the clip graph's genome-bp tables are keyed)
            g = full.setdefault(chroms_built[i] if i < len(chroms_built) else r.get("ref_chrom", "?"), {})
            g.update({k: sp._num(r.get(k, "")) for k in ("nodes", "edges", "length")})
            b = full_bp[i] if isinstance(full_bp, list) and i < len(full_bp) else None
            if isinstance(b, str) and Path(b).exists():
                g.update({"genome_" + k: v for k, v in sp.parse_genome_bp(sp.read_lines(Path(b))).items()})
    if full:
        entry["full_graph"] = {"chromosomes": full, **{k: int(sum(float(c.get(k) or 0) for c in full.values())) for k in ("nodes", "edges", "length")}}
    paths = outs.opt("chrom_degree_stats")
    if isinstance(paths, list):
        degree: dict[str, int] = {}
        for q in paths:
            if isinstance(q, str) and Path(q).exists():
                for k, v in sp.parse_degree_stats(sp.read_lines(Path(q))).items():
                    degree[k] = degree.get(k, 0) + v
        if degree:
            entry["degree"] = degree
    paths = outs.opt("chrom_growth")      # 0.22.0: panacus histograms and the ordered growth per chromosome
    if isinstance(paths, list):
        tables = [sp.parse_growth(sp.read_lines(Path(q))) for q in paths if isinstance(q, str) and Path(q).exists()]
        growth = pangenome_growth(tables, list((entry.get("name_map") or {}).keys()))  # type: ignore[union-attr]
        if growth:
            entry["growth"] = growth
    return entry


def _freq_resource_html(title: str, r: dict[str, object]) -> str:
    """The cards and charts of one resource of a frequency summary (cohort_freq's small_variants or structural_variants,
    cohort_pangenome's pangenome)."""
    rec: dict[str, object] = r.get("records", {})  # type: ignore[assignment]
    return (f"<h3>{_esc(title)}</h3>"
            + _cards([("records", sv.fmt(rec.get("total"))), ("with AC > 0", sv.fmt(rec.get("ac_gt0"))), ("singletons", sv.fmt(rec.get("singletons"))),
                      ("mean call rate", sv.fmt((r.get("mean_call_rate") or {}).get("all"), 4)), ("call rate < 0.9", sv.fmt(rec.get("call_rate_below_0.9"))),  # type: ignore[union-attr]
                      ("with AC > 0 in XX", sv.fmt((r.get("records_ac_gt0_in") or {}).get("XX"))), ("in XY", sv.fmt((r.get("records_ac_gt0_in") or {}).get("XY")))])  # type: ignore[union-attr]
            + '<div class="grid"><div><h4>Allele-frequency bins</h4>' + sv.hist([(k, sv.finite(v)) for k, v in (r.get("records_by_af_bin") or {}).items()], width=420, y_label="records")  # type: ignore[union-attr]
            + "</div><div><h4>By type</h4>" + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted((r.get("records_by_type") or {}).items())], width=300, label_w=70)  # type: ignore[union-attr]
            + "</div><div><h4>By contig class</h4>" + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted((r.get("records_by_contig_class") or {}).items())], width=300, label_w=70)  # type: ignore[union-attr]
            + "</div><div><h4>By filter</h4>" + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted((r.get("records_by_filter") or {}).items())], width=300, label_w=110) + "</div></div>")  # type: ignore[union-attr]


def _assemblies_html(asm: dict[str, dict[str, object]], link, open_below: int = 50) -> str:  # type: ignore[no-untyped-def]
    """One row per member: both haplotypes' contiguity side by side, the trio QC, the karyotype, Flagger, the reliable
    fraction, the concordance and both callers' counts; collapsed above `open_below` members."""
    def pair(vals: list[object], fmt) -> str:  # type: ignore[no-untyped-def]
        return " / ".join(fmt(v) for v in vals) if vals else "–"

    rows = []
    for sid, a in asm.items():
        haps: list[dict[str, object]] = a.get("haplotypes") or []  # type: ignore[assignment]
        st = [h.get("stats") or {} for h in haps]
        te = [h.get("trio_eval") or {} for h in haps]
        calls: dict[str, dict[str, object]] = a.get("calls") or {}  # type: ignore[assignment]
        dip, pav = calls.get("dipcall", {}), calls.get("pav", {})
        kar: dict[str, object] = a.get("karyotype") or {}  # type: ignore[assignment]
        fl: dict[str, object] = a.get("flagger") or {}  # type: ignore[assignment]
        rel: dict[str, object] = a.get("reliable") or {}  # type: ignore[assignment]
        con: dict[str, object] = a.get("concordance") or {}  # type: ignore[assignment]
        rows.append([link(sid), "trio" if a.get("trio") else "single", kar.get("karyotype") or "–",
                     pair([s.get("total_length") for s in st], sv.fmt_bp), pair([s.get("n_sequences") for s in st], sv.fmt),
                     pair([s.get("n50") for s in st], lambda v: sv.fmt_bp(v) if v else "–"), pair([s.get("aun") for s in st], sv.fmt_bp),
                     pair([t.get("switch_rate") for t in te], lambda v: sv.fmt(v, 4)) if any(te) else "–",
                     pair([t.get("hamming_rate") for t in te], lambda v: sv.fmt(v, 4)) if any(te) else "–",
                     sv.fmt(fl.get("non_hap_pct"), 2) if fl else "–", sv.fmt(rel.get("reliable_fraction_of_reference"), 3) if rel else "–",
                     sv.fmt(con.get("genotype_concordance"), 4) if con else "–", sv.fmt(con.get("het_loss_rate"), 4) if con else "–",
                     f"{sv.fmt(dip.get('snps'))} / {sv.fmt(dip.get('indels'))}" if dip else "–", f"{sv.fmt(pav.get('snps'))} / {sv.fmt(pav.get('indels'))}" if pav else "–",
                     f"{sv.fmt(kar.get('chrx_fraction'), 3)} / {sv.fmt(kar.get('chry_fraction'), 3)}" if kar.get("chrx_fraction") is not None else "–"])
    cols = ["sample", "mode", "karyotype", "length h1 / h2", "contigs", "NG50", "auNG", "switch error", "Hamming", "Flagger non-Hap %", "reliable fraction",
            "concordance", "het loss", "dipcall SNVs / indels", "PAV SNVs / indels", "chrX / chrY fraction"]
    state = " open" if len(rows) <= open_below else ""
    return (f"<details{state}><summary>{len(rows)} assemblies (one row per member; haplotype values h1 / h2)</summary>"
            + '<div class="wrap">' + _table(cols, rows) + "</div></details>"
            + "<p class='small muted'>Flagger non-Hap: Err + Dup + Col share of the diploid assembly; reliable fraction: dip.bed minus Flagger's regions over the reference; "
              "concordance and het loss against the member's read-based SNVs. The assembly metrics also appear in the distributions above.</p>")


SEVERITY_RANK = {"pass": 0, "info": 1, "warn": 2, "fail": 3}
IDENTITY_SAMPLE_CODES = ("sex_mismatch", "sex_not_inferred")   # the per-sample flags that are identity questions too


def _worst(severities: list[str]) -> str:
    return max(severities, key=lambda s: SEVERITY_RANK.get(s, 0), default="pass")


def _note_levels(row: dict[str, object], flags: list[dict[str, object]]) -> None:
    """Keep each flag's severity beside the member's flag codes (`flag_levels`): the cohort page marks the section
    a flag belongs to with the worst one."""
    levels: dict[str, str] = row.setdefault("flag_levels", {})  # type: ignore[assignment]
    for f in flags:
        code = str(f.get("code"))
        levels[code] = _worst([levels.get(code, "pass"), str(f.get("severity"))])


def identity_flags(pairs: list[dict[str, object]], members_tbl: list[dict[str, object]], digests: dict[str, dict[str, object]],
                   order: list[str], thr: dict[str, float]) -> dict[str, list[dict[str, object]]]:
    """The cohort-level identity flags per member, from cohort_qc's tables (docs/guide/07-results.md, "Identity"):
    `duplicate` (fail, both members of a pair at or above duplicate_relatedness_min), `pedigree_mismatch` (fail, child and
    parent of a declared pair outside pedigree_relatedness_min..max, or missing from the table), `related` (warn, both
    members of an undeclared pair at or above related_relatedness_max), `related_hub` (fail, a member related at
    related_hub_relatedness_min or more to related_hub_min members or more: contamination, whose pairs count against nobody
    else; the count starts at 0.1, below the `related` warning, because a mild mixture has its partners there),
    `het_outlier` (warn, heterozygosity ratio beyond
    median ± het_ratio_mad_max scaled MADs, from four members), and `sex_mismatch` (warn) for a member whose own run
    predates the somalier extract when cohort_qc's chrX call disagrees with the sheet or the coverage inference."""
    flags: dict[str, list[dict[str, object]]] = {sid: [] for sid in order}

    def flag(sid: str, code: str, severity: str, message: str, value: object = None, threshold: object = None) -> None:
        if sid in flags:
            flags[sid].append({"code": code, "severity": severity, "message": message, "value": value, "threshold": threshold})

    dup_min, ped_min, ped_max, rel_max = (thr["duplicate_relatedness_min"], thr["pedigree_relatedness_min"],
                                          thr["pedigree_relatedness_max"], thr["related_relatedness_max"])
    hub_min = int(thr.get("related_hub_min", 10))
    hub_floor = float(thr.get("related_hub_relatedness_min", 0.1))
    # a member related to many others is the anomaly, not its partners (summary_parsers.related_hubs)
    hubs = sp.related_hubs(pairs, lo=hub_floor, hi=dup_min, hub_min=hub_min)
    for sid, n in hubs.items():
        flag(sid, "related_hub", "fail", f"related at or above {hub_floor:g} to {n} members with no pedigree link in the sheet (at least "
             f"{hub_min}): a contaminated or mixed sample looks related to everyone; its partners are not flagged on its account", n, hub_min)
    rel: dict[tuple[str, str], float] = {}
    for p in pairs:
        a, b, r = str(p.get("sample_a") or ""), str(p.get("sample_b") or ""), p.get("relatedness")
        if not isinstance(r, (int, float)):
            continue
        rel[(a, b)] = rel[(b, a)] = float(r)
        expected = p.get("expected")
        declared = isinstance(expected, (int, float)) and expected > 0
        if r >= dup_min:
            for x, y in ((a, b), (b, a)):
                flag(x, "duplicate", "fail", f"same individual as {y} (relatedness {r:.3f}, at or above {dup_min:g})", r, dup_min)
        elif r >= rel_max and not declared and a not in hubs and b not in hubs:
            for x, y in ((a, b), (b, a)):
                flag(x, "related", "warn", f"related to {y} (relatedness {r:.3f}) with no pedigree link in the sheet", r, rel_max)
    for sid in order:
        sample: dict[str, object] = (digests.get(sid) or {}).get("sample") or {}  # type: ignore[assignment]
        for role in ("father", "mother"):
            parent = str(sample.get(f"{role}_id") or "")
            if not parent or parent not in flags or sid not in digests:
                continue   # a parent outside the cohort is not checked
            r = rel.get((sid, parent))
            if r is None:
                flag(sid, "pedigree_mismatch", "warn", f"declared {role} {parent} is in the cohort but the pair is not in the relatedness table")
            elif not ped_min <= r <= ped_max:
                side = "below" if r < ped_min else "above"
                flag(sid, "pedigree_mismatch", "fail", f"declared {role} {parent} but relatedness {r:.3f} is {side} the parent-child range "
                     f"{ped_min:g}–{ped_max:g}", r, [ped_min, ped_max])
                flag(parent, "pedigree_mismatch", "fail", f"declared {role} of {sid} but relatedness {r:.3f} is {side} the parent-child range "
                     f"{ped_min:g}–{ped_max:g}", r, [ped_min, ped_max])
    het = {str(r.get("sample_id")): float(r["het_ratio"]) for r in members_tbl if isinstance(r.get("het_ratio"), (int, float))}  # type: ignore[arg-type]
    if len(het) >= 4:
        med = statistics.median(het.values())
        mad = statistics.median(abs(v - med) for v in het.values())
        if mad > 0:
            lim = thr["het_ratio_mad_max"] * 1.4826 * mad
            for sid, v in het.items():
                if abs(v - med) > lim:
                    flag(sid, "het_outlier", "warn", f"heterozygosity ratio {v:.3f} is beyond the cohort's median {med:.3f} ± {thr['het_ratio_mad_max']:g} MAD "
                         f"({med - lim:.3f}–{med + lim:.3f}): contamination or a sample mix", v, [med - lim, med + lim])
    for r in members_tbl:
        sid = str(r.get("sample_id") or "")
        d = digests.get(sid)
        if not d or not ((d.get("identity") or {}).get("legacy")):  # type: ignore[union-attr]
            continue   # members with their own somalier call carry the flag in their digest
        som_raw = str(r.get("somalier_sex") or "")
        som = SEX_TO_GROUP.get(som_raw.upper())
        if not som:
            continue
        sample = d.get("sample") or {}  # type: ignore[assignment]
        cov: dict[str, object] = d.get("coverage") or {}  # type: ignore[assignment]
        others = [(name, raw, SEX_TO_GROUP.get(str(raw or "").upper())) for name, raw in (("the sheet", sample.get("sex_sheet")), ("coverage", cov.get("inferred_sex")))]
        dis = [(name, raw, g) for name, raw, g in others if g and g != som]
        if dis:
            flag(sid, "sex_mismatch", "warn", f"somalier's chrX call in cohort_qc is {som_raw} ({som}) but " + ", ".join(f"{n} says {raw} ({g})" for n, raw, g in dis),
                 som_raw, sample.get("sex_sheet"))
    return flags


def closest_clean(pairs: list[dict[str, object]], hubs: set[str]) -> dict[str, dict[str, object]]:
    """Per member, the closest partner in cohort_qc's pairs table that is not a hub: {relative, relatedness, ibs0}.
    A member whose every listed partner is a hub has no entry."""
    best: dict[str, dict[str, object]] = {}
    for p in pairs:
        a, b, r = str(p.get("sample_a") or ""), str(p.get("sample_b") or ""), p.get("relatedness")
        if not isinstance(r, (int, float)) or a in hubs or b in hubs:
            continue
        for x, y in ((a, b), (b, a)):
            if x not in best or float(r) > float(best[x]["relatedness"]):  # type: ignore[arg-type]
                best[x] = {"relative": y, "relatedness": float(r), "ibs0": p.get("ibs0")}
    return best


def identity_pass(d: dict[str, object], sheet_order: dict[str, int]) -> tuple[list[str], list[tuple[str, str]]]:
    """The members that pass the identity checks of a cohort digest, in sheet order, and the exclusions with their
    reason: a member whose identity status is fail is out; of an undeclared related pair (relatedness at or above
    related_relatedness_max, no expectation from the sheet's pedigree) the later member in the sheet is out. A pair
    the sheet declares (parent and child) stays: the pedigree is the analyst's statement, the surprises are the
    undeclared relatives and the duplicates (2026-11-05, the user's call)."""
    ident: dict[str, object] = d.get("identity", {}) or {}  # type: ignore[assignment]
    flags: dict[str, list[dict[str, object]]] = ident.get("flags", {}) or {}  # type: ignore[assignment]
    rows: list[dict[str, object]] = [r for r in d.get("members", []) if r.get("present")]  # type: ignore[union-attr]
    order = sorted((str(r["id"]) for r in rows), key=lambda s: sheet_order.get(s, len(sheet_order)))
    status = {str(r["id"]): str(r.get("identity_status", "pass")) for r in rows}
    thr: dict[str, float] = d.get("thresholds", {}) or {}  # type: ignore[assignment]
    rel_max = float(thr.get("related_relatedness_max", 0.2))
    pairs: list[dict[str, object]] = ident.get("pairs", []) or []  # type: ignore[assignment]
    hubs = {sid for sid, fl in flags.items() if any(f.get("code") == "related_hub" for f in fl)}   # out as failures; their pairs count against nobody
    pairs = [p for p in pairs if p.get("sample_a") not in hubs and p.get("sample_b") not in hubs]
    kept: list[str] = []
    excluded: list[tuple[str, str]] = []
    for sid in order:
        if status.get(sid) == "fail":
            why = "; ".join(str(f.get("message")) for f in flags.get(sid, []) if f.get("severity") == "fail") or "an identity failure"
            excluded.append((sid, why))
            continue
        partner = None
        for p in pairs:
            r, exp = p.get("relatedness"), p.get("expected")
            if not isinstance(r, (int, float)) or r < rel_max or (isinstance(exp, (int, float)) and exp > 0):
                continue   # below the threshold, or declared in the sheet
            other = p.get("sample_b") if p.get("sample_a") == sid else p.get("sample_a") if p.get("sample_b") == sid else None
            if other is not None and str(other) in kept:
                partner = (str(other), float(r))
                break
        if partner:
            excluded.append((sid, f"related to {partner[0]} (relatedness {partner[1]:.3f}) with no pedigree link in the sheet; {partner[0]} comes first"))
            continue
        kept.append(sid)
    return kept, excluded


def build_cohort_digest(cohort: Cohort, members: dict[str, dict[str, object]], cruns: dict[str, RunRecord], mode: str,
                        thr: dict[str, float], *, genes_of_interest: list[str] | None = None,
                        member_tools: dict[str, str] | None = None,
                        registered_cells: dict[str, dict[str, object]] | None = None) -> dict[str, object]:
    """`registered_cells`: the SMRT cell of every movie among the project's registered read files (sp.registered_cells),
    for the count of a cell's uses. `member_tools`: member -> "aligner + caller" (summary.member_tools), joined here so the digests stay as they are.
    More than one set among the members is the cohort warning `mixed_tools`: nothing is refused, the page says it."""
    warnings: list[str] = []
    rows: list[dict[str, object]] = []
    for sid in cohort.members:
        m = members.get(sid)
        if not m:
            rows.append({"id": sid, "present": False})
            continue
        qc = m.get("qc", {}) if isinstance(m.get("qc"), dict) else {}
        sample = m.get("sample", {}) if isinstance(m.get("sample"), dict) else {}
        cov = m.get("coverage", {}) if isinstance(m.get("coverage"), dict) else {}
        ident = m.get("identity", {}) if isinstance(m.get("identity"), dict) else {}
        row: dict[str, object] = {"id": sid, "present": True, "sex_sheet": sample.get("sex_sheet"), "sex_inferred": cov.get("inferred_sex"),
                                  "sex_somalier": ident.get("somalier") or "", "sex_used": ident.get("resolved") or "", "sex_source": ident.get("source") or "",
                                  "sex_legacy": bool(ident.get("legacy")),
                                  "identity_status": _worst([str(f.get("severity")) for f in qc.get("flags", []) if f.get("code") in IDENTITY_SAMPLE_CODES]),  # type: ignore[union-attr]
                                  "qc_status": qc.get("status", "pass"), "flags": sorted({str(f.get("code")) for f in qc.get("flags", [])}),  # type: ignore[union-attr]
                                  "flag_levels": {},
                                  "runs": {s: r.get("run_id") for s, r in (m.get("runs") or {}).items() if isinstance(r, dict)},  # type: ignore[union-attr]
                                  "ugc_wgw_version": next((r.get("ugc_wgw_version") for r in (m.get("runs") or {}).values() if isinstance(r, dict)), None),  # type: ignore[union-attr]
                                  "link": f"{sid}.summary.html", "has_reads": _has_read_data(m),
                                  "tools": (member_tools or {}).get(sid)}
        for key, _label, _d, _u, path, _t, _dir in MEMBER_METRICS:
            row[key] = _num(_dig(m, path))
        targeted = m.get("targeted", {}) if isinstance(m.get("targeted"), dict) else {}
        kivvi = targeted.get("kivvi", {}) if isinstance(targeted.get("kivvi"), dict) else {}
        _note_levels(row, qc.get("flags", []))  # type: ignore[arg-type]
        row["karyotype"] = ((m.get("assembly") or {}).get("karyotype") or {}).get("karyotype") if isinstance(m.get("assembly"), dict) else None  # type: ignore[union-attr]
        seq: dict[str, list[str]] = m.get("sequencing") or {}  # type: ignore[assignment]
        row.update({"runs": list(seq.get("runs") or []), "run_date": (seq.get("dates") or [None])[0], "instrument": ", ".join(seq.get("instruments") or []),
                    "movies": list(seq.get("movies") or []), "chemistry": ", ".join(seq.get("chemistry") or []),
                    "seq_cells": list(seq.get("cells") or []), "seq_inputs": list(seq.get("inputs") or [])})
        row["kivvi_kiv2_cn"] = _num((kivvi.get("kiv2") or {}).get("allele_cn"))
        row["kivvi_d4z4_cn"] = _num((kivvi.get("d4z4") or {}).get("allele_cn"))
        para = targeted.get("paraphase", {}) if isinstance(targeted.get("paraphase"), dict) else {}
        row["paraphase_failed"] = len(sp.paraphase_failed(para)) if para else None
        rows.append(row)
    present = [r for r in rows if r.get("present")]
    distributions: dict[str, object] = {}
    for key, label, digits, unit, _path, tkey, direction in MEMBER_METRICS:
        values = {str(r["id"]): float(r[key]) for r in present if r.get(key) is not None}  # type: ignore[arg-type]
        if not values:
            continue
        med, mad, outliers = _outliers(values)
        by_sex: dict[str, dict[str, object]] = {}
        if key in SEX_METRICS:
            outliers, by_sex, sex_ref = _outliers_by_sex(values, {str(r["id"]): str(r.get("sex_used") or r.get("sex_inferred") or "") for r in present})
        limit = thr.get(tkey) if tkey else None
        beyond = sorted(k for k, v in values.items() if limit is not None and ((v < limit) if direction == "min" else (v > limit)))
        distributions[key] = {"label": label, "digits": digits, "unit": unit, "values": values, "median": med, "mad": mad,
                              "outliers": outliers, "threshold": limit, "direction": direction, "beyond_threshold": beyond,
                              "below_threshold": beyond if direction == "min" else []}
        if by_sex:
            distributions[key]["by_sex"] = by_sex  # type: ignore[index]
            distributions[key]["outlier_reference"] = sex_ref  # type: ignore[index]
    # cohort stages' own outputs
    callsets: dict[str, object] = {}
    for stage, run in cruns.items():
        try:
            outs = Outputs.load(run)
        except UgcError as exc:
            warnings.append(f"{stage}: {exc}")
            continue
        entry: dict[str, object] = {"run_id": run.run_id, "attempt": run.attempt, "finished_at": run.finished_at}
        try:
            if stage == "cohort_call":
                p = outs.opt("cohort_small_variant_vcf")
                if isinstance(p, str) and Path(p).exists():
                    entry["small_variant_vcf"] = {"path": p, "bytes": Path(p).stat().st_size, "samples": sp.vcf_samples(Path(p))}
            elif stage == "cohort_merge":
                p = outs.opt("cohort_sv_vcf")
                if isinstance(p, str) and Path(p).exists():
                    entry["sv"] = sp.parse_sv_vcf(sp.read_binary_lines(Path(p)))
                    entry["sv"]["bytes"] = Path(p).stat().st_size  # type: ignore[index]
                p = outs.opt("cohort_trgt_lps")
                if isinstance(p, str) and Path(p).exists():
                    cols, n = sp.tsv_dims(Path(p))
                    entry["trgt_lps"] = {"loci": n, "samples": cols[2:], "bytes": Path(p).stat().st_size}
                p = outs.opt("cohort_trgt_vcf")
                if isinstance(p, str) and Path(p).exists():
                    entry["trgt_vcf"] = {"bytes": Path(p).stat().st_size, "samples": sp.vcf_samples(Path(p))}
                p = outs.opt("cohort_small_variant_vcf")
                if isinstance(p, str) and Path(p).exists():
                    entry["small_variant_vcf"] = {"path": p, "bytes": Path(p).stat().st_size, "samples": sp.vcf_samples(Path(p))}
                p = outs.opt("cohort_mt_small_variant_vcf")
                if isinstance(p, str) and Path(p).exists():
                    entry["mt"] = sp.parse_mt_vcf(sp.read_binary_lines(Path(p)))
                    entry["mt"]["bytes"] = Path(p).stat().st_size  # type: ignore[index]
                p = outs.opt("cohort_mt_sv_vcf")
                if isinstance(p, str) and Path(p).exists():
                    entry["mt_svs"] = {"bytes": Path(p).stat().st_size, "records": sp.parse_mt_vcf(sp.read_binary_lines(Path(p))).get("records")}
                p = outs.opt("cohort_mt_haplogroups")
                if isinstance(p, str) and Path(p).exists():
                    entry["mt_haplogroups"] = sp.parse_haplogroups(sp.read_lines(Path(p)))
            elif stage == "cohort_pangenome":
                entry.update(_pangenome_entry(outs, thr))
            elif stage == "cohort_qc":
                p = outs.opt("qc_summary")
                if isinstance(p, str) and Path(p).exists():
                    entry["summary"] = sp.parse_qc_summary(sp.read_lines(Path(p)))
                p = outs.opt("qc_members")
                if isinstance(p, str) and Path(p).exists():
                    entry["members"] = sp.parse_qc_members(sp.read_lines(Path(p)))
                p = outs.opt("qc_related_pairs")
                if isinstance(p, str) and Path(p).exists():
                    entry["related_pairs"] = sp.parse_somalier_pairs(sp.read_lines(Path(p)))
                p = outs.opt("qc_ancestry")
                if isinstance(p, str) and Path(p).exists():
                    arows = sp.parse_ancestry(sp.read_lines(Path(p)))
                    # the labelled set as a light background (label, PC1, PC2); the members with their probabilities
                    entry["ancestry_background"] = [[r["given"], r["pcs"][0], r["pcs"][1]] for r in arows if r.get("given") and len(r.get("pcs", [])) >= 2]  # type: ignore[index, arg-type]
                    entry["ancestry_members"] = [{"sample_id": r["sample_id"], "predicted": r["predicted"], "probs": r["probs"], "pcs": r["pcs"][:2]}  # type: ignore[index]
                                                 for r in arows if not r.get("given") and r.get("sample_id") in members]
                    entry["ancestry"] = {str(r["sample_id"]): str(r["predicted"]) for r in entry["ancestry_members"] if r.get("predicted")}  # type: ignore[union-attr, index]
                entry["legacy_extracted"] = [str(r.get("sample_id")) for r in entry.get("members", []) if str(r.get("extracted_here")) == "yes"]  # type: ignore[union-attr]
                for name in ("qc_html", "qc_ancestry_html"):
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[name] = {"path": p, "bytes": Path(p).stat().st_size}
            elif stage == "cohort_methyl":
                p = outs.opt("methyl_summary")
                if isinstance(p, str) and Path(p).exists():
                    entry["summary"] = sp.parse_methyl_summary(sp.read_lines(Path(p)))
                p = outs.opt("methyl_samples")
                if isinstance(p, str) and Path(p).exists():
                    entry["samples"] = sp.parse_methyl_samples(sp.read_lines(Path(p)))
                p = outs.opt("methyl_imprinting")
                if isinstance(p, str) and Path(p).exists():
                    entry["imprinting"] = sp.table(sp.read_lines(Path(p)))[1]
                p = outs.opt("methyl_regions")
                if isinstance(p, str) and Path(p).exists():
                    entry["regions"] = sp.parse_methyl_regions(sp.read_lines(Path(p)))
                p = outs.opt("methyl_deconvolution")   # 0.20.0; absent on earlier runs
                if isinstance(p, str) and Path(p).exists():
                    entry["deconvolution"] = sp.parse_methyl_deconvolution(sp.read_lines(Path(p)))
                p = outs.opt("methyl_events")
                if isinstance(p, str) and Path(p).exists():
                    entry["events"] = sp.parse_methyl_events(sp.read_lines(Path(p)), genes=genes_of_interest or ())
                    entry["events"]["bytes"] = Path(p).stat().st_size  # type: ignore[index]
                for name in ("cohort_background", "methyl_collection", "joint_segments"):
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[name] = {"path": p, "bytes": Path(p).stat().st_size}
                entry["genes_of_interest"] = list(genes_of_interest or [])
            elif stage == "cohort_tr":
                for name, parser, key in (("tr_summary", sp.parse_tr_summary, "summary"), ("tr_samples", sp.parse_tr_samples, "samples"),
                                          ("tr_pathogenic_screen", sp.parse_tr_screen, "screen"), ("tr_screen_loci", sp.parse_tr_screen_loci, "screen_loci"),
                                          ("tr_outliers_top", sp.parse_tr_outliers_top, "outliers_top")):
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[key] = parser(sp.read_lines(Path(p)))  # type: ignore[operator]
                for name in ("tr_locus_summary", "tr_allele_spectrum", "tr_outlier_pairs"):   # the big tables: sizes only
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[name] = {"bytes": Path(p).stat().st_size}
            elif stage == "cohort_mqtl":
                p = outs.opt("mqtl_summary")
                if isinstance(p, str) and Path(p).exists():
                    entry["summary"] = sp.parse_tr_summary(sp.read_lines(Path(p))).get("mqtl", {})   # the same long format
                rows_isl: list[dict[str, str]] | None = None
                p = outs.opt("mqtl_islands")
                if isinstance(p, str) and Path(p).exists():
                    _cols, rows_isl = sp.table(sp.read_lines(Path(p)))
                p = outs.opt("mqtl_top")
                if isinstance(p, str) and Path(p).exists():
                    if rows_isl is None:      # a run of 0.23.0: the pairs alone
                        _cols, rows_top = sp.table(sp.read_lines(Path(p)))
                        rows_isl = mqtl_islands(rows_top)
                if rows_isl is not None:
                    entry["n_islands"] = len(rows_isl)
                    entry["islands"] = rows_isl[:MQTL_TOP_ROWS]
                for name in ("mqtl_matrix", "mqtl_pairs"):
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[name] = {"bytes": Path(p).stat().st_size}
            elif stage == "cohort_graph_gt":
                p = outs.opt("graph_gt_summary")
                if isinstance(p, str) and Path(p).exists():
                    entry["summary"] = sp.parse_tr_summary(sp.read_lines(Path(p))).get("graph_gt", {})   # the same long format
                p = outs.opt("graph_gt_members")
                if isinstance(p, str) and Path(p).exists():
                    entry["members"] = graph_gt_members(sp.table(sp.read_lines(Path(p)))[1], thr)
                p = outs.opt("graph_gt_concordance")
                if isinstance(p, str) and Path(p).exists():   # the totals: per type and size class, and per member
                    entry["concordance"] = [r for r in sp.table(sp.read_lines(Path(p)))[1]
                                            if r.get("sample_id") == "ALL" or r.get("svtype") == "ALL"]
                for name in ("graph_gt_vcf", "graph_gt_sites_vcf"):
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[name] = {"bytes": Path(p).stat().st_size}
            elif stage == "cohort_freq":
                p = outs.opt("freq_summary")
                if isinstance(p, str) and Path(p).exists():
                    entry["summary"] = sp.parse_freq_summary(sp.read_lines(Path(p)))
                p = outs.opt("freq_samples")
                if isinstance(p, str) and Path(p).exists():
                    entry["samples"] = sp.parse_freq_samples(sp.read_lines(Path(p)))
                for name in ("small_variant_freq_vcf", "sv_freq_vcf", "mt_small_variant_freq_vcf", "mt_sv_freq_vcf"):
                    p = outs.opt(name)
                    if isinstance(p, str) and Path(p).exists():
                        entry[name] = {"bytes": Path(p).stat().st_size}
        except Exception as exc:  # noqa: BLE001 - one bad file must not sink the report
            warnings.append(f"{stage}: {type(exc).__name__}: {exc}")
        callsets[stage] = entry

    assembly = {sid: members[sid].get("assembly") for sid in cohort.members if sid in members and members[sid].get("assembly")}
    present_members = {sid: members[sid] for sid in cohort.members if sid in members}

    # identity: cohort_qc's tables, the cohort-level flags, merged into the member rows
    qc_entry: dict[str, object] = callsets.get("cohort_qc") if isinstance(callsets.get("cohort_qc"), dict) else {}  # type: ignore[assignment]
    identity: dict[str, object] = {"available": bool(qc_entry.get("members") is not None and qc_entry.get("related_pairs") is not None)}
    if identity["available"]:
        qc_members: list[dict[str, object]] = qc_entry.get("members", [])  # type: ignore[assignment]
        qc_pairs: list[dict[str, object]] = qc_entry.get("related_pairs", [])  # type: ignore[assignment]
        iflags = identity_flags(qc_pairs, qc_members, present_members, list(cohort.members), thr)
        by_id = {str(r.get("sample_id")): r for r in qc_members}
        for r in present:
            fl = iflags.get(str(r["id"]), [])
            r["flags"] = sorted(set(r["flags"]) | {str(f["code"]) for f in fl})  # type: ignore[arg-type]
            _note_levels(r, fl)
            r["qc_status"] = _worst([str(r.get("qc_status", "pass"))] + [str(f["severity"]) for f in fl])
            r["identity_status"] = _worst([str(r.get("identity_status", "pass"))] + [str(f["severity"]) for f in fl])
            qr = by_id.get(str(r["id"]))
            if qr is not None and r.get("sex_legacy") and not r.get("sex_somalier"):
                r["sex_somalier"] = qr.get("somalier_sex") or ""
        counts: dict[str, int] = {}
        for fl in iflags.values():
            for code in {str(f["code"]) for f in fl}:
                counts[code] = counts.get(code, 0) + 1
        hub_ids = {sid for sid, fl in iflags.items() if any(f.get("code") == "related_hub" for f in fl)}
        clean = closest_clean(qc_pairs, hub_ids)
        id_members: dict[str, dict[str, object]] = {}
        for sid in cohort.members:
            row = dict(by_id.get(sid, {"sample_id": sid}), flags=iflags.get(sid, []))
            if sid not in hub_ids and str(row.get("closest_relative") or "") in hub_ids:   # the page shows the closest that is not a hub
                c = clean.get(sid, {})
                row.update({"closest_is_hub": True, "closest_clean_relative": c.get("relative"),
                            "closest_clean_relatedness": c.get("relatedness"), "closest_clean_ibs0": c.get("ibs0")})
            id_members[sid] = row
        identity.update({"flags": iflags, "counts": counts, "pairs": qc_pairs,
                         "members": id_members,
                         "n_fail": sum(1 for r in present if r.get("identity_status") == "fail"),
                         "legacy_extracted": qc_entry.get("legacy_extracted", [])})

    # methylation: cohort_methyl's samples table joined to the member rows (events per member, the MAD outliers)
    me_entry: dict[str, object] = callsets.get("cohort_methyl") if isinstance(callsets.get("cohort_methyl"), dict) else {}  # type: ignore[assignment]
    methylation: dict[str, object] = {"available": bool(me_entry.get("samples") is not None)}
    if methylation["available"]:
        mrows: list[dict[str, object]] = me_entry.get("samples", [])  # type: ignore[assignment]
        by_id_m = {str(r.get("sample_id")): r for r in mrows}
        values = {sid: float(r["n_events"]) for sid, r in by_id_m.items() if isinstance(r.get("n_events"), (int, float)) and sid in present_members}
        mflags: dict[str, list[dict[str, object]]] = {}
        med, mad, _ = _outliers(values) if values else (None, None, [])
        limit = (med + thr.get("methyl_events_mad_max", 3.0) * mad) if (med is not None and mad is not None and len(values) >= 4) else None
        for sid, v in values.items():
            if limit is not None and v > limit and mad:   # a constant cohort (mad 0) flags nobody
                mflags.setdefault(sid, []).append({"code": "methyl_outlier", "severity": "warn",
                                                   "message": f"{int(v)} methylation events against the cohort background, above the cohort's median {sv.fmt(med)} + "
                                                              f"{sv.fmt(thr.get('methyl_events_mad_max', 3.0), 1)} MAD ({sv.fmt(limit, 1)})", "value": v, "threshold": limit})
        for r in present:
            fl = mflags.get(str(r["id"]), [])
            if fl:
                r["flags"] = sorted(set(r["flags"]) | {str(f["code"]) for f in fl})  # type: ignore[arg-type]
                _note_levels(r, fl)
                r["qc_status"] = _worst([str(r.get("qc_status", "pass"))] + [str(f["severity"]) for f in fl])
            mr = by_id_m.get(str(r["id"]))
            r["methyl_events"] = _num(mr.get("n_events")) if mr else None
            r["imprinting_anomalous"] = _num(mr.get("imprinting_anomalous")) if mr else None
        if values:
            distributions["methyl_events"] = {"label": "methylation events (cohort_methyl)", "digits": 0, "unit": "", "values": values, "median": med, "mad": mad,
                                              "outliers": sorted(mflags), "threshold": None, "direction": "max", "beyond_threshold": [], "below_threshold": []}
        deconv = _cell_composition(me_entry.pop("deconvolution", None), present_members, thr)  # type: ignore[arg-type]
        for sid, fl in (deconv.get("flags") or {}).items():  # type: ignore[union-attr]
            mflags.setdefault(sid, []).extend(fl)
        for r in present:
            fl = (deconv.get("flags") or {}).get(str(r["id"]), [])  # type: ignore[union-attr]
            if fl:
                r["flags"] = sorted(set(r["flags"]) | {str(f["code"]) for f in fl})  # type: ignore[arg-type]
                _note_levels(r, fl)
                r["qc_status"] = _worst([str(r.get("qc_status", "pass"))] + [str(f["severity"]) for f in fl])
        msumm: dict[str, dict[str, object]] = me_entry.get("summary") if isinstance(me_entry.get("summary"), dict) else {}  # type: ignore[assignment]
        methylation.update({"flags": mflags, "counts": {"methyl_outlier": sum(1 for fl in mflags.values() if any(f["code"] == "methyl_outlier" for f in fl)),
                                                        "cell_composition_outlier": len(deconv.get("flags") or {})},  # type: ignore[arg-type]
                            "deconvolution": deconv,
                            "members": {sid: by_id_m.get(sid, {"sample_id": sid}) for sid in cohort.members},
                            "legacy_reported": [sid for sid, r in by_id_m.items() if str(r.get("report_source")) == "stage"],
                            # each comparison's summary_comparison counts and where its differing regions lie (chrX, chrY, autosomal)
                            "comparisons": {pair: {"counts": counts, "contigs": (msumm.get("compare_contigs") or {}).get(pair, {})}
                                            for pair, counts in (msumm.get("compare") or {}).items()}})

    # tandem repeats: cohort_tr's samples table joined to the member rows (outliers per member, the MAD outliers), the
    # screen's findings with each member's own dropout class at the locus (from its digest: the stage reads no per-sample file)
    tr_entry: dict[str, object] = callsets.get("cohort_tr") if isinstance(callsets.get("cohort_tr"), dict) else {}  # type: ignore[assignment]
    tandem: dict[str, object] = {"available": bool(tr_entry.get("samples") is not None)}
    if tandem["available"]:
        trows: list[dict[str, object]] = tr_entry.get("samples", [])  # type: ignore[assignment]
        by_id_t = {str(r.get("sample_id")): r for r in trows}
        tvalues = {sid: float(r["n_outliers"]) for sid, r in by_id_t.items() if isinstance(r.get("n_outliers"), (int, float)) and sid in present_members}
        tflags: dict[str, list[dict[str, object]]] = {}
        tmed, tmad, _ = _outliers(tvalues) if tvalues else (None, None, [])
        tmax = thr.get("tr_outlier_count_mad_max", 3.0)
        # scaled MADs (1.4826 x MAD, a standard deviation for a normal count), as the stage's own locus rule: the plain MAD
        # flagged 7% of the members of a large cohort, the scaled one half as many
        tlimit = (tmed + tmax * 1.4826 * tmad) if (tmed is not None and tmad is not None and len(tvalues) >= 4) else None
        for sid, v in tvalues.items():
            if tlimit is not None and v > tlimit and tmad:   # a constant cohort (mad 0) flags nobody
                tflags.setdefault(sid, []).append({"code": "tr_outlier_count_high", "severity": "warn",
                                                   "message": f"{int(v)} expansion outliers at ordinary tandem-repeat loci, above the cohort's median {sv.fmt(tmed)} + "
                                                              f"{sv.fmt(tmax, 1)} scaled MADs ({sv.fmt(tlimit, 1)}): an ancestry that is rare in this cohort, a lower "
                                                              "depth than the others (the count rises as depth falls), or a sample problem",
                                                   "value": v, "threshold": tlimit})
        for r in present:
            fl = tflags.get(str(r["id"]), [])
            if fl:
                r["flags"] = sorted(set(r["flags"]) | {str(f["code"]) for f in fl})  # type: ignore[arg-type]
                _note_levels(r, fl)
                r["qc_status"] = _worst([str(r.get("qc_status", "pass"))] + [str(f["severity"]) for f in fl])
            tr_row = by_id_t.get(str(r["id"]))
            r["tr_outliers"] = _num(tr_row.get("n_outliers")) if tr_row else None
        if tvalues:
            distributions["tr_outliers"] = {"label": "expansion outliers at ordinary TR loci (cohort_tr)", "digits": 0, "unit": "", "values": tvalues, "median": tmed,
                                            "mad": tmad, "outliers": sorted(tflags), "threshold": None, "direction": "max", "beyond_threshold": [],
                                            "below_threshold": []}
        screen: dict[str, object] = tr_entry.get("screen") if isinstance(tr_entry.get("screen"), dict) else {}  # type: ignore[assignment]
        findings: list[dict[str, object]] = [dict(f) for f in screen.get("findings", [])]  # type: ignore[union-attr]
        for f in findings:
            loci_of: list[dict[str, object]] = ((present_members.get(str(f.get("sample_id"))) or {}).get("tandem_repeats") or {}).get("disease_loci") or []  # type: ignore[union-attr, assignment]
            f["dropout"] = next((str(l.get("dropout") or "") for l in loci_of if l.get("trid") == f.get("trid")), "")
        tandem.update({"flags": tflags, "counts": {"tr_outlier_count_high": len(tflags)},
                       "members": {sid: by_id_t.get(sid, {"sample_id": sid}) for sid in cohort.members},
                       "findings": findings, "by_class": screen.get("by_class", {}),
                       "outliers_top": tr_entry.get("outliers_top", {})})
        for dup in ("screen", "outliers_top", "samples"):
            tr_entry.pop(dup, None)

    sex: dict[str, object] = {"sheet": {}, "inferred": {}, "somalier": {}, "used": {}, "karyotype": {},
                              "mismatches": [r["id"] for r in present if "sex_mismatch" in r["flags"]],  # type: ignore[operator]
                              "karyotype_mismatches": [r["id"] for r in present if "asm_karyotype_mismatch" in r["flags"]],  # type: ignore[operator]
                              "not_inferred": [r["id"] for r in present if not r.get("sex_inferred") and r.get("has_reads")],
                              "unknown": [r["id"] for r in present if not r.get("sex_used") and r.get("has_reads")],
                              "sources": {}}
    for r in present:
        for kind, key in (("sex_sheet", "sheet"), ("sex_inferred", "inferred"), ("sex_somalier", "somalier"), ("sex_used", "used")):
            k = str(r.get(kind) or "unknown").upper()
            sex[key][k] = sex[key].get(k, 0) + 1  # type: ignore[index, call-overload]
        if r.get("has_reads"):
            src = str(r.get("sex_source") or "none")
            sex["sources"][src] = sex["sources"].get(src, 0) + 1  # type: ignore[index, call-overload]
        if r.get("karyotype"):
            k = str(r["karyotype"])
            sex["karyotype"][k] = sex["karyotype"].get(k, 0) + 1  # type: ignore[index, call-overload]
    ancestry = qc_entry.get("ancestry")
    try:
        cm_entry: dict[str, object] = callsets.get("cohort_merge") if isinstance(callsets.get("cohort_merge"), dict) else {}  # type: ignore[assignment]
        targeted = export.targeted_summary(present_members, export.strata_of(present_members, ("sex", "ancestry"),
                                                                             ancestry=ancestry if isinstance(ancestry, dict) else None),
                                           cohort_haplogroups=cm_entry.get("mt_haplogroups"))  # type: ignore[arg-type]
    except Exception as exc:  # noqa: BLE001 - one bad digest must not sink the page
        warnings.append(f"targeted callers: {type(exc).__name__}: {exc}")
        targeted = {}
    versions = {"ugc_wgw": sorted({str(r.get("ugc_wgw_version")) for r in present if r.get("ugc_wgw_version")}),
                "digest_schema": sorted({str(members[sid].get("schema")) for sid in members})}
    man = next((_manifest_of(cruns.get(s)) for s in ("cohort_freq", "cohort_merge", "cohort_call", "cohort_pangenome", "cohort_qc") if cruns.get(s)), {})
    prov = _provenance(man) if man else next((m.get("provenance", {}) for m in members.values()), {})
    # the aligner and caller sets among the members: one set is the normal case and says nothing
    tool_groups: dict[str, int] = {}
    for r in present:
        if r.get("tools"):
            tool_groups[str(r["tools"])] = tool_groups.get(str(r["tools"]), 0) + 1
    if len(tool_groups) > 1:
        shown = "; ".join(f"{k}: {n}" for k, n in sorted(tool_groups.items(), key=lambda kv: (-kv[1], kv[0])))
        warnings.append(f"mixed_tools: the members were made with different aligners or small-variant callers ({shown}); joint "
                        "calls, frequencies and outlier statistics can show that difference as a batch effect")
    # likewise the assemblers behind the members' assemblies (a graph cohort): hifiasm, or pblab's pbhifiasm
    asm_groups: dict[str, int] = {}
    for a in assembly.values():
        if isinstance(a, dict) and a.get("assembler"):
            asm_groups[str(a["assembler"])] = asm_groups.get(str(a["assembler"]), 0) + 1
    if len(asm_groups) > 1:
        shown = "; ".join(f"{k}: {n}" for k, n in sorted(asm_groups.items(), key=lambda kv: (-kv[1], kv[0])))
        warnings.append(f"mixed_assemblers: the members were assembled with different assemblers ({shown}); a graph of them "
                        "can show that difference as a batch effect")

    return {"schema": DIGEST_SCHEMA, "generated_at": utc_now(), "mode": mode,
            "cohort": {"id": cohort.cohort_id, "frozen_at": cohort.frozen_at, "sha256": cohort.sample_list_sha256, "n": len(cohort.members)},
            "runs": {s: {"run_id": r.run_id, "ugc_wgw_version": r.ugc_wgw_version, "attempt": r.attempt, "finished_at": r.finished_at} for s, r in cruns.items()},
            "members": rows, "missing_members": [r["id"] for r in rows if not r.get("present")],
            "distributions": distributions, "sex": sex, "identity": identity, "methylation": methylation, "tandem_repeats": tandem, "callsets": callsets,
            "targeted": targeted,
            "genes": cohort_genes({sid: m for sid, m in members.items() if m}),
            "batches": cohort_batches(present, registered_cells),
            "assembly": assembly,
            "versions": versions,
            "tools": {"groups": tool_groups, "mixed": len(tool_groups) > 1, "assemblers": asm_groups},
            "thresholds": dict(thr), "provenance": prov, "warnings": warnings}


def _identity_html(ident: dict[str, object], cq: dict[str, object], present: list[dict[str, object]], thr: dict[str, float], link) -> str:  # type: ignore[no-untyped-def]
    """The Identity section: cards, the relatedness histogram, the pairs worth a look, the flags, the ancestry projection."""
    counts: dict[str, int] = ident.get("counts", {}) or {}  # type: ignore[assignment]
    summ: dict[str, dict[str, dict[str, object]]] = cq.get("summary", {}) or {}  # type: ignore[assignment]
    pairs_n = (summ.get("pairs") or {}).get("n", {})
    members_n = (summ.get("members") or {}).get("n", {})
    hist_raw: dict[str, object] = (summ.get("pairs") or {}).get("hist", {})
    legacy: list[str] = ident.get("legacy_extracted", []) or []  # type: ignore[assignment]
    dup_min, ped_min, ped_max, rel_max = (thr.get("duplicate_relatedness_min", 0.9), thr.get("pedigree_relatedness_min", 0.35),
                                          thr.get("pedigree_relatedness_max", 0.65), thr.get("related_relatedness_max", 0.2))
    body = _cards([("pairs compared", pairs_n.get("total")), ("pairs worth a look", pairs_n.get("kept")), ("duplicates", counts.get("duplicate", 0)),
                   ("pedigree mismatches", counts.get("pedigree_mismatch", 0)), ("related, undeclared", counts.get("related", 0)),
                   ("heterozygosity outliers", counts.get("het_outlier", 0)), ("extracts made here", len(legacy)),
                   ("members with ancestry", members_n.get("with_ancestry", 0))])
    bins = sorted(((k, float(sv.finite(v))) for k, v in hist_raw.items()), key=lambda kv: float(kv[0]) if kv[0].replace(".", "", 1).replace("-", "", 1).isdigit() else 99)
    pairs: list[dict[str, object]] = ident.get("pairs", []) or []  # type: ignore[assignment]
    flags: dict[str, list[dict[str, object]]] = ident.get("flags", {}) or {}  # type: ignore[assignment]

    def pair_flags(p: dict[str, object]) -> str:
        """The flags this pair itself raises (the same rules as identity_flags), not the union of its members' flags."""
        r, exp = p.get("relatedness"), p.get("expected")
        if not isinstance(r, (int, float)):
            return ""
        declared = isinstance(exp, (int, float)) and exp > 0
        codes = []
        if r >= dup_min:
            codes.append("duplicate")
        elif r >= rel_max and not declared:
            codes.append("related")
        if declared and not ped_min <= r <= ped_max:
            codes.append("pedigree_mismatch")
        return ", ".join(codes)

    pair_rows = [[link(p.get("sample_a")), link(p.get("sample_b")), sv.fmt(p.get("relatedness"), 3), sv.fmt(p.get("ibs0")),
                  sv.fmt(p.get("expected"), 2) if p.get("expected") is not None else "–", pair_flags(p)] for p in pairs]
    body += ('<div class="grid"><div><h3>Relatedness of every pair</h3>'
             + (sv.hist(bins, width=460, height=170, y_label="pairs") if bins else "<p class='muted'>No pairs (one member).</p>")
             + f"<p class='small muted'>somalier relatedness in bins of 0.05 (the bin's lower edge). Thresholds: related at or above {rel_max:g}, "
             f"parent-child {ped_min:g}–{ped_max:g}, duplicate at or above {dup_min:g}; siblings and parent-child both sit near 0.5, "
             f"second degree near 0.25.</p></div>"
             + "<div><h3>Pairs worth a look</h3>"
             + (big_table(["sample a", "sample b", "relatedness", "IBS0", "expected", "flags"], pair_rows,
                          what=f"{len(pair_rows)} pairs with relatedness at or above 0.1 or a pedigree expectation", open_below=40)
                if pair_rows else "<p class='muted'>No pair is related and the sheet declares no pedigree.</p>") + "</div></div>")
    flag_rows = [[link(sid), f.get("code"), Raw(f"<span class='flag-{_esc(f.get('severity'))}'>{_esc(f.get('severity'))}</span>"), f.get("message")]
                 for sid in (str(r["id"]) for r in present) for f in flags.get(sid, [])]
    body += "<h3>Identity flags</h3>" + (big_table(["sample", "flag", "severity", "message"], flag_rows, what=f"{len(flag_rows)} identity flags", open_below=40)
                                        if flag_rows else "<p class='muted'>None: no duplicate, no pedigree mismatch, no undeclared relative, no heterozygosity outlier.</p>")
    body += ("<p class='small muted'>duplicate and pedigree_mismatch fail; related and het_outlier warn. <code>ugc-wgw summary --cohort &lt;id&gt; --pass-list FILE --pass-on identity</code> "
             "writes the members without a failure, keeping the first of each undeclared related pair in sheet order (a pair the sheet declares stays).</p>")
    anc_members: list[dict[str, object]] = cq.get("ancestry_members", []) or []  # type: ignore[assignment]
    if anc_members:
        label_counts: dict[str, int] = {}
        for r in anc_members:
            label_counts[str(r.get("predicted") or "unknown")] = label_counts.get(str(r.get("predicted") or "unknown"), 0) + 1
        background = [(str(b[0]), float(b[1]), float(b[2])) for b in cq.get("ancestry_background", []) or []]  # type: ignore[union-attr]
        points = [(str(r["sample_id"]), float(r["pcs"][0]), float(r["pcs"][1]), str(r.get("predicted") or "")) for r in anc_members if len(r.get("pcs", [])) >= 2]  # type: ignore[index, arg-type]
        anc_rows = [[link(r["sample_id"]), r.get("predicted") or "–", sv.fmt(max((r.get("probs") or {}).values(), default=None), 2),  # type: ignore[union-attr]
                     ", ".join(f"{k} {sv.fmt(v, 2)}" for k, v in sorted((r.get("probs") or {}).items(), key=lambda kv: -float(kv[1] or 0)))] for r in anc_members]  # type: ignore[union-attr]
        body += ("<h3>Ancestry (projection onto the 1000 Genomes superpopulations)</h3>"
                 "<p class='small muted'>somalier ancestry projects each member onto the principal components of the 1000 Genomes samples and assigns the "
                 "nearest superpopulation (AFR, AMR, EAS, EUR, SAS): a description of genetic structure for stratifying frequencies, not an origin.</p>"
                 '<div class="grid"><div>' + sv.bars_h([(k, float(v), "") for k, v in sorted(label_counts.items())], width=300, label_w=60, cls="m3") + "</div><div>"
                 + sv.scatter(background, points, width=460, height=320) + "</div></div>"
                 + big_table(["sample", "superpopulation", "probability", "all probabilities"], anc_rows, what=f"{len(anc_rows)} members with an ancestry label", open_below=40))
    else:
        body += ("<h3>Ancestry</h3><p class='muted'>Not run: the 1000 Genomes reference set (<code>somalier_1kg_tar</code> in the reference map) is not installed, "
                 "or run_ancestry was off.</p>")
    if legacy:
        body += (f"<p class='small muted'>Extracts made in this stage from the aligned BAM for {len(legacy)} member(s) whose run predates ugc-wgw 0.14: "
                 + ", ".join(_esc(x) for x in legacy[:50]) + ("…" if len(legacy) > 50 else "") + ".</p>")
    if cq.get("qc_html"):
        body += f"<p class='small muted'>somalier's own interactive report: <code>{_esc((cq.get('qc_html') or {}).get('path'))}</code>.</p>"  # type: ignore[union-attr]
    return body


def _tr_html(trd: dict[str, object], ctr: dict[str, object], outlier_dist: dict[str, object] | None, thr: dict[str, float], link) -> str:  # type: ignore[no-untyped-def]
    """The Tandem repeats section: the screen of the named disease loci (rows worth a look, the per-locus table), the
    expansion outliers per member and the loci with the most carriers, the resource files, STRchive's attribution."""
    summ: dict[str, dict[str, dict[str, object]]] = ctr.get("summary", {}) or {}  # type: ignore[assignment]
    cohort_s = summ.get("cohort", {})
    val = lambda metric: (cohort_s.get(metric) or {}).get("")  # noqa: E731
    status: dict[str, object] = (summ.get("loci", {}).get("outlier_status") or {})
    params = {k: (v or {}).get("") for k, v in (summ.get("parameters") or {}).items()}
    findings: list[dict[str, object]] = trd.get("findings", []) or []  # type: ignore[assignment]
    by_class: dict[str, int] = trd.get("by_class", {}) or {}  # type: ignore[assignment]
    classed = [f for f in findings if f.get("class") in ("pathogenic", "intermediate")]
    body = _cards([("members", val("n_members")), ("loci in the catalog", val("n_loci")), ("named disease loci", (summ.get("screen", {}).get("n_loci") or {}).get("")),
                   ("pathogenic-class rows", by_class.get("pathogenic", 0)), ("intermediate-class rows", by_class.get("intermediate", 0)),
                   ("expansion-outlier pairs", val("n_outlier_pairs")),
                   ("loci with a listed outlier", status.get("listed")), ("loci with a common long allele", status.get("common")),
                   ("members flagged tr_outlier_count_high", (trd.get("counts") or {}).get("tr_outlier_count_high", 0))])  # type: ignore[union-attr]
    body += ("<h3>Disease-locus screen (STRchive thresholds)</h3>"
             "<p class='small muted'><b>A research screen, not a diagnostic result.</b> Per member and named locus, each allele's copies of the pathogenic "
             "motif (TRGT's motif counts; allele length over motif length where the table says so) are classed against STRchive's ranges: "
             "<code>pathogenic</code>, <code>intermediate</code>, <code>above_benign</code> and <code>below_benign</code> for the gaps around the benign "
             "range, <code>below_pathogenic</code> where the locus has no benign maximum, <code>not_assessable</code> where the thresholds do not count "
             "the repeat unit. TRGT's counts tolerate interruptions and its frames are wider than the clinical ones at some loci, so a class is a "
             "reason to look at the reads (<code>trgt plot</code> on the member's spanning reads), not a finding. Fit: <code>consistent</code> with the "
             "locus's inheritance, or <code>carrier</code> (one allele at a recessive locus).</p>")
    if classed or findings:
        rows = [[link(str(f.get("sample_id"))), f.get("gene"), _clip(str(f.get("disease") or ""), 40), f.get("inheritance"), Raw(f"<b>{_esc(f.get('class'))}</b>"),
                 f.get("mode_match"), f.get("gt"), f"{sv.fmt(f.get('a1_copies'))} / {sv.fmt(f.get('a2_copies'))}" if f.get("a2_copies") is not None else sv.fmt(f.get("a1_copies")),
                 f"{sv.fmt(f.get('a1_al'))} / {sv.fmt(f.get('a2_al'))}" if f.get("a2_al") is not None else sv.fmt(f.get("a1_al")), sv.fmt(f.get("a1_lps")),
                 f.get("a1_am") or "", f.get("borderline") or "", f.get("dropout") or "", _clip(str(f.get("notes") or ""), 60)] for f in findings]
        body += big_table(["member", "gene", "disease", "inheritance", "class", "fit", "GT", "copies (a1 / a2)", "AL bp (a1 / a2)", "LPS a1", "5mC a1", "borderline",
                           "dropout", "notes"], rows, what=f"{len(rows)} member x locus rows worth a look ({len(classed)} pathogenic or intermediate)", open_below=40)
        body += ("<p class='small muted'>a1 is the allele with more copies. LPS: the pathogenic motif's longest uninterrupted run (shorter than the copies means "
                 "interruptions). 5mC: the allele's mean methylation; read it within a sex group at X-linked loci. Dropout: the member's own class at the locus "
                 "from its run. Listed: the pathogenic and intermediate rows, and any row whose call is in doubt (the allele's sequence and length disagree, "
                 "the ploidy does not fit the sex, the catalog's motifs changed). The other classes are counted below and per locus; every row is in the "
                 "stage's screen table.</p>")
    else:
        body += "<p class='muted'>No member has a pathogenic or intermediate class, or a call in doubt, at a called locus.</p>"
    if by_class:
        body += "<p class='small'>Member x locus rows by class: " + ", ".join(f"{_esc(k)} {sv.fmt(v)}" for k, v in sorted(by_class.items(), key=lambda kv: -kv[1])) + ".</p>"
    loci: list[dict[str, object]] = ctr.get("screen_loci", []) or []  # type: ignore[assignment]
    if loci:
        lrows = [[l.get("gene"), l.get("trid"), l.get("inheritance"), f"{l.get('chrom')}:{sv.fmt(l.get('start'))}", _clip(str(l.get("pathogenic_motifs") or ""), 28),
                  f"{sv.fmt(l.get('benign_max'))} / {sv.fmt(l.get('pathogenic_min'))}", f"{sv.fmt(l.get('n_called'))} of {sv.fmt(l.get('n_expected'))}",
                  sv.fmt(l.get("copies_median"), 1), sv.fmt(l.get("copies_max")), sv.fmt(l.get("n_below_benign")), sv.fmt(l.get("n_above_benign")),
                  sv.fmt(l.get("n_intermediate")), sv.fmt(l.get("n_pathogenic")), sv.fmt(l.get("n_expanded_other_motif")), l.get("call_note")] for l in loci]
        body += ("<h3>Named loci</h3>"
                 + big_table(["gene", "locus", "inheritance", "position", "pathogenic motif(s)", "benign max / pathogenic min", "members called", "copies median",
                              "copies max", "below benign", "above benign", "intermediate", "pathogenic", "other motif", "note"], lrows,
                             what=f"{len(lrows)} named loci ({sum(1 for l in loci if l.get('call_note') != 'ok')} with a call note)", open_below=10)
                 + "<p class='small muted'>Members per class at each locus. <code>mostly_uncalled</code>: a catalog or coverage problem at the locus, not a "
                   "property of the members; <code>few_uncalled</code>: the uncalled members are the ones to check for an allele longer than the reads; "
                   "<code>threshold_or_frame_suspect</code>: more than a fifth of the alleles are above or below the benign range, so the thresholds and "
                   "TRGT's frame disagree here and the classes at this locus say little; <code>not_assessable</code>: the thresholds do not count this "
                   "repeat unit (ADTKD_MUC1: one inserted base inside a unit), so nothing is classed.</p>")
    body += "<h3>Expansion outliers</h3>"
    if outlier_dist:
        body += sv.strip_or_band([{"label": "outliers per member", "points": sorted(outlier_dist["values"].items()), "outliers": outlier_dist.get("outliers", []),  # type: ignore[union-attr, attr-defined]
                                   "threshold": None, "beyond": [], "digits": 0, "unit": ""}], width=700)
    body += ("<p class='small muted'>A member and locus pair is listed when the member's longer allele is at least "
             f"{_esc(sv.fmt(params.get('outlier_min_bp')))} bp and {_esc(sv.fmt(params.get('outlier_mad_min'), 1))} scaled MADs above the cohort's median (the scale "
             "never below one repeat unit), at loci with at least " + _esc(sv.fmt(params.get("outlier_min_called"))) + " called members, and only while "
             "the carriers are few: a locus where many members qualify has a common long allele and lists nobody. The count per member is over the ordinary "
             "loci; red rings lie beyond median + " + _esc(sv.fmt(thr.get("tr_outlier_count_mad_max", 3.0), 1)) + " scaled MADs "
             "(<code>tr_outlier_count_high</code>, warn). A high count goes with an ancestry that is rare in the cohort and with a lower depth than the "
             "others, more often than with a sample problem; contractions are not scanned.</p>")
    top_loci = (summ.get("outlier_loci", {}).get("n_carriers") or {})
    named_of = (summ.get("outlier_loci", {}).get("named_locus") or {})
    if top_loci:
        trows = [[trid, sv.fmt(n), named_of.get(trid, "")] for trid, n in sorted(top_loci.items(), key=lambda kv: (-float(kv[1]), kv[0]))[:25]]  # type: ignore[arg-type]
        body += "<h3>Loci with the most outlier members</h3>" + big_table(["locus", "members listed", "named locus"], trows, what=f"{len(trows)} loci", open_below=12)
    body += _kv([["allele-length resource (trid, al, n_alleles, n_members)", _bytes((ctr.get("tr_allele_spectrum") or {}).get("bytes"))],  # type: ignore[union-attr]
                 ["per-locus table (median, MAD, quantiles, status)", _bytes((ctr.get("tr_locus_summary") or {}).get("bytes"))],  # type: ignore[union-attr]
                 ["every outlier pair", _bytes((ctr.get("tr_outlier_pairs") or {}).get("bytes"))]])  # type: ignore[union-attr]
    source = ((summ.get("source", {}).get("tr_map_source") or {}).get("values") or [])
    if source:
        body += "<p class='small muted'>Thresholds: " + _esc(str(source[0])) + ".</p>"  # type: ignore[index]
    return body


def _methyl_html(meth: dict[str, object], cme: dict[str, object], events_dist: dict[str, object] | None, thr: dict[str, float], link) -> str:  # type: ignore[no-untyped-def]
    """The Methylation section: the background and its labels, events per member, the recurrent regions and genes, the
    imprinting screen, the comparisons, deconvolution when run."""
    summ: dict[str, dict[str, dict[str, object]]] = cme.get("summary", {}) or {}  # type: ignore[assignment]
    cohort_s = summ.get("cohort", {})
    val = lambda metric: (cohort_s.get(metric) or {}).get("")  # noqa: E731
    labels: dict[str, object] = (summ.get("labels", {}).get("n_members") or {})
    notes = summ.get("notes", {})
    below = notes.get("label_below_min", {}) or {}
    body = _cards([("members", val("n_members")), ("regions", val("n_regions")), ("events (Hypo/Hyper rows)", val("n_events")),
                   ("labels", len(labels)), ("reports made in the stage", val("reports_made_in_stage")),
                   ("members flagged methyl_outlier", (meth.get("counts") or {}).get("methyl_outlier", 0))])  # type: ignore[union-attr]
    body += ("<h3>Background labels</h3>"
             + _table(["label", "members", "note"], [[lab, sv.fmt(n), ("below the minimum: " + str(below[lab])) if lab in below else ""] for lab, n in labels.items()], cls="")
             + f"<p class='small muted'>Every member is in <code>ALL</code>; its sex group and the project's <code>methyl_label_columns</code> add labels. A label needs "
               f"{sv.fmt(val('background_min_datasets'))} members before a member can be Hypo- or Hyper-methylated against it (MethBat's --min-datasets); "
               "below that every comparison is <code>InsufficientData</code>.</p>")
    if events_dist:
        body += ("<h3>Events per member</h3>"
                 + sv.strip_or_band([{"label": "methylation events", "points": sorted(events_dist["values"].items()), "outliers": events_dist.get("outliers", []),  # type: ignore[union-attr, attr-defined]
                                      "threshold": None, "beyond": [], "digits": 0, "unit": ""}], width=700)
                 + "<p class='small muted'>Rows of a member's scored profile whose compare_label is HypoMethylated, HyperMethylated, HypoASM or HyperASM, over "
                   "every label the member carries; red rings lie beyond median + 3 MAD (<code>methyl_outlier</code>, warn). A member with many events "
                   "against a healthy background is the one to look at; a region flagged in many members is a cohort artefact, not many events.</p>")
    genes = summ.get("genes", {}).get("members_with_event", {}) or {}
    types = summ.get("region_type", {}).get("n_events", {}) or {}
    regions_entry: dict[str, object] = cme.get("regions", {}) or {}  # type: ignore[assignment]
    top_regions: list[dict[str, object]] = regions_entry.get("top", []) or []  # type: ignore[assignment]
    if genes or types or top_regions:
        body += '<div class="grid"><div><h3>Genes with the most members carrying an event</h3>'
        body += (sv.bars_h(sorted(((g, float(n), "") for g, n in genes.items()), key=lambda t: -t[1])[:25], width=300, label_w=120, cls="m3") if genes
                 else "<p class='muted'>No event.</p>")
        body += "</div><div><h3>Events by region type</h3>"
        body += (sv.bars_h(sorted(((t, float(n), "") for t, n in types.items()), key=lambda t: -t[1]), width=300, label_w=100, cls="m5") if types else "<p class='muted'>None.</p>")
        body += "</div></div>"
        if top_regions:
            body += ("<h3>Recurrent regions (label ALL)</h3>"
                     + big_table(["region", "position", "genes", "type", "members with an event", "hypo", "hyper", "hypo ASM", "hyper ASM", "datasets"],
                                 [[r.get("region"), f"{r.get('chrom')}:{sv.fmt(r.get('start'))}-{sv.fmt(r.get('end'))}", r.get("gene_symbol"), r.get("region_type"),
                                   sv.fmt(r.get("events")), sv.fmt(r.get("n_hypo")), sv.fmt(r.get("n_hyper")), sv.fmt(r.get("n_hypo_asm")), sv.fmt(r.get("n_hyper_asm")),
                                   sv.fmt(r.get("n_datasets"))] for r in top_regions],
                                 what=f"{len(top_regions)} regions with the most members carrying an event", open_below=30)
                     + "<p class='small muted'>A region flagged in a large share of members is a reference or mappability artefact to exclude, not a shared rare event; "
                       "the full table is <code>methyl_regions</code> and the export's <code>methyl.regions.tsv</code>.</p>")
    ev: dict[str, object] = cme.get("events", {}) or {}  # type: ignore[assignment]
    goi: list[str] = cme.get("genes_of_interest", []) or []  # type: ignore[assignment]
    if goi:
        rows: list[dict[str, object]] = ev.get("rows", []) or []  # type: ignore[assignment]
        body += (f"<h3>Events in the genes of interest</h3><p class='small muted'>methyl_genes_of_interest: {_esc(', '.join(goi))}.</p>"
                 + (big_table(["sample", "region", "genes", "type", "label", "call", "methylation z", "delta %", "ASM z"],
                              [[link(r.get("sample_id")), r.get("region"), r.get("gene_symbol"), r.get("region_type"), r.get("label"), r.get("compare"),
                                sv.fmt(r.get("zscore"), 2), sv.fmt(r.get("delta"), 1), sv.fmt(r.get("asm_zscore"), 2)] for r in rows],
                              what=f"{len(rows)} events in the genes of interest", open_below=50) if rows else "<p class='muted'>None.</p>"))
    imp_rows: list[dict[str, str]] = cme.get("imprinting", []) or []  # type: ignore[assignment]
    if imp_rows:
        per_region: dict[str, dict[str, int]] = {}
        anomalous_members: dict[str, list[str]] = {}
        for r in imp_rows:
            reg = r.get("region_label", "")
            c = per_region.setdefault(reg, {"PASS": 0, "Inconclusive": 0, "Anomalous": 0, "AnomalousQcWarning": 0})
            c[r.get("report_summary", "")] = c.get(r.get("report_summary", ""), 0) + 1
            if r.get("report_summary") in ("Anomalous", "AnomalousQcWarning"):
                anomalous_members.setdefault(reg, []).append(r.get("sample_id", ""))
        imp_summary = summ.get("imprinting", {})
        n_anom = sum(1 for sid, v in (imp_summary.get("Anomalous") or {}).items() if isinstance(v, (int, float)) and v > 0)
        body += ("<h3>Imprinting screen (methbat report)</h3>"
                 + _cards([("regions", len(per_region)), ("members with an Anomalous region", n_anom),
                           ("reports made in the stage", len(meth.get("legacy_reported", []) or []))])  # type: ignore[arg-type]
                 + _table(["region", "PASS", "inconclusive", "anomalous", "anomalous with QC warning", "members anomalous"],
                          [[reg, c["PASS"], c["Inconclusive"], c["Anomalous"], c["AnomalousQcWarning"],
                            Raw(", ".join(str(link(m)) for m in anomalous_members.get(reg, [])[:12]) + (" …" if len(anomalous_members.get(reg, [])) > 12 else ""))]
                           for reg, c in per_region.items()], cls="")
                 + "<p class='small muted'>Expected allele-specific methylation at every region; <code>Inconclusive</code> mostly means low haplotype coverage "
                   "or few phased sites. The member table is <code>methyl_imprinting</code>; each member's page lists its regions.</p>")
    comp = summ.get("compare", {})
    if comp:
        contigs: dict[str, dict[str, object]] = summ.get("compare_contigs", {}) or {}

        def where(pair: str) -> str:
            cls = {k: v for k, v in (contigs.get(pair) or {}).items() if isinstance(v, (int, float))}
            total = sum(cls.values())
            if not total:
                return ""
            return f"{sv.fmt(total)} differing region(s): " + ", ".join(f"{k} {sv.fmt(v)}" for k, v in sorted(cls.items(), key=lambda kv: -kv[1]))

        crow = [[pair, ", ".join(f"{lab} {sv.fmt(n)}" for lab, n in sorted(counts.items())),
                 "; ".join(x for x in (where(pair), str((notes.get("compare") or {}).get(pair, ""))) if x)] for pair, counts in comp.items()]
        body += "<h3>Group comparisons (methbat compare)</h3>" + _table(["pair (baseline:compare)", "summary_comparison counts", "where, note"], crow, cls="")
        body += ("<p class='small muted'>The default <code>XX:XY</code> pair is a check as much as a result: chrX regions should differ and little else. "
                 "Each comparison file is an output of the stage.</p>")
    body += _cell_composition_html(meth.get("deconvolution") or {}, summ, thr, link)  # type: ignore[arg-type]
    return body


def _cell_composition_html(dec: dict[str, object], summ: dict[str, dict[str, dict[str, object]]], thr: dict[str, float], link) -> str:  # type: ignore[no-untyped-def]
    """Cell-type composition under Methylation: the cohort's composition per cell type, the members' spread for the
    main types, the members far from the cohort. A run from before the table (0.16 to 0.19 with run_deconvolve) has
    only each member's top cell type."""
    if not dec.get("available"):
        top = summ.get("deconvolution", {}).get("top_cell_type", {}) or {}
        if not top:
            return ""
        counts_c: dict[str, int] = {}
        for cell in top.values():
            counts_c[str(cell)] = counts_c.get(str(cell), 0) + 1
        return ("<h3>Cell-type composition (methbat deconvolve)</h3>"
                + sv.bars_h(sorted(((c, float(n), "") for c, n in counts_c.items()), key=lambda t: -t[1]), width=300, label_w=140)
                + "<p class='small muted'>Each member's largest estimated fraction; the stage's run predates the composition table (rerun cohort_methyl "
                  "for the full picture).</p>")
    stats: dict[str, dict[str, float]] = dec.get("stats", {})  # type: ignore[assignment]
    members: dict[str, dict[str, object]] = dec.get("members", {})  # type: ignore[assignment]
    group_of: dict[str, str] = dec.get("group_of", {})  # type: ignore[assignment]
    flags: dict[str, object] = dec.get("flags", {})  # type: ignore[assignment]
    dist: dict[str, object] = dec.get("distance", {})  # type: ignore[assignment]
    shown = [c for c in dec.get("cell_types", []) if stats[c]["max"] >= 0.01]  # type: ignore[union-attr]
    blood = sorted(float((m.get("groups") or {}).get("blood", 0.0)) for m in members.values())  # type: ignore[union-attr]
    pct = lambda v: f"{100 * float(v):.1f}%"  # noqa: E731
    body = ("<h3>Cell-type composition (methbat deconvolve)</h3>"
            + _cards([("members with an estimate", dec.get("n_members")), ("cell types above 1% in a member", len(shown)),
                      ("blood lineage, cohort median", pct(statistics.median(blood)) if blood else "–"),
                      ("members flagged cell_composition_outlier", len(flags))])
            + "<p class='small muted'><b>An estimate for research, not a blood count.</b> Each member's 5mC pileup is explained as a mixture of the atlas's "
              "39 cell types (nanomix, built from bisulfite data; non-negative least squares). The main lineages of a blood sample come out as expected "
              "(granulocytes, T cells, monocytes); fractions of a few percent in unrelated tissues are the method's noise, and closely related cell types "
              "share their signal (B and NK cells often read 0). Composition is the first thing to check behind a member with many methylation events.</p>")
    # the picture first: every member as one column, sorted by the cohort's main cell type
    main_types = shown[:5]
    if main_types and len(members) >= 2:
        columns = []
        for sid, m in members.items():
            fr: dict[str, float] = m.get("fractions") or {}  # type: ignore[assignment]
            vals = {c: float(fr.get(c, 0.0)) for c in main_types}
            vals["other"] = max(0.0, sum(float(v) for v in fr.values()) - sum(vals.values()))
            columns.append((sid, vals))
        columns.sort(key=lambda cv: (-cv[1][main_types[0]], cv[0]))
        body += (sv.ribbon(columns, main_types + ["other"], width=700, marked=set(flags))
                 + f"<p class='small muted'>One column per member (above {sv.RIBBON_COLUMNS} members, the mean of adjacent ones), sorted by "
                   f"{_esc(main_types[0])}: the five cell types with the largest cohort medians and the rest. The members flagged below stand at the "
                   "right with a red tick, one column each; hover for the member and its fractions.</p>")
    rows = [[c, group_of.get(c, "other"), pct(stats[c]["median"]), f"{pct(stats[c]['p5'])} – {pct(stats[c]['p95'])}", pct(stats[c]["max"]),
             sv.fmt(stats[c]["n_above_5pct"])] for c in shown]
    body += big_table(["cell type", "lineage", "median", "5th – 95th percentile", "maximum", "members at 5% or more"], rows,
                      what=f"{len(rows)} cell types above 1% in at least one member", open_below=20)
    main = [c for c in shown if stats[c]["median"] >= 0.02][:6]
    if main and len(members) >= 2:
        body += sv.strip_or_band([{"label": c, "points": sorted((sid, 100 * float((m.get("fractions") or {}).get(c, 0.0))) for sid, m in members.items()),  # type: ignore[union-attr]
                                   "outliers": sorted(flags), "threshold": None, "beyond": [], "digits": 0, "unit": "%"} for c in main], width=700)
        body += ("<p class='small muted'>The members' fractions for the cell types with a cohort median of 2% or more; red rings are the members flagged "
                 "below.</p>")
    if flags:
        frows = []
        for sid in sorted(flags, key=lambda s: -float(members[s].get("distance") or 0.0)):  # type: ignore[arg-type]
            m = members[sid]
            fr = sorted((m.get("fractions") or {}).items(), key=lambda kv: -kv[1])[:4]  # type: ignore[union-attr]
            frows.append([link(sid), sv.fmt(m.get("distance"), 2), ", ".join(f"{c} {pct(v)}" for c, v in fr),
                          ", ".join(f"{g} {pct(v)}" for g, v in list((m.get("groups") or {}).items())[:3])])  # type: ignore[union-attr]
        body += ("<h4>Members far from the cohort's composition</h4>"
                 + big_table(["member", "distance", "largest fractions", "lineages"], frows, what=f"{len(frows)} members", open_below=30))
    lim = dist.get("limit")
    body += ("<p class='small muted'>Distance: half the summed absolute differences between a member's fractions and the cohort's medians (0 = the median "
             "composition, 1 = nothing shared). <code>cell_composition_outlier</code> (warn): beyond the cohort's median + "
             + _esc(sv.fmt(thr.get("cell_composition_mad_max", 4.0), 1)) + " scaled MADs and at least "
             + _esc(sv.fmt(thr.get("cell_composition_distance_min", 0.25), 2))
             + (f" (here {_esc(sv.fmt(lim, 2))})" if isinstance(lim, (int, float)) else " (needs four members)")
             + ": another tissue or sample type, a cell line, contamination, or an unusual blood picture. The stage's table has every fraction "
               "(<code>ugc-wgw export --domains methyl</code>).</p>")
    return body


def render_cohort(d: dict[str, object], tools: list[dict[str, object]], *, project_name: str, project_url: str,
                  run_report: str = "") -> str:
    """`run_report`: the file name of the run report beside the page, when there is one, for the side list."""
    c: dict[str, object] = d["cohort"]  # type: ignore[assignment]
    cid = str(c["id"])
    rows: list[dict[str, object]] = d.get("members", [])  # type: ignore[assignment]
    present = [r for r in rows if r.get("present")]
    dist: dict[str, dict[str, object]] = d.get("distributions", {})  # type: ignore[assignment]
    sex: dict[str, object] = d.get("sex", {})  # type: ignore[assignment]
    callsets: dict[str, dict[str, object]] = d.get("callsets", {})  # type: ignore[assignment]
    runs: dict[str, dict[str, object]] = d.get("runs", {})  # type: ignore[assignment]
    thr: dict[str, float] = d.get("thresholds", {})  # type: ignore[assignment]
    sections: list[tuple[str, str]] = []
    parts: list[str] = []
    # which members warn or fail in which section: a member counts once per section, under its worst flag there
    # (a digest from before the flags' severities were kept: every flag as a warning)
    sec_worst: dict[str, dict[str, str]] = {}
    sec_codes: dict[str, dict[str, int]] = {}
    for r in present:
        levels: dict[str, str] = r.get("flag_levels") or {}  # type: ignore[assignment]
        for code in r.get("flags", []):  # type: ignore[union-attr]
            severity = levels.get(str(code), "warn")
            if severity not in ("warn", "fail"):
                continue
            sec = flag_section(str(code), True)
            mine = sec_worst.setdefault(sec, {})
            mine[str(r["id"])] = "fail" if "fail" in (severity, mine.get(str(r["id"]))) else "warn"
            sec_codes.setdefault(sec, {})[str(code)] = sec_codes.setdefault(sec, {}).get(str(code), 0) + 1
    gg_flagged = list(((callsets.get("cohort_graph_gt") or {}).get("members") or {}).get("flagged") or [])  # type: ignore[union-attr]
    for sid in gg_flagged:   # graph_gt_missing_rate is listed by its own section, not kept as a member's flag
        sec_worst.setdefault("sec-graph-gt", {}).setdefault(str(sid), "warn")
    if gg_flagged:
        sec_codes.setdefault("sec-graph-gt", {})["graph_gt_missing_rate"] = len(gg_flagged)
    status_of = {str(r["id"]): str(r.get("qc_status") or "pass") for r in present}
    sec_worst["sec-members"] = {sid: s for sid, s in status_of.items() if s in ("warn", "fail")}
    sec_codes["sec-members"] = {s: n for s in ("fail", "warn") for n in [sum(1 for v in status_of.values() if v == s)] if n}

    def flagged_in(sec_id: str) -> tuple[int, int]:
        worst = sec_worst.get(sec_id, {})
        return sum(1 for s in worst.values() if s == "fail"), sum(1 for s in worst.values() if s == "warn")

    def add(sec_id: str, title: str, body: str, *, wide: bool = False, notes: list[tuple[str, str]] | None = None) -> None:
        sections.append((sec_id, title))
        parts.append(_sec(sec_id, title, body, wide=wide, flags=status_notes(*flagged_in(sec_id)) + (notes or [])))

    def link(sid: object) -> Raw:
        return Raw(f'<a href="{_esc(sid)}.summary.html">{_esc(sid)}</a>')

    status_counts = {s: sum(1 for r in present if r.get("qc_status") == s) for s in ("pass", "info", "warn", "fail")}
    add("sec-overview", "Overview",
        f"<p class='muted'>cohort <b>{_esc(cid)}</b> · mode {_esc(d.get('mode'))} · frozen {_esc(c.get('frozen_at'))} · "
        f"sample list sha256 <code>{_esc(str(c.get('sha256'))[:12])}</code> · generated {_esc(d.get('generated_at'))}</p>"
        + _cards([("members", c.get("n")), ("with results", len(present)), ("missing", len(rows) - len(present)),
                  ("QC pass", status_counts["pass"] + status_counts["info"]), ("QC warn", status_counts["warn"]), ("QC fail", status_counts["fail"]),
                  ("sex mismatches", len(sex.get("mismatches", []))), ("cohort stages run", len(runs)),  # type: ignore[arg-type]
                  *([("aligner and caller sets", len((d.get("tools") or {}).get("groups", {})))] if (d.get("tools") or {}).get("mixed") else [])])  # type: ignore[union-attr]
        + "<h3>Cohort runs summarised</h3>"
        + (_table(["stage", "run", "ugc-wgw version", "attempt", "finished"], [[s, r.get("run_id"), r.get("ugc_wgw_version"), r.get("attempt"), r.get("finished_at") or ""] for s, r in runs.items()], cls="")
           if runs else "<p class='muted'>No successful cohort stage yet.</p>")
        + (("<h3>Members without a summarised run</h3><p>" + ", ".join(_esc(x) for x in d.get("missing_members", [])) + "</p>") if d.get("missing_members") else "")  # type: ignore[union-attr]
        + (("<h3>Warnings</h3><ul class='plain small'>" + "".join(f"<li>{_esc(w)}</li>" for w in d.get("warnings", [])) + "</ul>") if d.get("warnings") else ""))  # type: ignore[union-attr]

    add("sec-attention", "Needs attention", _attention_html(present, link, cid))

    member_rows = [[link(r["id"]), r.get("sex_sheet") or "–", r.get("sex_inferred") or "–", (f"{r.get('sex_used')} ({r.get('sex_source')})" if r.get("sex_used") else "–"),
                    _status_badge(str(r.get("qc_status", "pass"))),
                    ", ".join(r.get("flags", [])),  # type: ignore[arg-type]
                    sv.fmt(r.get("depth_mean"), 1), sv.fmt(r.get("mapped_pct"), 2), sv.fmt(r.get("read_n50")), sv.fmt(r.get("snv")), sv.fmt(r.get("indel")),
                    sv.fmt(r.get("tstv"), 2), sv.fmt(r.get("sv_total")), sv.fmt_bp(r.get("block_ng50")), sv.fmt(r.get("trgt_genotyped")), sv.fmt_bp(r.get("roh_total")),
                    sv.fmt(r.get("kivvi_kiv2_cn"), 1), sv.fmt(r.get("kivvi_d4z4_cn"), 1)]
                   for r in present] + [[link(r["id"]), "–", "–", "–", "–", "no summarised run"] + [""] * 12 for r in rows if not r.get("present")]
    n_flagged = sum(1 for r in present if r.get("qc_status") in ("warn", "fail"))
    add("sec-members", "Members",
        big_table(["sample", "sex (sheet)", "sex (coverage)", "sex used", "QC", "flags", "depth", "mapped %", "read N50", "SNVs", "indels",
                   "Ts/Tv", "SVs", "block NG50", "TRGT genotyped", "ROH (autosomes)", "KIV-2 CN", "D4Z4 CN"], member_rows,
                  what=f"{len(member_rows)} members ({n_flagged} with a QC warning or failure)",
                  row_status=[str(r.get("qc_status") or "") for r in present] + [""] * (len(rows) - len(present)))
        + "<p class='small muted'>Click a header to sort; type in the box to keep the rows that mention the text (an id, a flag, 'fail'); "
        "each sample links to its own page.</p>", wide=True)

    groups = []
    outlier_rows = []
    n_outliers = 0
    for key, label, digits, unit, _path, _tkey, direction in MEMBER_METRICS:
        g = dist.get(key)
        if not g:
            continue
        groups.append({"label": label, "points": sorted(g["values"].items()), "outliers": g.get("outliers", []), "threshold": g.get("threshold"),  # type: ignore[union-attr]
                       "beyond": g.get("beyond_threshold", []), "digits": digits, "unit": unit, "key": key, "help": page_help.METRIC_HELP.get(key, "")})
        own: dict[str, object] = g.get("outlier_reference") or {}  # type: ignore[assignment]
        for sid in g.get("outliers", []):  # type: ignore[union-attr]
            outlier_rows.append([link(sid), label, sv.fmt(g["values"].get(sid), digits, unit),  # type: ignore[union-attr]
                                 (sv.fmt(own[sid], digits, unit) + " (median of its sex)") if sid in own else sv.fmt(g.get("median"), digits, unit)])
            n_outliers += 1
        for sid in g.get("beyond_threshold", g.get("below_threshold", [])):  # type: ignore[union-attr]
            side = "above" if g.get("direction", direction) == "max" else "below"
            outlier_rows.append([link(sid), label, sv.fmt(g["values"].get(sid), digits, unit), f"{side} threshold {sv.fmt(g.get('threshold'), digits, unit)}"])  # type: ignore[union-attr]
    n_members = max((len(g["points"]) for g in groups), default=0)
    by_sex_note = " In the rows that follow the sex chromosomes a member is compared with the members of its own sex."
    legend = ("One row per metric on its own scale: dots are samples (hover for the id), the box is the interquartile range, "
              "the line the median; a red ring is a sample beyond median ± 3 MAD (from four members up) or past a QC threshold, which a dashed line marks."
              + by_sex_note
              if n_members < sv.BAND_FROM else
              f"One row per metric on its own scale, drawn for {n_members} members: the thick line spans the 5th to 95th percentile, "
              "the box the interquartile range, the orange line the median, the small bars under the axis the members per bin; "
              "only the outliers (beyond median ± 3 MAD) and the threshold failures are drawn, as red rings (hover for the id); "
              "a dashed line marks a QC threshold. Every member's value is in the digest JSON." + by_sex_note)
    member_ids = [str(r["id"]) for r in present]
    pick = ('<div><label class="small muted" for="ugc-pick">Mark a member in every chart and table: </label>'
            '<input class="pick" id="ugc-pick" type="search" list="ugc-members" placeholder="a member\'s id" aria-label="mark a member in every chart and table">'
            '<datalist id="ugc-members">' + "".join(f'<option value="{_esc(m)}"></option>' for m in member_ids) + "</datalist> "
            "<span class='small muted'>or click a point; click it again to clear.</span></div>")
    metric_help = [[g["label"], Raw(page_help.inline(str(g["help"])))] for g in groups if g.get("help")]
    add("sec-distributions", "Distributions across members",
        f"<p class='small muted'>{legend}</p>" + pick
        + sv.strip_or_band(groups, width=700, order=member_ids)
        + ("<details><summary>What these metrics are</summary>" + _table(["metric", "what it measures, and what moves it"], metric_help, cls="") + "</details>"
           if metric_help else "")
        + "<h3>Outliers and threshold failures</h3>"
        + (big_table(["sample", "metric", "value", "reference"], outlier_rows, what=f"{len(outlier_rows)} outliers and threshold failures", open_below=60)
           if outlier_rows else "<p class='muted'>None.</p>"),
        wide=True, notes=[("note", f"{n_outliers} outlier{'s' if n_outliers != 1 else ''}")] if n_outliers else None)

    batches: dict[str, object] = d.get("batches") or {}  # type: ignore[assignment]
    if batches.get("available"):
        add("sec-batches", "Sequencing batches", _batches_html(batches, present, dist, link), wide=bool(batches.get("cells")))

    sheet_counts: dict[str, int] = sex.get("sheet", {})  # type: ignore[assignment]
    inf_counts: dict[str, int] = sex.get("inferred", {})  # type: ignore[assignment]
    som_counts: dict[str, int] = sex.get("somalier", {})  # type: ignore[assignment]
    used_counts: dict[str, int] = sex.get("used", {})  # type: ignore[assignment]
    src_counts: dict[str, int] = sex.get("sources", {})  # type: ignore[assignment]
    kar_counts: dict[str, int] = sex.get("karyotype", {})  # type: ignore[assignment]
    kar_of = {"MALE": "XY", "FEMALE": "XX"}
    ratio_groups = [g for g in groups if g["label"] in ("chrX / autosomes", "chrY / autosomes", "assembly: non-PAR chrX fraction", "assembly: non-PAR chrY fraction")]
    sex_keys = sorted(set(sheet_counts) | set(inf_counts) | set(som_counts) | set(used_counts))
    add("sec-sex", "Sex consistency",
        '<div class="grid"><div>' + _table(["sex", "in the sheet", "inferred from coverage", "somalier (chrX)", "used by the run"] + (["karyotype from the assembly"] if kar_counts else []),
                                          [[k, sheet_counts.get(k, 0), inf_counts.get(k, 0), som_counts.get(k, 0), used_counts.get(k, 0)]
                                           + ([kar_counts.get(kar_of.get(k, k), 0)] if kar_counts else []) for k in sex_keys]
                                          + ([["unknown karyotype", "", "", "", "", kar_counts.get("unknown", 0)]] if kar_counts.get("unknown") else []), cls="")
        + "<p class='small muted'>The run's sex (sawfish, TRGT, the frequency strata) is the sheet's when given, else the coverage inference, else somalier's "
        f"chrX call: {', '.join(f'{k} {v}' for k, v in sorted(src_counts.items())) or 'no read-based member'}.</p>"
        + f"<p>mismatches: {', '.join(_esc(x) for x in sex.get('mismatches', [])) or 'none'}; not inferred from coverage: {', '.join(_esc(x) for x in sex.get('not_inferred', [])) or 'none'}"  # type: ignore[union-attr]
        + f"; no sex from any source: {', '.join(_esc(x) for x in sex.get('unknown', [])) or 'none'}"  # type: ignore[union-attr]
        + (f"; karyotype mismatches: {', '.join(_esc(x) for x in sex.get('karyotype_mismatches', []))}" if sex.get("karyotype_mismatches") else "") + "</p>"  # type: ignore[union-attr]
        + "</div><div>" + sv.strip_or_band(ratio_groups, width=420, label_w=170) + "</div></div>")

    # identity (cohort_qc)
    ident: dict[str, object] = d.get("identity", {}) or {}  # type: ignore[assignment]
    cq: dict[str, object] = callsets.get("cohort_qc", {}) or {}
    if d.get("mode") != "assembly":
        add("sec-identity", "Identity (cohort_qc)", _identity_html(ident, cq, present, thr, link) if ident.get("available") else
            "<p class='muted'>cohort_qc has not run for this cohort (<code>ugc-wgw submit --cohort " + _esc(cid) + " --stage cohort_qc</code>).</p>")

    cc = callsets.get("cohort_call", {})
    cm = callsets.get("cohort_merge", {})
    cf = callsets.get("cohort_freq", {})
    body = ""
    if cc:
        jv: dict[str, object] = cc.get("small_variant_vcf", {})  # type: ignore[assignment]
        body += "<h3>Joint small-variant call set (cohort_call, GLnexus)</h3>" + _kv([["samples in the VCF", sv.fmt(len(jv.get("samples", [])))], ["size", _bytes(jv.get("bytes"))]])  # type: ignore[arg-type]
    if cm:
        svm: dict[str, object] = cm.get("sv", {})  # type: ignore[assignment]
        lps: dict[str, object] = cm.get("trgt_lps", {})  # type: ignore[assignment]
        supp: dict[str, object] = svm.get("supp", {})  # type: ignore[assignment]
        n_sv_samples = len(svm.get("samples", []))  # type: ignore[arg-type]
        n_records = sv.finite(svm.get("n")) or 1.0
        singletons = sv.finite(supp.get("1"))
        in_all = sv.finite(supp.get(str(n_sv_samples))) if n_sv_samples else 0.0
        body += ("<h3>Merged structural variants (cohort_merge, svx)</h3>"
                 + _cards([("records", sv.fmt(svm.get("n"))), ("samples", sv.fmt(n_sv_samples)), ("size", _bytes(svm.get("bytes"))),  # type: ignore[arg-type]
                           ("singletons", f"{sv.fmt(singletons)} ({100 * singletons / n_records:.1f} %)"),
                           ("in every member", f"{sv.fmt(in_all)} ({100 * in_all / n_records:.1f} %)")])
                 + '<div class="grid"><div><h4>By type</h4>' + sv.bars_h([(t, sv.finite(v), "") for t, v in sorted(svm.get("counts", {}).items())], width=300, label_w=60)  # type: ignore[union-attr]
                 + "</div><div><h4>Samples supporting a merged variant (SUPP)</h4>"
                 + sv.hist(supp_bins(supp, n_sv_samples), width=420, y_label="records", cumulative=True)
                 + "<p class='small muted'>Bars: records by the number of members carrying the variant, in bins that scale with the cohort; "
                 "line: the cumulative share (right axis).</p></div></div>"
                 + "<h3>Merged tandem repeats (trgt merge, trgt-lps)</h3>"
                 + _kv([["rows of the trgt-lps table (locus x motif)", sv.fmt(lps.get("loci"))], ["samples", sv.fmt(len(lps.get("samples", [])))], ["size", _bytes(lps.get("bytes"))]]))  # type: ignore[arg-type]
        if cm.get("small_variant_vcf"):
            jv2: dict[str, object] = cm.get("small_variant_vcf", {})  # type: ignore[assignment]
            body += "<h3>Joint small-variant call set (cohort_merge, GLnexus)</h3>" + _kv([["samples in the VCF", sv.fmt(len(jv2.get("samples", [])))], ["size", _bytes(jv2.get("bytes"))]])  # type: ignore[arg-type]
    add("sec-callsets", "Cohort call sets", body or "<p class='muted'>No cohort call set summarised.</p>")

    fbody = ""
    if cf:
        summ: dict[str, dict[str, dict[str, object]]] = cf.get("summary", {})  # type: ignore[assignment]
        samples_block = summ.get("samples", {})
        fbody += _cards([("members counted", sv.fmt((samples_block.get("n") or {}).get("total"))), ("XX", sv.fmt((samples_block.get("n") or {}).get("XX"))),
                         ("XY", sv.fmt((samples_block.get("n") or {}).get("XY"))), ("unknown sex", sv.fmt((samples_block.get("n") or {}).get("unknown"))),
                         ("sex from the sheet", sv.fmt((samples_block.get("n_sex_source") or {}).get("sheet"))),
                         ("sex inferred", sv.fmt((samples_block.get("n_sex_source") or {}).get("inferred")))])
        for resource, title in (("small_variants", "small variants"), ("structural_variants", "structural variants"),
                                ("mt_small_variants", "mitochondrial small variants (mitorsaw; AC_Het heteroplasmic, AC_Hom homoplasmic members; no sex strata)"),
                                ("mt_svs", "mitochondrial SVs")):
            r = summ.get(resource)
            if r:
                fbody += _freq_resource_html(title, r)  # type: ignore[arg-type]
        fs: list[dict[str, str]] = cf.get("samples", [])  # type: ignore[assignment]
        if fs:
            has_mt = any(r.get("in_mt_vcf") not in (None, "", "none") for r in fs)
            fbody += ("<details><summary>members in the frequency VCFs</summary>"
                      + _table(["sample", "group", "sex source", "in small-variant VCF", "in SV VCF"] + (["in mt VCF"] if has_mt else []),
                               [[link(r.get("sample_id")), r.get("group"), r.get("sex_source"), r.get("in_small_variant_vcf"), r.get("in_sv_vcf")]
                                + ([r.get("in_mt_vcf")] if has_mt else []) for r in fs]) + "</details>")
    add("sec-freq", "Allele frequencies (cohort_freq)", fbody or "<p class='muted'>cohort_freq has not run.</p>")

    # tandem repeats (cohort_tr)
    trd: dict[str, object] = d.get("tandem_repeats", {}) or {}  # type: ignore[assignment]
    ctr: dict[str, object] = callsets.get("cohort_tr", {}) or {}
    if d.get("mode") != "assembly":
        add("sec-tr", "Tandem repeats (cohort_tr)", _tr_html(trd, ctr, dist.get("tr_outliers"), thr, link) if ctr and trd.get("available") else
            "<p class='muted'>cohort_tr has not run for this cohort (<code>ugc-wgw submit --cohort " + _esc(cid) + " --stage cohort_tr</code>).</p>")

    # methylation (cohort_methyl)
    meth: dict[str, object] = d.get("methylation", {}) or {}  # type: ignore[assignment]
    cme: dict[str, object] = callsets.get("cohort_methyl", {}) or {}
    if d.get("mode") != "assembly":
        add("sec-methyl", "Methylation (cohort_methyl)", _methyl_html(meth, cme, dist.get("methyl_events"), thr, link) if cme else
            "<p class='muted'>cohort_methyl has not run for this cohort (<code>ugc-wgw submit --cohort " + _esc(cid) + " --stage cohort_methyl</code>).</p>")

    # structural variants and repeats against methylation (cohort_mqtl, optional)
    cmq: dict[str, object] = callsets.get("cohort_mqtl", {}) or {}
    if d.get("mode") != "assembly":
        add("sec-mqtl", "Variants and methylation (cohort_mqtl)", _mqtl_html(cmq) if cmq.get("summary") else
            "<p class='muted'>cohort_mqtl has not run for this cohort (<code>ugc-wgw submit --cohort " + _esc(cid) + " --stage cohort_mqtl</code>).</p>")

    # the graph's structural variants genotyped in every member (cohort_graph_gt, optional; only for a project that names a graph)
    cgg: dict[str, object] = callsets.get("cohort_graph_gt", {}) or {}
    if d.get("mode") != "assembly" and cgg.get("summary"):
        add("sec-graph-gt", "Structural variants of the graph in every member (cohort_graph_gt)", _graph_gt_html(cgg, thr, link))

    # targeted callers across the cohort (export.targeted_summary: the same tables `ugc-wgw export` writes)
    tg: dict[str, object] = d.get("targeted", {}) or {}  # type: ignore[assignment]
    if tg:
        para_tg: dict[str, object] = tg.get("paraphase", {}) or {}  # type: ignore[assignment]
        pgx_tg: dict[str, object] = tg.get("pgx", {}) or {}  # type: ignore[assignment]
        hla_tg: dict[str, object] = tg.get("hla", {}) or {}  # type: ignore[assignment]
        mito_tg: dict[str, object] = tg.get("mito", {}) or {}  # type: ignore[assignment]
        strata_names: list[str] = tg.get("strata", []) or []  # type: ignore[assignment]
        tbody = (f"<p class='small muted'>From the members' digests, the computation `ugc-wgw export` writes as <code>cn</code>, <code>pgx</code>, "
                 f"<code>hla</code> and <code>mito</code> tables (chapter 07). Strata: {_esc(', '.join(strata_names))}"
                 + ("; ancestry is somalier's projection onto the 1000 Genomes superpopulations." if "ancestry" in strata_names
                    else "; ancestry strata appear once <code>cohort_qc</code> has run with its ancestry table.") + "</p>")
        regions: list[dict[str, object]] = [r for r in (para_tg.get("regions", []) or []) if r.get("n_called")]  # type: ignore[union-attr]
        tbody += "<h3>Copy number (Paraphase)</h3>" + _cards([
            ("regions with a call", para_tg.get("n_regions_called")), ("regions", para_tg.get("n_regions")),
            ("with a gene copy number", para_tg.get("n_regions_gene_cn")), ("members with a failed region", para_tg.get("n_members_with_failed"))])
        if regions:
            panels = []
            for reg in regions:
                counts: dict[str, int] = reg.get("cn_counts", {}) or {}  # type: ignore[assignment]
                gcounts: dict[str, int] = reg.get("gene_cn_counts", {}) or {}  # type: ignore[assignment]
                panel = (f"<div><h4>{_esc(reg.get('region'))} <span class='muted small'>{_esc(reg.get('genes'))} · {reg.get('n_called')} called"
                         f"{', ' + str(reg.get('n_failed')) + ' failed' if reg.get('n_failed') else ''}</span></h4>"
                         + sv.hist([(str(k), float(v)) for k, v in counts.items()], width=300, height=150, y_label="members"))
                if gcounts:
                    panel += "<p class='small muted'>gene copy number</p>" + sv.hist([(str(k), float(v)) for k, v in gcounts.items()], width=300, height=130, cls="m2", y_label="members")
                panels.append(panel + "</div>")
            tbody += (f"<p class='small muted'>Total copy number per member for the {len(regions)} regions with the most variation across the cohort "
                      "(then by members called); every region is in the table and in the export.</p><div class='grid'>" + "".join(panels) + "</div>")
        cn_freq: list[dict[str, object]] = para_tg.get("freq", []) or []  # type: ignore[assignment]
        all_rows = [r for r in cn_freq if r.get("stratum_kind") == "ALL" and r.get("metric") == "total_cn"]
        by_region: dict[str, list[dict[str, object]]] = {}
        for r in all_rows:
            by_region.setdefault(str(r.get("region")), []).append(r)
        region_rows = [[reg, rs[0].get("genes"), rs[0].get("n_called"), rs[0].get("n_members"),
                        ", ".join(f"{sv.fmt(r.get('value'))} × {r.get('count')}" for r in rs)] for reg, rs in sorted(by_region.items())]
        tbody += (big_table(["region", "genes", "called", "members", "copy number × members"], region_rows, what=f"{len(region_rows)} Paraphase regions with a call", open_below=40)
                  if region_rows else "<p class='muted'>No Paraphase region has a copy number in this cohort.</p>")
        genes: dict[str, dict[str, object]] = pgx_tg.get("genes", {}) or {}  # type: ignore[assignment]
        tbody += "<h3>Pharmacogenomics (StarPhase)</h3>"
        if genes:
            rates = [float(g["called_rate"]) for g in genes.values() if g.get("called_rate") is not None]
            tbody += _cards([("genes typed", len(genes)), ("median called rate", sv.fmt(statistics.median(rates), 2) if rates else "–")])
            gene_panels = []
            for gname, g in sorted(genes.items()):
                top: list = g.get("top", []) or []  # type: ignore[assignment]
                if not top:
                    continue
                gene_panels.append(f"<div><h4>{_esc(gname)} <span class='muted small'>{g.get('n_called')} of {g.get('n_members')} called</span></h4>"
                                   + sv.bars_h([(str(dip), float(n), "") for dip, n in top], width=300, label_w=130, row_h=15) + "</div>")
            tbody += "<div class='grid'>" + "".join(gene_panels) + "</div>"
            pgx_freq: list[dict[str, object]] = pgx_tg.get("freq", []) or []  # type: ignore[assignment]
            tbody += big_table(["gene", "diplotype", "stratum", "count", "fraction", "called", "members"],
                               [[r.get("gene"), r.get("simple_diplotype"), f"{r.get('stratum_kind')}:{r.get('stratum')}" if r.get("stratum_kind") != "ALL" else "ALL",
                                 r.get("count"), sv.fmt(r.get("fraction"), 3), r.get("n_called"), r.get("n_members")] for r in pgx_freq],
                               what=f"{len(pgx_freq)} diplotype frequency rows", open_below=1)
        else:
            tbody += "<p class='muted'>No StarPhase results.</p>"
        hla_freq: list[dict[str, object]] = hla_tg.get("freq", []) or []  # type: ignore[assignment]
        tbody += "<h3>HLA (StarPhase)</h3>"
        tbody += (big_table(["gene", "allele", "stratum", "count", "fraction", "alleles", "members"],
                            [[r.get("gene"), r.get("allele"), f"{r.get('stratum_kind')}:{r.get('stratum')}" if r.get("stratum_kind") != "ALL" else "ALL",
                              r.get("count"), sv.fmt(r.get("fraction"), 3), r.get("n_called"), r.get("n_members")] for r in hla_freq],
                            what=f"{len(hla_freq)} HLA allele frequency rows (both haplotypes pooled)", open_below=1)
                  if hla_freq else "<p class='muted'>No HLA alleles.</p>")
        tbody += "<h3>Mitochondria (mitorsaw)</h3>"
        unexplained: dict[str, float] = mito_tg.get("unexplained", {}) or {}  # type: ignore[assignment]
        flagged: list[str] = mito_tg.get("flagged", []) or []  # type: ignore[assignment]
        hg_counts: dict[str, int] = mito_tg.get("haplogroups", {}) or {}  # type: ignore[assignment]
        tbody += _cards([("members with haplotypes", mito_tg.get("n_members")), ("with two or more", len(mito_tg.get("multi_haplotype", []) or [])),  # type: ignore[arg-type]
                         ("minor haplotype abundance (median)", sv.fmt(mito_tg.get("minor_abundance_median"), 3)),
                         ("above the unexplained threshold", len(flagged)), ("members with a haplogroup", mito_tg.get("n_haplogrouped")),
                         ("haplogroups", len(hg_counts))])
        if hg_counts:
            macro: dict[str, int] = {}
            for hg, n in hg_counts.items():
                macro[hg[:1]] = macro.get(hg[:1], 0) + n
            tbody += ("<p class='small muted'>Haplogroup of each member's major haplotype (haplogrep3; from the member's run, or from cohort_merge for a run "
                      "before 0.15); the macro-haplogroup is its first letter. The cohort's heteroplasmic sites are in the frequency section and the export.</p>"
                      '<div class="grid"><div>' + sv.bars_h(sorted(((k, float(v), "") for k, v in macro.items()), key=lambda t: -t[1]), width=300, label_w=60, cls="m3")
                      + "</div><div>" + sv.bars_h(sorted(((k, float(v), "") for k, v in hg_counts.items()), key=lambda t: -t[1])[:30], width=300, label_w=110, cls="m5")
                      + "</div></div>")
        if unexplained:
            tbody += sv.strip_or_band([{"label": "unexplained fingerprint fraction", "points": sorted(unexplained.items()), "outliers": [],
                                        "threshold": thr.get("mito_unexplained_max"), "beyond": flagged, "digits": 3, "unit": ""}], width=700)
            if flagged:
                tbody += "<p class='small'>Above <code>mito_unexplained_max</code>: " + ", ".join(str(link(s)) for s in flagged) + "</p>"
        else:
            tbody += "<p class='muted'>No member has a fingerprint fraction (mitorsaw reports none when no heteroplasmic site is seen).</p>"
        add("sec-targeted", "Targeted callers", tbody)

    cgenes: dict[str, object] = d.get("genes") or {}  # type: ignore[assignment]
    if cgenes.get("available"):
        add("sec-genes", "Medically relevant genes", _genes_html(cgenes, link), wide=True)

    cp = callsets.get("cohort_pangenome", {})
    if cp or d.get("mode") == "assembly":
        pbody = ""
        if cp:
            graph: dict[str, object] = cp.get("graph", {})  # type: ignore[assignment]
            per_chrom: dict[str, dict[str, object]] = graph.get("chromosomes", {})  # type: ignore[assignment]
            split: dict[str, object] = cp.get("split", {})  # type: ignore[assignment]
            psumm: dict[str, dict[str, dict[str, object]]] = cp.get("summary", {})  # type: ignore[assignment]
            ps = psumm.get("samples", {})
            name_map: dict[str, dict[str, object]] = cp.get("name_map") or {}  # type: ignore[assignment]
            assigned_total = sv.finite(split.get("assigned_bp")) + sv.finite(split.get("ambiguous_bp"))
            pbody += _cards([("chromosomes built", sv.fmt(len(cp.get("chromosomes", [])))), ("members", sv.fmt((ps.get("n") or {}).get("total"))),  # type: ignore[arg-type]
                             ("in the graph VCF", sv.fmt((ps.get("n_in_vcf") or {}).get("pangenome"))),
                             ("trio-binned (phased)", sv.fmt(sum(1 for v in name_map.values() if v.get("trio"))) if name_map else "–"),
                             ("XX", sv.fmt((ps.get("n") or {}).get("XX"))), ("XY", sv.fmt((ps.get("n") or {}).get("XY"))),
                             ("karyotype unknown", sv.fmt((ps.get("n") or {}).get("unknown"))),
                             ("strata from the karyotype", sv.fmt((ps.get("n_sex_source") or {}).get("karyotype"))),
                             ("graph nodes", sv.fmt(graph.get("nodes"))), ("edges", sv.fmt(graph.get("edges"))), ("graph length", sv.fmt_bp(graph.get("length"))),
                             ("ambiguous sequence", f"{sv.fmt(sv.finite(split.get('ambiguous_bp')) / assigned_total * 100, 2)}%" if assigned_total else "–"),
                             ("graph VCF", _bytes((cp.get("pangenome_vcf") or {}).get("bytes"))), ("vcfwave VCF", _bytes((cp.get("pangenome_wave_vcf") or {}).get("bytes"))),  # type: ignore[union-attr]
                             ("frequency VCF", _bytes((cp.get("freq_vcf") or {}).get("bytes")))])  # type: ignore[union-attr]
            construct: dict[str, object] = cp.get("construct") or {}  # type: ignore[assignment]
            c_in, c_of = construct.get("members"), construct.get("of")
            if isinstance(c_in, int) and isinstance(c_of, int) and c_in < c_of:
                pbody += (f"<p><b>SV graph from the first {sv.fmt(c_in)} of {sv.fmt(c_of)} members.</b> minigraph built the graph's large variation from the "
                          f"haplotypes of the cohort's first {sv.fmt(c_in)} members (<code>construct_members</code>); every member was then mapped to it, "
                          "aligned and joined. A member outside the construct keeps its own variants through the alignment; satellite-rich stretches "
                          "(a centromere's flank, a chromosome's end) resolve differently than with every member in the construct, for all members alike.</p>")
            rm: dict[str, object] = cp.get("rdna_mask") or {}  # type: ignore[assignment]
            if rm:
                pbody += (f"<p><b>Ribosomal DNA masked on {_esc(rm.get('chromosome') or 'the rDNA chromosome')}.</b> Before that chromosome's graph was built, "
                          f"{sv.fmt(rm.get('rdna_copies'))} copies of the reference's rDNA unit were found on the contigs of {sv.fmt(rm.get('haplotypes'))} "
                          f"haplotypes: {sv.fmt(rm.get('contigs_left_out'))} contigs that are almost all rDNA were left out ({sv.fmt_bp(rm.get('bp_left_out'))}) and "
                          f"{sv.fmt_bp(rm.get('bp_masked'))} in {sv.fmt(rm.get('contigs_masked'))} other contigs were replaced by N "
                          "(<code>mask_rdna</code>). The reference has rDNA on this chromosome only, so the arrays of every acrocentric chromosome are "
                          "assigned to it; they cannot be placed, and the graph is built without them. A member's sequence in the graph is lower by "
                          "that much on this chromosome. The assemblies themselves are unchanged.</p>")
            if per_chrom:
                has_sizes = any(g.get("ref_length") for g in per_chrom.values())
                rows_pc = []
                for c, g in per_chrom.items():
                    ref_len = sv.finite(g.get("ref_length"))
                    rows_pc.append([c, sv.fmt(g.get("nodes")), sv.fmt(g.get("edges")), sv.fmt_bp(g.get("length"))]
                                   + ([sv.fmt_bp(g.get("ref_length")), sv.fmt(sv.finite(g.get("length")) / ref_len, 3) if ref_len else "–",
                                       f"{sv.fmt_bp(g.get('hap_bp_min'))} / {sv.fmt_bp(g.get('hap_bp_avg'))} / {sv.fmt_bp(g.get('hap_bp_max'))}"] if has_sizes else [])
                                   + [sv.fmt(sv.finite(g.get("nodes")) / (ref_len / 1e6), 0) if ref_len else "–"])
                pbody += ("<h3>Per chromosome</h3>"
                          + _table(["chromosome", "nodes", "edges", "graph length"] + (["reference length", "graph / reference", "haplotype bp min / avg / max"] if has_sizes else []) + ["nodes per reference Mb"],
                                   rows_pc, cls=""))
                if has_sizes:
                    pbody += ('<div class="grid"><div><h4>Graph length over reference length</h4>'
                              + sv.bars_h([(c, sv.finite(g.get("length")) / sv.finite(g.get("ref_length")), "") for c, g in per_chrom.items() if sv.finite(g.get("ref_length"))],
                                          width=300, label_w=60, digits=3)
                              + "</div><div><h4>Shortest haplotype as a fraction of the reference</h4>"
                              + sv.bars_h([(c, sv.finite(g.get("hap_bp_min")) / sv.finite(g.get("ref_length")), "") for c, g in per_chrom.items() if sv.finite(g.get("ref_length"))],
                                          width=300, label_w=60, digits=3, vmax=1.0)
                              + "</div></div>")
            if split:
                pbody += ("<h3>Contigs binned by the split (cactus-graphmap-split)</h3>"
                          + _cards([("assigned", sv.fmt_bp(split.get("assigned_bp"))), ("ambiguous, in no graph", sv.fmt_bp(split.get("ambiguous_bp"))),
                                    ("ambiguous contigs", sv.fmt(split.get("ambiguous_contigs")))])
                          + "<details><summary>per haplotype</summary>"
                          + _table(["haplotype", "contigs assigned", "bp assigned", "contigs ambiguous", "bp ambiguous"],
                                   [[g.get("genome"), sv.fmt(g.get("assigned")), sv.fmt_bp(g.get("assigned_bp")), sv.fmt(g.get("ambiguous")), sv.fmt_bp(g.get("ambiguous_bp"))]
                                    for g in split.get("genomes", [])]) + "</details>")  # type: ignore[union-attr]
            if psumm.get("pangenome"):
                pbody += _freq_resource_html("Allele frequencies of the vcfwave VCF (missing genotypes kept: no assembled sequence)", psumm["pangenome"])  # type: ignore[arg-type]
            tv: dict[str, object] = cp.get("truvari", {})  # type: ignore[assignment]
            if tv:
                params: dict[str, object] = tv.get("params") or {}  # type: ignore[assignment]
                tp = sv.finite(tv.get("TP-base"))
                gt_ok = sv.finite(tv.get("TP-base_TP-gt"))
                pbody += ("<h3>Graph SVs against the read-based merge (truvari bench)</h3>"
                          + _cards([("recall", sv.fmt(tv.get("recall"), 4)), ("precision", sv.fmt(tv.get("precision"), 4)), ("F1", sv.fmt(tv.get("f1"), 4)),
                                    ("read-based SVs compared", sv.fmt(tv.get("base cnt"))), ("graph variants compared", sv.fmt(tv.get("comp cnt"))),
                                    ("TP (base)", sv.fmt(tv.get("TP-base"))), ("FN", sv.fmt(tv.get("FN"))), ("FP", sv.fmt(tv.get("FP"))),
                                    ("genotype concordance", sv.fmt(tv.get("gt_concordance"), 4)),
                                    ("TP with matching genotype", f"{sv.fmt(gt_ok)} ({sv.fmt(gt_ok / tp * 100, 1)}%)" if tp and tv.get("TP-base_TP-gt") is not None else "–")])
                          + "<p class='small muted'>Base: the cohort_merge SV VCF; comparison: the vcfwave VCF split to biallelic records; variants of "
                          + f"{sv.fmt(params.get('sizemin') or 50)} to {sv.fmt(params.get('sizemax') or 50000)} bp, sequence similarity not required (pctseq {sv.fmt(params.get('pctseq') if params.get('pctseq') is not None else 0, 1)}); "
                            "genotype concordance over the matched pairs.</p>")
            levels = (psumm.get("pangenome") or {}) if psumm else {}
            has_sizes = per_chrom and any(g.get("ref_length") for g in per_chrom.values())
            structure = ""
            if any(g.get("genome_bp_total") for g in per_chrom.values()):
                structure += ("<h4>Haplotype sequence in each chromosome's graph</h4>"
                              + _table(["chromosome", "haplotypes with sequence", "bp min / avg / max", "reference gaps (n, bp)"],
                                       [[c, sv.fmt(g.get("genome_haplotypes")), f"{sv.fmt_bp(g.get('genome_bp_min'))} / {sv.fmt_bp(g.get('genome_bp_avg'))} / {sv.fmt_bp(g.get('genome_bp_max'))}",
                                         f"{sv.fmt((g.get('refgaps') or {}).get('n'))}, {sv.fmt_bp((g.get('refgaps') or {}).get('bp'))}" if g.get("refgaps") else "–"]  # type: ignore[union-attr]
                                        for c, g in per_chrom.items()], cls="")
                              + "<p class='small muted'>From the join's path statistics (every haplotype's path fragments) and its reference gaps: the reference intervals no "
                                "haplotype covers in the graph (centromeres, telomeres, unassembled regions). <b>This is Cactus's clip graph</b>, and so is "
                                "everything else on this page: haplotype sequence that stays unaligned to the SV graph over 10 kb or more is cut out of it "
                                "(Cactus's way of leaving out centromeric satellite and other sequence that does not align between genomes), which is why a haplotype has less sequence here than the split assigned to the chromosome "
                                "(the table above), and why its genotype is missing at the sites inside such a stretch.</p>")
            full_graph: dict[str, object] = cp.get("full_graph") or {}  # type: ignore[assignment]
            full_chroms: dict[str, dict[str, object]] = full_graph.get("chromosomes") or {}  # type: ignore[assignment]
            if full_chroms:
                structure += ("<h4>The full graph (<code>full_graph</code>)</h4>"
                              + _table(["chromosome", "nodes", "edges", "graph length", "clip graph length", "haplotype bp min / avg / max", "clip graph, avg"],
                                       [[c, sv.fmt(g.get("nodes")), sv.fmt(g.get("edges")), sv.fmt_bp(g.get("length")), sv.fmt_bp((per_chrom.get(c) or {}).get("length")),
                                         f"{sv.fmt_bp(g.get('genome_bp_min'))} / {sv.fmt_bp(g.get('genome_bp_avg'))} / {sv.fmt_bp(g.get('genome_bp_max'))}",
                                         sv.fmt_bp((per_chrom.get(c) or {}).get("genome_bp_avg"))] for c, g in full_chroms.items()], cls="")
                              + "<p class='small muted'>The graph before the clip, written beside the other one as <code>chrom_full_gbzs</code> and "
                                "<code>chrom_full_gfas</code>: every haplotype's whole sequence is in it, the unaligned stretches as paths of their own. "
                                "The VCFs, the frequencies and the curves on this page are not made from it.</p>")
            growth: dict[str, object] = cp.get("growth") or {}  # type: ignore[assignment]
            if growth.get("nonref_bp"):
                pbody += _growth_html(growth)
            degree: dict[str, object] = cp.get("degree") or {}  # type: ignore[assignment]
            lv: dict[str, object] = levels.get("records_by_level") or {}  # type: ignore[union-attr, assignment]
            vg_type: dict[str, object] = levels.get("records_by_vg_type") or {}  # type: ignore[union-attr, assignment]
            len_bins: dict[str, object] = levels.get("records_by_len_bin") or {}  # type: ignore[union-attr, assignment]
            grid = ""
            if degree:
                grid += "<div><h4>Node degree (sides)</h4>" + sv.hist([(k, sv.finite(v)) for k, v in sorted(degree.items(), key=lambda kv: (len(kv[0]), kv[0]))], width=420, y_label="node sides") + "</div>"
            if lv:
                grid += "<div><h4>Records by nesting level (vg deconstruct LV)</h4>" + sv.bars_h([(str(k), sv.finite(v), "") for k, v in sorted(lv.items())], width=300, label_w=60) + "</div>"
            if vg_type:
                grid += "<div><h4>Records by vcfwave type</h4>" + sv.bars_h([(str(k), sv.finite(v), "") for k, v in sorted(vg_type.items())], width=300, label_w=70) + "</div>"
            if len_bins:
                order_bins = ["1", "2-9", "10-49", "50-999", "1k-9.9k", ">=10k"]
                grid += "<div><h4>Allele length (vcfwave LEN)</h4>" + sv.hist([(k, sv.finite(len_bins.get(k))) for k in order_bins if k in len_bins], width=420, y_label="records") + "</div>"
            if grid:
                structure += f'<div class="grid">{grid}</div>'
                if lv or vg_type:
                    structure += ("<p class='small muted'>Level 0 records are top-level bubbles, deeper levels sit inside another record's alleles; vcfwave's TYPE and LEN are set on the "
                                  "records it realigned, the rest count as '.'.</p>")
            if structure:
                pbody += "<h3>Graph structure</h3>" + structure
            members: list[dict[str, object]] = cp.get("members") or []  # type: ignore[assignment]
            mdist: dict[str, dict[str, object]] = cp.get("member_distributions") or {}  # type: ignore[assignment]
            if members:
                groups = [{"label": g["label"], "points": sorted(g["values"].items()), "outliers": g.get("outliers", []), "threshold": g.get("threshold"),  # type: ignore[union-attr, index]
                           "digits": g.get("digits", 0), "unit": ""} for g in mdist.values()]
                crd: dict[str, object] = mdist.get("call_rate") or {}
                low: list[str] = crd.get("beyond_threshold") or []  # type: ignore[assignment]
                # a summary JSON written before the relative listing has no low_outliers: its outliers on the low side are the same members
                crv: dict[str, float] = crd.get("values") or {}  # type: ignore[assignment]
                cmed = crd.get("median")
                rel: list[str] = crd.get("low_outliers", [k for k in crd.get("outliers") or []  # type: ignore[assignment, union-attr]
                                                          if isinstance(cmed, (int, float)) and crv.get(k, cmed) < cmed])
                floor = crd.get("threshold")
                pbody += ("<h3>Members' genotypes in the graph VCF</h3>"
                          + _cards([("members", sv.fmt(len(members))), ("median call rate", sv.fmt(cmed, 4)),
                                    ("low for this cohort", sv.fmt(len(rel)))]
                                   + ([(f"call rate below {sv.fmt(floor, 2)}", sv.fmt(len(low)))] if floor else [])
                                   + [("median singletons", sv.fmt((mdist.get("n_singletons") or {}).get("median")))])
                          + sv.strip(groups, width=700)
                          + (("<p>Members with a low call rate for this cohort"
                              + (f" (below {sv.fmt(crd.get('low_bound'), 4)})" if crd.get("low_bound") is not None else "")
                              + ": " + ", ".join(str(link(x)) for x in rel) + ".</p>") if rel else "")  # type: ignore[arg-type]
                          + (("<p>Members below the call-rate threshold: " + ", ".join(str(link(x)) for x in low) + ".</p>") if low else "")  # type: ignore[arg-type]
                          + "<details><summary>per member</summary>"
                          + _table(["sample", "call rate", "het", "hom-alt", "hom-ref", "singletons", "missing", "sites"],
                                   [[link(m.get("sample_id")), sv.fmt(m.get("call_rate"), 4), sv.fmt(m.get("n_hets")), sv.fmt(m.get("n_nonref_hom")), sv.fmt(m.get("n_ref_hom")),
                                     sv.fmt(m.get("n_singletons")), sv.fmt(m.get("n_missing")), sv.fmt(m.get("n_sites"))] for m in members]) + "</details>"
                          + "<p class='small muted'>bcftools stats over the vcfwave VCF: a genotype is missing when either haplotype of the member has no assembled "
                            "sequence at the site, so the call rate is the share of sites both haplotypes cover (the frequency summary's call rate counts a member "
                            "with one haplotype there as called, and is higher). It follows the contiguity of the assembly, and it falls as a cohort grows, because "
                            "the sites more members add lie in regions fewer haplotypes cross: it is read against the cohort's own median. A member is listed when "
                            "it lies below the median by more than three scaled MADs (from four members up), or below pg_member_call_rate_min when a site sets "
                            "one: a signal for the next cohort freeze, not a sample flag. Singletons are alleles only this member carries.</p>")
            pm: list[dict[str, str]] = cp.get("samples", [])  # type: ignore[assignment]
            if pm:
                cs: dict[str, object] = cp.get("contig_sizes") or {}  # type: ignore[assignment]
                assigned: dict[str, object] = cs.get("assigned_bp") or {}  # type: ignore[assignment]
                ambiguous: dict[str, object] = cs.get("ambiguous_bp") or {}  # type: ignore[assignment]

                def genome_bp(sid: object, table: dict[str, object]) -> str:
                    safe = str((name_map.get(str(sid)) or {}).get("safe_name") or sid)
                    # the haplotype's genome name: <safe>.1 as the seqfile has it (Cactus 3), <safe>#1 as Cactus 4 writes it (PanSN)
                    vals = [table.get(f"{safe}.{h}", table.get(f"{safe}#{h}")) for h in (1, 2)]
                    return " / ".join(sv.fmt_bp(v) for v in vals) if any(v is not None for v in vals) else "–"

                pbody += ("<details><summary>members in the graph VCF</summary>"
                          + _table(["sample", "group", "sex source", "trio-binned", "in the graph VCF", "assigned bp h1 / h2", "ambiguous bp h1 / h2"],
                                   [[link(r.get("sample_id")), r.get("group"), r.get("sex_source"), "yes" if (name_map.get(str(r.get("sample_id"))) or {}).get("trio") else "no",
                                     r.get("in_pangenome_vcf"), genome_bp(r.get("sample_id"), assigned), genome_bp(r.get("sample_id"), ambiguous)] for r in pm]) + "</details>")
            pbody += ("<p class='muted'>Genotypes of members that are not trio-binned are unphased: hifiasm's hap1/hap2 are local phase blocks, so the graph's paths "
                      "of those members are not haplotypes (no LD, imputation or PanGenie-style use without statistical phasing). Contigs the split left ambiguous are in no graph.</p>")
        add("sec-pangenome", "Pangenome graph (cohort_pangenome)", pbody or "<p class='muted'>cohort_pangenome has not run.</p>")

    asm: dict[str, dict[str, object]] = d.get("assembly", {})  # type: ignore[assignment]
    if asm:
        add("sec-assembly", "Assemblies", _assemblies_html(asm, link, open_below=50), wide=True)

    versions: dict[str, list[str]] = d.get("versions", {})  # type: ignore[assignment]
    note = f" Members were summarised from ugc-wgw versions {', '.join(versions.get('ugc', []))}." if len(versions.get("ugc_wgw", [])) > 1 else ""
    add("sec-software", "Software and workflow", _software_sections(d.get("provenance", {}), tools, project_url, note))  # type: ignore[arg-type]

    marks = {sec: ("fail" if "fail" in worst.values() else "warn", len(worst),
                   ", ".join(f"{n} {code}" for code, n in sorted(sec_codes.get(sec, {}).items())))
             for sec, worst in sec_worst.items() if worst}
    more = ([f'<a href="{_esc(cid)}.explore.html" title="any two metrics against each other, coloured by a grouping">Explore: two metrics</a>']
            if len(present) >= 2 else [])
    if run_report:
        more.append(f'<a href="{_esc(run_report)}" title="how the runs went: failures, tasks run again, usage, timeline">Run report</a>')
    explore = '<div class="sub">more</div>' + "".join(more) if more else ""
    nav = _nav(f"{cid} · {project_name}", sections, explore + member_nav(present), marks)
    ids_block = '<script type="application/json" id="ugc-ids">' + json.dumps(member_ids, separators=(",", ":")).replace("</", "<\\/") + "</script>"
    return _page(f"{cid} cohort summary", nav, f"<h1>{_esc(cid)} cohort summary</h1>" + "".join(parts), before_script=ids_block)
