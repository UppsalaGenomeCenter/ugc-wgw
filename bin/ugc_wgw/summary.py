"""`ugc-wgw summary`: self-contained HTML analysis reports, one per sample and one per cohort (docs/guide/07-results.md,
"Analysis summary"; docs/DESIGN.md §8.1).

Data flow: the latest successful runs of a sample (`singleton`, or `upstream` + `downstream` in joint mode, plus
`assembly` when present) are read once into a JSON digest `<sample>.summary.json` (small numbers only: the big
files are streamed, never copied), the sample page is rendered from the digest, and the cohort page is rendered
from its members' digests, so a large cohort never re-reads sample files. Charts are inline SVG
(`summary_svg.py`), the page needs no network. QC flags are advisory driver-side checks with thresholds from
`config.json` (`summary_thresholds`) or `--threshold`; upstream's own messages are shown as they are.
"""
from __future__ import annotations

import concurrent.futures
import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import bam, page_help, page_style
from . import summary_parsers as sp
from . import summary_svg as sv
from .config import PREVIEW_TOOLS, Config
from .db import DB, Cohort, RunRecord
from .inputs import SEX_TO_GROUP
from .layout import run_files
from .log import LOGGER
from .manifest import CodeInfo
from .outputs import Outputs
from .report import CSS as REPORT_CSS
from .report import JS as REPORT_JS
from .report import Raw, _bytes, _esc, _table
from .stages import mode_stages, namespace, sample_stages, stage_spec
from .util import Meter, UgcError, diag, hms, read_json, utc_now, write_json

DIGEST_SCHEMA = 7   # 7 (1.2.1): the run and the SMRT cell of each movie in the sequencing block; 6 (1.2.0): the places of the long runs of homozygosity, the long phase blocks and the large SVs (the genome picture), the gene table, and where and when the sample was sequenced (the BAM's read groups); 5 (0.16.0): the methylation block gains the imprinting report; 4 (0.15.0): the mitorsaw block gained the collapsed chrM counts and the haplogroups; every per-sample digest rebuilds once per bump
# The public repository (scripts/export-public.sh fills the owner); `project_url` in config.json overrides it.
DEFAULT_PROJECT_URL = "https://github.com/UppsalaGenomeCenter/ugc-wgw"

DEFAULT_THRESHOLDS: dict[str, float] = {
    "depth_mean_min": 20.0,           # mean depth (x) below which the sample fails
    "mapped_read_percent_min": 95.0,  # mapped reads (%) below which the sample fails
    "read_quality_median_min": 25.0,  # median read quality (Phred) below which the sample fails
    # assembly (docs/design/assembly-v2.md §8): permissive placeholders, set from the per-sample pilot
    "asm_flagger_err_pct_max": 5.0,       # Flagger Err + Dup + Col (% of the assembly) above which the assembly fails
    "asm_hap_length_min": 2.7e9,          # a haplotype's total length (bp) below which the assembly fails
    "asm_hap_length_max": 3.2e9,          # ... or above which
    "asm_reliable_fraction_min": 0.80,    # reliable.bed as a fraction of the reference below which the assembly fails
    "asm_het_loss_max": 0.10,             # het-loss rate (read hets the assembly calls hom or not at all) above which it fails
    "asm_switch_error_max": 0.05,         # yak trioeval switch-error rate above which a trio-binned haplotype fails
    "asm_genotype_concordance_min": 0.98, # genotype concordance with the sample's read-based SNVs below which the assembly fails (a swap scores 0.5-0.7)
    "pg_member_call_rate_min": 0.0,       # an absolute floor for a member's call rate in the pangenome VCF (0: none; the cohort page lists the low outliers of the cohort itself)
    "mito_unexplained_max": 0.02,         # mitorsaw's unexplained fingerprint fraction above which the sample warns (mitorsaw's own passing criterion)
    # identity (cohort_qc, somalier relatedness: ~1 duplicate, ~0.5 parent-child or siblings, ~0.25 second degree)
    "duplicate_relatedness_min": 0.9,     # a pair at or above this is the same individual: both fail `duplicate`
    "pedigree_relatedness_min": 0.35,     # a declared parent-child pair below this fails `pedigree_mismatch` ...
    "pedigree_relatedness_max": 0.65,     # ... as does one above this (a "parent" that is a duplicate)
    "related_relatedness_max": 0.2,       # an undeclared pair at or above this warns `related`
    "related_hub_min": 10,                # a member related (undeclared) to this many members or more fails `related_hub`: contamination, not kinship; its partners are not flagged on its account
    "related_hub_relatedness_min": 0.1,   # ... counting the partners from this relatedness on (cohort_qc's table starts there; `cohort rank` counts the same way): a mild mixture has its partners between 0.1 and 0.2
    "het_ratio_mad_max": 3.0,             # het/(het+hom-alt) beyond median ± this many MADs across the cohort warns `het_outlier`
    "tr_outlier_count_mad_max": 3.0,      # a member's expansion outliers at ordinary loci (cohort_tr) beyond median + this many scaled MADs across the cohort warns `tr_outlier_count_high`
    "cell_composition_mad_max": 4.0,      # a member's distance from the cohort's median cell-type composition (cohort_methyl's deconvolution)
                                          # beyond median + this many scaled MADs warns `cell_composition_outlier` ...
    "graph_gt_missing_excess_max": 0.03,  # cohort_graph_gt: a member whose share of uncalled sites is more than this above the cohort's
                                          # median warns `graph_gt_missing_rate` on the cohort page (advisory)
    "cell_composition_distance_min": 0.25,  # ... and at least this far (total variation distance, 0 to 1): ordinary blood differs by 0.1 to 0.2
    "methyl_events_mad_max": 3.0,         # a member's methylation events (cohort_methyl) beyond median + this many MADs across the cohort warns `methyl_outlier`
    "sex_unknown_fails": 1,               # 1: a sample no source could sex fails `sex_not_inferred`; 0: it warns
}

STAGE_ORDER = ("singleton", "downstream", "upstream", "intake", "assembly_call", "assembly")  # which stage's file wins when several carry it
PASS_ON = ("assembly", "identity", "all")   # what `summary --pass-list` gates on (docs/guide/06-running.md)
SOURCE_MAP: dict[str, dict[str, str]] = {  # logical name -> {stage: output name}
    "stats_file": {"singleton": "stats_file", "downstream": "stats_file"},
    "msg_file": {"singleton": "msg_file", "downstream": "msg_file"},
    "mosdepth_summary": {"singleton": "mosdepth_summary", "upstream": "mosdepth_summary", "intake": "mosdepth_summary"},
    "mosdepth_region_bed": {"singleton": "mosdepth_region_bed", "upstream": "mosdepth_region_bed", "intake": "mosdepth_region_bed"},
    "sv_copynum_summary": {"singleton": "sv_copynum_summary", "upstream": "sv_copynum_summary"},
    "sv_copynum_bedgraph": {"singleton": "sv_copynum_bedgraph", "upstream": "sv_copynum_bedgraph"},
    "small_variant_stats": {"singleton": "small_variant_stats", "downstream": "small_variant_stats"},
    "bcftools_roh_out": {"singleton": "bcftools_roh_out", "downstream": "bcftools_roh_out"},
    "sv_vcf": {"singleton": "phased_sv_vcf", "downstream": "phased_sv_vcf", "upstream": "sv_vcf", "intake": "sv_vcf"},
    "phase_stats": {"singleton": "phase_stats", "downstream": "phase_stats"},
    "phase_blocks": {"singleton": "phase_blocks", "downstream": "phase_blocks"},
    "trgt_vcf": {"singleton": "phased_trgt_vcf", "downstream": "trgt_vcf"},
    "trgt_coverage_dropouts": {"singleton": "trgt_coverage_dropouts", "downstream": "trgt_coverage_dropouts"},
    "methbat_profile": {"singleton": "methbat_profile", "downstream": "methbat_profile"},
    "methbat_report": {"singleton": "methbat_report", "downstream": "methbat_report"},
    "input_checks": {"upstream": "input_checks", "intake": "input_checks"},
    "input_provenance": {"upstream": "input_provenance", "intake": "input_provenance"},
    "paraphase_json": {"singleton": "paraphase_summary", "upstream": "paraphase_output_json"},
    "mitorsaw_hap_stats": {"singleton": "mitorsaw_hap_stats", "upstream": "mitorsaw_hap_stats"},
    "pbstarphase_tsv": {"singleton": "pbstarphase_tsv", "downstream": "pbstarphase_tsv"},
    "pbstarphase_json": {"singleton": "pbstarphase_summary", "downstream": "pbstarphase_json"},
    "kivvi_kiv2_json": {"singleton": "kivvi_kiv2_json", "upstream": "kivvi_kiv2_json"},
    "kivvi_d4z4_json": {"singleton": "kivvi_d4z4_json", "upstream": "kivvi_d4z4_json"},
    "haplotagged_bam": {"singleton": "merged_haplotagged_bam", "downstream": "merged_haplotagged_bam"},
    "aligned_bam": {"upstream": "aligned_hifi_reads"},
    "small_variant_vcf": {"singleton": "phased_small_variant_vcf", "downstream": "phased_small_variant_vcf", "upstream": "small_variant_vcf"},
    "small_variant_gvcf": {"singleton": "small_variant_gvcf", "upstream": "small_variant_gvcf"},
    "cpg_pileup_bed": {"singleton": "cpg_pileup_bed", "downstream": "cpg_pileup_bed"},
    # identity (0.14.0): the somalier extract and the sex resolution table of the per-sample run
    "somalier_extract": {"singleton": "somalier_extract", "upstream": "somalier_extract"},
    "somalier_sex_tsv": {"singleton": "somalier_sex_tsv", "upstream": "somalier_sex_tsv"},
    # mitochondria (0.15.0): mitorsaw's calls collapsed to diploid, the per-haplotype VCF and the haplogroups
    "mt_small_variant_vcf": {"singleton": "mt_small_variant_vcf", "upstream": "mt_small_variant_vcf"},
    "mt_sv_vcf": {"singleton": "mt_sv_vcf", "upstream": "mt_sv_vcf"},
    "mt_haplotypes_vcf": {"singleton": "mt_haplotypes_vcf", "upstream": "mt_haplotypes_vcf"},
    "mt_summary": {"singleton": "mt_summary", "upstream": "mt_summary"},
    "mt_haplogroups": {"singleton": "mt_haplogroups", "upstream": "mt_haplogroups"},
    # the assembly track (arrays such as assembly_stats are read through Sources.paths)
    "assembler_version": {"assembly": "assembler_version"},
    "primary_stats": {"assembly": "primary_stats"},
    "flagger_summary": {"assembly": "flagger_summary"},
    "flagger_bed": {"assembly": "flagger_bed"},
    "chrom_coverage": {"assembly_call": "chrom_coverage"},
    "karyotype_json": {"assembly_call": "karyotype_json"},
    "regroup_log": {"assembly_call": "regroup_log"},
    "dipcall_vcf": {"assembly_call": "dipcall_vcf"},
    "dipcall_vcf_stats": {"assembly_call": "dipcall_vcf_stats"},
    "dipcall_bed": {"assembly_call": "dipcall_bed"},
    "pav_vcf": {"assembly_call": "pav_vcf"},
    "pav_vcf_stats": {"assembly_call": "pav_vcf_stats"},
    "reliable_bed": {"assembly_call": "reliable_bed"},
    "reliable_summary": {"assembly_call": "reliable_summary"},
    "concordance": {"assembly_call": "concordance"},
    "contig_qc": {"assembly": "contig_qc"},
    "call_spectra": {"assembly_call": "call_spectra"},
}
STAT_ALIASES = {"small_variant_SNV_count": "SNV_count", "small_variant_INDEL_count": "INDEL_count",
                "small_variant_TSTV_ratio": "TSTV_ratio", "small_variant_HETHOM_ratio": "HETHOM_ratio",
                "phased_basepairs": "stat_phased_basepairs"}
READ_KEYS = ["read_count", "read_length_mean", "read_length_median", "read_length_n50", "read_quality_mean",
             "read_quality_median", "mapped_read_count", "mapped_read_percent", "gap_compressed_identity_mean",
             "gap_compressed_identity_median"]
CITATIONS: list[tuple[str, str]] = [
    ("HiFi-human-WGS-WDL (PacBio)", "https://github.com/PacificBiosciences/HiFi-human-WGS-WDL"),
    ("pbmm2 / minimap2", "https://github.com/PacificBiosciences/pbmm2; Li H. Bioinformatics 2018, doi:10.1093/bioinformatics/bty191"),
    ("DeepVariant", "https://github.com/google/deepvariant; Poplin R et al. Nat Biotechnol 2018, doi:10.1038/nbt.4235"),
    ("sawfish", "https://github.com/PacificBiosciences/sawfish"),
    ("TRGT", "https://github.com/PacificBiosciences/trgt; Dolzhenko E et al. Nat Biotechnol 2024, doi:10.1038/s41587-023-02057-3"),
    ("HiPhase", "https://github.com/PacificBiosciences/HiPhase; Holt JM et al. Bioinformatics 2024, doi:10.1093/bioinformatics/btae042"),
    ("mosdepth", "https://github.com/brentp/mosdepth; Pedersen BS, Quinlan AR. Bioinformatics 2018, doi:10.1093/bioinformatics/btx699"),
    ("bcftools / samtools", "https://github.com/samtools/bcftools; Danecek P et al. GigaScience 2021, doi:10.1093/gigascience/giab008"),
    ("Paraphase", "https://github.com/PacificBiosciences/paraphase"),
    ("mitorsaw", "https://github.com/PacificBiosciences/mitorsaw"),
    ("haplogrep3", "https://github.com/genepi/haplogrep3; Schönherr S et al. Nucleic Acids Res 2023, doi:10.1093/nar/gkad284"),
    ("MethBat", "https://github.com/PacificBiosciences/MethBat"),
    ("StarPhase", "https://github.com/PacificBiosciences/pb-StarPhase"),
    ("kivvi", "https://github.com/PacificBiosciences/kivvi"),
    ("pbjam", "https://github.com/PacificBiosciences/pbjam"),
    ("GLnexus", "https://github.com/dnanexus-rnd/GLnexus; Yun T et al. Bioinformatics 2021, doi:10.1093/bioinformatics/btaa1081"),
    ("svx", "https://github.com/PacificBiosciences/svx"),
    ("trgt-lps", "https://github.com/PacificBiosciences/trgt-lps"),
    ("hifiasm", "https://github.com/chhylp123/hifiasm; Cheng H et al. Nat Methods 2021, doi:10.1038/s41592-020-01056-5"),
    ("yak, gfatools", "https://github.com/lh3/yak; https://github.com/lh3/gfatools"),
]


# ---- sources ------------------------------------------------------------------------------


@dataclass
class Sources:
    """Everything the digest builder needs, as plain values (picklable for --jobs)."""
    sample_id: str
    mode: str
    runs: dict[str, RunRecord]                 # stage -> run
    docs: dict[str, dict[str, object]]         # stage -> outputs.json
    sheet_sex: str | None = None
    father_id: str | None = None
    mother_id: str | None = None
    entry_kind: str = "reads"

    def _stages(self) -> list[str]:
        return [s for s in STAGE_ORDER if s in self.docs]

    def output(self, stage: str, name: str) -> object | None:
        return self.docs.get(stage, {}).get(f"{namespace(stage)}.{name}")

    def path(self, logical: str) -> Path | None:
        for stage in self._stages():
            name = SOURCE_MAP.get(logical, {}).get(stage)
            if name:
                v = self.output(stage, name)
                if isinstance(v, str) and v and Path(v).exists():
                    return Path(v)
        return None

    def paths(self, stage: str, name: str) -> list[Path]:
        """An Array[File] output of one stage, existing files only, in the array's order."""
        v = self.output(stage, name)
        return [Path(str(x)) for x in v if isinstance(x, str) and x and Path(x).exists()] if isinstance(v, list) else []

    def containers(self) -> list[str]:
        """Every image digest the summarised runs' manifests record (read and assembly runs together)."""
        out: set[str] = set()
        for stage in self._stages():
            run = self.runs.get(stage)
            if run:
                p = run_files(run.run_path).manifest
                if p.exists():
                    doc = read_json(p)
                    if isinstance(doc, dict):
                        out.update(str(c.get("image")) for c in doc.get("containers", []) if isinstance(c, dict) and c.get("image"))
        return sorted(out)

    def scalar(self, name: str) -> str | None:
        for stage in self._stages():
            v = self.output(stage, name)
            if v is not None and not isinstance(v, (list, dict)):
                return str(v)
        return None

    def stats(self) -> dict[str, str]:
        """The stats table: the stats_file columns, then the `stat_*` scalar outputs (aliases applied)."""
        out: dict[str, str] = {}
        p = self.path("stats_file")
        if p:
            out.update(sp.parse_two_line_tsv(sp.read_lines(p)))
        for stage in reversed(self._stages()):
            ns = namespace(stage) + ".stat_"
            for k, v in self.docs[stage].items():
                if k.startswith(ns) and v is not None and not isinstance(v, (list, dict)):
                    name = k[len(ns):]
                    name = STAT_ALIASES.get(name, name)
                    out.setdefault(name, str(v))
        sex = self.scalar("inferred_sex")
        if sex is not None:
            out["inferred_sex"] = sex
        return out

    def messages(self) -> list[str]:
        seen: list[str] = []
        p = self.path("msg_file")
        if p:
            for line in sp.read_lines(p):
                if line.strip() and line not in seen:
                    seen.append(line)
        for stage in ("upstream", "downstream", "singleton"):
            v = self.output(stage, "msg")
            if isinstance(v, list):
                for m in v:
                    if str(m).strip() and str(m) not in seen:
                        seen.append(str(m))
        return seen

    def manifest(self) -> dict[str, object]:
        for stage in self._stages():
            run = self.runs.get(stage)
            if run:
                p = run_files(run.run_path).manifest
                if p.exists():
                    doc = read_json(p)
                    if isinstance(doc, dict):
                        return doc
        return {}


def latest_success_in_mode(db: DB, subject_type: str, subject_id: str, stage: str, mode: str, version: str | None) -> RunRecord | None:
    """The latest successful run of a stage that was submitted in `mode` (the stage names cohort_merge and
    cohort_freq exist in both modes and mean different inputs)."""
    runs = [r for r in db.runs_for(subject_type, subject_id, stage)
            if r.status == "success" and r.mode == mode and (version is None or r.ugc_wgw_version == version)]
    if not runs:
        return None
    return max(runs, key=lambda r: (r.finished_at or "", r.attempt))


def resolve_sources(db: DB, sample_id: str, mode: str, version: str | None) -> Sources | None:
    """The latest successful runs of a sample in `mode` (plus assembly and assembly_call); None when it has none."""
    rec = db.get_sample(sample_id)
    kind = (rec.entry_kind if rec else None) or "reads"
    stages: tuple[str, ...] = sample_stages(mode, kind) if mode in ("standalone", "joint") else ()
    if mode == "standalone" and kind != "reads":   # a member rebased after a singleton run keeps that run's summary too
        stages = stages + ("singleton",)
    runs: dict[str, RunRecord] = {}
    docs: dict[str, dict[str, object]] = {}
    for stage in stages + ("assembly", "assembly_call"):
        run = latest_success_in_mode(db, "sample", sample_id, stage, "assembly" if stage.startswith("assembly") else mode, version)
        if run is None:
            continue
        try:
            docs[stage] = Outputs.load(run).doc
        except UgcError as exc:
            LOGGER.warning("summary: %s %s: %s", sample_id, stage, exc)
            continue
        runs[stage] = run
    if not runs:   # a sample with only an assembly gets a summary too (its assembly section and QC)
        return None
    return Sources(sample_id=sample_id, mode=mode, runs=runs, docs=docs,
                   sheet_sex=(rec.sex or None) if rec else None,
                   father_id=(rec.father_id or None) if rec else None,
                   mother_id=(rec.mother_id or None) if rec else None,
                   entry_kind=kind)


def resolve_cohort_runs(db: DB, cohort_id: str, mode: str, version: str | None) -> dict[str, RunRecord]:
    stages = tuple(s for s in mode_stages(mode) if stage_spec(s).subject_type == "cohort")   # the mode's cohort stages, in order
    out: dict[str, RunRecord] = {}
    for stage in stages:
        run = latest_success_in_mode(db, "cohort", cohort_id, stage, mode, version)
        if run is not None:
            out[stage] = run
    return out


# ---- thresholds and QC flags ------------------------------------------------------------------


def thresholds_for(cfg: Config, overrides: list[str] | None = None) -> dict[str, float]:
    """Defaults, then config.json `summary_thresholds`, then `--threshold KEY=VALUE`; unknown keys are errors."""
    thr = dict(DEFAULT_THRESHOLDS)
    for source, items in (("config.json summary_thresholds", cfg.summary_thresholds.items()),
                          ("--threshold", [tuple(o.split("=", 1)) if "=" in o else (o, "") for o in (overrides or [])])):
        for key, value in items:
            if key not in DEFAULT_THRESHOLDS:
                raise UgcError(f"{source}: unknown threshold {key!r} (known: {', '.join(sorted(DEFAULT_THRESHOLDS))})")
            try:
                thr[key] = float(value)  # type: ignore[arg-type]
            except (TypeError, ValueError):
                raise UgcError(f"{source}: {key} needs a number, got {value!r}") from None
    return thr


def _stat_num(stats: dict[str, object], key: str) -> float | None:
    v = stats.get(key)
    if v in (None, "", "NA"):
        return None
    try:
        return float(str(v))
    except ValueError:
        return None


READ_STAGES = ("singleton", "upstream", "downstream")   # the stages that process reads; assembly-only samples have none


def _has_read_data(digest: dict[str, object]) -> bool:
    """Whether the sample has read-based results: a read stage ran, or a depth was measured. The coverage-based
    checks (sex inference, depth) mean nothing for a sample with only assembly runs (2026-10-26: every page of
    an assembly-only cohort carried `sex_not_inferred`)."""
    runs: dict[str, object] = digest.get("runs") or {}  # type: ignore[assignment]
    if any(st in runs for st in READ_STAGES):
        return True
    stats: dict[str, object] = digest.get("stats") or {}  # type: ignore[assignment]
    cov: dict[str, object] = digest.get("coverage") or {}  # type: ignore[assignment]
    return bool(stats.get("depth_mean")) or cov.get("mean") is not None


def qc_flags(digest: dict[str, object], thr: dict[str, float]) -> dict[str, object]:
    """Advisory flags; status is the worst severity (pass < info < warn < fail)."""
    stats: dict[str, object] = digest.get("stats", {})  # type: ignore[assignment]
    flags: list[dict[str, object]] = []

    def flag(code: str, severity: str, message: str, value: object = None, threshold: object = None) -> None:
        flags.append({"code": code, "severity": severity, "message": message, "value": value, "threshold": threshold})

    for code, key, tkey, label, unit in (("low_depth", "depth_mean", "depth_mean_min", "mean depth", "x"),
                                         ("low_mapped", "mapped_read_percent", "mapped_read_percent_min", "mapped reads", "%"),
                                         ("low_read_quality", "read_quality_median", "read_quality_median_min", "median read quality", "")):
        v = _stat_num(stats, key)
        if v is not None and v < thr[tkey]:
            flag(code, "fail", f"{label} {sv.fmt(v, 1)}{unit} is below {sv.fmt(thr[tkey], 1)}{unit}", v, thr[tkey])
    sample: dict[str, object] = digest.get("sample", {})  # type: ignore[assignment]
    ident: dict[str, object] = digest.get("identity", {}) or {}  # type: ignore[assignment]
    inferred_raw = str(stats.get("inferred_sex") or "")
    somalier_raw = str(ident.get("somalier") or "")
    sources = [("the sheet", str(sample.get("sex_sheet") or "")), ("coverage", inferred_raw), ("somalier", somalier_raw)]
    groups = [(name, raw, SEX_TO_GROUP.get(raw.upper())) for name, raw in sources if SEX_TO_GROUP.get(raw.upper())]
    if len({g for _n, _r, g in groups}) > 1:
        used = f"; the run used {ident.get('resolved')} ({ident.get('source')})" if ident.get("resolved") else ""
        flag("sex_mismatch", "warn", "sex sources disagree: " + ", ".join(f"{name} {raw} ({g})" for name, raw, g in groups) + used,
             ", ".join(f"{name.replace('the ', '')} {raw}" for name, raw, _g in groups), sample.get("sex_sheet"))
    if _has_read_data(digest):
        if not groups:
            missing = "not in the sheet, coverage inferred nothing (autosome depth zero or mosdepth did not run)" + \
                      (", somalier's chrX call is empty (too few sites or an intermediate heterozygosity)" if not ident.get("legacy") else
                       "; this run predates the somalier extract (ugc-wgw 0.13)")
            flag("sex_not_inferred", "fail" if thr.get("sex_unknown_fails", 1) else "warn",
                 f"no source could sex the sample: {missing}; sawfish and TRGT ran with the XX default")
        elif not inferred_raw:
            flag("sex_not_inferred", "warn", "coverage inferred no sex (autosome depth zero or mosdepth did not run); "
                 + (f"the run used {ident.get('resolved')} ({ident.get('source')})" if ident.get("resolved") else
                    f"the sheet says {sample.get('sex_sheet')}"))
    targeted: dict[str, object] = digest.get("targeted", {})  # type: ignore[assignment]
    kivvi: dict[str, object] = targeted.get("kivvi", {})  # type: ignore[assignment]
    for region, d in kivvi.items():
        status = str((d or {}).get("call_status") or "")
        if "fail" in status.lower():
            flag("tool_status", "warn", f"kivvi {region}: {status}", status)
    para: dict[str, object] = targeted.get("paraphase", {})  # type: ignore[assignment]
    if para and isinstance(para.get("regions"), list):
        para_failed = sp.paraphase_failed(para)                  # not the chrY regions of a sample without a Y chromosome
        if para_failed:   # information since 1.3.2: a region or two without the coverage is what a 20x genome has (one member in ten of the first hundred)
            flag("paraphase_coverage", "info", f"Paraphase: {len(para_failed)} of {para.get('n_regions')} regions failed for coverage ("
                 + ", ".join(para_failed[:6]) + (f" and {len(para_failed) - 6} more" if len(para_failed) > 6 else "") + ")",
                 len(para_failed), para.get("n_regions"))
    elif para and para.get("n_failed"):                          # a block without its regions: the count as it is
        flag("paraphase_coverage", "info", f"Paraphase: {para['n_failed']} of {para.get('n_regions')} regions failed for coverage",
             para["n_failed"], para.get("n_regions"))
    mito: dict[str, object] = targeted.get("mitorsaw", {})  # type: ignore[assignment]
    if mito and not mito.get("haplotypes"):
        flag("tool_status", "warn", "mitorsaw reported no haplotypes")
    uf = (mito.get("fingerprint") or {}).get("unexplained_fraction") if mito else None  # type: ignore[union-attr]
    if isinstance(uf, (int, float)) and uf > thr["mito_unexplained_max"]:
        flag("mito_unexplained_high", "warn", f"mitorsaw's haplotypes leave {sv.fmt(100 * uf, 1)}% of the fingerprint reads unexplained, above "
             f"{sv.fmt(100 * thr['mito_unexplained_max'], 1)}% (a contamination or NUMT signal)", uf, thr["mito_unexplained_max"])
    imp: dict[str, object] = (digest.get("methylation", {}) or {}).get("imprinting", {}) or {}  # type: ignore[union-attr, assignment]
    if isinstance(imp.get("anomalous"), (int, float)) and imp["anomalous"] > 0:  # type: ignore[operator]
        regions = ", ".join(str(r["region"]) for r in imp.get("regions", []) if r.get("summary") == "Anomalous")  # type: ignore[union-attr]
        flag("imprinting_anomalous", "warn", f"methbat report: {imp['anomalous']} imprinting region(s) have lost their expected allele-specific "
             f"methylation without a QC warning: {regions}", imp["anomalous"], 0)
    asm: dict[str, object] = digest.get("assembly", {}) or {}  # type: ignore[assignment]
    if asm:
        fl: dict[str, object] = asm.get("flagger") or {}  # type: ignore[assignment]
        nh = fl.get("non_hap_pct")
        if isinstance(nh, (int, float)) and nh > thr["asm_flagger_err_pct_max"]:
            flag("asm_flagger_err", "fail", f"Flagger flags {sv.fmt(nh, 2)}% of the assembly as Err, Dup or Col, above {sv.fmt(thr['asm_flagger_err_pct_max'], 1)}%",
                 nh, thr["asm_flagger_err_pct_max"])
        for h in asm.get("haplotypes", []):  # type: ignore[union-attr]
            length = (h.get("stats") or {}).get("total_length")
            if isinstance(length, (int, float)) and not thr["asm_hap_length_min"] <= length <= thr["asm_hap_length_max"]:
                flag("asm_hap_length", "fail", f"haplotype {h.get('name')} is {sv.fmt_bp(length)} long, outside "
                     f"{sv.fmt_bp(thr['asm_hap_length_min'])} to {sv.fmt_bp(thr['asm_hap_length_max'])}", length, [thr["asm_hap_length_min"], thr["asm_hap_length_max"]])
            te = h.get("trio_eval") or {}
            sw = te.get("switch_rate")
            if isinstance(sw, (int, float)) and sw > thr["asm_switch_error_max"]:
                flag("asm_switch_error", "fail", f"haplotype {h.get('name')} switch-error rate {sv.fmt(sw, 4)} is above {sv.fmt(thr['asm_switch_error_max'], 4)}",
                     sw, thr["asm_switch_error_max"])
        rel: dict[str, object] = asm.get("reliable") or {}  # type: ignore[assignment]
        rf = rel.get("reliable_fraction_of_reference")
        if isinstance(rf, (int, float)) and rf < thr["asm_reliable_fraction_min"]:
            flag("asm_reliable_fraction", "fail", f"only {sv.fmt(rf, 3)} of the reference is reliably assembled, below {sv.fmt(thr['asm_reliable_fraction_min'], 2)}",
                 rf, thr["asm_reliable_fraction_min"])
        con: dict[str, object] = asm.get("concordance") or {}  # type: ignore[assignment]
        hl = con.get("het_loss_rate")
        if isinstance(hl, (int, float)) and hl > thr["asm_het_loss_max"]:
            flag("asm_het_loss", "fail", f"het-loss rate {sv.fmt(hl, 4)} against the read-based calls is above {sv.fmt(thr['asm_het_loss_max'], 2)} (collapsed haplotypes)",
                 hl, thr["asm_het_loss_max"])
        gc = con.get("genotype_concordance")
        if isinstance(gc, (int, float)) and gc < thr["asm_genotype_concordance_min"]:
            flag("asm_concordance_low", "fail", f"genotype concordance {sv.fmt(gc, 4)} with the sample's read-based SNVs is below "
                 f"{sv.fmt(thr['asm_genotype_concordance_min'], 2)} (a different sample, or a failed assembly)", gc, thr["asm_genotype_concordance_min"])
        kar = str(((asm.get("karyotype") or {}).get("karyotype")) or "")  # type: ignore[union-attr]
        sheet_k = {"MALE": "XY", "FEMALE": "XX"}.get(str(sample.get("sex_sheet") or "").upper())
        if sheet_k and kar in ("XX", "XY") and kar != sheet_k:
            flag("asm_karyotype_mismatch", "warn", f"sex in the sheet is {sample.get('sex_sheet')} ({sheet_k}) but the assembly infers {kar}", kar, sample.get("sex_sheet"))
        elif kar == "unknown":
            flag("asm_karyotype_unknown", "warn", "the assembly's karyotype is unknown (too little non-PAR chrX assembled): the sample is in no sex "
                 "stratum of the pangenome frequencies", kar)
    entry_kind = str((digest.get("sample") or {}).get("entry_kind") or "reads")  # type: ignore[union-attr]
    if entry_kind != "reads":
        flag("external_input", "info", "the alignment" + (" and the small-variant and SV calls" if entry_kind == "vcf" else "")
             + f" came from outside this project (the {entry_kind} entry kind); the manifest names the files", entry_kind)
    if digest.get("messages"):
        flag("messages", "info", f"{len(digest['messages'])} workflow message(s)")  # type: ignore[arg-type]
    if digest.get("warnings"):
        flag("parser_warnings", "info", f"{len(digest['warnings'])} file(s) could not be summarised")  # type: ignore[arg-type]
    rank = {"pass": 0, "info": 1, "warn": 2, "fail": 3}
    status = max((str(f["severity"]) for f in flags), key=lambda s: rank.get(s, 0), default="pass")
    return {"status": status, "flags": flags, "thresholds": dict(thr)}


# ---- the digest ------------------------------------------------------------------------------


def _bin_series(pairs: list[list[float]], edges: list[float], labels: list[str], value_index: int = 1) -> list[list[object]]:
    out = {label: 0.0 for label in labels}
    for row in pairs:
        x, v = float(row[0]), float(row[value_index])
        out[sp._bin_label(x, edges, labels)] += v
    return [[label, out[label]] for label in labels]


def _dp_bins(dp: list[list[object]]) -> list[list[object]]:
    labels = ["<10", "10-20", "20-30", "30-40", "40-60", "60-100", ">=100"]
    edges = [10, 20, 30, 40, 60, 100]
    out = {label: 0 for label in labels}
    for bin_label, genotypes, _sites in dp:
        s = str(bin_label)
        x = float(s.lstrip("<>")) if s.lstrip("<>").replace(".", "", 1).isdigit() else None
        if x is None:
            continue
        if s.startswith(">"):
            x = x + 1
        out[sp._bin_label(x, edges, labels)] += int(genotypes)
    return [[label, out[label]] for label in labels]


def _first_line(path: Path) -> str:
    for line in sp.read_lines(path):
        if line.strip():
            return line.strip()
    return ""


def _by_label(paths: list[Path], labels: list[str], aliases: dict[str, list[str]] | None = None) -> list[Path | None]:
    """Match an Array[File] to the haplotype labels by file name (`.pat.`, `_pat.`, `hap1`, `h1`...), index order as a
    fallback when no name matches."""
    out: list[Path | None] = []
    for i, label in enumerate(labels):
        wanted = [label] + (aliases or {}).get(label, []) + [f"hap{i + 1}", f"h{i + 1}"]
        hit = next((q for q in paths if any(f".{w}." in q.name or f"_{w}." in q.name or f".{w}_" in q.name for w in wanted)), None)
        out.append(hit if hit is not None else (paths[i] if i < len(paths) and not any(p.name == q.name for p in out if p) else None))
    return out


def _assembly_digest(src: Sources, safe) -> dict[str, object]:  # type: ignore[no-untyped-def]
    """The assembly track (assembly and assembly_call runs) as plain numbers: contiguity per haplotype, Flagger's
    composition, trio QC, per-chromosome coverage and reliability, the karyotype with its evidence, both callers'
    statistics, the reliable region and the concordance, plus a flat `summary` block for the cohort distributions."""
    asm: dict[str, object] = {}
    if "assembly" not in src.docs:
        return asm
    doc = src.docs["assembly"]
    ns = namespace("assembly") + "."
    labels = [str(x) for x in doc.get(ns + "haplotype_labels")] if isinstance(doc.get(ns + "haplotype_labels"), list) else []  # type: ignore[union-attr]
    stats_paths = src.paths("assembly", "assembly_stats")
    labels = labels or [f"hap{i + 1}" for i in range(len(stats_paths))]
    trio = bool(doc.get(ns + "trio"))
    version_path = src.path("assembler_version")
    asm = {"trio": trio, "assembler": doc.get(ns + "assembler_used"), "read_aligner": doc.get(ns + "read_aligner_used"),
           "assembler_version": (safe("assembler_version", _first_line, version_path) if version_path else None) or None,
           "parents": {"hap1": doc.get(ns + "hap1_parent"), "hap2": doc.get(ns + "hap2_parent")} if trio else None,
           "haplotypes": [], "calls": {}, "karyotype": None, "flagger": None, "reliable": None, "concordance": None,
           "chrom_coverage": None, "regions": None, "summary": {}}
    trio_paths = _by_label(src.paths("assembly", "trio_eval"), labels)
    # the array also holds the unitig graphs' regions and, since 0.21.0, the primary contigs' (no .hapN. in the name)
    lowq_paths = _by_label([q for q in src.paths("assembly", "assembly_lowQ_beds") if "utg" not in q.name and ".hap" in q.name], labels)
    for i, label in enumerate(labels):
        g = (safe("assembly_stats", lambda q=stats_paths[i]: sp.parse_caln50(sp.read_lines(q))) or {}) if i < len(stats_paths) else {}
        te = safe("trio_eval", lambda q=trio_paths[i]: sp.parse_trioeval(sp.read_lines(q))) if trio_paths[i] else None
        lowq = None
        if lowq_paths[i]:
            bp = safe("assembly_lowQ_beds", lambda q=lowq_paths[i]: sp.bed_bp_by_chrom(sp.read_binary_lines(q)))
            lowq = {"n": sum(1 for _ in sp.read_binary_lines(lowq_paths[i])), "bp": sum(bp.values())} if bp is not None else None
        asm["haplotypes"].append({"name": label, "stats": g, "trio_eval": te or None, "lowq": lowq,  # type: ignore[attr-defined]
                                  "unreliable_bp": None, "hap_bed_bp": None, "pav_callable_bp": None})
    pstats = src.path("primary_stats")
    if pstats:   # hifiasm's primary contigs: HiFi-only runs from 0.21.0 on
        asm["primary"] = {"stats": safe("primary_stats", lambda: sp.parse_caln50(sp.read_lines(pstats))) or {}}
    reads_on_asm = {"bam_kept": bool(doc.get(ns + "read_alignment_bam")), "cpg_pileup": bool(doc.get(ns + "asm_cpg_pileup_bed")),
                    "cpg_sites": sp._int(doc.get(ns + "asm_cpg_sites"))}
    if ns + "asm_cpg_sites" in doc:   # the stage aligns the reads with their 5mC tags from 0.21.0 on
        asm["read_alignment"] = reads_on_asm
    fs = src.path("flagger_summary")
    if fs:
        asm["flagger"] = safe("flagger_summary", lambda: sp.parse_flagger_summary(sp.read_lines(fs))) or None
    cq_path = src.path("contig_qc")
    cq = (safe("contig_qc", lambda: sp.parse_contig_qc(sp.read_lines(cq_path))) or None) if cq_path else None
    if cq:
        by_hap = {str(g["haplotype"]): g for g in cq.get("haplotypes", [])}  # type: ignore[union-attr]
        for h in asm["haplotypes"]:  # type: ignore[union-attr]
            g = by_hap.get(str(h["name"]))
            if g:
                h["flagger"] = {"bp": g.get("flagger_bp"), "non_hap_pct": g.get("non_hap_pct")}
                h["seq"] = {"gc_pct": g.get("gc_pct"), "n_bp": g.get("n_bp"), "gaps": g.get("gaps"), "telo_ends": g.get("telo_ends"), "telo_bp": g.get("telo_bp")}
        asm["contig_qc"] = {"top_contigs": cq.get("top_contigs", [])}
    lengths: dict[str, int] = {}
    if "assembly_call" in src.docs:
        cdoc = src.docs["assembly_call"]
        cns = namespace("assembly_call") + "."
        for caller in ("dipcall", "pav"):
            q = src.path(f"{caller}_vcf_stats")
            if q:
                bs = safe(f"{caller}_vcf_stats", lambda q=q: sp.parse_bcftools_stats(sp.read_lines(q))) or {}
                sn, psc = bs.get("sn", {}), bs.get("psc", {})
                hets, hom = psc.get("n_hets"), psc.get("n_nonref_hom")
                asm["calls"][caller] = {  # type: ignore[index]
                    "snps": sn.get("number of SNPs"), "indels": sn.get("number of indels"), "records": sn.get("number of records"),
                    "mnps": sn.get("number of MNPs"), "others": sn.get("number of others"), "multiallelic": sn.get("number of multiallelic sites"),
                    "tstv": (bs.get("tstv") or {}).get("ratio"),
                    "psc": {k: psc.get(k) for k in ("n_hets", "n_nonref_hom", "n_singletons", "n_missing", "n_indels")},
                    "hethom": round(hets / hom, 3) if isinstance(hets, int) and isinstance(hom, int) and hom else None,
                    "st": bs.get("st", {}),
                    "idd": _bin_series(bs.get("idd", []), [-49, -9, 1, 10, 50], ["<=-50", "-49..-10", "-9..-1", "+1..+9", "+10..+49", ">=+50"]) if bs.get("idd") else []}
        cc_path = src.path("chrom_coverage")
        cc = safe("chrom_coverage", lambda: sp.parse_chrom_coverage(sp.read_lines(cc_path))) if cc_path else None
        if cc:
            lengths = dict(cc.get("lengths", {}))
            asm["chrom_coverage"] = {"haplotypes": cc.get("haplotypes", []), "rows": cc.get("rows", [])}
        kj = src.path("karyotype_json")
        kar = safe("karyotype_json", lambda: sp.load_json(kj)) if kj else None
        asm["karyotype"] = kar if isinstance(kar, dict) else {"karyotype": cdoc.get(cns + "inferred_karyotype")}
        rl = src.path("regroup_log")
        moved = (safe("regroup_log", lambda: sp.parse_regroup_log(sp.read_lines(rl))) or []) if rl else []
        asm["karyotype"]["moved"] = sorted(moved, key=lambda r: -float(r.get("length") or 0))[:20]  # type: ignore[index]
        for key, out in (("reliable_summary", "reliable"), ("concordance", "concordance")):
            q = src.path(key)
            if q:
                asm[out] = safe(key, lambda q=q: sp.parse_kv_table(sp.read_lines(q))) or None
        cs_path = src.path("call_spectra")
        spectra = (safe("call_spectra", lambda: sp.parse_call_spectra(sp.read_lines(cs_path))) or {}) if cs_path else {}
        for caller, spec in spectra.items():
            asm["calls"].setdefault(caller, {})["spectra"] = spec  # type: ignore[union-attr]
        regions: dict[str, object] = {}
        for key, name in (("dipcall_bed", "dip"), ("reliable_bed", "reliable")):
            q = src.path(key)
            if q:
                b = safe(key, lambda q=q: sp.bed_bins(sp.read_binary_lines(q), lengths))
                if b:
                    regions[name] = b
        asm["regions"] = regions or None
        hap_beds = _by_label(src.paths("assembly_call", "dipcall_hap_beds"), labels)
        unrel = _by_label(src.paths("assembly_call", "unreliable_beds"), labels)
        callable_beds = _by_label(src.paths("assembly_call", "pav_callable_beds"), labels, {"pat": ["pat"], "mat": ["mat"]})
        for i, h in enumerate(asm["haplotypes"]):  # type: ignore[union-attr]
            for key, paths in (("hap_bed_bp", hap_beds), ("unreliable_bp", unrel), ("pav_callable_bp", callable_beds)):
                if paths[i]:
                    bp = safe(key, lambda q=paths[i]: sp.bed_bp_by_chrom(sp.read_binary_lines(q)))
                    h[key] = sum(bp.values()) if bp is not None else None  # type: ignore[index]
    asm["summary"] = _assembly_summary(asm)
    return asm


def _assembly_summary(asm: dict[str, object]) -> dict[str, object]:
    """The flat per-sample numbers the cohort page draws distributions of."""
    haps: list[dict[str, object]] = asm.get("haplotypes", [])  # type: ignore[assignment]
    lengths = [h["stats"].get("total_length") for h in haps if isinstance(h.get("stats"), dict) and isinstance(h["stats"].get("total_length"), int)]  # type: ignore[index]
    ng50s = [h["stats"].get("n50") for h in haps if isinstance(h.get("stats"), dict) and isinstance(h["stats"].get("n50"), int)]  # type: ignore[index]
    contigs = [h["stats"].get("n_sequences") for h in haps if isinstance(h.get("stats"), dict) and isinstance(h["stats"].get("n_sequences"), int)]  # type: ignore[index]
    switches = [(h.get("trio_eval") or {}).get("switch_rate") for h in haps if (h.get("trio_eval") or {}).get("switch_rate") is not None]  # type: ignore[union-attr]
    hammings = [(h.get("trio_eval") or {}).get("hamming_rate") for h in haps if (h.get("trio_eval") or {}).get("hamming_rate") is not None]  # type: ignore[union-attr]
    fl: dict[str, object] = asm.get("flagger") or {}  # type: ignore[assignment]
    rel: dict[str, object] = asm.get("reliable") or {}  # type: ignore[assignment]
    con: dict[str, object] = asm.get("concordance") or {}  # type: ignore[assignment]
    kar: dict[str, object] = asm.get("karyotype") or {}  # type: ignore[assignment]
    calls: dict[str, dict[str, object]] = asm.get("calls") or {}  # type: ignore[assignment]
    dip, pav = calls.get("dipcall", {}), calls.get("pav", {})
    return {"hap_length_min": min(lengths) if lengths else None, "hap_length_max": max(lengths) if lengths else None,
            "ng50_min": min(ng50s) if ng50s else None, "contigs": sum(contigs) if contigs else None,
            "flagger_non_hap_pct": fl.get("non_hap_pct"), "reliable_fraction": rel.get("reliable_fraction_of_reference"),
            "het_loss": con.get("het_loss_rate"), "genotype_concordance": con.get("genotype_concordance"),
            "switch_max": max(switches) if switches else None, "hamming_max": max(hammings) if hammings else None,
            "dipcall_snvs": dip.get("snps"), "dipcall_indels": dip.get("indels"), "dipcall_hethom": dip.get("hethom"),
            "pav_records": pav.get("records"), "pav_snvs": pav.get("snps"), "pav_indels": pav.get("indels"),
            "pav_sv_pass": _sv_pass(pav), "dipcall_pass_fraction": _pass_fraction(dip),
            "telo_ends_max": max([((h.get("seq") or {}).get("telo_ends") or {}).get("2", 0) for h in haps] or [0]) if any(h.get("seq") for h in haps) else None,  # type: ignore[union-attr]
            "chrx_fraction": kar.get("chrx_fraction"), "chry_fraction": kar.get("chry_fraction")}


def _sv_pass(call: dict[str, object]) -> int | None:
    spec: dict[str, object] = call.get("spectra") or {}  # type: ignore[assignment]
    sizes: dict[str, dict[str, int]] = spec.get("sv_sizes") or {}  # type: ignore[assignment]
    return sum(n for by_bin in sizes.values() for n in by_bin.values()) if sizes else None


def _pass_fraction(call: dict[str, object]) -> float | None:
    spec: dict[str, object] = call.get("spectra") or {}  # type: ignore[assignment]
    total, passed = spec.get("total"), spec.get("pass_total")
    return round(passed / total, 4) if isinstance(total, int) and total and isinstance(passed, int) else None


# The gene table: a gene counts as covered when this share of its 500 bp windows has sp.GENE_MIN_DEPTH or more, as
# in one phase block when one block spans this share of it, as assembled when both haplotypes cover this share
GENE_COVERED_MIN = 0.95
GENE_PHASED_MIN = 0.90
GENE_ASM_MIN = 0.99
GENE_COLUMNS = ["gene", "chrom", "start", "end", "depth", "covered", "depth_min", "phase_blocks", "phased", "roh", "cn", "svs", "svs_large", "asm_both",
                "asm_reliable"]


def gene_rows(genes: dict[str, list[tuple[int, int, str]]], depth: dict[str, dict[str, float]], blocks: dict[str, list[tuple[int, int]]],
              roh: dict[str, list[list[int]]], cn_segments: dict[str, list[list[float]]], sv_spans: dict[str, list[tuple[int, int, str]]],
              dip: dict[str, list[tuple[int, int]]] | None, reliable: dict[str, list[tuple[int, int]]] | None, male: bool = False) -> list[list[object]]:
    """One row per gene of the list, in GENE_COLUMNS: mean depth, the share of its windows covered and the lowest
    window; the phase blocks that touch it and the share of it inside the longest of them; the share in a long run
    of homozygosity; the copy numbers sawfish gives it other than the expected one (2; 1 on chrX and chrY of a
    `male` sample); the PASS structural variants that touch it ("2 DEL, 1 INS": a genome has one every few tens of
    kilobases, most of them small and in introns) and how many of them are of sp.GENOME_LARGE_SV or more; with an
    assembly, the share both haplotypes cover (dip.bed) and the reliable share. None where the sample has no such
    result."""
    rows: list[list[object]] = []
    order = {c: i for i, c in enumerate(sp.PRIMARY_CONTIGS)}
    for chrom, items in sorted(genes.items(), key=lambda kv: (order.get(kv[0], len(order)), kv[0])):
        for start, end, name in items:
            length = max(end - start, 1)
            dp = depth.get(name) or {}
            touching = [(s, e) for s, e in blocks.get(chrom, []) if s < end and e > start] if blocks else None
            phased = round(max((min(e, end) - max(s, start) for s, e in touching), default=0) / length, 3) if touching is not None else None
            in_roh = round(sp.overlap_bp([(int(s), int(e)) for s, e in roh.get(chrom, [])], start, end) / length, 3) if roh is not None else None
            expected = 1 if male and chrom in ("chrX", "chrY") else 2
            cns = sorted({int(round(float(v))) for s, e, v in cn_segments.get(chrom, []) if s < end and e > start and int(round(float(v))) != expected}) \
                if cn_segments else []
            types: dict[str, int] = {}
            n_large = 0
            for s, e, t in sv_spans.get(chrom, []) if sv_spans else []:
                if s < end and e > start:
                    types[t] = types.get(t, 0) + 1
                    n_large += 1 if e - s >= sp.GENOME_LARGE_SV else 0
            rows.append([name, chrom, start, end, dp.get("mean"), dp.get("covered"), dp.get("min"),
                         len(touching) if touching is not None else None, phased, in_roh,
                         ",".join(str(c) for c in cns), ", ".join(f"{n} {t}" for t, n in sorted(types.items())), n_large,
                         round(sp.overlap_bp(dip.get(chrom, []), start, end) / length, 3) if dip is not None else None,
                         round(sp.overlap_bp(reliable.get(chrom, []), start, end) / length, 3) if reliable is not None else None])
    return rows


def build_digest(src: Sources, thr: dict[str, float], y_threshold: float = 0.1,
                 genes: dict[str, list[tuple[int, int, str]]] | None = None, genes_name: str = "") -> dict[str, object]:
    """Read the sample's result files once into plain numbers. A file that cannot be read becomes a warning. `genes`
    (sp.read_genes_bed; `genes_name` its file's name) asks for the gene table."""
    d: dict[str, object] = {"schema": DIGEST_SCHEMA, "generated_at": utc_now(), "mode": src.mode,
                            "sample": {"id": src.sample_id, "sex_sheet": src.sheet_sex, "father_id": src.father_id,
                                       "mother_id": src.mother_id, "entry_kind": src.entry_kind},
                            "runs": {s: {"run_id": r.run_id, "ugc_wgw_version": r.ugc_wgw_version, "attempt": r.attempt,
                                         "finished_at": r.finished_at, "run_dir": r.run_dir} for s, r in src.runs.items()},
                            "warnings": []}
    warnings: list[str] = d["warnings"]  # type: ignore[assignment]

    def safe(name: str, fn, *args):  # type: ignore[no-untyped-def]
        try:
            return fn(*args)
        except Exception as exc:  # noqa: BLE001 - one bad file must not sink the report
            warnings.append(f"{name}: {type(exc).__name__}: {exc}")
            return None

    def text(logical: str, parser, *args):  # type: ignore[no-untyped-def]
        p = src.path(logical)
        return safe(logical, lambda: parser(sp.read_lines(p), *args)) if p else None

    def binary(logical: str, parser, *args):  # type: ignore[no-untyped-def]
        p = src.path(logical)
        return safe(logical, lambda: parser(sp.read_binary_lines(p), *args)) if p else None

    def jsonf(logical: str, parser):  # type: ignore[no-untyped-def]
        p = src.path(logical)
        return safe(logical, lambda: parser(sp.load_json(p))) if p else None

    stats = safe("stats", src.stats) or {}
    d["stats"] = stats
    d["reads"] = {k: _stat_num(stats, k) for k in READ_KEYS}

    # coverage
    md = text("mosdepth_summary", sp.parse_mosdepth_summary) or {}
    chrom_rows = [r for r in md.get("chrom", []) if r["chrom"] in sp.PRIMARY_CONTIGS or r["chrom"] == "chrM"]
    ratios = sp.coverage_ratios(md.get("chrom", []), y_threshold) if md else {}
    track = binary("mosdepth_region_bed", lambda lines: sp.aggregate_region_bed(lines, genes=genes)) or {}
    gene_depth: dict[str, dict[str, float]] | None = track.pop("genes", None)  # type: ignore[assignment]
    cn = jsonf("sv_copynum_summary", sp.parse_copynum_summary) or {}
    segs = text("sv_copynum_bedgraph", sp.parse_bedgraph) or {}
    d["coverage"] = {"mean": _stat_num(stats, "depth_mean"), "inferred_sex": stats.get("inferred_sex") or "",
                     "total": md.get("total", {}), "chrom": chrom_rows, "ratios": ratios, "track": track,
                     "copynum": {"haploid_coverage": cn.get("haploid_coverage"),
                                 "chrom": [r for r in cn.get("chrom", []) if r["chrom"] in sp.PRIMARY_CONTIGS],
                                 "segments": segs}}

    # where and when it was sequenced: the read groups of the sample's BAM (the header only)
    rg_bam = src.path("haplotagged_bam") or src.path("aligned_bam")

    def read_groups() -> dict[str, object]:
        try:
            return sp.sequencing_block(bam.read_group_lines(rg_bam))  # type: ignore[arg-type]
        except ValueError:          # not a BAM (a placeholder, another format): no read groups to show, nothing to warn about
            return {}

    d["sequencing"] = (safe("read groups", read_groups) or {}) if rg_bam else {}

    # small variants
    bs = text("small_variant_stats", sp.parse_bcftools_stats) or {}
    roh = binary("bcftools_roh_out", sp.parse_roh_out) or {}
    d["small_variants"] = {
        "snv": _stat_num(stats, "SNV_count"), "indel": _stat_num(stats, "INDEL_count"),
        "tstv": _stat_num(stats, "TSTV_ratio"), "hethom": _stat_num(stats, "HETHOM_ratio"),
        "sn": bs.get("sn", {}), "psc": bs.get("psc", {}), "st": bs.get("st", {}),
        "idd": _bin_series(bs.get("idd", []), [-49, -9, 1, 10, 50], ["<=-50", "-49..-10", "-9..-1", "+1..+9", "+10..+49", ">=+50"]) if bs.get("idd") else [],
        "qual": _bin_series([[q, s + i] for q, s, _t, _v, i in bs.get("qual", [])], [10, 20, 30, 40, 50, 60],
                            ["<10", "10-20", "20-30", "30-40", "40-50", "50-60", ">=60"]) if bs.get("qual") else [],
        "dp": _dp_bins(bs.get("dp", [])) if bs.get("dp") else [],
        "roh": roh}

    # structural variants
    svd = binary("sv_vcf", sp.parse_sv_vcf) or {}
    sv_spans: dict[str, list[tuple[int, int, str]]] = svd.pop("_spans", {})  # type: ignore[assignment]
    d["sv"] = {"counts": {t: _stat_num(stats, f"sv_{t}_count") for t in ("DEL", "INS", "DUP", "INV", "BND", "SWAP")},
               "vcf_counts": svd.get("counts", {}), "sizes": svd.get("sizes", {}), "size_bins": svd.get("size_bins", sp.SV_SIZE_BINS),
               "filters": svd.get("filters", {}), "n": svd.get("n"), "large": svd.get("large", []), "n_large": svd.get("n_large")}

    # phasing
    ps = text("phase_stats", sp.parse_phase_stats) or {}
    pb = text("phase_blocks", sp.parse_phase_blocks) or {}
    phase_blocks: dict[str, list[tuple[int, int]]] = pb.pop("_blocks", {})  # type: ignore[assignment]
    keep = ("chromosome", "num_variants", "num_heterozygous", "num_phased", "num_unphased", "num_blocks",
            "basepairs_per_block_sum", "block_ng50")
    d["phasing"] = {"phased_bp": _stat_num(stats, "stat_phased_basepairs"), "block_ng50": _stat_num(stats, "phase_block_ng50"),
                    "all": {k: ps.get("all", {}).get(k) for k in keep} if ps.get("all") else {},
                    "chrom": [{k: r.get(k) for k in keep} for r in ps.get("chrom", []) if str(r.get("chromosome")) in sp.PRIMARY_CONTIGS],
                    "blocks": pb}

    # tandem repeats
    messages = safe("messages", src.messages) or []
    fr = sp.fail_reads_trids(messages)
    tv = binary("trgt_vcf", sp.parse_trgt_vcf, fr) or {}
    dr = binary("trgt_coverage_dropouts", sp.parse_trgt_dropouts) or {}
    loci = tv.get("loci", [])
    for locus in loci:
        locus["dropout"] = dr.get("named", {}).get(locus["trid"], "")
    d["tandem_repeats"] = {"genotyped": _stat_num(stats, "trgt_genotyped_count"), "uncalled": _stat_num(stats, "trgt_uncalled_count"),
                           "n_records": tv.get("n_records"), "dropouts": {"n": dr.get("n"), "by_class": dr.get("by_class", {})},
                           "n_named": tv.get("n_named"), "n_named_called": tv.get("n_named_called"),
                           "disease_loci": loci, "fail_reads_trids": fr}

    # methylation
    mb = text("methbat_profile", sp.parse_methbat_profile) or {}
    d["methylation"] = {"cpg": {k: _stat_num(stats, f"cpg_{k}_count") for k in ("combined", "hap1", "hap2")},
                        "methbat": {k: _stat_num(stats, f"methbat_{k}_count") for k in ("methylated", "unmethylated", "asm")},
                        "profile": mb,
                        "imprinting": text("methbat_report", sp.parse_methbat_report) or {}}

    # targeted callers; the mitorsaw block carries the collapsed chrM counts and the haplogroups (0.15.0) when the run has them
    mitorsaw: dict[str, object] = jsonf("mitorsaw_hap_stats", sp.parse_mitorsaw) or {}
    mt_summary = text("mt_summary", sp.parse_mt_summary) or {}
    haplogroups = text("mt_haplogroups", sp.parse_haplogroups) or []
    if mitorsaw or mt_summary:
        by_label = {str(h.get("haplotype")): h for h in haplogroups}
        for h in mitorsaw.get("haplotypes", []) or []:  # type: ignore[union-attr]
            hg = by_label.get(str(h.get("label")))
            h["haplogroup"] = (hg or {}).get("haplogroup") or ""
            h["haplogroup_quality"] = (hg or {}).get("quality")
        major = str(mt_summary.get("major_haplotype") or "")
        mitorsaw["collapsed"] = mt_summary
        mitorsaw["haplogroups"] = haplogroups
        mitorsaw["haplogroup"] = (by_label.get(major) or {}).get("haplogroup") or "" if major else ""
        mitorsaw["legacy"] = src.path("mt_summary") is None
    d["targeted"] = {"paraphase": jsonf("paraphase_json", sp.parse_paraphase) or {},
                     "mitorsaw": mitorsaw,
                     "starphase": text("pbstarphase_tsv", sp.parse_starphase_tsv) or [],
                     "starphase_meta": jsonf("pbstarphase_json", sp.parse_starphase_json) or {},
                     "kivvi": {k: (jsonf(f"kivvi_{k}_json", sp.parse_kivvi) or {}) for k in ("kiv2", "d4z4")}}

    # identity: the sex resolution of the per-sample run (0.14.0); a legacy run (no somalier outputs) gets the
    # rule cohort_freq's grouping applies to it: the sheet, else the coverage inference
    sex_tsv = text("somalier_sex_tsv", sp.parse_sex_tsv) or {}
    legacy = src.path("somalier_sex_tsv") is None and src.scalar("resolved_sex") is None
    declared = str(sex_tsv.get("declared") or src.sheet_sex or "")
    coverage_sex = str(stats.get("inferred_sex") or "")
    somalier_sex = str(src.scalar("somalier_sex") or sex_tsv.get("somalier") or "")
    if legacy:
        resolved, source = (declared, "declared") if SEX_TO_GROUP.get(declared.upper()) else (coverage_sex, "coverage") if coverage_sex else ("", "none")
    else:
        resolved, source = str(src.scalar("resolved_sex") or sex_tsv.get("resolved") or ""), str(src.scalar("resolved_sex_source") or sex_tsv.get("source") or "none")
    d["identity"] = {"declared": declared, "coverage": coverage_sex, "somalier": somalier_sex, "resolved": resolved, "source": source,
                     "legacy": legacy, "detail": sex_tsv}

    d["messages"] = messages
    files: dict[str, object] = {}
    for logical in SOURCE_MAP:
        p = src.path(logical)
        if p:
            try:
                files[logical] = {"path": str(p), "bytes": p.stat().st_size}
            except OSError:
                files[logical] = {"path": str(p), "bytes": None}
    d["files"] = files

    d["assembly"] = _assembly_digest(src, safe)

    # the gene table: what the sample's own results say about each gene of the list
    if genes and gene_depth is not None:
        beds: dict[str, dict[str, list[tuple[int, int]]] | None] = {}
        for key in ("dipcall_bed", "reliable_bed"):
            q = src.path(key)
            beds[key] = safe(key + " (genes)", lambda q=q: sp.read_bed_intervals(sp.read_lines(q))) if q else None  # type: ignore[misc]
        d["genes"] = {"list": genes_name, "min_depth": sp.GENE_MIN_DEPTH, "columns": GENE_COLUMNS,
                      "rows": gene_rows(genes, gene_depth, phase_blocks if src.path("phase_blocks") else None,  # type: ignore[arg-type]
                                        roh.get("segments") if src.path("bcftools_roh_out") else None, segs, sv_spans,  # type: ignore[arg-type]
                                        beds["dipcall_bed"], beds["reliable_bed"], male=str(resolved).upper() == "MALE")}

    # provenance from the primary run's manifest
    man = safe("run_manifest", src.manifest) or {}
    upstream = man.get("upstream") if isinstance(man.get("upstream"), dict) else {}
    references = man.get("references") if isinstance(man.get("references"), dict) else {}
    ugc_wgw_man = man.get("ugc_wgw_manifest") if isinstance(man.get("ugc_wgw_manifest"), dict) else {}
    d["provenance"] = {
        "ugc_wgw": man.get("ugc_pacbio_wgw", {}), "engine": man.get("engine", {}), "host": man.get("host"),
        "finished_at": man.get("finished_at"),
        "upstream": {k: {"tag": v.get("tag"), "commit": v.get("commit")} for k, v in upstream.items() if isinstance(v, dict)},
        "workflow": ugc_wgw_man.get("upstream", {}) if isinstance(ugc_wgw_man, dict) else {},
        "references": {k: {"version": v.get("version"), "build": v.get("build"), "source": v.get("source"),
                           "files": v.get("files", [])} for k, v in references.items() if isinstance(v, dict)},
        "containers": safe("containers", src.containers) or sorted({str(c.get("image")) for c in man.get("containers", []) if isinstance(c, dict)}),
    }
    d["qc"] = qc_flags(d, thr)
    return d


def digest_is_fresh(doc: object, src: Sources) -> bool:
    if not isinstance(doc, dict) or doc.get("schema") != DIGEST_SCHEMA:
        return False
    runs = doc.get("runs")
    if not isinstance(runs, dict) or set(runs) != set(src.runs):
        return False
    return all(isinstance(runs.get(s), dict) and runs[s].get("run_id") == r.run_id for s, r in src.runs.items())


# ---- the pages ---------------------------------------------------------------------------------

SUMMARY_CSS = """
body{max-width:none;padding:0}
main{margin-left:var(--nav);padding:24px 32px 64px;max-width:calc(var(--nav) + 1560px)}
.run-meta{color:var(--muted);margin:0 0 4px}
/* the side list: the page's sections as the bands of a chromosome; a band takes a colour only for a status */
nav.side{position:fixed;top:0;bottom:0;left:0;width:var(--nav);display:flex;flex-direction:column;padding:18px 14px 10px;overflow:auto;font-size:12.5px;background:var(--panel);border-right:1px solid var(--line)}
nav.side>*{flex:0 0 auto}
nav.side .brand{margin:0 0 12px;overflow-wrap:anywhere}
nav.side .brand b{display:block;font-size:16px;letter-spacing:-.01em}
nav.side .brand span{color:var(--muted)}
nav.side .chrom>a{position:relative;display:block;padding:5px 30px 5px 32px;line-height:1.25;color:var(--fg);text-decoration:none;border-radius:0 3px 3px 0}
nav.side .chrom>a small{display:block;color:var(--muted);font-size:11px}
nav.side .chrom>a::before{content:"";position:absolute;left:8px;top:0;bottom:0;width:12px;background:var(--band-a)}
nav.side .chrom>a:nth-of-type(even)::before{background:var(--band-b)}
nav.side .chrom>a:first-of-type::before{border-radius:4px 4px 0 0}
nav.side .chrom>a:last-of-type::before{border-radius:0 0 4px 4px}
nav.side .chrom>a.cen::before{left:10px;width:8px}
nav.side .chrom>a[data-status=warn]::before{background:repeating-linear-gradient(135deg,var(--warn) 0 3px,var(--panel) 3px 5px)}
nav.side .chrom>a[data-status=fail]::before{background:var(--bad)}
nav.side .chrom>a .n{position:absolute;right:6px;top:5px;min-width:18px;padding:0 4px;border:1px solid var(--muted);border-radius:5px;font-size:10.5px;font-weight:700;line-height:15px;text-align:center;color:var(--muted);background:var(--panel)}
nav.side .chrom>a[data-status=warn] .n{color:var(--warn-fg);border-color:var(--warn)}
nav.side .chrom>a[data-status=fail] .n{color:var(--on-bad);background:var(--bad);border-color:var(--bad)}
nav.side .chrom>a:hover{background:var(--head)}
nav.side .chrom>a[aria-current]{background:var(--head);font-weight:650}
nav.side .chrom>a[aria-current]::after{content:"";position:absolute;left:4px;top:50%;width:20px;height:6px;margin-top:-3px;border:2px solid var(--accent);border-radius:2px;background:var(--panel)}
nav.side>a{display:block;padding:3px 10px;border-radius:5px;color:var(--fg);text-decoration:none}nav.side>a:hover{background:var(--head)}
nav.side .sub{margin:16px 2px 4px;font-size:12px;font-weight:700;color:var(--muted)}
nav.side input.navfilter{width:100%;margin:2px 0 6px;padding:6px 12px;font:inherit;color:var(--fg);background:var(--bg);border:1px solid var(--line);border-radius:8px}
nav.side .navcount{color:var(--muted);margin:0 6px 4px;font-size:11px}
nav.side .members{flex:1 1 0;min-height:12em;overflow:auto;margin:4px -4px 0;padding:4px;border-top:1px solid var(--line)}
nav.side .members a{display:block;padding:2px 8px;border-radius:5px;color:var(--fg);text-decoration:none;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
nav.side .members a:hover{background:var(--head)}nav.side .members a[hidden]{display:none}
/* a member's dot: pass a small full dot, warn a ring, fail a square: told apart without the colour */
nav.side .dot{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:7px;background:var(--line)}
nav.side .dot-pass{background:var(--ok);transform:scale(.7)}
nav.side .dot-warn{background:var(--panel);box-shadow:inset 0 0 0 2px var(--warn)}
nav.side .dot-fail{background:var(--bad);border-radius:1px}
/* sections: the name in a sticky gutter beside the content; a wide section (class wide) and a narrow window put
   the name in a bar above it and give the content the whole width */
main>section{display:grid;grid-template-columns:var(--gutter) minmax(0,1fr);column-gap:28px;margin-top:40px;padding-top:16px;border-top:1px solid var(--line);scroll-margin-top:12px}
.sec-head{position:sticky;top:14px;align-self:start}
.sec-head h2{margin:0;padding:0;border:0}
.sec-flags{margin:8px 0 0;font-size:12px;line-height:1.5}
.sec-flags span{display:inline-block;margin:0 4px 3px 0;padding:0 8px;border:1px solid transparent;border-radius:5px;font-weight:650;color:var(--muted);background:var(--head)}
.sec-flags .fail{color:var(--on-bad);background:var(--bad)}
.sec-flags .warn{color:var(--warn-fg);background:var(--warn-bg);border-color:var(--warn)}
.sec-body{min-width:0}
.sec-body>:first-child{margin-top:0}
main>section.wide{display:block}
main>section.wide>.sec-head{top:0;z-index:2;display:flex;flex-wrap:wrap;align-items:center;gap:4px 12px;margin:0 -8px 10px;padding:8px;background:var(--bar)}
main>section.wide>.sec-head h2 small{display:inline;margin-left:6px}
main>section.wide>.sec-head .sec-flags{margin:0}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(380px,1fr));gap:12px 28px;align-items:start}
.grid>*{min-width:0}
/* charts: the class names the chart code writes; an outlier is a ring where a member is a dot */
svg.legend{display:block;margin:4px 0;font-family:var(--font)}
.m1{fill:var(--m1)}.m2{fill:var(--m2)}.m3{fill:var(--m3)}.m4{fill:var(--m4)}.m5{fill:var(--m5)}.m6{fill:var(--m6)}
.ln1{stroke:var(--m1);fill:none;stroke-width:1.5}.ln2{stroke:var(--m2);fill:none;stroke-width:2}.ln3{stroke:var(--m4);fill:none;stroke-width:1.5}
.ok{fill:var(--ok)}.warn{fill:var(--warn)}.bad{fill:var(--bad)}.pt{fill:var(--m1);opacity:.8}
.lane{fill:var(--lane)}.iqr{fill:var(--iqr)}.base{stroke:var(--warn)}.thr{stroke:var(--bad)}.axis{stroke:var(--grid)}
svg circle.bad{fill:var(--panel);stroke:var(--bad);stroke-width:2}
svg circle.pt,svg circle.bad{cursor:pointer}
/* the chosen member: a ring around its place in every row; on a sample page the sample itself is a diamond */
svg circle.sel-mark{fill:none;stroke:var(--accent);stroke-width:2.5;pointer-events:none}
svg path.me{fill:var(--accent)}
svg path.me.bad{fill:var(--panel);stroke:var(--bad);stroke-width:2}
svg text.val{fill:var(--fg);font-weight:600}
nav.side .members a.sel{background:var(--head);font-weight:650;box-shadow:inset 3px 0 var(--accent)}
#ugc-explore .controls{display:flex;flex-wrap:wrap;align-items:center;gap:8px 16px;margin:0 0 10px;font-size:12.5px}
#ugc-explore select{font:inherit;padding:5px 8px;max-width:340px;color:var(--fg);background:var(--panel);border:1px solid var(--line);border-radius:8px}
#ugc-explore svg.plot{width:100%;max-width:780px;height:auto;background:var(--panel);border:1px solid var(--line);border-radius:8px;font-family:var(--font);font-size:10px}
#ugc-explore svg.plot circle[data-m]{cursor:pointer}
#ugc-explore .legend{display:flex;flex-wrap:wrap;gap:4px 16px;margin:8px 0;font-size:12px}
nav.side .pager{display:flex;align-items:center;gap:6px;margin:0 0 12px;font-size:12px}
nav.side .pager a{flex:1 1 0;min-width:0;padding:4px 6px;border:1px solid var(--line);border-radius:6px;color:var(--fg);text-decoration:none;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
nav.side .pager a[rel=next]{text-align:right}
nav.side .pager a:hover{background:var(--head)}
nav.side .pager a[hidden]{display:block;visibility:hidden}
nav.side .pager .pos{flex:0 0 auto;color:var(--muted);font-size:11px;text-align:center}
@media (max-width:1180px){
main>section{display:block}
.sec-head{top:0;z-index:2;display:flex;flex-wrap:wrap;align-items:center;gap:4px 12px;margin:0 -8px 10px;padding:8px;background:var(--bar)}
.sec-head h2 small{display:inline;margin-left:6px}
.sec-flags{margin:0}
}
@media (max-width:900px){
nav.side{position:static;width:auto;display:block;padding:12px 16px;border-right:0;border-bottom:1px solid var(--line)}
nav.side .chrom>a{display:inline-block;margin:0 2px 4px 0;padding:4px 10px 8px}
nav.side .chrom>a small{display:none}
nav.side .chrom>a::before,nav.side .chrom>a:first-of-type::before,nav.side .chrom>a:last-of-type::before,nav.side .chrom>a.cen::before{left:0;right:0;top:auto;bottom:0;width:auto;height:4px;border-radius:1px}
nav.side .chrom>a .n{position:static;display:inline-block;margin-left:4px}
nav.side .chrom>a[aria-current]::after{display:none}
nav.side .members{max-height:9em}
.theme-switch{max-width:260px}
main{margin-left:0;padding:16px}
.grid{grid-template-columns:minmax(0,1fr)}
}
@media print{nav.side{display:none}main{margin-left:0}.sec-head,main>section.wide>.sec-head{position:static;background:none}svg circle.sel-mark{display:none}}
"""

# Where a QC flag is shown: the section of the sample page and of the cohort page whose band in the side list takes
# its status. Every asm_* flag belongs to the assembly's section; a flag not named here to the overview (the sample
# page, where the flag table is) or to the members (the cohort page).
FLAG_SECTIONS: dict[str, tuple[str, str]] = {
    "low_depth": ("sec-coverage", "sec-distributions"), "low_mapped": ("sec-reads", "sec-distributions"),
    "low_read_quality": ("sec-reads", "sec-distributions"),
    "sex_mismatch": ("sec-coverage", "sec-sex"), "sex_not_inferred": ("sec-coverage", "sec-sex"),
    "tool_status": ("sec-targeted", "sec-targeted"), "paraphase_coverage": ("sec-targeted", "sec-targeted"),
    "mito_unexplained_high": ("sec-targeted", "sec-targeted"),
    "imprinting_anomalous": ("sec-methylation", "sec-methyl"), "methyl_outlier": ("sec-methylation", "sec-methyl"),
    "cell_composition_outlier": ("sec-methylation", "sec-methyl"),
    "tr_outlier_count_high": ("sec-tr", "sec-tr"),
    "duplicate": ("sec-identity", "sec-identity"), "related": ("sec-identity", "sec-identity"), "related_hub": ("sec-identity", "sec-identity"),
    "pedigree_mismatch": ("sec-identity", "sec-identity"), "het_outlier": ("sec-identity", "sec-identity"),
    "graph_gt_missing_rate": ("sec-assembly", "sec-graph-gt"),
}


def flag_section(code: str, cohort_page: bool) -> str:
    if code.startswith("asm_"):
        return "sec-assembly"
    pair = FLAG_SECTIONS.get(code)
    return pair[1 if cohort_page else 0] if pair else ("sec-members" if cohort_page else "sec-overview")


def status_notes(n_fail: int, n_warn: int) -> list[tuple[str, str]]:
    """The notes under a section's name: how many of its items fail and warn."""
    return ([("fail", f"{n_fail} fail")] if n_fail else []) + ([("warn", f"{n_warn} warn")] if n_warn else [])


# a section title that ends in its stage, "Identity (cohort_qc)": the stage is set small under the name
_STAGE_IN_TITLE = re.compile(r"^(.*\S)\s*\((cohort_[a-z_]+)\)$")


def _title_html(title: str) -> str:
    m = _STAGE_IN_TITLE.match(title)
    return f"{_esc(m.group(1))} <small>{_esc(m.group(2))}</small>" if m else _esc(title)


def _sec(sec_id: str, title: str, body: str, *, wide: bool = False, flags: list[tuple[str, str]] | None = None) -> str:
    """One section of a page: its name (and its stage) in the gutter, its content beside it. `flags` are the
    notes under the name, (kind, text) with kind fail, warn or note: "2 fail", "1 mismatch". `wide` puts the name
    above the content, for a table or a chart that needs the whole width."""
    notes = "".join(f'<span class="{_esc(kind)}">{_esc(text)}</span>' for kind, text in flags or [])
    wide_attr = ' class="wide"' if wide else ""
    return (f'<section id="{sec_id}"{wide_attr}><header class="sec-head"><h2>{_title_html(title)}</h2>'
            + (f'<p class="sec-flags">{notes}</p>' if notes else "") + f'</header><div class="sec-body">{body}</div></section>')


def _cards(items: list[tuple[str, object]]) -> str:
    return '<div class="cards">' + "".join(
        f'<div class="card"><span class="muted">{_esc(k)}</span><b>{v if isinstance(v, Raw) else _esc(v)}</b></div>' for k, v in items) + "</div>"


def _kv(rows: list[list[object]]) -> str:
    return _table(["what", "value"], rows, cls="")


def _nav(brand: str, items: list[tuple[str, str]], extra: str = "", marks: dict[str, tuple[str, int, str]] | None = None, top: str = "") -> str:
    """The side list: the brand ("<id> · <project>" on two lines), the theme switch, the sections as the bands of a
    chromosome, then `extra` (the member finder, the links to cohorts). `marks` gives a section its status: the band
    takes the status ("warn" hatched, "fail" full), with the number of flagged items and what they are as the tooltip.
    `top` goes between the theme switch and the sections (a sample page's previous and next member)."""
    name, _, project = brand.partition(" · ")
    cen = items[len(items) // 3][0] if len(items) >= 3 else None   # the pinch of the centromere: a third of the way down
    links = []
    for sec_id, title in items:
        status, n, tip = (marks or {}).get(sec_id, ("", 0, ""))
        attrs = (' class="cen"' if sec_id == cen else "") + (f' data-status="{_esc(status)}" title="{_esc(tip)}"' if status in ("warn", "fail") else "")
        count = f'<span class="n">{n}</span>' if status in ("warn", "fail") and n else ""
        links.append(f'<a href="#{sec_id}"{attrs}>{_title_html(title)}{count}</a>')
    return (f'<nav class="side"><div class="brand"><b>{_esc(name)}</b>' + (f"<span>{_esc(project)}</span>" if project else "") + "</div>"
            + page_style.THEME_SWITCH + top + f'<div class="chrom">{"".join(links)}</div>{extra}</nav>')


# the member finder of the cohort page's side list: every member is a link; typing narrows the list by id, QC status
# or flag name; Enter opens the first match
NAV_JS = """
document.querySelectorAll('nav.side input.navfilter').forEach(function(inp){var box=inp.parentNode.querySelector('.members');
if(!box)return;var links=Array.from(box.querySelectorAll('a')),count=inp.parentNode.querySelector('.navcount');
function apply(){var q=inp.value.trim().toLowerCase().split(/\\s+/).filter(Boolean),n=0;links.forEach(function(a){
var k=a.dataset.k,hit=q.every(function(w){return k.indexOf(w)>=0;});a.hidden=!hit;n+=hit?1:0;});
if(count)count.textContent=q.length?n+' of '+links.length:links.length+' members';
window.ugc.carry.only=q.length?q.join(' '):null;}
var only=window.ugc.param('only');if(only)inp.value=only;
inp.addEventListener('input',apply);inp.addEventListener('keydown',function(e){if(e.key==='Enter'){
var first=links.find(function(a){return !a.hidden;});if(first)first.click();}});apply();});
"""

# A sample page made with --cohort: the previous and the next member. The links in the page are the cohort's order;
# with the cohort's member list beside the page (<cohort>.summary.members.js) and a filter in the address (?only=fail,
# the text of the cohort page's member finder) they become the previous and next member that matches. Keys: k and j.
PAGER_JS = r"""
(function(){var box=document.querySelector('nav.side .pager');if(!box)return;
var M=window.UGC_MEMBERS,me=box.dataset.me,only=(window.ugc.param('only')||'').trim().toLowerCase();
var prev=box.querySelector('a[rel=prev]'),next=box.querySelector('a[rel=next]'),pos=box.querySelector('.pos');
function set(a,r,before){if(r){a.setAttribute('href',r[0]+'.summary.html');a.textContent=before?'\u2039 '+r[0]:r[0]+' \u203a';a.hidden=false;}else{a.removeAttribute('href');a.hidden=true;}}
if(M&&M.rows&&only){var words=only.split(/\s+/).filter(Boolean),rows=M.rows.filter(function(r){
  var k=(r[0]+' '+r[1]+' '+r[2]).toLowerCase();return r[0]===me||words.every(function(w){return k.indexOf(w)>=0;});});
  var i=rows.findIndex(function(r){return r[0]===me;});
  if(i>=0){set(prev,rows[i-1],true);set(next,rows[i+1],false);pos.textContent=(i+1)+' of '+rows.length;pos.title='only: '+only;box.classList.add('filtered');}
  window.ugc.carry.only=only;}
document.addEventListener('keydown',function(e){if(e.ctrlKey||e.metaKey||e.altKey||(e.target.closest&&e.target.closest('input,textarea,select,button')))return;
  var a=e.key==='j'?next:e.key==='k'?prev:null;if(a&&!a.hidden&&a.getAttribute('href'))a.click();});})();
"""

# The cohort page: a member, or the members of a sequencing run, marked in every chart and table. Chosen by a click
# on a point, by the box above the distributions, by a run's mark button, or by ?m=<id>[,<id>...] in the address
# (the link from a member's own page). A row that draws every member has the point; a row of a large cohort has
# every member's value (data-v, in the order of #ugc-ids).
PICK_JS = r"""
(function(){var ids=null;try{ids=JSON.parse(document.getElementById('ugc-ids').textContent);}catch(e){}
var inp=document.querySelector('input.pick'),cur=[],NS='http://www.w3.org/2000/svg';
function mark(list){document.querySelectorAll('circle.sel-mark').forEach(function(c){c.remove();});
  document.querySelectorAll('.sel').forEach(function(e){e.classList.remove('sel');});
  cur=(list||[]).filter(function(x){return x&&(!ids||ids.indexOf(x)>=0);});var one=cur.length===1?cur[0]:'';
  if(inp&&inp.value!==one)inp.value=one;window.ugc.setParam('m',cur.length&&cur.length<=40?cur.join(','):null);if(!cur.length)return;
  var want={};cur.forEach(function(x){want[x]=ids?ids.indexOf(x):-1;});
  document.querySelectorAll('svg g.row').forEach(function(g){var drawn={};
    g.querySelectorAll('circle[data-m]').forEach(function(c){if(c.dataset.m in want)drawn[c.dataset.m]=c;});
    var vals=g.dataset.v!==undefined?g.dataset.v.split(','):null;
    cur.forEach(function(id){var x=null,y=+g.dataset.yc,d=drawn[id];
      if(d){x=+d.getAttribute('cx');y=+d.getAttribute('cy');}
      else if(vals&&want[id]>=0){var v=vals[want[id]];if(v!==undefined&&v!=='')x=+g.dataset.x0+(+v-+g.dataset.lo)/(+g.dataset.hi-+g.dataset.lo)*+g.dataset.w;}
      if(x===null)return;var c=document.createElementNS(NS,'circle');c.setAttribute('class','sel-mark');
      c.setAttribute('cx',x);c.setAttribute('cy',y);c.setAttribute('r',6.5);g.appendChild(c);});});
  document.querySelectorAll('main td:first-child a').forEach(function(a){if(a.textContent in want)a.closest('tr').classList.add('sel');});
  document.querySelectorAll('nav.side .members a').forEach(function(a){if(a.textContent.trim() in want)a.classList.add('sel');});
  document.querySelectorAll('button.mark').forEach(function(b){if(b.dataset.ids===cur.join(' '))b.classList.add('sel');});}
document.addEventListener('click',function(e){var t=e.target.closest?e.target:null;if(!t)return;
  var c=t.closest('circle[data-m]');if(c){mark(cur.length===1&&cur[0]===c.dataset.m?[]:[c.dataset.m]);return;}
  var b=t.closest('button.mark');if(b){var list=b.dataset.ids.split(' ').filter(Boolean);mark(cur.join(' ')===list.join(' ')?[]:list);}});
if(inp)inp.addEventListener('change',function(){var v=inp.value.trim();mark(v?[v]:[]);});
var m=window.ugc.param('m');if(m)mark(m.split(','));})();
"""

# The explorer page of a cohort: any two metrics of the members against each other, coloured by a grouping. The data
# are in the page (#ugc-data: ids, metrics with a value per member, groups with a label per member); the choice
# lives in the address (?x=&y=&c=&logx=&logy=), so a view can be sent. A click on a point opens the member's page.
EXPLORE_JS = r"""
(function(){var el=document.getElementById('ugc-explore');if(!el)return;var D,ugc=window.ugc;
try{D=JSON.parse(document.getElementById('ugc-data').textContent);}catch(e){return;}
var NS='http://www.w3.org/2000/svg',svg=el.querySelector('svg'),W=780,H=520,L=84,R=16,T=14,B=48,PW=W-L-R,PH=H-T-B;
var sx=el.querySelector('select[name=x]'),sy=el.querySelector('select[name=y]'),sc=el.querySelector('select[name=c]'),
    lx=el.querySelector('input[name=logx]'),ly=el.querySelector('input[name=logy]'),info=el.querySelector('.rho'),legend=el.querySelector('.legend');
var TONES=['m1','m2','m3','m4','m5'],STATUS={pass:'ok',info:'m6',warn:'warn',fail:'bad'};
function fill(sel,items,cur){items.forEach(function(m){var o=document.createElement('option');o.value=m.key;o.textContent=m.label;sel.appendChild(o);});
  if(cur&&items.some(function(m){return m.key===cur;}))sel.value=cur;}
function find(items,key){for(var i=0;i<items.length;i++)if(items[i].key===key)return items[i];return null;}
function show(v,m){return v.toLocaleString('en-US',{minimumFractionDigits:m.digits,maximumFractionDigits:m.digits})+(m.unit||'');}
function node(name,attrs,text){var e=document.createElementNS(NS,name);for(var k in attrs)e.setAttribute(k,attrs[k]);if(text!==undefined)e.textContent=text;return e;}
function ticks(lo,hi){var raw=(hi-lo)/5,mag=Math.pow(10,Math.floor(Math.log10(raw))),step=[1,2,5,10].map(function(m){return m*mag;}).filter(function(s){return s>=raw;})[0]||10*mag,
  out=[];for(var t=Math.ceil(lo/step)*step;t<=hi+step*1e-9;t+=step)out.push(+t.toPrecision(12));return out;}
function ranks(a){var idx=a.map(function(v,i){return [v,i];}).sort(function(p,q){return p[0]-q[0];}),r=new Array(a.length),i=0;
  while(i<idx.length){var j=i;while(j+1<idx.length&&idx[j+1][0]===idx[i][0])j++;for(var k=i;k<=j;k++)r[idx[k][1]]=(i+j)/2+1;i=j+1;}return r;}
function spearman(xs,ys){var n=xs.length;if(n<3)return null;var a=ranks(xs),b=ranks(ys),ma=0,mb=0;
  for(var i=0;i<n;i++){ma+=a[i];mb+=b[i];}ma/=n;mb/=n;var sab=0,saa=0,sbb=0;
  for(i=0;i<n;i++){sab+=(a[i]-ma)*(b[i]-mb);saa+=(a[i]-ma)*(a[i]-ma);sbb+=(b[i]-mb)*(b[i]-mb);}return saa&&sbb?sab/Math.sqrt(saa*sbb):null;}
fill(sx,D.metrics,ugc.param('x'));fill(sy,D.metrics,ugc.param('y')||(D.metrics[1]||D.metrics[0]).key);
fill(sc,[{key:'',label:'nothing'}].concat(D.groups),ugc.param('c')===null?'status':ugc.param('c'));
lx.checked=ugc.param('logx')==='1';ly.checked=ugc.param('logy')==='1';
var marked={};(ugc.param('m')||'').split(',').filter(Boolean).forEach(function(x){marked[x]=1;});
function draw(){var mx=find(D.metrics,sx.value),my=find(D.metrics,sy.value),g=find(D.groups,sc.value),pts=[];
  D.ids.forEach(function(id,i){var x=mx.v[i],y=my.v[i];if(x===null||y===null||(lx.checked&&x<=0)||(ly.checked&&y<=0))return;
    pts.push({id:id,x:lx.checked?Math.log10(x):x,y:ly.checked?Math.log10(y):y,rx:x,ry:y,c:g?String(g.v[i]===null||g.v[i]===''?'unknown':g.v[i]):''});});
  svg.textContent='';legend.textContent='';
  ['x','y','c'].forEach(function(k,n){ugc.setParam(k,[sx,sy,sc][n].value||null);});ugc.setParam('logx',lx.checked?'1':null);ugc.setParam('logy',ly.checked?'1':null);
  if(!pts.length){info.textContent='No member has both values.';return;}
  var xs=pts.map(function(p){return p.x;}),ys=pts.map(function(p){return p.y;}),x0=Math.min.apply(null,xs),x1=Math.max.apply(null,xs),
      y0=Math.min.apply(null,ys),y1=Math.max.apply(null,ys);
  if(x1<=x0){x0-=1;x1+=1;}if(y1<=y0){y0-=1;y1+=1;}var px=(x1-x0)*.05,py=(y1-y0)*.05;x0-=px;x1+=px;y0-=py;y1+=py;
  function X(v){return L+(v-x0)/(x1-x0)*PW;}function Y(v){return T+PH-(v-y0)/(y1-y0)*PH;}
  ticks(x0,x1).forEach(function(t){svg.appendChild(node('line',{x1:X(t),y1:T,x2:X(t),y2:T+PH}));
    svg.appendChild(node('text',{x:X(t),y:T+PH+14,'text-anchor':'middle'},show(lx.checked?Math.pow(10,t):t,mx)));});
  ticks(y0,y1).forEach(function(t){svg.appendChild(node('line',{x1:L,y1:Y(t),x2:L+PW,y2:Y(t)}));
    svg.appendChild(node('text',{x:L-6,y:Y(t)+3,'text-anchor':'end'},show(ly.checked?Math.pow(10,t):t,my)));});
  svg.appendChild(node('text',{x:L+PW/2,y:H-8,'text-anchor':'middle','font-weight':600},mx.label+(lx.checked?' (log scale)':'')));
  svg.appendChild(node('text',{x:14,y:T+PH/2,'text-anchor':'middle','font-weight':600,transform:'rotate(-90 14 '+(T+PH/2)+')'},my.label+(ly.checked?' (log scale)':'')));
  var count={};pts.forEach(function(p){count[p.c]=(count[p.c]||0)+1;});
  var cats=Object.keys(count).sort(function(a,b){return count[b]-count[a]||(a<b?-1:1);}),cls={};
  cats.forEach(function(c,i){cls[c]=!g?'pt':g.key==='status'?(STATUS[c]||'m6'):(i<TONES.length?TONES[i]:'m6');});
  pts.forEach(function(p){var c=node('circle',{'class':cls[p.c],'data-m':p.id,cx:X(p.x).toFixed(1),cy:Y(p.y).toFixed(1),r:3.5,'fill-opacity':.85});
    c.appendChild(node('title',{},p.id+': '+show(p.rx,mx)+', '+show(p.ry,my)+(p.c?' ('+p.c+')':'')));svg.appendChild(c);
    if(marked[p.id])svg.appendChild(node('circle',{'class':'sel-mark',cx:X(p.x).toFixed(1),cy:Y(p.y).toFixed(1),r:7}));});
  var rho=spearman(xs,ys);info.textContent=pts.length+' of '+D.ids.length+' members have both values'+(rho===null?'':'; Spearman rank correlation '+rho.toFixed(2));
  if(g)cats.forEach(function(c,i){var s=document.createElement('span');s.innerHTML='<svg width="10" height="10" viewBox="0 0 10 10"><circle class="'+cls[c]+'" cx="5" cy="5" r="3.5"/></svg> ';
    s.appendChild(document.createTextNode(c+' ('+count[c]+')'+(i>=TONES.length&&g.key!=='status'&&i===TONES.length?' and the groups after it share this colour':'')));legend.appendChild(s);});}
svg.addEventListener('click',function(e){var c=e.target.closest?e.target.closest('circle[data-m]'):null;if(!c)return;
  var set={theme:document.documentElement.getAttribute('data-theme')};for(var k in ugc.carry)set[k]=ugc.carry[k];location.href=ugc.href(c.dataset.m+'.summary.html',set);});
[sx,sy,sc,lx,ly].forEach(function(e){e.addEventListener('change',draw);});draw();})();
"""

# the band of the section in view is marked on the chromosome of the side list
SECTION_JS = """
(function(){var links={};document.querySelectorAll('nav.side .chrom>a[href^="#"]').forEach(function(a){links[a.getAttribute('href').slice(1)]=a;});
if(!('IntersectionObserver' in window))return;
var io=new IntersectionObserver(function(es){es.forEach(function(e){if(!e.isIntersecting)return;
for(var k in links)links[k].removeAttribute('aria-current');var a=links[e.target.id];if(a)a.setAttribute('aria-current','true');});},{rootMargin:'-10% 0px -80% 0px'});
document.querySelectorAll('main section[id]').forEach(function(s){io.observe(s);});})();
"""


TOOL_NAMES = {"pbmm2": "pbmm2", "pbweave": "pbweave", "pbalign": "pbalign", "deepvariant": "DeepVariant",
              "parabricks_deepvariant": "Parabricks DeepVariant", "pbdv": "pbdv", "external": "external"}
DEFAULT_TOOLS = "pbmm2 + deepvariant"


def member_tools(db: DB, digest: dict[str, object]) -> dict[str, str]:
    """The aligner and small-variant caller behind a member's results: the `tools` block its first per-sample run
    recorded (0.19.0), else what every earlier run used (pbmm2 and DeepVariant; `external` for what came with a bam or
    vcf sample). Read from the state database when a page is made: the per-sample digest does not carry it, so no
    digest is rebuilt for it. `label` is the pair as one string, the key cohorts are grouped by."""
    runs: dict[str, dict[str, object]] = digest.get("runs") or {}  # type: ignore[assignment]
    kind = str((digest.get("sample") or {}).get("entry_kind") or "reads")  # type: ignore[union-attr]
    tools: dict[str, str] = {"aligner": "pbmm2" if kind == "reads" else "external",
                             "small_variant_caller": "external" if kind == "vcf" else "deepvariant"}
    for stage in ("singleton", "upstream", "intake"):
        ref = runs.get(stage)
        run = db.get_run(str(ref.get("run_id"))) if isinstance(ref, dict) and ref.get("run_id") else None
        recorded = run.meta.get("tools") if run is not None else None
        if isinstance(recorded, dict):
            tools = {k: str(v) for k, v in recorded.items()}
            break
    tools["label"] = f"{tools.get('aligner')} + {tools.get('small_variant_caller')}"
    return tools


def _tools_html(tools: dict[str, str]) -> str:
    aligner, caller = tools.get("aligner", ""), tools.get("small_variant_caller", "")
    device = f" on {tools['small_variant_device']}" if tools.get("small_variant_device") and caller != "external" else ""
    preview = [TOOL_NAMES.get(t, t) for t in (aligner, caller) if t in PREVIEW_TOOLS]
    note = (f" {' and '.join(preview)} {'are' if len(preview) > 1 else 'is'} from PacBio's pblab, which PacBio marks Preview; "
            "the default tools are pbmm2 and DeepVariant.") if preview else ""
    return (f"<p class='small'><b>Aligner and small-variant caller</b>: {_esc(TOOL_NAMES.get(aligner, aligner))}; "
            f"{_esc(TOOL_NAMES.get(caller, caller))}{_esc(device)}.{_esc(note)}</p>")


def _cell_row_html(row: dict[str, object], cohort_id: str | None) -> str:
    """A member's cell-type composition on its page: its fractions of 1% and more beside the cohort's medians, joined
    from the cohort digest when the page is made (cohort_methyl's deconvolution; nothing in the member's own digest)."""
    fractions: dict[str, float] = row.get("fractions") or {}  # type: ignore[assignment]
    medians: dict[str, float] = row.get("medians") or {}  # type: ignore[assignment]
    items = [(c, 100 * float(v), f"(cohort median {100 * float(medians.get(c, 0.0)):.0f}%)") for c, v in sorted(fractions.items(), key=lambda kv: -kv[1])
             if float(v) >= 0.01]
    if not items:
        return ""
    groups = ", ".join(f"{g} {100 * float(v):.0f}%" for g, v in list((row.get("groups") or {}).items())[:3])  # type: ignore[union-attr]
    flag = " This member is flagged <code>cell_composition_outlier</code>." if row.get("flagged") else ""
    return ("<h3>Cell-type composition (methbat deconvolve" + (f", cohort {_esc(cohort_id)}" if cohort_id else "") + ")</h3>"
            + sv.bars_h(items, width=420, label_w=170, vmax=100.0, digits=0, unit="%")
            + f"<p class='small muted'>An estimate for research, not a blood count: the member's 5mC pileup as a mixture of the atlas's cell types. Lineages: "
              f"{_esc(groups)}; distance from the cohort's median composition {_esc(sv.fmt(row.get('distance'), 2))} (0 = the median, 1 = nothing shared)."
              f"{flag} Fractions of a few percent in unrelated tissues are the method's noise.</p>")


def member_nav(rows: list[dict[str, object]]) -> str:
    """The side list of a cohort page: every member present, in the cohort's order, each with a dot for its QC status
    (fail, warn) and its flags as the tooltip, under a box that narrows the list as one types an id, a status or a
    flag name. About 150 bytes per member."""
    if not rows:
        return ""
    links = []
    for r in rows:
        sid, status = str(r["id"]), str(r.get("qc_status") or "")
        flags = [str(f) for f in (r.get("flags") or [])]
        other = str(r.get("tools") or "")
        key = " ".join([sid.lower(), status, *flags, *([other] if other and other != DEFAULT_TOOLS else [])])
        tip = f"{status}: {', '.join(flags)}" if flags else status
        links.append(f'<a href="{_esc(sid)}.summary.html" data-k="{_esc(key)}" title="{_esc(tip)}">'
                     f'<span class="dot dot-{_esc(status)}"></span>{_esc(sid)}</a>')
    return (f"<div class='sub'>members</div>"
            f'<input class="navfilter" type="search" placeholder="find: id, status or flag" aria-label="find a member by id, QC status or flag">'
            f"<div class='navcount'>{len(rows)} members</div><div class='members'>{''.join(links)}</div>")


def _page(title: str, nav: str, body: str, *, before_script: str = "") -> str:
    """The page. The scripts follow what the page holds: the member finder with the member list, the pager with a
    sample page's previous and next member, the member picker with the cohort page's box. `before_script` is HTML
    put before the page's script (a data block, the script tag of a file beside the page)."""
    scripts = (REPORT_JS + (NAV_JS if "navfilter" in nav else "") + (PAGER_JS if 'class="pager"' in nav else "")
               + (PICK_JS if 'class="pick"' in body else "") + (EXPLORE_JS if 'id="ugc-explore"' in body else "") + SECTION_JS)
    return (f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width, initial-scale=1'>"
            f"<title>{_esc(title)}</title><style>{REPORT_CSS}{SUMMARY_CSS}</style><script>{page_style.HEAD_JS}</script></head>"
            f"<body>{nav}<main>{body}</main>{before_script}"
            f"<script>{scripts}</script></body></html>")


def _clip(text: str, n: int) -> Raw:
    """A cell that shows at most n characters, the whole text as a tooltip."""
    if len(text) <= n:
        return Raw(_esc(text))
    return Raw(f'<span title="{_esc(text)}">{_esc(text[: n - 1])}…</span>')


def _status_badge(status: str) -> Raw:
    return Raw(f'<span class="status status-{_esc(status)}">{_esc(status)}</span>')


def _imprinting_html(imp: dict[str, object]) -> str:
    """The methbat report of the sample's imprinting regions (0.16.0), or a note when the run predates it."""
    if not imp:
        return "<p class='small muted'>No imprinting report (methbat report) in this run: a run from before 0.16; cohort_methyl makes one for the cohort.</p>"
    regions: list[dict[str, object]] = imp.get("regions", []) or []  # type: ignore[assignment]
    badge = {"PASS": "pass", "Inconclusive": "info", "Anomalous": "warn", "AnomalousQcWarning": "warn"}
    rows = [[r.get("region"), Raw(f"<span class='flag-{badge.get(str(r.get('summary')), 'info')}'>{_esc(r.get('summary'))}</span>"),
             r.get("warnings"), r.get("observed"), sv.fmt(r.get("combined"), 1), sv.fmt(r.get("delta"), 1), sv.fmt(r.get("phased_sites")), sv.fmt(r.get("coverage"))]
            for r in regions]
    return ("<h3>Imprinting regions (methbat report)</h3>"
            + _cards([("regions", imp.get("n")), ("PASS", imp.get("pass")), ("inconclusive", imp.get("inconclusive")),
                      ("anomalous", imp.get("anomalous")), ("anomalous with a QC warning", imp.get("anomalous_qc"))])
            + _table(["region", "result", "QC warnings", "observed", "combined methylation %", "haplotype delta", "phased sites", "coverage"], rows)
            + "<p class='small muted'>Expected: allele-specific methylation at every region (MethBat's imprinting targets, Mackay et al. 2022). "
            "<code>Inconclusive</code> with <code>LowHaplotypeCoverage</code> or <code>LowPhasedSites</code> is a phasing or coverage question, not biology; "
            "<code>Anomalous</code> without a warning is a loss of imprinting worth a look (<code>imprinting_anomalous</code>).</p>")


def _flags_table(qc: dict[str, object]) -> str:
    flags: list[dict[str, object]] = qc.get("flags", [])  # type: ignore[assignment]
    if not flags:
        return "<p>No flags: every check passed.</p>"
    rows = [[_status_badge(str(f["severity"])), f["code"], f["message"],
             sv.fmt(f.get("value"), 2) if isinstance(f.get("value"), (int, float)) else (f.get("value") or ""),
             sv.fmt(f.get("threshold"), 2) if isinstance(f.get("threshold"), (int, float)) else (f.get("threshold") or ""),
             Raw(page_help.inline(page_help.flag_action(str(f["code"]))))] for f in flags]
    return _table(["severity", "flag", "message", "value", "threshold", "what to do"], rows, cls="", row_status=[str(f["severity"]) for f in flags])


GENES_NOTE = ("A research aid, not a clinical report: it says how well the data cover each gene of the list, not whether a gene carries a "
              "variant of consequence.")


def gene_state(row: dict[str, object]) -> dict[str, bool | None]:
    """What a gene's row amounts to: covered, in one phase block, assembled on both haplotypes (None: no such
    result), and whether sawfish gives it another copy number than expected or a large structural variant
    (sp.GENOME_LARGE_SV or more) touches it. Small variants in a gene are the rule, not a finding."""
    covered, phased, asm = row.get("covered"), row.get("phased"), row.get("asm_both")
    return {"covered": (float(covered) >= GENE_COVERED_MIN) if isinstance(covered, (int, float)) else None,
            "phased": (float(phased) >= GENE_PHASED_MIN) if isinstance(phased, (int, float)) else None,
            "assembled": (float(asm) >= GENE_ASM_MIN) if isinstance(asm, (int, float)) else None,
            "cn": bool(row.get("cn")), "sv": bool(row.get("svs_large"))}


def gene_dicts(block: dict[str, object] | None) -> list[dict[str, object]]:
    cols: list[str] = (block or {}).get("columns") or []  # type: ignore[assignment]
    return [dict(zip(cols, r)) for r in (block or {}).get("rows") or []]  # type: ignore[union-attr]


def _genes_html(block: dict[str, object], depth_mean: object) -> str:
    """The sample page's gene table: the cards, the genes worth a look (not covered, another copy number than
    expected, a large structural variant, not assembled on both haplotypes), and every gene folded."""
    rows = gene_dicts(block)
    if not rows:
        return "<p class='muted'>No gene of the list has a depth window in this sample.</p>"
    states = [gene_state(r) for r in rows]
    have_phase = any(s["phased"] is not None for s in states)
    have_asm = any(s["assembled"] is not None for s in states)
    mean = sv.finite(depth_mean)

    def pct(v: object) -> str:
        return f"{100 * float(v):.1f}%" if isinstance(v, (int, float)) else "–"

    def line(r: dict[str, object]) -> list[object]:
        rel = f" ({float(r['depth']) / mean:.2f} of the mean)" if mean and isinstance(r.get("depth"), (int, float)) else ""
        blocks = r.get("phase_blocks")
        return ([r["gene"], f"{r['chrom']}:{sv.fmt(r['start'])}", sv.fmt_bp(sv.finite(r["end"]) - sv.finite(r["start"])), sv.fmt(r.get("depth"), 1, "x") + rel,
                 pct(r.get("covered")), sv.fmt(r.get("depth_min"), 1, "x")]
                + ([("no block" if blocks == 0 else f"{pct(r.get('phased'))} in one of {sv.fmt(blocks)}" if sv.finite(blocks) > 1 else pct(r.get("phased")))
                    if blocks is not None else "–", pct(r.get("roh")) if sv.finite(r.get("roh")) else ""] if have_phase else [])
                + [r.get("cn") or "", r.get("svs") or ""]
                + ([pct(r.get("asm_both")), pct(r.get("asm_reliable"))] if have_asm else []))

    head = (["gene", "position", "length", "mean depth", f"windows at {sp.GENE_MIN_DEPTH:g}x or more", "lowest window"]
            + (["in one phase block", "in a run of homozygosity"] if have_phase else [])
            + ["copy number other than expected", "structural variants (PASS)"] + (["both haplotypes assembled", "assembled reliably"] if have_asm else []))
    look = [r for r, s in zip(rows, states) if s["covered"] is False or s["cn"] or s["sv"] or s["assembled"] is False]
    n = len(rows)
    cards = ([("genes in the list", sv.fmt(n)), (f"covered ({100 * GENE_COVERED_MIN:g}% of windows at {sp.GENE_MIN_DEPTH:g}x)", sv.fmt(sum(1 for s in states if s["covered"])))]
             + ([(f"in one phase block ({100 * GENE_PHASED_MIN:g}% of the gene)", sv.fmt(sum(1 for s in states if s["phased"])))] if have_phase else [])
             + [(f"with a structural variant of {sv.fmt_bp(sp.GENOME_LARGE_SV)} or more", sv.fmt(sum(1 for s in states if s["sv"]))),
                ("copy number other than expected", sv.fmt(sum(1 for s in states if s["cn"])))]
             + ([(f"assembled on both haplotypes ({100 * GENE_ASM_MIN:g}%)", sv.fmt(sum(1 for s in states if s["assembled"])))] if have_asm else []))
    return (f"<p class='small muted'>{_esc(GENES_NOTE)} The list: <code>{_esc(block.get('list'))}</code>.</p>" + _cards(cards)
            + "<h3>Genes worth a look</h3>"
            + (_table(head, [line(r) for r in look]) if look else "<p>None: every gene is covered, at the expected copy number, with no large structural variant in it"
               + (" and assembled on both haplotypes" if have_asm else "") + ".</p>")
            + f"<details><summary>all {n} genes</summary>" + _table(head, [line(r) for r in rows]) + "</details>"
            + "<p class='small muted'>Depth is the mean of the 500 bp windows that overlap the gene's span, introns included. A gene is in one phase block "
              "when one block of HiPhase spans it; \"no block\" means no heterozygous variant was phased there, as in a homozygous stretch. Copy number "
              "is sawfish's, from depth, against 2 (1 on chrX and chrY of a male sample). The structural variants are the PASS calls that overlap the "
              f"span: every genome has small ones in most long genes, so only one of {sv.fmt_bp(sp.GENOME_LARGE_SV)} or more puts a gene among those worth "
              "a look. Not listed here: paralogous genes, where reads "
              "of one copy can map to the other and depth alone looks fine (the targeted callers' section has those the pipeline resolves).</p>")


def _sequencing_html(seq: dict[str, object], uses: dict[str, int] | None = None) -> str:
    """Where and when the sample was sequenced, from its BAM's read groups (the table of facts)."""
    return _sequencing_parts(seq, uses)[0]


def _movies_html(seq: dict[str, object], uses: dict[str, int] | None = None, reads: dict[str, object] | None = None) -> str:
    """Each movie of the sample with its run, SMRT cell and use and, where the project has the sample's read files per
    movie, what the sample got from it: a table as wide as the section. `reads`: the digest's read statistics, to
    set the files' sum beside what was counted in the aligned reads."""
    return _sequencing_parts(seq, uses, reads)[1]


def _sequencing_parts(seq: dict[str, object], uses: dict[str, int] | None = None, reads: dict[str, object] | None = None) -> tuple[str, str]:
    """(the facts, the movies). `uses`: movie -> which load of its SMRT cell it is, as the cohort counts it (a page
    made with --cohort)."""
    if not seq.get("movies"):
        return "", ""
    cells: list[dict[str, str]] = [c for c in seq.get("cells") or [] if isinstance(c, dict) and c.get("cell_id")]  # type: ignore[union-attr]
    cell_ids = list(dict.fromkeys(str(c.get("cell_id")) for c in cells))
    # what the sample's read files hold per movie, and so per use of a cell
    files: list[dict[str, object]] = [f for f in seq.get("inputs") or [] if isinstance(f, dict)]  # type: ignore[union-attr]
    per_movie = {m: sp.pool_yields(f for f in files if f.get("movie") == m) for m in {str(f.get("movie")) for f in files if f.get("movie")}}
    total = sum(int(y["bases"]) for y in per_movie.values() if y)  # type: ignore[call-overload]
    have_yield = bool(total) and all(per_movie.get(str(c.get("movie"))) for c in cells) and bool(cells)
    exact = all(bool(y and y.get("reads_exact")) for y in per_movie.values())
    all_exact = bool(per_movie) and all(bool(y and y.get("bases_exact")) for y in per_movie.values())   # the index gave every read's length
    basis = "bases" if all_exact or not exact else "reads"   # what is exact is compared; with nothing exact, the estimated bases
    whole = sum(int(y[basis]) for y in per_movie.values() if y)  # type: ignore[call-overload]

    def held(movie: object) -> list[object]:
        y = per_movie.get(str(movie)) if have_yield else None
        if not y:
            return []
        return [sv.fmt(y["reads"]), f"{100 * int(y[basis]) / whole:.1f} %",  # type: ignore[call-overload]
                Raw(f'<span data-v="{int(y["bases"])}">{_esc(sv.fmt_bp(y["bases"]))}</span>'),  # type: ignore[call-overload]
                sv.fmt(y["mean_read_length"])] + ([sv.fmt(y.get("n50"))] if all_exact else []) + [sv.fmt(y["quality"], 1)]

    cell_rows = [[c.get("movie"), c.get("run_id") or "–", c.get("cell_id"), sv.fmt((uses or {}).get(str(c.get("movie")))) if uses else "–"]
                 + held(c.get("movie")) for c in cells]
    by_use: dict[int, int] = {}
    if have_yield and uses:
        for c in cells:
            use = uses.get(str(c.get("movie")))
            if use:
                by_use[use] = by_use.get(use, 0) + int(per_movie[str(c.get("movie"))][basis])  # type: ignore[index, call-overload]
    use_line = (f"<p class='small'>Share of the sample's {basis} by use of the cell: "
                + ", ".join(f"use {u} <b>{100 * b / sum(by_use.values()):.0f}&nbsp;%</b>" for u, b in sorted(by_use.items())) + ".</p>") if len(by_use) > 1 else ""
    # the files' sum beside the count over the sample's aligned reads: how far the estimate from each file's start is off
    counted, mean_len = sv.finite((reads or {}).get("read_count")), sv.finite((reads or {}).get("read_length_mean"))
    files_reads = sum(int(y["reads"]) for y in per_movie.values() if y)  # type: ignore[call-overload]
    check = ""
    if have_yield and counted > 0 and mean_len > 0 and all_exact:
        check = (f" The files hold {sv.fmt(files_reads)} reads and {sv.fmt_bp(total)}; the sample's aligned reads are {sv.fmt(counted)} "
                 f"with {sv.fmt_bp(counted * mean_len)}.")
    elif have_yield and counted > 0 and mean_len > 0:
        check = (f" <b>How far off:</b> the files hold {sv.fmt(files_reads)} reads, the sample's aligned reads are {sv.fmt(counted)}; "
                 f"the bases estimated for the files are {sv.fmt_bp(total)}, the aligned reads have {sv.fmt_bp(counted * mean_len)}: "
                 f"the estimate is {100 * total / (counted * mean_len):.0f}&nbsp;% of what is there.")

    def join(key: str) -> str:
        return ", ".join(str(x) for x in seq.get(key) or []) or "–"  # type: ignore[union-attr]

    facts = ("<div><h3>Sequencing</h3>" + _kv([
        ["instrument", f"{join('instruments')} ({join('models')})"], ["dates", join("dates")],
        ["movies", f"{len(seq.get('movies') or [])}: {join('movies')}"]]  # type: ignore[arg-type]
        + ([["SMRT cells", f"{len(cell_ids)}: {', '.join(cell_ids)}"]] if cell_ids else []) + [
        ["chemistry", join("chemistry")], ["binding kit / sequencing kit", f"{join('binding_kits')} / {join('sequencing_kits')}"],
        ["basecaller", join("basecallers")]])
        + "<p class='small muted'>From the read groups of the sample's BAM. A movie is one load of one SMRT cell; on the cohort page the members are grouped by load.</p></div>")
    movies = ((("<details" + (" open" if have_yield else "") + "><summary>"
            + _esc(f"Each movie's run, SMRT cell and use ({len(cell_rows)})" + (", and what the sample got from it" if have_yield else "")) + "</summary>"
            + _table(["movie", "run", "SMRT cell", "use"]
                     + ((["reads", f"share of {basis}", "bases", "mean read length", "read N50", "read quality"] if all_exact else
                         ["reads", f"share of {basis}", "bases, estimated", "read length, first reads", "read quality, first reads"]) if have_yield else []),
                     cell_rows, cls="sortable" if have_yield else "")
            + use_line
            + "<p class='small muted'>A cell that is loaded again keeps its id. The use is counted by the cohort among the movies it holds"
            + ("" if uses else "; this page was made without one") + "."
            + ((" The figures are those of the sample's read files as the project recorded them"
                + (", all exact: each file's index holds every read's length and quality (the quality is the file's median)."
                   if all_exact else
                   ": the read count is " + ("exact (from each file's index)" if exact else "estimated from the file's size where it has no .pbi index")
                   + "; the bases are the reads times the mean length of the file's first 1,000 reads and the quality is the median of those reads, "
                     "both estimates, since a file's first reads are not typical of it (ugc-wgw samples check of this version takes them from the "
                     "index, exactly, where there is one).")
                + check)
               if have_yield else "")
            + "</p></details>") if cell_rows else ""))
    return facts, movies


def _software_sections(prov: dict[str, object], tools: list[dict[str, object]], project_url: str, versions_note: str = "") -> str:
    containers = set(prov.get("containers", []))  # type: ignore[arg-type]
    tool_rows = []
    for t in tools:
        digest = str(t.get("digest") or "")
        tag = f"{t['tool']}:{t['version']}"
        in_run = any(digest in c for c in containers) if digest else (any(tag in c for c in containers) or None)
        tool_rows.append([t["tool"], t["version"], t.get("build") or "", Raw(f"<code>{_esc(digest[:12])}</code>") if digest else "",
                          "yes" if in_run else ("–" if in_run is None else "no"), Raw("<br>".join(_esc(f) for f in t.get("files", [])))])  # type: ignore[union-attr]
    engine: dict[str, object] = prov.get("engine", {})  # type: ignore[assignment]
    ugc: dict[str, object] = prov.get("ugc_wgw", {})  # type: ignore[assignment]
    wf = prov.get("workflow", {})
    wf_rows: list[list[object]] = [["ugc-pacbio-wgw", f"{ugc.get('version', '')} ({ugc.get('git_commit', '')})"]]
    for name, u in sorted(prov.get("upstream", {}).items()):  # type: ignore[union-attr]
        wf_rows.append([f"upstream {name}", f"{u.get('tag', '')} ({str(u.get('commit', ''))[:12]})"])
    if isinstance(wf, dict) and wf:
        wf_rows.append(["upstream workflow", f"{wf.get('workflow_name', '')} {wf.get('workflow_version', '')}"])
    for name, r in sorted(prov.get("references", {}).items()):  # type: ignore[union-attr]
        wf_rows.append([f"reference bundle {name}", f"{r.get('version', '')} {r.get('build') or ''} · {r.get('source') or ''}"])
    for k, v in sorted(engine.items()):
        wf_rows.append([f"engine {k}", str(v)])
    wf_rows.append(["run host", str(prov.get("host") or "")])
    wf_rows.append(["project", Raw(f'<a href="{_esc(project_url)}">{_esc(project_url)}</a>')])
    ref_files = []
    for name, r in sorted(prov.get("references", {}).items()):  # type: ignore[union-attr]
        for f in r.get("files", []) or []:
            if isinstance(f, dict):
                ref_files.append([name, f.get("name", ""), sv.fmt(f.get("bytes")), Raw(f"<code>{_esc(f.get('md5') or f.get('sha256') or '')}</code>")])
    body = ("<h3>Tools</h3><p class='small muted'>Versions as pinned in the WDL task definitions of this code version; "
            "the digest column is the container image; 'in run' says whether that image is in the run's manifest." + _esc(versions_note) + "</p>"
            + '<div class="wrap">' + _table(["tool", "version", "build", "image digest", "in run", "defined in"], tool_rows) + "</div>"
            + "<h3>Workflow and references</h3>" + _kv(wf_rows)
            + ("<details><summary>reference files</summary>" + _table(["bundle", "file", "bytes", "checksum"], ref_files, cls="") + "</details>" if ref_files else "")
            + "<h3>Citations</h3><ul class='plain small'>" + "".join(f"<li><b>{_esc(n)}</b>: {_esc(c)}</li>" for n, c in CITATIONS) + "</ul>"
            + "<p class='small muted'>The workflow itself: HiFi-human-WGS-WDL and this composition layer (above). Please cite the tools whose results you use.</p>")
    return body


def _assembly_html(asm: dict[str, object]) -> str:
    """The sample page's Assembly section: contiguity, Flagger composition, trio QC, the chromosomes, the karyotype's
    evidence, both callers with their spectra, the reliable region and the concordance with the read-based calls."""
    haps: list[dict[str, object]] = asm.get("haplotypes", [])  # type: ignore[assignment]
    parents: dict[str, object] = asm.get("parents") or {}  # type: ignore[assignment]
    head = (f"<p class='muted'>{'trio-binned' if asm.get('trio') else 'single-sample'} {_esc(str(asm.get('assembler') or 'hifiasm'))}"
            + (f" {_esc(str(asm.get('assembler_version')))}" if asm.get("assembler_version") else "") + " assembly"
            + (f"; hap1 follows {_esc(str(parents.get('hap1')))}, hap2 follows {_esc(str(parents.get('mat') or parents.get('hap2')))}" if parents.get("hap1") else "")
            + ("; pbhifiasm is from PacBio's pblab, which PacBio marks Preview; the default assembler is hifiasm" if asm.get("assembler") in PREVIEW_TOOLS else "")
            + ("; the reads were put on the assembly with pbalign (pblab, Preview) where the default is minimap2" if asm.get("read_aligner") in PREVIEW_TOOLS else "")
            + "</p>")

    def st(h: dict[str, object]) -> dict[str, object]:
        return h.get("stats") if isinstance(h.get("stats"), dict) else {}  # type: ignore[return-value]

    hap_rows = [[h["name"], sv.fmt_bp(st(h).get("total_length")), sv.fmt(st(h).get("n_sequences")),
                 sv.fmt_bp(st(h).get("n50")) if st(h).get("n50") else "–", sv.fmt(st(h).get("l50")) if st(h).get("l50") else "–",
                 sv.fmt_bp(st(h).get("aun")),
                 f"{sv.fmt((h.get('lowq') or {}).get('n'))} ({sv.fmt_bp((h.get('lowq') or {}).get('bp'))})" if h.get("lowq") else "–"] for h in haps]  # type: ignore[union-attr]
    body = head + _table(["haplotype", "total length", "contigs", "NG50", "LG50", "auNG", "low-quality regions (hifiasm)"], hap_rows, cls="")
    body += "<p class='small muted'>NG50, LG50 and auNG are against a 3.1 Gb genome (calN50 -L3.1g), not the assembly's own length.</p>"
    prim: dict[str, object] = asm.get("primary") or {}  # type: ignore[assignment]
    pst: dict[str, object] = prim.get("stats") or {}  # type: ignore[assignment]
    if pst:
        body += ("<p class='small'>Primary contigs (one assembly that switches between the haplotypes, kept beside the two): "
                 f"{_esc(sv.fmt_bp(pst.get('total_length')))} in {_esc(sv.fmt(pst.get('n_sequences')))} contigs"
                 + (f", NG50 {_esc(sv.fmt_bp(pst.get('n50')))}" if pst.get("n50") else "") + ".</p>")
    ra: dict[str, object] = asm.get("read_alignment") or {}  # type: ignore[assignment]
    if ra:
        sites = ra.get("cpg_sites")
        body += ("<p class='small'>Reads on this assembly: the alignment is " + ("kept" if ra.get("bam_kept") else "not kept")
                 + (f"; 5mC pileup in assembly coordinates with {_esc(sv.fmt(sites))} CpG sites" if ra.get("cpg_pileup") and sites
                    else "; no 5mC pileup (the reads carry no methylation calls)") + ".</p>")
    xs = sorted({int(row[0]) for h in haps for row in (st(h).get("nl") or []) if len(row) >= 3})  # type: ignore[union-attr]
    if len(xs) > 1:
        ng_rows = []
        for x in xs:
            cells: list[object] = [f"NG{x}"]
            for h in haps:
                row = next((r for r in (st(h).get("nl") or []) if len(r) >= 3 and int(r[0]) == x), None)  # type: ignore[union-attr]
                cells += [sv.fmt_bp(row[1]) if row else "–", sv.fmt(row[2]) if row else "–"]
            ng_rows.append(cells)
        body += ("<details><summary>NGx curve</summary>"
                 + _table(["x"] + [c for h in haps for c in (f"{h['name']} NGx", f"{h['name']} LGx")], ng_rows, cls="") + "</details>")

    fl: dict[str, object] = asm.get("flagger") or {}  # type: ignore[assignment]
    if fl:
        cats = ["err", "dup", "hap", "col", "unk"]
        bp: dict[str, object] = fl.get("bp") or {}  # type: ignore[assignment]
        blocks: dict[str, object] = fl.get("blocks") or {}  # type: ignore[assignment]
        row_vals = {c: sv.finite(bp.get(c)) for c in cats} if bp else {c: sv.finite(fl.get(c + "_pct")) for c in cats}
        body += ("<h3>Flagger: what the reads say about the assembly</h3>"
                 + _cards([("Err", sv.fmt(fl.get("err_pct"), 2, "%")), ("Dup", sv.fmt(fl.get("dup_pct"), 2, "%")), ("Hap", sv.fmt(fl.get("hap_pct"), 2, "%")),
                           ("Col", sv.fmt(fl.get("col_pct"), 2, "%")), ("Unk", sv.fmt(fl.get("unk_pct"), 2, "%")),
                           ("non-Hap (Err + Dup + Col)", sv.fmt(fl.get("non_hap_pct"), 2, "%")),
                           ("flagged blocks (Err / Dup / Col)", f"{sv.fmt(blocks.get('err'))} / {sv.fmt(blocks.get('dup'))} / {sv.fmt(blocks.get('col'))}" if blocks else "–")])
                 + sv.stacked([("bases by label" if bp else "share by label", row_vals)], cats, width=560, percent=True)
                 + "<p class='small muted'>Err: erroneous, Dup: falsely duplicated, Hap: correctly haploid, Col: collapsed (both haplotypes in one), Unk: unlabelled; "
                 "shares of the diploid assembly from the reads' coverage and MAPQ (HMM-Flagger, base level).</p>")
        hap_fl = [(str(h["name"]), {c: sv.finite(((h.get("flagger") or {}).get("bp") or {}).get(c)) for c in cats[:4]}) for h in haps if h.get("flagger")]  # type: ignore[union-attr]
        if hap_fl:
            body += "<h4>Per haplotype</h4>" + sv.stacked(hap_fl, cats[:4], width=560, percent=True)
    seq_rows = [[h["name"], sv.fmt((h.get("seq") or {}).get("gc_pct"), 2, "%"), sv.fmt_bp((h.get("seq") or {}).get("n_bp")), sv.fmt((h.get("seq") or {}).get("gaps")),  # type: ignore[union-attr]
                 " / ".join(sv.fmt(((h.get("seq") or {}).get("telo_ends") or {}).get(k)) for k in ("0", "1", "2")), sv.fmt_bp((h.get("seq") or {}).get("telo_bp")),  # type: ignore[union-attr]
                 sv.fmt((h.get("flagger") or {}).get("non_hap_pct"), 2, "%")] for h in haps if h.get("seq")]  # type: ignore[union-attr]
    if seq_rows:
        body += ("<h3>Sequence QC per haplotype</h3>"
                 + _table(["haplotype", "GC", "N bases", "N runs (10 bp+)", "contigs with 0 / 1 / 2 telomeric ends", "telomere bases", "Flagger non-Hap"], seq_rows, cls="")
                 + "<p class='small muted'>Telomeres by the assembly's motif (seqtk telo); a contig with both ends telomeric spans a chromosome arm to arm.</p>")
        cq: dict[str, object] = asm.get("contig_qc") or {}  # type: ignore[assignment]
        topc: list[dict[str, object]] = cq.get("top_contigs") or []  # type: ignore[assignment]
        if topc:
            body += ("<details><summary>contigs with the most non-Hap bases</summary>"
                     + _table(["haplotype", "contig", "length", "GC", "N bases", "telomeric ends", "Err bp", "Dup bp", "Col bp", "Hap bp"],
                              [[c.get("haplotype"), c.get("contig"), sv.fmt_bp(c.get("length")), sv.fmt(c.get("gc_pct"), 1), sv.fmt(c.get("n_bp")), c.get("telo_ends"),
                                sv.fmt_bp(c.get("err_bp")), sv.fmt_bp(c.get("dup_bp")), sv.fmt_bp(c.get("col_bp")), sv.fmt_bp(c.get("hap_bp"))] for c in topc], cls="")
                     + "</details>")

    if asm.get("trio"):
        trio_rows: list[list[object]] = []
        contig_rows: list[list[object]] = []
        for h in haps:
            te: dict[str, object] = h.get("trio_eval") or {}  # type: ignore[assignment]
            if not te:
                continue
            trio_rows.append([f"trioeval {h.get('name')}: switch / Hamming error rate",
                              f"{sv.fmt(te.get('switch_rate'), 4)} ({sv.fmt(te.get('switch_errors'))} of {sv.fmt(te.get('switch_sites'))}) / "
                              f"{sv.fmt(te.get('hamming_rate'), 4)} ({sv.fmt(te.get('hamming_errors'))} of {sv.fmt(te.get('hamming_sites'))})"
                              + (f"; {sv.fmt(te.get('n_contigs'))} contigs evaluated" if te.get("n_contigs") else "")])
            for c in te.get("contigs") or []:  # type: ignore[union-attr]
                contig_rows.append([h.get("name"), c.get("name"), sv.fmt(c.get("pat_blocks")), sv.fmt(c.get("mat_blocks")), sv.fmt(c.get("switches")), sv.fmt(c.get("hamming"))])
        if trio_rows:
            body += "<h3>Trio QC (yak trioeval)</h3>" + _kv(trio_rows)
            if contig_rows:
                body += ("<details><summary>contigs with the most switches</summary>"
                         + _table(["haplotype", "contig", "paternal k-mer blocks", "maternal k-mer blocks", "switches", "Hamming errors"], contig_rows, cls="")
                         + "<p class='small muted'>Blocks of parent-specific k-mers along the contig; a switch is a paternal block followed by a maternal one or the reverse; "
                         "Hamming errors are the blocks of the minority parent.</p></details>")

    cc: dict[str, object] = asm.get("chrom_coverage") or {}  # type: ignore[assignment]
    regions: dict[str, dict[str, object]] = asm.get("regions") or {}  # type: ignore[assignment]
    kar: dict[str, object] = asm.get("karyotype") or {}  # type: ignore[assignment]
    if cc or regions:
        rows: list[dict[str, object]] = cc.get("rows", [])  # type: ignore[assignment]
        order = {c: i for i, c in enumerate(sp.PRIMARY_CONTIGS + ["other"])}
        panels = ""
        for hap in cc.get("haplotypes", []):  # type: ignore[union-attr]
            items = [(str(r["chrom"]), sv.finite(r.get("fraction")), f"{sv.fmt(r.get('contigs'))} contigs")
                     for r in sorted((r for r in rows if r.get("haplotype") == hap and r.get("chrom") != "other"), key=lambda r: order.get(str(r["chrom"]), 99))]
            if items:
                top = max(1.0, max(v for _, v, _ in items))
                panels += (f"<div><h4>{_esc(str(hap))}: assembled fraction per chromosome</h4>"
                           + sv.bars_h(items, width=300, label_w=60, digits=3, vmax=top) + "</div>")
        body += "<h3>Chromosomes</h3>"
        if kar.get("karyotype"):
            thr: dict[str, object] = kar.get("thresholds") or {}  # type: ignore[assignment]
            body += (f"<p class='small muted'>inferred karyotype <b>{_esc(str(kar.get('karyotype')))}</b>: non-PAR chrX {sv.fmt(kar.get('chrx_fraction'), 3)} of its length "
                     f"(threshold {sv.fmt(thr.get('chrx_min_fraction'), 2)}), non-PAR chrY {sv.fmt(kar.get('chry_fraction'), 3)} (threshold {sv.fmt(thr.get('chry_min_fraction'), 2)})"
                     + (f"; {_esc(str(kar.get('reason')))}" if kar.get("reason") else "") + "</p>")
        if panels:
            body += f'<div class="grid">{panels}</div><p class="small muted">Aligned bases of the haplotype\'s contigs over the chromosome length (MAPQ 5 or more); above 1 where contigs overlap.</p>'
        dip = regions.get("dip") or {}
        rel = regions.get("reliable") or {}
        main_src, main = ("reliable", rel) if rel else ("dip", dip)
        chroms: dict[str, dict[str, object]] = main.get("chroms", {}) if main else {}  # type: ignore[assignment]
        if chroms:
            dip_chroms: dict[str, dict[str, object]] = dip.get("chroms", {}) if dip else {}  # type: ignore[assignment]
            bin_bp = int(main.get("bin_bp") or 1_000_000)
            track_rows = []
            for c in sorted(chroms, key=lambda c: order.get(c, 99)):
                t = chroms[c]
                steps = []
                if rel and c in dip_chroms:
                    steps = [[i * bin_bp, min((i + 1) * bin_bp, int(dip_chroms[c]["len"])), v] for i, v in enumerate(dip_chroms[c].get("bins") or []) if v is not None]  # type: ignore[union-attr, arg-type]
                track_rows.append({"chrom": c, "len": t["len"], "bins": t["bins"], "bin_bp": bin_bp, "steps": steps})
            body += (f"<h4>Where the assembly is reliable along the genome ({sv.fmt_bp(bin_bp)} bins)</h4>"
                     + sv.legend([(f"{main_src}.bed covered fraction per bin", "m1")] + ([("dip.bed covered fraction per bin", "m4")] if rel else []))
                     + sv.track(track_rows, vmax=1.0, steps_max=1.0, unit="")
                     + "<p class='small muted'>dip.bed: the reference covered by exactly one contig of each haplotype (dipcall's confident region); reliable.bed: dip.bed minus "
                       "the regions Flagger did not label Hap. The gap between the two is what the mask removed.</p>")
        table_rows: list[list[object]] = []
        haps_names = list(cc.get("haplotypes", []))
        for c in sorted({str(r["chrom"]) for r in rows} | set(chroms), key=lambda c: order.get(c, 99)):
            if c == "other" and not any(r.get("chrom") == "other" for r in rows):
                continue
            cells: list[object] = [c]
            for hap in haps_names:
                r = next((r for r in rows if r.get("haplotype") == hap and r.get("chrom") == c), None)
                cells += [sv.fmt_bp(r.get("aligned_bases")) if r else "–", sv.fmt(r.get("fraction"), 3) if r and r.get("fraction") is not None else "–", sv.fmt(r.get("contigs")) if r else "–"]
            dc = (dip.get("chroms", {}) if dip else {}).get(c, {})
            rc = (rel.get("chroms", {}) if rel else {}).get(c, {})
            cells += [sv.fmt_bp(dc.get("bp")) if dc else "–", sv.fmt_bp(rc.get("bp")) if rc else "–"]
            table_rows.append(cells)
        if table_rows:
            body += ("<details><summary>per chromosome</summary>"
                     + _table(["chromosome"] + [h for hap in haps_names for h in (f"{hap} bp", f"{hap} fraction", f"{hap} contigs")] + ["dip.bed bp", "reliable bp"], table_rows, cls="")
                     + "</details>")
    if kar and len(kar) > 1:
        kv_rows: list[list[object]] = [["inferred karyotype", f"{kar.get('karyotype')}: {kar.get('reason') or ''}"],
                                       ["non-PAR chrX assembled", f"{sv.fmt_bp(kar.get('chrx_bases_outside_par'))} of {sv.fmt_bp(kar.get('chrx_length'))} ({sv.fmt(kar.get('chrx_fraction'), 3)})"],
                                       ["non-PAR chrY assembled", f"{sv.fmt_bp(kar.get('chry_bases_outside_par'))} of {sv.fmt_bp(kar.get('chry_length'))} ({sv.fmt(kar.get('chry_fraction'), 3)})"],
                                       ["dipcall copies regrouped (non-trio XY)", ("yes" if kar.get("regrouped") else "no") + f", {sv.fmt(kar.get('moved_contigs'))} contigs moved"]]
        body += "<h3>Karyotype evidence</h3>" + _kv(kv_rows)
        moved: list[dict[str, object]] = kar.get("moved") or []  # type: ignore[assignment]
        if moved:
            body += ("<details><summary>contigs moved between dipcall's haplotype copies</summary>"
                     + _table(["from", "contig", "length", "to", "home chromosome", "chrY bases", "non-PAR chrX bases"],
                              [[m.get("from_haplotype"), m.get("contig"), sv.fmt_bp(m.get("length")), m.get("to_haplotype"), m.get("home_chrom"), sv.fmt(m.get("chrY_bases")), sv.fmt(m.get("chrX_nonpar_bases"))] for m in moved], cls="")
                     + "</details>")

    calls: dict[str, dict[str, object]] = asm.get("calls", {})  # type: ignore[assignment]
    if calls or kar.get("karyotype"):
        body += "<h3>Calls against the reference (assembly_call)</h3>"
        if calls:
            call_rows = []
            for c, v in sorted(calls.items()):
                psc: dict[str, object] = v.get("psc") or {}  # type: ignore[assignment]
                call_rows.append([c, sv.fmt(v.get("records")), sv.fmt(v.get("snps")), sv.fmt(v.get("indels")), sv.fmt(v.get("tstv"), 2),
                                  sv.fmt(psc.get("n_hets")), sv.fmt(psc.get("n_nonref_hom")), sv.fmt(v.get("hethom"), 2), sv.fmt(psc.get("n_missing"))])
            body += (_table(["caller", "records", "SNVs", "indels", "Ts/Tv", "het", "hom-alt", "het/hom", "missing GT"], call_rows, cls="")
                     + "<p class='small muted'>bcftools stats over the whole primary VCF, ASM_UNRELIABLE records included; PAV's Ts/Tv is pulled down by its "
                       "unfiltered paralogue placements, count by PASS to compare callers.</p>")
            region_rows: list[list[object]] = []
            dip_bp = sum(r.get("bp", 0) for r in (regions.get("dip") or {}).get("chroms", {}).values()) if regions.get("dip") else None  # type: ignore[union-attr]
            if dip_bp:
                region_rows.append(["dip.bed (both haplotypes, exactly one contig each)", sv.fmt_bp(dip_bp)])
            for h in haps:
                if h.get("hap_bed_bp"):
                    region_rows.append([f"dipcall {h.get('name')} covered", sv.fmt_bp(h.get("hap_bed_bp"))])
            for h in haps:
                if h.get("pav_callable_bp"):
                    region_rows.append([f"PAV callable {h.get('name')}", sv.fmt_bp(h.get("pav_callable_bp"))])
            if region_rows:
                body += "<h4>Reference covered by the callers</h4>" + _kv(region_rows)
            grid = ""
            for c, v in sorted(calls.items()):
                if v.get("idd"):
                    grid += f"<div><h4>{_esc(c)}: indel length (sites)</h4>" + sv.hist([(str(l), sv.finite(n)) for l, n in v.get("idd", [])], width=420) + "</div>"  # type: ignore[union-attr]
            dip_st: dict[str, object] = (calls.get("dipcall") or {}).get("st") or {}  # type: ignore[assignment]
            if dip_st:
                grid += "<div><h4>dipcall: substitution spectrum</h4>" + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted(dip_st.items())], width=300, label_w=60) + "</div>"
            if grid:
                body += f'<div class="grid">{grid}</div>'
            spectra = {c: v.get("spectra") for c, v in sorted(calls.items()) if isinstance(v.get("spectra"), dict)}
            if spectra:
                fclasses = ["PASS", "ASM_UNRELIABLE", "BOTH", "OTHER"]
                body += ("<h4>Calls by FILTER class</h4>"
                         + sv.stacked([(c, {k: sv.finite((sp_.get("by_filter") or {}).get(k)) for k in fclasses}) for c, sp_ in spectra.items()], fclasses, width=560, percent=True)  # type: ignore[union-attr]
                         + "<p class='small muted'>PASS: inside the reliable region with the caller's own filters passed; ASM_UNRELIABLE: outside it (Flagger's mask); "
                           "OTHER: the caller's own filter; BOTH: masked and filtered.</p>")
                type_order = ["SNV", "MNV", "INDEL", "INS", "DEL", "INV", "OTHER"]
                type_rows = []
                for kind in type_order:
                    cells: list[object] = [kind]
                    for c, sp_ in spectra.items():
                        bt: dict[str, dict[str, int]] = sp_.get("by_type") or {}  # type: ignore[union-attr, assignment]
                        d = bt.get(kind) or {}
                        cells += [sv.fmt(d.get("PASS")), sv.fmt(sum(v for k, v in d.items() if k != "PASS"))]
                    if any(x not in ("–", "0") for x in cells[1:]):
                        type_rows.append(cells)
                body += ("<h4>Calls by type (PASS / masked or filtered)</h4>"
                         + _table(["type"] + [h for c in spectra for h in (f"{c} PASS", f"{c} other")], type_rows, cls=""))
                grid2 = ""
                for c, sp_ in spectra.items():
                    sizes: dict[str, dict[str, int]] = sp_.get("sv_sizes") or {}  # type: ignore[union-attr, assignment]
                    if sizes:
                        grid2 += (f"<div><h4>{_esc(c)}: PASS structural variants by size</h4>"
                                  + sv.stacked([(t, {b: sv.finite(v) for b, v in sizes[t].items()}) for t in sorted(sizes)], sp.SV_SIZE_BINS, width=380) + "</div>")
                if grid2:
                    body += f'<div class="grid">{grid2}</div>'
        else:
            body += "<p class='muted'>No caller statistics.</p>"
    elif not calls:
        body += "<p class='muted'>assembly_call has not run.</p>"

    rel_s: dict[str, object] = asm.get("reliable") or {}  # type: ignore[assignment]
    if rel_s:
        rel_rows: list[list[object]] = [
            ["reference", sv.fmt_bp(rel_s.get("reference_bp"))],
            ["dip.bed", f"{sv.fmt_bp(rel_s.get('dip_bed_bp'))} ({sv.fmt(sv.finite(rel_s.get('dip_bed_bp')) / sv.finite(rel_s.get('reference_bp')) if sv.finite(rel_s.get('reference_bp')) else None, 3)} of the reference)"],
            ["Flagger's non-Hap regions lifted to the reference", f"{sv.fmt_bp(rel_s.get('unreliable_bp'))}, of which {sv.fmt_bp(rel_s.get('unreliable_in_dip_bed_bp'))} inside dip.bed"],
            ["reliable.bed (dip.bed minus them)", f"{sv.fmt_bp(rel_s.get('reliable_bp'))}: {sv.fmt(rel_s.get('reliable_fraction_of_reference'), 3)} of the reference, "
                                                   f"{sv.fmt(rel_s.get('reliable_fraction_of_dip_bed'), 3)} of dip.bed"]]
        for h in haps:
            if h.get("unreliable_bp") is not None:
                rel_rows.append([f"unreliable regions from {h.get('name')} (reference bp)", sv.fmt_bp(h.get("unreliable_bp"))])
        body += "<h3>Reliable region</h3>" + _kv(rel_rows)

    con: dict[str, object] = asm.get("concordance") or {}  # type: ignore[assignment]
    if con:
        con_rows: list[list[object]] = [
            [f"region compared", str(con.get("region") or "")],
            ["sites merged / called by both", f"{sv.fmt(con.get('sites_merged'))} / {sv.fmt(con.get('both_called'))}"],
            ["concordant / discordant genotypes", f"{sv.fmt(con.get('concordant'))} / {sv.fmt(con.get('discordant'))}"],
            ["genotype concordance", sv.fmt(con.get("genotype_concordance"), 4)],
            ["read-based hets, het loss (hom or absent in the assembly)", f"{sv.fmt(con.get('read_het'))}, {sv.fmt(con.get('het_loss'))} (rate {sv.fmt(con.get('het_loss_rate'), 4)})"],
            ["read-only / assembly-only sites", f"{sv.fmt(con.get('read_only'))} / {sv.fmt(con.get('asm_only'))}"],
            ["assembly-only hets", sv.fmt(con.get("asm_only_het"))]]
        body += ("<h3>Concordance with the read-based SNVs</h3>" + _kv(con_rows)
                 + "<p class='small muted'>dipcall's PASS SNVs against the sample's read-based phased VCF inside the region: concordance checks the sample's identity, "
                   "het loss shows collapsed haplotypes.</p>")
    return body


def _tr_cohort_html(tr_row: dict[str, object], cohort_id: str | None) -> str:
    """The sample against its cohort (cohort_tr): counts, the named-locus rows worth a look, the strongest outliers."""
    counts: dict[str, object] = tr_row.get("counts", {}) or {}  # type: ignore[assignment]
    findings: list[dict[str, object]] = tr_row.get("findings", []) or []  # type: ignore[assignment]
    outliers: list[dict[str, object]] = tr_row.get("outliers", []) or []  # type: ignore[assignment]
    body = (f"<h3>Against the cohort{' ' + _esc(cohort_id) if cohort_id else ''} (cohort_tr)</h3>"
            + _cards([("expansion outliers, ordinary loci", sv.fmt(counts.get("n_outliers"))), ("on both alleles", sv.fmt(counts.get("n_outliers_both_alleles"))),
                      ("outliers at named loci or their twins", sv.fmt(counts.get("n_outliers_named"))),
                      ("named loci called", f"{sv.fmt(counts.get('n_named_called'))} of {sv.fmt((counts.get('n_named_called') or 0) + (counts.get('n_named_uncalled') or 0))}"),  # type: ignore[operator]
                      ("named loci pathogenic / intermediate", f"{sv.fmt(counts.get('n_loci_pathogenic'))} / {sv.fmt(counts.get('n_loci_intermediate'))}")]))
    if findings:
        rows = [[f.get("gene"), _clip(str(f.get("disease") or ""), 40), f.get("inheritance"), Raw(f"<b>{_esc(f.get('class'))}</b>"), f.get("mode_match"), f.get("gt"),
                 f"{sv.fmt(f.get('a1_copies'))} / {sv.fmt(f.get('a2_copies'))}" if f.get("a2_copies") is not None else sv.fmt(f.get("a1_copies")),
                 sv.fmt(f.get("a1_lps")), f.get("a1_am") or "", f.get("borderline") or "", _clip(str(f.get("notes") or ""), 60)] for f in findings]
        body += ("<p class='small muted'><b>A research screen, not a diagnostic result</b>: copies of the pathogenic motif per allele against STRchive's ranges; "
                 "the cohort page explains the classes.</p>"
                 '<div class="wrap">' + _table(["gene", "disease", "inheritance", "class", "fit", "GT", "copies (a1 / a2)", "LPS a1", "5mC a1", "borderline", "notes"], rows)
                 + "</div>")
    else:
        body += "<p class='small muted'>Disease-locus screen: every called named locus is within its benign range, with no note.</p>"
    if outliers:
        rows = [[_clip(str(o.get("trid") or ""), 44), o.get("named_locus") or "", sv.fmt(o.get("al")), sv.fmt(o.get("al_other")), sv.fmt(o.get("cohort_median"), 1),
                 sv.fmt(o.get("excess_bp")), sv.fmt(o.get("excess_units"), 1), sv.fmt(o.get("z"), 1), o.get("sd"), sv.fmt(o.get("n_carriers")), o.get("both_alleles")]
                for o in outliers]
        body += ("<h4>Strongest expansion outliers</h4>"
                 '<div class="wrap">' + _table(["locus", "named locus", "AL", "other allele", "cohort median", "excess bp", "repeat units", "scaled MADs", "spanning reads",
                                                "carriers", "both alleles"], rows) + "</div>"
                 "<p class='small muted'>The longer allele against the cohort's distribution at the locus; every pair is in the cohort's outlier table.</p>")
    return body


def render_sample(d: dict[str, object], tools: list[dict[str, object]], *, project_name: str, project_url: str,
                  cohort_links: list[tuple[str, str]] | None = None, identity_row: dict[str, object] | None = None,
                  movie_use: dict[str, int] | None = None,
                  identity_cohort: str | None = None, tr_row: dict[str, object] | None = None,
                  tools_row: dict[str, str] | None = None, cell_row: dict[str, object] | None = None,
                  context_rows: list[dict[str, object]] | None = None, pager: dict[str, object] | None = None) -> str:
    """The sample's page. `context_rows` are the sample's values among its cohort's (summary_cohort.member_context)
    and `pager` its place in the cohort ({prev, next, index, n}): both only when the page is made with --cohort.
    `identity_row` is the sample's row of the cohort's cohort_qc tables (with the identity flags
    the cohort page computed for it) when the page is made with --cohort and that cohort has a cohort_qc run; `tr_row`
    the sample's part of the cohort's cohort_tr tables (counts, the screen rows worth a look, its strongest outliers):
    cohort-level results reach the page at render time, never through the digest."""
    s: dict[str, object] = d["sample"]  # type: ignore[assignment]
    sid = str(s["id"])
    stats: dict[str, object] = d.get("stats", {})  # type: ignore[assignment]
    qc: dict[str, object] = d.get("qc", {})  # type: ignore[assignment]
    reads: dict[str, object] = d.get("reads", {})  # type: ignore[assignment]
    cov: dict[str, object] = d.get("coverage", {})  # type: ignore[assignment]
    smv: dict[str, object] = d.get("small_variants", {})  # type: ignore[assignment]
    svd: dict[str, object] = d.get("sv", {})  # type: ignore[assignment]
    ph: dict[str, object] = d.get("phasing", {})  # type: ignore[assignment]
    tr: dict[str, object] = d.get("tandem_repeats", {})  # type: ignore[assignment]
    me: dict[str, object] = d.get("methylation", {})  # type: ignore[assignment]
    tg: dict[str, object] = d.get("targeted", {})  # type: ignore[assignment]
    prov: dict[str, object] = d.get("provenance", {})  # type: ignore[assignment]
    runs: dict[str, dict[str, object]] = d.get("runs", {})  # type: ignore[assignment]
    inferred = str(cov.get("inferred_sex") or "") or "not inferred"
    ident: dict[str, object] = d.get("identity", {}) or {}  # type: ignore[assignment]
    sex_used = (f"{ident.get('resolved')} ({ident.get('source')})" if ident.get("resolved") else "none")
    sections: list[tuple[str, str]] = []
    parts: list[str] = []
    # the flags that warn or fail, with the cohort's own flags for this member, each under the section that shows it
    levels: dict[str, str] = {}
    for f in list(qc.get("flags", [])) + list((identity_row or {}).get("flags", []) or []):  # type: ignore[call-overload]
        code, severity = str(f.get("code")), str(f.get("severity"))
        if severity in ("warn", "fail") and levels.get(code) != "fail":
            levels[code] = severity
    if (cell_row or {}).get("flagged"):
        levels.setdefault("cell_composition_outlier", "warn")
    by_section: dict[str, list[str]] = {}
    for code in sorted(levels):
        by_section.setdefault(flag_section(code, False), []).append(code)

    def add(sec_id: str, title: str, body: str, *, wide: bool = False) -> None:
        sections.append((sec_id, title))
        codes = list(levels) if sec_id == "sec-overview" else by_section.get(sec_id, [])
        parts.append(_sec(sec_id, title, body, wide=wide,
                          flags=status_notes(sum(1 for c in codes if levels[c] == "fail"), sum(1 for c in codes if levels[c] == "warn"))))

    # overview
    cards = [("QC", _status_badge(str(qc.get("status", "pass")))), ("sex (sheet)", s.get("sex_sheet") or "–"),
             ("sex (coverage)", inferred), ("sex (somalier)", ident.get("somalier") or ("not run" if ident.get("legacy") else "unknown")),
             ("sex used", sex_used), ("mean depth", sv.fmt(cov.get("mean"), 2, "x")),
             ("reads", sv.fmt(reads.get("read_count"))), ("read N50", sv.fmt(reads.get("read_length_n50"), 0, " bp")),
             ("SNVs", sv.fmt(smv.get("snv"))), ("indels", sv.fmt(smv.get("indel"))),
             ("SVs", sv.fmt(sum(sv.finite(v) for v in svd.get("counts", {}).values()))),  # type: ignore[union-attr]
             ("phase block NG50", sv.fmt_bp(ph.get("block_ng50")))]
    run_rows = [[stage, r.get("run_id"), r.get("ugc_wgw_version"), r.get("attempt"), r.get("finished_at") or ""] for stage, r in runs.items()]
    add("sec-overview", "Overview",
        f"<p class='muted'>sample <b>{_esc(sid)}</b> · mode {_esc(d.get('mode'))} · father {_esc(s.get('father_id') or '–')} · "
        f"mother {_esc(s.get('mother_id') or '–')} · generated {_esc(d.get('generated_at'))}</p>"
        + _cards(cards) + "<h3>QC flags</h3>" + _flags_table(qc)
        + "<p class='small muted'>Thresholds: " + _esc(", ".join(f"{k} = {v:g}" for k, v in sorted(qc.get("thresholds", {}).items()))) + "</p>"  # type: ignore[union-attr]
        + "<h3>Runs summarised</h3>" + _table(["stage", "run", "ugc-wgw version", "attempt", "finished"], run_rows, cls="")
        + (_tools_html(tools_row) if tools_row else "")
        + (f"<p class='small'><b>External input</b>: this sample entered as the <code>{_esc(s.get('entry_kind'))}</code> kind: "
           + ("its aligned BAM" if s.get("entry_kind") == "bam" else "its aligned BAM and its small-variant and SV calls")
           + " were made outside this project; the run manifest names the files and the producing programs.</p>"
           if s.get("entry_kind", "reads") != "reads" else ""))

    # among the cohort: the member's value in every metric of the cohort page's distributions, on the cohort's spread
    if context_rows and identity_cohort:
        metric_help = [[r["label"], Raw(page_help.inline(page_help.METRIC_HELP.get(str(r["key"]), "")))] for r in context_rows
                       if r.get("value") is not None and page_help.METRIC_HELP.get(str(r["key"]))]
        n_cohort = max((int(sv.finite(r.get("n"))) for r in context_rows), default=0)
        add("sec-context", f"Among cohort {identity_cohort}",
            f"<p class='small muted'>This sample (the diamond) on the spread of the {n_cohort} members of {_esc(identity_cohort)}: the line is the cohort's "
            "5th to 95th percentile, the box its interquartile range, the tick its median, a dashed line a QC threshold. A red ring instead of the "
            "diamond: an outlier (beyond median ± 3 MAD) or past the threshold. The rows that follow the sex chromosomes compare with the "
            "members of the same sex. "
            f'<a href="{_esc(identity_cohort)}.summary.html?m={_esc(sid)}#sec-distributions">See it among every member on the cohort page.</a></p>'
            + sv.context(context_rows, width=520)
            + ("<details><summary>What these metrics are</summary>" + _table(["metric", "what it measures, and what moves it"], metric_help, cls="") + "</details>"
               if metric_help else ""))

    # reads
    add("sec-reads", "Reads", '<div class="grid"><div>' + _kv([
        ["reads", sv.fmt(reads.get("read_count"))], ["mapped reads", f"{sv.fmt(reads.get('mapped_read_count'))} ({sv.fmt(reads.get('mapped_read_percent'), 2)}%)"],
        ["read length mean / median / N50", f"{sv.fmt(reads.get('read_length_mean'), 0)} / {sv.fmt(reads.get('read_length_median'), 0)} / {sv.fmt(reads.get('read_length_n50'), 0)} bp"],
        ["read quality mean / median", f"{sv.fmt(reads.get('read_quality_mean'), 1)} / {sv.fmt(reads.get('read_quality_median'), 1)}"],
        ["gap-compressed identity mean / median", f"{sv.fmt(reads.get('gap_compressed_identity_mean'), 2)} / {sv.fmt(reads.get('gap_compressed_identity_median'), 2)} %"]])
        + "</div>" + _sequencing_html(d.get("sequencing") or {}, movie_use) + "</div>"  # type: ignore[arg-type]
        + _movies_html(d.get("sequencing") or {}, movie_use, reads))  # type: ignore[arg-type]

    # coverage
    ratios: dict[str, object] = cov.get("ratios", {})  # type: ignore[assignment]
    chrom_rows: list[dict[str, object]] = cov.get("chrom", [])  # type: ignore[assignment]
    track: dict[str, object] = cov.get("track", {})  # type: ignore[assignment]
    cn: dict[str, object] = cov.get("copynum", {})  # type: ignore[assignment]
    segs: dict[str, list[list[float]]] = cn.get("segments", {})  # type: ignore[assignment]
    order = {c: i for i, c in enumerate(sp.PRIMARY_CONTIGS)}
    track_rows = [{"chrom": c, "len": t["len"], "bins": t["bins"], "bin_bp": track.get("bin_bp"), "steps": segs.get(c, [])}
                  for c, t in sorted(track.get("chroms", {}).items(), key=lambda kv: (order.get(kv[0], 99), kv[0]))]  # type: ignore[union-attr]
    cn_rows = [[r["chrom"], r.get("most_common_cn"), sv.fmt_bp(r.get("total_bases"))] for r in cn.get("chrom", [])]  # type: ignore[union-attr]
    cov_cards = [("mean depth (mosdepth)", sv.fmt(cov.get("mean"), 2, "x")),
                 ("haploid coverage (sawfish, GC-corrected)", sv.fmt(cn.get("haploid_coverage"), 1, "x")),
                 ("chrX / autosomes", sv.fmt(ratios.get("chrX_ratio"), 2)), ("chrY / autosomes", sv.fmt(ratios.get("chrY_ratio"), 3)),
                 ("chrY threshold (female max)", sv.fmt(ratios.get("y_threshold"), 2)),
                 ("sex from ratio", ratios.get("sex_from_ratio") or "–"), ("sex reported", inferred)]
    add("sec-coverage", "Coverage",
        _cards(cov_cards)
        + '<div class="grid"><div><h3>Mean depth per chromosome</h3>'
        + sv.bars_h([(str(r["chrom"]), sv.finite(r.get("mean")), "") for r in chrom_rows], digits=2, unit="x", width=300, label_w=60)
        + "</div><div><h3>Most common copy number (sawfish)</h3>"
        + (_table(["chromosome", "copy number", "bases"], cn_rows, cls="") if cn_rows else "<p class='muted'>Not available.</p>")
        + "</div></div>"
        + '<p class="small muted">Depth along the chromosomes, with the copy-number segments: <a href="#sec-genome">the genome in one picture</a>, below.</p>')

    # the genome in one picture: what the sample's results say along each chromosome, on one axis
    asm_regions: dict[str, dict[str, object]] = ((d.get("assembly") or {}).get("regions") or {})  # type: ignore[union-attr, assignment]
    reliable_bins: dict[str, dict[str, object]] = (asm_regions.get("reliable") or {}).get("chroms") or {}  # type: ignore[assignment]
    phase_segs: dict[str, list[list[int]]] | None = (ph.get("blocks") or {}).get("segments")  # type: ignore[union-attr, assignment]
    roh_segs: dict[str, list[list[int]]] | None = (smv.get("roh") or {}).get("segments")  # type: ignore[union-attr, assignment]
    large_svs: list[list[object]] | None = svd.get("large")  # type: ignore[assignment]
    by_chrom_sv: dict[str, list[list[object]]] = {}
    for c, s, e, kind in large_svs or []:
        by_chrom_sv.setdefault(str(c), []).append([s, e, kind])
    one_x = str(ident.get("resolved") or "").upper() == "MALE"      # chrX and chrY are then one run each: nothing to show
    genome_rows = [{**r, "phase": (phase_segs.get(str(r["chrom"]), []) if phase_segs is not None else None),
                    "roh": (([] if one_x and str(r["chrom"]) in ("chrX", "chrY") else roh_segs.get(str(r["chrom"]), [])) if roh_segs is not None else None),
                    "sv": (by_chrom_sv.get(str(r["chrom"]), []) if large_svs is not None else None),
                    "asm": ((reliable_bins.get(str(r["chrom"])) or {}).get("bins") or [] if reliable_bins else None)} for r in track_rows]
    if genome_rows:
        lanes = [("depth per bin", "m1"), ("copy number (0–4 scale)", "m4"), ("mean depth, dashed", "warn")]
        lane_notes = []
        if phase_segs is not None:
            lanes.append(("phase blocks", "m5"))
            lane_notes.append(f"the phase blocks of {sv.fmt_bp(sp.GENOME_MIN_SEGMENT)} and more (two tones in turn; a gap is where phasing breaks or the blocks are short)")
        if roh_segs is not None:
            lanes.append(("runs of homozygosity", "m2"))
            lane_notes.append(f"the runs of homozygosity of {sv.fmt_bp(sp.GENOME_MIN_SEGMENT)} and more"
                              + (" (not on chrX and chrY, which a sample with one X has as one run)" if one_x else ""))
        if large_svs is not None:
            lanes += [("deletion", "m4"), ("duplication", "m3"), ("inversion", "m5"), ("insertion", "m2")]
            n_large = svd.get("n_large")
            lane_notes.append(f"the PASS structural variants of {sv.fmt_bp(sp.GENOME_LARGE_SV)} and more ({sv.fmt(n_large)}"
                              + (f", the {sp.GENOME_MAX_SVS} longest drawn" if sv.finite(n_large) > sp.GENOME_MAX_SVS else "") + "), a mark each, as long as the variant")
        if reliable_bins:
            lanes.append(("assembled reliably", "m3"))
            lane_notes.append("the share of each bin both haplotypes of the assembly cover outside Flagger's flagged regions (full colour: all of it)")
        add("sec-genome", "The genome in one picture",
            f"<p class='small muted'>A row per chromosome, all on one scale. On top, the mean depth per {sv.fmt_bp(track.get('bin_bp'))} bin with the sample's mean "
            "dashed and sawfish's copy number as a line (the lane's height is 0 to 4 copies). Under it, on the same axis: "
            + "; ".join(lane_notes) + ". Things that line up are the point: a dip in depth under a deletion, a run of homozygosity where the phase "
            "blocks stop, a gap in the assembly at a duplication. Hover for positions.</p>"
            + sv.legend(lanes) + sv.karyogram(genome_rows, baseline=sv.finite(cov.get("mean")) or None), wide=True)

    # small variants
    roh: dict[str, object] = smv.get("roh", {})  # type: ignore[assignment]
    sn: dict[str, object] = smv.get("sn", {})  # type: ignore[assignment]
    psc: dict[str, object] = smv.get("psc", {})  # type: ignore[assignment]
    st: dict[str, object] = smv.get("st", {})  # type: ignore[assignment]
    by_chrom_roh = sorted(roh.get("by_chrom", {}).items(), key=lambda kv: -sv.finite(kv[1]))[:12]  # type: ignore[union-attr]
    add("sec-small-variants", "Small variants",
        _cards([("SNVs", sv.fmt(smv.get("snv"))), ("indels", sv.fmt(smv.get("indel"))), ("Ts/Tv", sv.fmt(smv.get("tstv"), 2)),
                ("het/hom", sv.fmt(smv.get("hethom"), 2)), ("records (bcftools)", sv.fmt(sn.get("number of records"))),
                ("het genotypes", sv.fmt(psc.get("n_hets"))), ("hom-alt genotypes", sv.fmt(psc.get("n_nonref_hom"))),
                ("singletons", sv.fmt(psc.get("n_singletons"))), ("missing genotypes", sv.fmt(psc.get("n_missing")))])
        + '<div class="grid"><div><h3>Substitution spectrum</h3>' + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted(st.items())], width=300, label_w=60)
        + "</div><div><h3>Indel length (sites)</h3>" + sv.hist([(str(l), sv.finite(v)) for l, v in smv.get("idd", [])], width=420)  # type: ignore[union-attr]
        + "</div><div><h3>Site quality (SNVs and indels)</h3>" + sv.hist([(str(l), sv.finite(v)) for l, v in smv.get("qual", [])], width=420)  # type: ignore[union-attr]
        + "</div><div><h3>Depth at called sites (genotypes)</h3>" + sv.hist([(str(l), sv.finite(v)) for l, v in smv.get("dp", [])], width=420)  # type: ignore[union-attr]
        + "</div></div><h3>Runs of homozygosity (bcftools roh)</h3>"
        + _cards([("runs", sv.fmt(roh.get("n"))), ("total", sv.fmt_bp(roh.get("total_bp"))),
                  ("total on the autosomes", sv.fmt_bp(sum(sv.finite(v) for k, v in (roh.get("by_chrom") or {}).items() if k in sp.AUTOSOMES))),  # type: ignore[union-attr]
                  ("longest", sv.fmt_bp(roh.get("longest_bp")))])
        + ("<p class='small muted'>With one X chromosome all of chrX is one run of homozygosity, and chrY with it: the total over every chromosome "
           "is 100 to 200 Mb larger for it. The cohort page compares the autosomes.</p>" if str(ident.get("resolved") or "").upper() == "MALE" else "")
        + '<div class="grid"><div>' + sv.hist([(str(l), sv.finite(v)) for l, v in roh.get("hist", [])], width=420, y_label="runs")  # type: ignore[union-attr]
        + "</div><div><h3>Longest total per chromosome</h3>" + sv.bars_h([(str(c), sv.finite(v) / 1e6, "Mb") for c, v in by_chrom_roh], digits=1, width=300, label_w=60) + "</div></div>")

    # structural variants
    sizes: dict[str, dict[str, float]] = svd.get("sizes", {})  # type: ignore[assignment]
    size_bins: list[str] = svd.get("size_bins", sp.SV_SIZE_BINS)  # type: ignore[assignment]
    counts: dict[str, object] = svd.get("counts", {})  # type: ignore[assignment]
    add("sec-sv", "Structural variants",
        _cards([(t, sv.fmt(v)) for t, v in counts.items()] + [("records in the VCF", sv.fmt(svd.get("n")))])
        + '<div class="grid"><div><h3>Calls by type</h3>' + sv.bars_h([(t, sv.finite(v), "") for t, v in counts.items()], width=300, label_w=60)
        + "</div><div><h3>Size by type</h3>" + sv.stacked([(t, {b: sv.finite(v) for b, v in sizes.get(t, {}).items()}) for t in sorted(sizes)], size_bins, width=380)
        + "</div></div><h3>Filters</h3>" + (_table(["filter", "records"], [[k, sv.fmt(v)] for k, v in sorted(svd.get("filters", {}).items())], cls="") if svd.get("filters") else "<p class='muted'>Not available.</p>"))  # type: ignore[union-attr]

    # phasing
    pall: dict[str, object] = ph.get("all", {})  # type: ignore[assignment]
    blocks: dict[str, object] = ph.get("blocks", {})  # type: ignore[assignment]
    het = sv.finite(pall.get("num_heterozygous"))
    add("sec-phasing", "Phasing",
        _cards([("phased bases", sv.fmt_bp(ph.get("phased_bp"))), ("block NG50", sv.fmt_bp(ph.get("block_ng50"))),
                ("block N50", sv.fmt_bp(blocks.get("n50"))), ("blocks", sv.fmt(blocks.get("n") or pall.get("num_blocks"))),
                ("heterozygous variants", sv.fmt(pall.get("num_heterozygous"))),
                ("phased", f"{sv.fmt(pall.get('num_phased'))} ({sv.finite(pall.get('num_phased')) / het * 100:.1f}%)" if het else sv.fmt(pall.get("num_phased")))])
        + '<div class="grid"><div><h3>Block length</h3>' + sv.hist([(str(l), sv.finite(v)) for l, v in blocks.get("hist", [])], width=420, y_label="blocks")  # type: ignore[union-attr]
        + "</div><div><h3>Phased heterozygous variants per chromosome</h3>"
        + sv.bars_h([(str(r.get("chromosome")), sv.finite(r.get("num_phased")) / sv.finite(r.get("num_heterozygous")) * 100 if sv.finite(r.get("num_heterozygous")) else 0.0,
                      f"of {sv.fmt(r.get('num_heterozygous'))}") for r in ph.get("chrom", [])], vmax=100, digits=1, unit="%", width=300, label_w=60)  # type: ignore[union-attr]
        + "</div></div><details><summary>per chromosome</summary>"
        + _table(["chromosome", "variants", "heterozygous", "phased", "unphased", "blocks", "phased bp", "block NG50"],
                 [[r.get("chromosome"), sv.fmt(r.get("num_variants")), sv.fmt(r.get("num_heterozygous")), sv.fmt(r.get("num_phased")),
                   sv.fmt(r.get("num_unphased")), sv.fmt(r.get("num_blocks")), sv.fmt_bp(r.get("basepairs_per_block_sum")), sv.fmt_bp(r.get("block_ng50"))]
                  for r in ph.get("chrom", [])]) + "</details>")  # type: ignore[union-attr]

    # tandem repeats
    dro: dict[str, object] = tr.get("dropouts", {})  # type: ignore[assignment]
    loci: list[dict[str, object]] = tr.get("disease_loci", [])  # type: ignore[assignment]
    locus_rows = [[l.get("gene"), l.get("disease"), f"{l.get('chrom')}:{sv.fmt(l.get('pos'))}-{sv.fmt(l.get('end'))}", _clip(str(l.get("motifs") or ""), 36),
                   Raw(f"<b>{_esc(l.get('gt'))}</b>") if l.get("called") else l.get("gt"), _clip(str(l.get("al") or ""), 24), _clip(str(l.get("mc") or ""), 24),
                   l.get("sd"), l.get("dropout") or "", "yes" if l.get("fail_reads") else ""] for l in loci]
    add("sec-tr", "Tandem repeats",
        _cards([("loci genotyped", sv.fmt(tr.get("genotyped"))), ("loci uncalled", sv.fmt(tr.get("uncalled"))),
                ("catalog records", sv.fmt(tr.get("n_records"))), ("dropout loci", sv.fmt(dro.get("n"))),
                ("disease loci", f"{sv.fmt(tr.get('n_named_called'))} called of {sv.fmt(tr.get('n_named'))}")])
        + '<div class="grid"><div><h3>Coverage dropouts by class</h3>' + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted(dro.get("by_class", {}).items())], width=300, label_w=120)  # type: ignore[union-attr]
        + "</div></div><h3>Known disease loci (STRchive set in the catalog)</h3>"
        + "<p class='small muted'>GT, allele lengths (AL, bp), motif counts (MC) and spanning reads (SD) as TRGT reports them; "
        + "fail reads: locus genotyped with the fail reads included (" + _esc(", ".join(tr.get("fail_reads_trids", []))) + ").</p>"  # type: ignore[arg-type]
        + ('<div class="wrap">' + _table(["gene", "disease", "locus", "motifs", "GT", "AL", "MC", "SD", "dropout", "fail reads"], locus_rows) + "</div>" if locus_rows else "<p class='muted'>Not available.</p>")
        + (_tr_cohort_html(tr_row, identity_cohort) if tr_row else ""))

    # methylation
    cpg: dict[str, object] = me.get("cpg", {})  # type: ignore[assignment]
    mbt: dict[str, object] = me.get("methbat", {})  # type: ignore[assignment]
    prof: dict[str, object] = me.get("profile", {})  # type: ignore[assignment]
    add("sec-methylation", "Methylation",
        _cards([("CpG sites (combined)", sv.fmt(cpg.get("combined"))), ("hap1", sv.fmt(cpg.get("hap1"))), ("hap2", sv.fmt(cpg.get("hap2"))),
                ("regions methylated", sv.fmt(mbt.get("methylated"))), ("unmethylated", sv.fmt(mbt.get("unmethylated"))),
                ("allele-specific", sv.fmt(mbt.get("asm"))), ("profile regions", sv.fmt(prof.get("n_regions")))])
        + '<div class="grid"><div><h3>Region categories (MethBat profile)</h3>' + sv.bars_h([(k, sv.finite(v), "") for k, v in sorted(prof.get("labels", {}).items())], width=250, label_w=170)  # type: ignore[union-attr]
        + "</div><div><h3>Combined methylation per region (%)</h3>" + sv.hist([(str(l), sv.finite(v)) for l, v in prof.get("hist", [])], width=420, y_label="regions")  # type: ignore[union-attr]
        + "</div></div>" + _imprinting_html(me.get("imprinting", {}) or {})  # type: ignore[arg-type]
        + (_cell_row_html(cell_row, identity_cohort) if cell_row else ""))

    # targeted callers
    para: dict[str, object] = tg.get("paraphase", {})  # type: ignore[assignment]
    mito: dict[str, object] = tg.get("mitorsaw", {})  # type: ignore[assignment]
    star: list[dict[str, str]] = tg.get("starphase", [])  # type: ignore[assignment]
    star_meta: dict[str, object] = tg.get("starphase_meta", {})  # type: ignore[assignment]
    kivvi: dict[str, dict[str, object]] = tg.get("kivvi", {})  # type: ignore[assignment]
    para_rows = [[r["region"], r.get("genes"), sv.fmt(r.get("depth_median"), 1), sv.fmt(r.get("total_cn")), sv.fmt(r.get("gene_cn")), sv.fmt(r.get("n_haplotypes")),
                  ", ".join(f"{g} {n}" for g, n in (r.get("haplotypes_by_gene") or {}).items()) or "–", ", ".join(r.get("fusions") or []) or "–",  # type: ignore[union-attr]
                  "no Y chromosome" if sp.paraphase_absent(r) else Raw('<span class="flag-warn">failed for coverage</span>') if r.get("failed") else "ok"]
                 for r in para.get("regions", [])]  # type: ignore[union-attr]
    para_absent = sum(1 for r in para.get("regions", []) if sp.paraphase_absent(r))  # type: ignore[union-attr]
    mito_rows = [[h.get("label"), sv.fmt(h.get("seq_len")), sv.fmt(h.get("num_ref_variants")), sv.fmt(h.get("estimated_abundance"), 3),
                  h.get("haplogroup") or "–", sv.fmt(h.get("haplogroup_quality"), 3)] for h in mito.get("haplotypes", [])]  # type: ignore[union-attr]
    fp: dict[str, object] = mito.get("fingerprint", {}) or {}  # type: ignore[assignment]
    collapsed: dict[str, object] = mito.get("collapsed", {}) or {}  # type: ignore[assignment]
    thr_mito = (d.get("qc", {}) or {}).get("thresholds", {}).get("mito_unexplained_max", DEFAULT_THRESHOLDS["mito_unexplained_max"])  # type: ignore[union-attr]
    star_genes: dict[str, dict[str, object]] = star_meta.get("genes", {}) or {}  # type: ignore[assignment]
    pgx_rows = [[g, v.get("diplotype"), v.get("simple_diplotype"), v.get("hap1"), v.get("hap2"), "yes" if v.get("called") else Raw('<span class="flag-warn">no</span>')]
                for g, v in star_genes.items() if not v.get("hla")]
    hla_rows = [[g, v.get("hap1") or "–", v.get("hap2") or "–", "yes" if v.get("called") else Raw('<span class="flag-warn">no</span>')] for g, v in star_genes.items() if v.get("hla")]
    kivvi_rows = [[{"kiv2": "LPA KIV-2", "d4z4": "DUX4 D4Z4"}.get(k, k), sv.fmt(v.get("allele_cn"), 1) if isinstance(v.get("allele_cn"), (int, float)) else (v.get("allele_cn") or "–"),
                   sv.fmt(v.get("n_complete_alleles")), sv.fmt(v.get("repeat_depth"), 1), sv.fmt(v.get("genome_depth"), 1), v.get("call_status") or "ok"] for k, v in kivvi.items()]
    db_meta = star_meta.get("database", {})
    add("sec-targeted", "Targeted callers",
        "<h3>Paraphase (paralogous regions)</h3>"
        + _cards([("regions", sv.fmt(para.get("n_regions"))), ("with a copy number", sv.fmt(para.get("n_with_cn"))),
                  ("failed for coverage", sv.fmt(len(sp.paraphase_failed(para)) if para else None))]
                 + ([("on chrY, no Y chromosome", sv.fmt(para_absent))] if para_absent else []))
        + ("<details><summary>per region</summary>" + _table(["region", "genes", "depth median", "total copy number", "gene copy number", "haplotypes", "haplotypes by gene", "fusions", "status"], para_rows) + "</details>" if para_rows else "<p class='muted'>Not available.</p>")
        + "<h3>mitorsaw (mitochondrial haplotypes)</h3>"
        + (_cards([("haplogroup (major haplotype)", mito.get("haplogroup") or ("not run" if mito.get("legacy") else "–")),
                   ("homoplasmic sites", sv.fmt(collapsed.get("homoplasmic"))), ("heteroplasmic sites", sv.fmt(collapsed.get("heteroplasmic"))),
                   ("chrM SVs", sv.fmt(collapsed.get("svs"))), ("heteroplasmic VAF max", sv.fmt(collapsed.get("het_vaf_max"), 3))]) if collapsed else "")
        + (_table(["haplotype", "length", "variants vs reference", "estimated abundance", "haplogroup", "quality"], mito_rows, cls="") if mito_rows else "<p class='muted'>Not available.</p>")
        + (f"<p class='small muted'>fingerprint explanation passing: {_esc(fp.get('passing_explanation'))}; unexplained fraction "
           f"{sv.fmt(fp.get('unexplained_fraction'), 4)} (warns above {sv.fmt(thr_mito, 3)})</p>" if fp else "")
        + ("<p class='small muted'>The collapsed chrM call set (0/0, 0/1 heteroplasmic, 1/1 homoplasmic; VAF the read fraction) is what cohort_merge merges "
           "and cohort_freq counts; haplogroups by haplogrep3 per haplotype.</p>" if collapsed else
           "<p class='small muted'>This run predates the collapsed chrM set (0.15); cohort_merge collapses and classifies it when the cohort is merged.</p>")
        + "<h3>StarPhase (pharmacogenomic diplotypes)</h3>"
        + (f"<p class='small muted'>StarPhase {_esc(star_meta.get('version') or '')}; database: " + _esc(", ".join(f"{k} {v}" for k, v in sorted(db_meta.items()))) + "</p>" if star_meta else "")  # type: ignore[union-attr]
        + (_table(["gene", "diplotype", "core alleles", "haplotype 1", "haplotype 2", "called"], pgx_rows) if pgx_rows
           else (_table(["gene", "diplotype"], [[r["gene"], r["diplotype"]] for r in star]) if star else "<p class='muted'>Not available.</p>"))
        + ("<h3>StarPhase (HLA alleles)</h3>" + _table(["gene", "allele 1", "allele 2", "called"], hla_rows) if hla_rows else "")
        + "<h3>kivvi (KIV-2 and D4Z4 repeats)</h3>"
        + (_table(["repeat", "copy number", "complete alleles", "repeat depth", "genome depth", "status"], kivvi_rows, cls="") if kivvi_rows else "<p class='muted'>Not available.</p>"))


    # the gene table
    if d.get("genes"):
        add("sec-genes", "Medically relevant genes", _genes_html(d["genes"], cov.get("mean")), wide=True)  # type: ignore[arg-type]

    # assembly
    asm: dict[str, object] = d.get("assembly", {})  # type: ignore[assignment]
    if asm:
        add("sec-assembly", "Assembly", _assembly_html(asm))

    # identity in the cohort (cohort_qc's row for this member)
    if identity_row:
        ir = identity_row
        iflags: list[dict[str, object]] = ir.get("flags", []) or []  # type: ignore[assignment]
        exp = ir.get("closest_expected")
        # the closest sample of cohort_qc's table may be a contaminated one, which is close to everybody: the card then
        # shows the closest member that is not, and a line names the hub
        closest, closest_r, closest_ibs0, hub_note = ir.get("closest_relative") or "–", ir.get("closest_relatedness"), ir.get("closest_ibs0"), ""
        if ir.get("closest_is_hub"):
            hub_note = (f"<p class='small muted'>The closest sample in cohort_qc's table is <b>{_esc(closest)}</b> (relatedness "
                        f"{_esc(sv.fmt(closest_r, 3))}), which fails <code>related_hub</code>: a contaminated or mixed sample looks related to "
                        "everyone, so it is not this member's relative.</p>")
            closest = ir.get("closest_clean_relative") or "none at 0.1 or above"
            closest_r, closest_ibs0 = ir.get("closest_clean_relatedness"), ir.get("closest_clean_ibs0")
        add("sec-identity", f"Identity in cohort {identity_cohort}",
            _cards([("somalier sex (cohort_qc)", ir.get("somalier_sex") or "unknown"), ("closest relative", closest),
                    ("relatedness", sv.fmt(closest_r, 3) if closest_r is not None else "–"), ("expected from the pedigree", sv.fmt(exp, 2) if exp not in (None, "") else "none declared"),
                    ("IBS0 with the closest", sv.fmt(closest_ibs0) if closest_ibs0 is not None else "–"), ("heterozygosity ratio", sv.fmt(ir.get("het_ratio"), 3)),
                    ("ancestry (1000 Genomes projection)", f"{ir.get('ancestry')} ({sv.fmt(ir.get('ancestry_prob'), 2)})" if ir.get("ancestry") else "not run"),
                    ("extract made in cohort_qc", ir.get("extracted_here") or "no")])
            + ("<h3>Identity flags</h3>" + _table(["flag", "severity", "message"], [[f.get("code"), Raw(f"<span class='flag-{_esc(f.get('severity'))}'>{_esc(f.get('severity'))}</span>"), f.get("message")] for f in iflags], cls="")
               if iflags else "<p class='muted'>No identity flag.</p>")
            + hub_note
            + f"<p class='small muted'>From the cohort's latest <code>cohort_qc</code> run; the cohort page's Identity section has every pair.</p>")

    # messages and files
    msgs: list[str] = d.get("messages", [])  # type: ignore[assignment]
    warns: list[str] = d.get("warnings", [])  # type: ignore[assignment]
    files: dict[str, dict[str, object]] = d.get("files", {})  # type: ignore[assignment]
    file_rows = [[k, Raw(f'<a href="file://{_esc(v.get("path"))}"><code>{_esc(Path(str(v.get("path"))).name)}</code></a>'), _bytes(v.get("bytes"))]  # type: ignore[arg-type]
                 for k, v in sorted(files.items())]
    add("sec-messages", "Messages and files",
        "<h3>Workflow messages</h3>" + ("<ul class='plain'>" + "".join(f"<li>{_esc(m)}</li>" for m in msgs) + "</ul>" if msgs else "<p class='muted'>None.</p>")
        + "<h3>Summary warnings</h3>" + ("<ul class='plain small'>" + "".join(f"<li>{_esc(w)}</li>" for w in warns) + "</ul>" if warns else "<p class='muted'>None: every file was read.</p>")
        + "<h3>Files summarised</h3>" + _table(["what", "file", "size"], file_rows))

    add("sec-software", "Software and workflow", _software_sections(prov, tools, project_url))

    extra = ""
    if cohort_links:
        extra = "<div class='sub'>cohorts</div>" + "".join(f'<a href="{_esc(href)}">{_esc(name)}</a>' for name, href in cohort_links)
    on_page = {sec_id for sec_id, _title in sections}
    marks: dict[str, tuple[str, int, str]] = {}
    for sec_id, codes in by_section.items():
        target = sec_id if sec_id in on_page else "sec-overview"   # a flag whose section this page lacks: the overview's flag table has it
        codes = sorted(set(codes) | set(marks[target][2].split(", ")) if target in marks else set(codes))
        marks[target] = ("fail" if any(levels[c] == "fail" for c in codes) else "warn", len(codes), ", ".join(codes))
    top, before = "", ""
    if pager and identity_cohort:
        def side(other: object, rel: str, key: str, text: str) -> str:
            if not other:
                return f'<a rel="{rel}" hidden></a>'
            return f'<a rel="{rel}" href="{_esc(other)}.summary.html" title="{text} member of {_esc(identity_cohort)} (key {key})">' + \
                   (f"‹ {_esc(other)}" if rel == "prev" else f"{_esc(other)} ›") + "</a>"
        top = (f'<div class="pager" data-me="{_esc(sid)}">' + side(pager.get("prev"), "prev", "k", "previous")
               + f'<span class="pos">{_esc(pager.get("index"))} of {_esc(pager.get("n"))}</span>' + side(pager.get("next"), "next", "j", "next") + "</div>")
        before = f'<script src="{_esc(identity_cohort)}.summary.members.js"></script>'
    nav = _nav(f"{sid} · {project_name}", sections, extra, marks, top)
    header = f"<h1>{_esc(sid)} analysis summary</h1>"
    return _page(f"{sid} analysis summary", nav, header + "".join(parts), before_script=before)


# ---- orchestration -----------------------------------------------------------------------------


def _digest_job(args: tuple[Sources, dict[str, float], float, dict[str, list[tuple[int, int, str]]] | None, str]) -> dict[str, object]:
    src, thr, y, genes, genes_name = args
    return build_digest(src, thr, y, genes, genes_name)


def genes_of(cfg: Config) -> tuple[dict[str, list[tuple[int, int, str]]] | None, str]:
    """The gene list of the gene table and its file's name: `genes_bed` of config.json, else the reference map's
    medical_genes_bed (GIAB's challenging medically relevant genes). None when there is none (a map from before
    1.2.0): the pages then have no gene table."""
    path = Path(cfg.genes_bed) if cfg.genes_bed else None
    if path is None:
        try:
            for line in sp.read_lines(Path(cfg.ref_map_file)):
                k, _, v = line.rstrip("\n").partition("\t")
                if k == "medical_genes_bed" and v:
                    path = Path(v)
        except OSError:
            path = None
    if path is None or not path.exists():
        if cfg.genes_bed:
            raise UgcError(f"genes_bed in config.json names {cfg.genes_bed}, which does not exist")
        return None, ""
    genes = sp.read_genes_bed(sp.read_lines(path))
    if not genes:
        raise UgcError(f"the gene list {path} holds no row of chrom, start, end, name")
    return genes, path.name


def y_threshold_of(code: CodeInfo) -> float:
    b = code.references.get("hifi-wdl-resources")
    if isinstance(b, dict) and isinstance(b.get("scalars"), dict):
        try:
            return float(b["scalars"].get("max_norm_female_chrY_depth", 0.1))  # type: ignore[union-attr]
        except (TypeError, ValueError):
            pass
    return 0.1


def assembly_passes(digest: dict[str, object]) -> bool:
    """The sample has an assembly and no assembly QC flag of severity fail."""
    if not digest.get("assembly"):
        return False
    qc: dict[str, object] = digest.get("qc", {}) or {}  # type: ignore[assignment]
    return not any(str(f.get("code", "")).startswith("asm_") and f.get("severity") == "fail" for f in qc.get("flags", []))  # type: ignore[union-attr]


def _input_yields(db: DB, sid: str, digest: dict[str, object]) -> None:
    """`sequencing.inputs`: what the project recorded about the sample's read files, per movie (sp.input_yields). Like
    `qc` it is set at every summary, from the project's database and not from a run's outputs, so it needs no new
    digest."""
    seq = digest.get("sequencing")
    rec = db.get_sample(sid)
    if isinstance(seq, dict) and rec is not None:
        seq["inputs"] = sp.input_yields(rec.hifi_reads, rec.input_info)


RUN_REPORT_NAME = "run-report.html"   # the run report when it is written beside the summary pages (summary --run-report)


@dataclass
class Collected:
    """The digests of the requested samples, fresh: reused from disk or rebuilt, QC re-evaluated, written back."""
    digests: dict[str, dict[str, object]]
    sources: dict[str, Sources]
    rebuilt: list[str]
    skipped: list[str]   # samples without a successful run in the mode


def collect_digests(cfg: Config, db: DB, code: CodeInfo, *, sample_ids: list[str], mode: str, version: str | None, out_dir: Path,
                    force: bool = False, thresholds: dict[str, float] | None = None, jobs: int = 1) -> Collected:
    """Fresh digests for the samples: reused from `out_dir` when `digest_is_fresh`, rebuilt (in `jobs` processes) and
    written back otherwise; `qc` re-evaluated against the thresholds either way. Shared by `summary` and `export`."""
    thr = thresholds or dict(DEFAULT_THRESHOLDS)
    for sid in sample_ids:
        if not db.sample_exists(sid):
            raise UgcError(f"unknown sample {sid}")
    out_dir.mkdir(parents=True, exist_ok=True)
    y = y_threshold_of(code)
    digests: dict[str, dict[str, object]] = {}
    sources: dict[str, Sources] = {}
    to_build: list[str] = []
    skipped: list[str] = []
    for sid in sample_ids:
        src = resolve_sources(db, sid, mode, version)
        if src is None:
            skipped.append(sid)
            continue
        sources[sid] = src
        dpath = out_dir / f"{sid}.summary.json"
        if not force and dpath.exists():
            doc = read_json(dpath)
            if digest_is_fresh(doc, src):
                digests[sid] = doc  # type: ignore[assignment]
                continue
        to_build.append(sid)
    if to_build:
        # each digest is written the moment it is built: an interrupted run (hours for hundreds of whole-genome
        # members, 30 to 40 s each on one process) resumes where it stopped, the written ones being fresh
        meter = Meter(f"digests ({jobs} process{'es' if jobs > 1 else ''})")
        genes, genes_name = genes_of(cfg)
        work = [(sources[sid], thr, y, genes, genes_name) for sid in to_build]

        def keep(sid: str, digest: dict[str, object], i: int) -> None:
            digest["qc"] = qc_flags(digest, thr)
            _input_yields(db, sid, digest)
            write_json(out_dir / f"{sid}.summary.json", digest)
            digests[sid] = digest
            meter.update(i, len(work), sid)

        if jobs > 1 and len(work) > 1:
            with concurrent.futures.ProcessPoolExecutor(max_workers=jobs) as pool:
                for i, (sid, digest) in enumerate(zip(to_build, pool.map(_digest_job, work)), 1):
                    keep(sid, digest, i)
        else:
            for i, (sid, w) in enumerate(zip(to_build, work), 1):
                keep(sid, _digest_job(w), i)
        meter.close(f"digests: {len(work)} built in {hms(meter.elapsed)}" if len(work) >= 10 else None)
    for sid, digest in digests.items():
        if sid in to_build:
            continue   # written above
        digest["qc"] = qc_flags(digest, thr)  # thresholds may have changed since the digest was written
        _input_yields(db, sid, digest)        # and `samples check` may have read the files again
        write_json(out_dir / f"{sid}.summary.json", digest)
    return Collected(digests=digests, sources=sources, rebuilt=to_build, skipped=skipped)


def run(cfg: Config, db: DB, code: CodeInfo, *, sample_ids: list[str] | None, cohort_id: str | None, mode: str,
        version: str | None, out_dir: Path, force: bool = False, thresholds: dict[str, float] | None = None,
        jobs: int = 1, pass_list: Path | None = None, pass_on: str = "assembly", run_report: bool = False) -> list[Path]:
    """Write the per-sample reports (and the cohort report when asked); returns the report paths written. With
    `run_report` the run report of the same runs goes into the folder as run-report.html; the cohort page links to
    a run report that lies beside it, and the report to the cohort pages beside it. With
    pass_list, also the IDs that pass `pass_on`, in the sample sheet's order, one per line: `assembly` (an assembly
    without a QC fail), `identity` (no identity failure in the cohort's cohort_qc run and no undeclared relative or
    duplicate earlier in the sheet; a pair the sheet declares stays; needs --cohort), `all` (both)."""
    thr = thresholds or dict(DEFAULT_THRESHOLDS)
    if pass_on not in PASS_ON:
        raise UgcError(f"--pass-on must be one of {', '.join(PASS_ON)}, not {pass_on!r}")
    cohort: Cohort | None = None
    if cohort_id:
        cohort = db.get_cohort(cohort_id)
        if cohort is None:
            raise UgcError(f"unknown cohort {cohort_id}")
    if pass_list is not None and pass_on != "assembly" and cohort is None:
        raise UgcError(f"--pass-on {pass_on} needs --cohort: the identity checks come from the cohort's cohort_qc run")
    targets: list[str] = []
    for sid in (sample_ids or []) + (cohort.members if cohort else []) + ([] if (sample_ids or cohort) else db.list_sample_ids()):
        if sid not in targets:
            targets.append(sid)
    tools = sp.scan_tool_versions(cfg.code_dir)
    project_name = cfg.project_dir.name or "project"
    written: list[Path] = []
    collected = collect_digests(cfg, db, code, sample_ids=targets, mode=mode, version=version, out_dir=out_dir, force=force,
                                thresholds=thr, jobs=jobs)
    for sid in collected.skipped:
        diag(f"{sid}: no successful {mode} run; skipped")
    digests, to_build = collected.digests, collected.rebuilt
    cohort_links = [(c, f"{c}.summary.html") for c in ([cohort.cohort_id] if cohort else [])]
    # the cohort digest first: the identity rows of its cohort_qc run go into the members' pages
    cdigest: dict[str, object] | None = None
    identity_rows: dict[str, dict[str, object]] = {}
    tr_rows: dict[str, dict[str, object]] = {}
    cell_rows: dict[str, dict[str, object]] = {}
    if cohort:
        from .summary_cohort import build_cohort_digest  # noqa: PLC0415 - keeps the cohort page optional
        cruns = resolve_cohort_runs(db, cohort.cohort_id, mode, version)
        cdigest = build_cohort_digest(cohort, {sid: digests[sid] for sid in cohort.members if sid in digests}, cruns, mode, thr,
                                      genes_of_interest=cfg.methyl_genes_of_interest,
                                      registered_cells=sp.registered_cells(db.read_file_infos()),
                                      member_tools={sid: member_tools(db, digests[sid])["label"] for sid in cohort.members if sid in digests})
        ident: dict[str, object] = cdigest.get("identity", {}) or {}  # type: ignore[assignment]
        identity_rows = ident.get("members", {}) or {}  # type: ignore[assignment]
        dec: dict[str, object] = (cdigest.get("methylation", {}) or {}).get("deconvolution", {}) or {}  # type: ignore[union-attr, assignment]
        if dec.get("available"):
            medians = {c: s.get("median", 0.0) for c, s in (dec.get("stats") or {}).items()}  # type: ignore[union-attr]
            for msid, row in (dec.get("members") or {}).items():  # type: ignore[union-attr]
                cell_rows[msid] = {**row, "medians": medians, "flagged": msid in (dec.get("flags") or {})}
        trd: dict[str, object] = cdigest.get("tandem_repeats", {}) or {}  # type: ignore[assignment]
        if trd.get("available"):
            for msid, counts in (trd.get("members") or {}).items():  # type: ignore[union-attr]
                tr_rows[msid] = {"counts": counts, "findings": [f for f in trd.get("findings", []) if f.get("sample_id") == msid],  # type: ignore[union-attr]
                                 "outliers": (trd.get("outliers_top") or {}).get(msid, [])}  # type: ignore[union-attr]
    context: dict[str, list[dict[str, object]]] = {}
    pagers: dict[str, dict[str, object]] = {}
    if cohort and cdigest is not None:
        from .summary_cohort import member_context  # noqa: PLC0415
        context = member_context(cdigest)
        present_rows = [r for r in cdigest.get("members", []) if r.get("present")]  # type: ignore[union-attr]
        order = [str(r["id"]) for r in present_rows]
        for n, msid in enumerate(order):
            pagers[msid] = {"prev": order[n - 1] if n else None, "next": order[n + 1] if n + 1 < len(order) else None, "index": n + 1, "n": len(order)}
        # the member list beside the pages: a sample page reads it to step through the members a filter keeps
        rows_js = [[str(r["id"]), str(r.get("qc_status") or ""), " ".join(str(f) for f in r.get("flags") or [])] for r in present_rows]  # type: ignore[union-attr]
        (out_dir / f"{cohort.cohort_id}.summary.members.js").write_text(
            "window.UGC_MEMBERS=" + json.dumps({"cohort": cohort.cohort_id, "rows": rows_js}, separators=(",", ":")) + ";\n")
    asm_passed: list[str] = []
    for i, sid in enumerate(targets):
        if sid not in digests:
            continue
        digest = digests[sid]
        if assembly_passes(digest):
            asm_passed.append(sid)
        hpath = out_dir / f"{sid}.summary.html"
        links = cohort_links or [(c, f"{c}.summary.html") for c in db.sample_cohorts(sid) if (out_dir / f"{c}.summary.html").exists()]
        hpath.write_text(render_sample(digest, tools, project_name=project_name, project_url=cfg.project_url or DEFAULT_PROJECT_URL,
                                       cohort_links=links, identity_row=identity_rows.get(sid), identity_cohort=cohort.cohort_id if cohort else None,
                                       tr_row=tr_rows.get(sid), tools_row=member_tools(db, digest), cell_row=cell_rows.get(sid),
                                       context_rows=context.get(sid), pager=pagers.get(sid),
                                       movie_use=((cdigest or {}).get("batches") or {}).get("movie_use") if cohort else None))  # type: ignore[union-attr]
        written.append(hpath)
        diag(f"{sid}: digest {'rebuilt' if sid in to_build else 'reused'}, wrote {hpath.name}")
        if (i + 1) % 50 == 0:
            diag(f"{i + 1}/{len(targets)} samples")
    if cohort and cdigest is not None:
        from .summary_cohort import render_cohort, render_explorer  # noqa: PLC0415
        write_json(out_dir / f"{cohort.cohort_id}.summary.json", cdigest)
        cpath = out_dir / f"{cohort.cohort_id}.summary.html"
        beside = run_report or (out_dir / RUN_REPORT_NAME).is_file()
        cpath.write_text(render_cohort(cdigest, tools, project_name=project_name, project_url=cfg.project_url or DEFAULT_PROJECT_URL,
                                       run_report=RUN_REPORT_NAME if beside else ""))
        written.append(cpath)
        (out_dir / f"{cohort.cohort_id}.explore.html").write_text(render_explorer(cdigest, project_name=project_name))
        diag(f"{cohort.cohort_id}: wrote {cpath.name} ({len(cdigest.get('members', []))} members)")  # type: ignore[arg-type]
    if run_report:
        from . import report as run_report_mod  # noqa: PLC0415 - this module is imported by it lazily, and imports it for its tables
        from . import usage as usage_mod  # noqa: PLC0415
        rpath = out_dir / RUN_REPORT_NAME
        rpath.write_text(run_report_mod.build(cfg, db, code, ugc_wgw_version=version, cohort=cohort.cohort_id if cohort else None,
                                              prices=usage_mod.parse_prices(cfg, None),
                                              cohort_links=run_report_mod.cohort_pages_beside(db, out_dir)))
        written.append(rpath)
        diag(f"wrote {rpath.name}")
    if pass_list is not None:
        sheet_order = {sid: i for i, sid in enumerate(db.list_sample_ids())}
        if pass_on == "assembly":
            passed, what = asm_passed, "have an assembly without a QC fail"
        else:
            from .summary_cohort import identity_pass  # noqa: PLC0415
            assert cohort is not None and cdigest is not None
            if not (cdigest.get("identity") or {}).get("available"):  # type: ignore[union-attr]
                raise UgcError(f"--pass-on {pass_on}: cohort {cohort.cohort_id} has no successful cohort_qc run in {mode} mode "
                               f"(ugc-wgw submit --mode {mode} --cohort {cohort.cohort_id} --stage cohort_qc)")
            passed, excluded = identity_pass(cdigest, sheet_order)
            for sid, why in excluded:
                diag(f"pass list: {sid} excluded: {why}")
            what = "pass the identity checks (no failure, no undeclared relative or duplicate earlier in the sheet)"
            if pass_on == "all":
                passed = [sid for sid in passed if sid in asm_passed]
                what += " and have an assembly without a QC fail"
        pass_list.parent.mkdir(parents=True, exist_ok=True)
        pass_list.write_text("".join(sid + "\n" for sid in sorted(passed, key=lambda s: sheet_order.get(s, len(sheet_order)))))
        written.append(pass_list)
        diag(f"pass list ({pass_on}): {len(passed)} of {len(digests)} summarised sample(s) {what} -> {pass_list}")
    return written
