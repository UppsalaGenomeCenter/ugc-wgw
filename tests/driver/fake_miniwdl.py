#!/usr/bin/env python3
"""Fake `miniwdl` for driver tests: reproduces miniwdl 1.15.0's run-directory conventions without running WDL.

Accepts `miniwdl run <wdl> -i INPUTS --dir DIR/. -o RUN.json [--cfg F] [--no-color] [--log-json]` and
`miniwdl --version`. Validates the inputs the way miniwdl does (namespaced keys, only declared inputs,
required inputs present; exit 2 otherwise), writes workflow.log, then either succeeds (out/, outputs.json,
run.json with "outputs", exit 0) or fails (error.json, run.json with "error", exit 1).

Environment knobs:
  UGC_WGW_FAKE_FAIL=id1,id2   subjects that fail (ids ending in _FAIL always fail)
  UGC_WGW_FAKE_SLEEP=SECONDS  wait before finishing
  UGC_WGW_FAKE_HANG=1         ignore completion; on SIGTERM write an Interrupted error and exit 143
  UGC_WGW_FAKE_VERSION=STR    echo this as ugc_wgw_workflow_version instead of the input
  UGC_WGW_FAKE_TRACE=FILE     append "start <id> <t>" / "end <id> <t>" lines
  UGC_WGW_FAKE_ENV_LOG=FILE   append "<id> MINIWDL__UGC_WGW__GPU_TYPE=<repr>" per run (the driver's GPU-type override)
  UGC_WGW_FAKE_FAIL_CLASS=<class>[:<exit_status>]   error class of a failure (default CommandFailed:1); CommandFailed
                          mimics miniwdl 1.15 (no message, exit_status/stderr_file/node/dir, top-level from_dir)
  UGC_WGW_FAKE_FAIL_ATTEMPTS=1,2   fail only when the attempt directory is attempt-<n> for n in the list
  UGC_WGW_FAKE_FAIL_RESOURCE=memory|time   the failure is a resource one: exit 137 with an oom_kill line (memory) or
                          143 with DUE TO TIME LIMIT (time) in the task's SLURM log; it is cured by an escalation of
                          task fake_task for that resource in MINIWDL__UGC_WGW__ESCALATIONS (a factor above 1 or a
                          minimum), which the fake applies like the plugin: a NOTICE `ugc-wgw resource escalation
                          applied` in workflow.log.json and success. UGC_WGW_FAKE_FAIL_RESOURCE_INCURABLE=1 fails anyway.
  UGC_WGW_FAKE_SLURM_LOG=TEXT write TEXT (\n decoded) to <attempt>/call-fake/slurm_singularity.log.txt on every run
  UGC_WGW_FAKE_STDERR=TEXT    write TEXT to <attempt>/call-fake/stderr.txt
  UGC_WGW_FAKE_TASK_LOG=1     log one task (`fake_task`, dir call-fake) as `task setup` + `done` in workflow.log.json
  UGC_WGW_FAKE_IGNORE_TERM=1  with UGC_WGW_FAKE_HANG: ignore SIGTERM so the driver has to SIGKILL
  UGC_WGW_FAKE_INFERRED_SEX=S1=MALE,S2=FEMALE   inferred_sex per sample for singleton/upstream (default ""); a seed
                          may also carry a non-WDL "inferred_sex" key (tests/driver/helpers.py seed_success)
  UGC_WGW_FAKE_SOMALIER_SEX=S1=MALE             somalier's chrX call per sample (default ""); seed key "somalier_sex";
                          seed key "legacy" (true) omits the 0.14.0 sex outputs and the extract (a run from before them)
  UGC_WGW_FAKE_RELATEDNESS=S1:S2=0.98,S1:S3=0.5 relatedness of pairs in cohort_qc's tables (default 0.01 per pair); a pair the
                          cohort_qc inputs declare as parent-child gets expected 0.5 in the tables
  UGC_WGW_FAKE_FAIL_STAGES=cohort_qc   stages that fail (every subject), on top of UGC_WGW_FAKE_FAIL
  UGC_WGW_FAKE_SHARED_AFTER=SECONDS|never   the stage's shared calls (stages.StageSpec.shared_calls) are logged as
                          finished at the start of a run, as a run that replays them does; with SECONDS that long after
                          the start (a run that computes them), with `never` not at all
  seed key "haplogroup" (default H5a7): the sample's mitochondrial haplogroup in the 0.15.0 outputs (omitted with "legacy")
  seed key "imprinting" ("anomalous"): the sample's methbat report (0.16.0; omitted with "legacy") carries an Anomalous region
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import pathlib
import signal
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "bin"))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ugc_wgw.stages import STAGES, declared_calls, declared_inputs  # noqa: E402
from fixtures import PANGENOME_CHROMS, fixture_bytes, stats_values  # noqa: E402

REF = "GRCh38_GIABv3"


def _trace(line: str) -> None:
    path = os.environ.get("UGC_WGW_FAKE_TRACE")
    if path:
        with open(path, "a") as fh:
            fh.write(f"{line} {time.time():.3f}\n")
    env_log = os.environ.get("UGC_WGW_FAKE_ENV_LOG")
    if env_log and line.startswith("start "):   # what the driver put in the engine's environment
        with open(env_log, "a") as fh:
            fh.write(f"{line.split()[1]} MINIWDL__UGC_WGW__GPU_TYPE={os.environ.get('MINIWDL__UGC_WGW__GPU_TYPE', '-')!r}\n")


def _sex_outputs(sid: str, v: dict[str, object], inferred: str, files: dict[str, object], strings: dict[str, object]) -> None:
    """The 0.14.0 outputs of upstream/singleton (the extract, somalier's call, the resolved sex), unless the seed says
    `legacy` (a run from before them). somalier's call: the seed's `somalier_sex`, else UGC_WGW_FAKE_SOMALIER_SEX."""
    if v.get("legacy"):
        return
    if "somalier_sex" in v:
        somalier = str(v["somalier_sex"] or "")
    else:
        table = dict(item.split("=", 1) for item in os.environ.get("UGC_WGW_FAKE_SOMALIER_SEX", "").split(",") if "=" in item)
        somalier = table.get(sid, "")
    declared = str(v.get("declared_sex") or "").upper()
    resolved, source = (declared, "declared") if declared else (inferred, "coverage") if inferred else (somalier, "somalier") if somalier else ("", "none")
    files["somalier_extract"] = f"{sid}.somalier"
    files["somalier_sex_tsv"] = f"{sid}.sex.tsv"
    strings.update({"somalier_sex": somalier, "resolved_sex": resolved, "resolved_sex_source": source})


def _mito_outputs(sid: str, v: dict[str, object], files: dict[str, object], strings: dict[str, object]) -> None:
    """The 0.15.0 outputs of upstream/singleton (the collapsed chrM sets, the per-haplotype VCF, the haplogroups), unless
    the seed says `legacy`; the sample's haplogroup from the seed's `haplogroup` (default H5a7)."""
    if v.get("legacy"):
        return
    for name, suffix in (("mt_small_variant_vcf", "mt.small_variants.vcf.gz"), ("mt_sv_vcf", "mt.svs.vcf.gz"), ("mt_haplotypes_vcf", "mt.haplotypes.vcf.gz")):
        files[name] = f"{sid}.{REF}.{suffix}"
        files[name + "_index"] = f"{sid}.{REF}.{suffix}.tbi"
    files["mt_haplotypes_tsv"] = f"{sid}.{REF}.mt.haplotypes.tsv"
    files["mt_summary"] = f"{sid}.{REF}.mt.summary.tsv"
    files["mt_haplogroups"] = f"{sid}.{REF}.mt.haplogroups.tsv"
    strings["mt_haplogroup"] = str(v.get("haplogroup") or "H5a7")


def _inferred_sex(sid: str, v: dict[str, object]) -> str:
    """mosdepth's inference, faked: the seed's knob, else the UGC_WGW_FAKE_INFERRED_SEX table, else unknown."""
    if "inferred_sex" in v:
        return str(v["inferred_sex"] or "")
    table = dict(item.split("=", 1) for item in os.environ.get("UGC_WGW_FAKE_INFERRED_SEX", "").split(",") if "=" in item)
    return table.get(sid, "")


def _write_json(path: pathlib.Path, doc: object) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def make_outputs(stage: str, inputs: dict[str, object], run_dir: pathlib.Path,
                 ugc_wgw_version: str | None = None) -> dict[str, object]:
    """Create out/<name>/... files and return the namespaced outputs dict (absolute paths), like miniwdl."""
    ns = f"ugc_wgw_{stage}."
    v = {k[len(ns):]: val for k, val in inputs.items() if k.startswith(ns)}
    sid = str(v.get("sample_id") or v.get("cohort_id"))
    files: dict[str, object] = {}
    strings: dict[str, object] = {}

    def f(name: str, filename: str) -> None:
        files[name] = filename
        files[name + "_index"] = filename + (".bai" if filename.endswith(".bam") else ".tbi")

    if stage == "singleton":
        f("merged_haplotagged_bam", f"{sid}.{REF}.haplotagged.bam")
        f("phased_small_variant_vcf", f"{sid}.{REF}.small_variants.phased.vcf.gz")
        f("phased_sv_vcf", f"{sid}.{REF}.structural_variants.phased.vcf.gz")
        f("phased_trgt_vcf", f"{sid}.{REF}.trgt.sorted.vcf.gz")
        f("small_variant_gvcf", f"{sid}.{REF}.small_variants.g.vcf.gz")
        f("cpg_pileup_bed", f"{sid}.{REF}.haplotagged.cpg.bed.gz")
        f("kivvi_kiv2_vcf", f"{sid}.{REF}.kivvi.kiv2.vcf.gz")
        f("mosdepth_region_bed", f"{sid}.{REF}.mosdepth.regions.bed.gz")
        f("mitorsaw_vcf", f"{sid}.{REF}.mitorsaw.vcf.gz")
        files["read_quality_plot"] = f"{sid}.{REF}.read_quality.png"
        files["sv_stats_plot"] = f"{sid}.{REF}.sv_stats.png"
        files["pbstarphase_tsv"] = f"{sid}.{REF}.pbstarphase.pharmcat.tsv"
        files["stats_file"] = f"{sid}.stats.txt"
        files["msg_file"] = f"{sid}.messages.txt"
        for name, fname in (("mosdepth_summary", f"{sid}.{REF}.mosdepth.summary.txt"), ("sv_copynum_summary", f"{sid}.{REF}.copynum.summary.json"),
                            ("sv_copynum_bedgraph", f"{sid}.{REF}.copynum.bedgraph"), ("small_variant_stats", f"{sid}.{REF}.small_variants.vcf.stats.txt"),
                            ("bcftools_roh_out", f"{sid}.{REF}.bcftools_roh.out.gz"), ("phase_stats", f"{sid}.{REF}.hiphase.stats.tsv"),
                            ("phase_blocks", f"{sid}.{REF}.hiphase.blocks.tsv"), ("trgt_coverage_dropouts", f"{sid}.{REF}.trgt.dropouts.txt"),
                            ("methbat_profile", f"{sid}.{REF}.methbat.profile.tsv"), ("paraphase_summary", f"{sid}.paraphase.json"),
                            ("mitorsaw_hap_stats", f"{sid}.{REF}.mitorsaw.json"), ("pbstarphase_summary", f"{sid}.pbstarphase.json"),
                            ("kivvi_kiv2_json", f"{sid}.{REF}.kivvi.kiv2.json"), ("kivvi_d4z4_json", f"{sid}.{REF}.kivvi.d4z4.json")):
            files[name] = fname
        inferred = _inferred_sex(sid, v)
        strings.update({"inferred_sex": inferred, "msg": []})
        strings.update({"stat_" + k: val for k, val in stats_values(sid, inferred).items() if k not in ("sample_id", "inferred_sex")})
        strings["stat_depth_mean"] = "30.1"
        _sex_outputs(sid, v, inferred, files, strings)
        _mito_outputs(sid, v, files, strings)
        if not v.get("legacy"):
            files["methbat_report"] = f"{sid}.{REF}.methbat.report.tsv"
    elif stage == "upstream":
        if v.get("run_fibertools"):   # upstream v4.1.0: the tagged BAM is the stage's alignment, the untagged one an output of its own
            f("aligned_hifi_reads", f"{sid}.{REF}.ft.nucleosomes.bam")
            f("discover_aligned_bam", f"{sid}.{REF}.hifi_reads.bam")
        else:
            f("aligned_hifi_reads", f"{sid}.{REF}.hifi_reads.bam")
        if v.get("aligned_bam_in"):
            files["input_checks"] = f"{sid}.input_checks.tsv"
            files["input_provenance"] = f"{sid}.input_provenance.tsv"
        if v.get("fail_reads"):
            f("aligned_fail_reads", f"{sid}.{REF}.fail_reads.bam")
        f("small_variant_vcf", f"{sid}.{REF}.small_variants.vcf.gz")
        f("small_variant_gvcf", f"{sid}.{REF}.small_variants.g.vcf.gz")
        if v.get("run_sawfish_call", True):
            f("sv_vcf", f"{sid}.{REF}.structural_variants.vcf.gz")
        files["discover_tar"] = f"{sid}.tar"
        f("kivvi_kiv2_vcf", f"{sid}.{REF}.kivvi.kiv2.vcf.gz")
        f("mosdepth_region_bed", f"{sid}.{REF}.mosdepth.regions.bed.gz")
        for name, fname in (("mosdepth_summary", f"{sid}.{REF}.mosdepth.summary.txt"), ("sv_copynum_summary", f"{sid}.{REF}.copynum.summary.json"),
                            ("sv_copynum_bedgraph", f"{sid}.{REF}.copynum.bedgraph"), ("paraphase_output_json", f"{sid}.paraphase.json"),
                            ("mitorsaw_hap_stats", f"{sid}.{REF}.mitorsaw.json"), ("kivvi_kiv2_json", f"{sid}.{REF}.kivvi.kiv2.json"),
                            ("kivvi_d4z4_json", f"{sid}.{REF}.kivvi.d4z4.json")):
            files[name] = fname
        f("mitorsaw_vcf", f"{sid}.{REF}.mitorsaw.vcf.gz")
        inferred = _inferred_sex(sid, v)
        strings.update({"inferred_sex": inferred, "stat_depth_mean": "30.1", "msg": [f"{sid}: fake upstream message"]})
        _sex_outputs(sid, v, inferred, files, strings)
        _mito_outputs(sid, v, files, strings)
    elif stage == "cohort_call":
        members = list(v.get("sample_ids", []))  # type: ignore[arg-type]
        f("cohort_small_variant_vcf", f"{sid}.joint.{REF}.small_variants.vcf.gz")
        files["split_small_variant_vcfs"] = [f"{m}.{sid}.joint.{REF}.small_variants.vcf.gz" for m in members]
        files["split_small_variant_vcf_indices"] = [x + ".tbi" for x in files["split_small_variant_vcfs"]]  # type: ignore[union-attr]
        if v.get("run_sawfish_joint_call"):
            f("cohort_sv_vcf", f"{sid}.joint.{REF}.structural_variants.vcf.gz")
            files["split_sv_vcfs"] = [f"{m}.{sid}.joint.{REF}.structural_variants.vcf.gz" for m in members]
            files["split_sv_vcf_indices"] = [x + ".tbi" for x in files["split_sv_vcfs"]]  # type: ignore[union-attr]
    elif stage == "downstream":
        if not v.get("legacy"):
            files["methbat_report"] = f"{sid}.{REF}.methbat.report.tsv"
        f("merged_haplotagged_bam", f"{sid}.{REF}.haplotagged.bam")
        f("phased_small_variant_vcf", f"{sid}.{REF}.small_variants.phased.vcf.gz")
        f("phased_sv_vcf", f"{sid}.{REF}.structural_variants.phased.vcf.gz")
        f("trgt_vcf", f"{sid}.{REF}.trgt.sorted.vcf.gz")
        f("cpg_pileup_bed", f"{sid}.{REF}.haplotagged.cpg.bed.gz")
        files["read_quality_plot"] = f"{sid}.{REF}.read_quality.png"
        files["sv_stats_plot"] = f"{sid}.{REF}.sv_stats.png"
        files["pbstarphase_tsv"] = f"{sid}.{REF}.pbstarphase.pharmcat.tsv"
        files["stats_file"] = f"{sid}.stats.txt"
        files["msg_file"] = f"{sid}.messages.txt"
        for name, fname in (("small_variant_stats", f"{sid}.{REF}.small_variants.vcf.stats.txt"), ("bcftools_roh_out", f"{sid}.{REF}.bcftools_roh.out.gz"),
                            ("phase_stats", f"{sid}.{REF}.hiphase.stats.tsv"), ("phase_blocks", f"{sid}.{REF}.hiphase.blocks.tsv"),
                            ("trgt_coverage_dropouts", f"{sid}.{REF}.trgt.dropouts.txt"), ("methbat_profile", f"{sid}.{REF}.methbat.profile.tsv"),
                            ("pbstarphase_json", f"{sid}.pbstarphase.json")):
            files[name] = fname
        strings.update({"msg": list(v.get("upstream_msg", []))})  # type: ignore[arg-type]
        strings.update({"stat_" + k: val for k, val in stats_values(sid, str(v.get("sex") or "")).items() if k not in ("sample_id", "inferred_sex")})
    elif stage == "assembly":
        trio = bool(v.get("father_hifi_reads")) and bool(v.get("mother_hifi_reads"))
        tag = "dip" if trio else "bp"
        haps = ["hap1", "hap2"]
        prim = [] if trio else ["p_ctg"]       # hifiasm writes primary contigs only without trio binning
        files["assembly_noseq_gfas"] = [f"{sid}.asm.{tag}.{h}.p_ctg.noseq.gfa" for h in haps] + \
            [f"{sid}.asm.{tag}.{p}.noseq.gfa" for p in prim] + [f"{sid}.asm.{tag}.{u}_utg.noseq.gfa" for u in ("p", "r")]
        files["assembly_lowQ_beds"] = [f"{sid}.asm.{tag}.{h}.p_ctg.lowQ.bed" for h in haps] + \
            [f"{sid}.asm.{tag}.{p}.lowQ.bed" for p in prim] + [f"{sid}.asm.{tag}.{u}_utg.lowQ.bed" for u in ("p", "r")]
        if prim:
            files["primary_fasta"] = f"{sid}.asm.bp.p_ctg.fasta.gz"
            files["primary_stats"] = f"{sid}.asm.bp.p_ctg.fasta.stats.txt"
        files["hap_fastas"] = [f"{sid}.asm.{tag}.{h}.p_ctg.fasta.gz" for h in haps]
        files["assembly_stats"] = [f"{sid}.asm.{tag}.{h}.p_ctg.fasta.stats.txt" for h in haps]
        files["assembler_version"] = f"{sid}.asm.hifiasm.version.txt"
        files["flagger_bed"] = f"{sid}.asm.flagger.bed"
        files["flagger_summary"] = f"{sid}.asm.flagger.summary.tsv"
        files["contig_qc"] = f"{sid}.asm.contig_qc.tsv"
        if v.get("keep_read_alignment", True):   # the entrypoint's default since 0.21.0
            f("read_alignment_bam", f"{sid}.asm.reads.bam")
        f("asm_cpg_pileup_bed", f"{sid}.asm.reads.5mC.bed.gz")
        files["asm_cpg_pileup_summary"] = f"{sid}.asm.reads.summary.json"
        strings["asm_cpg_sites"] = "55000000"
        strings.update({"trio": trio, "haplotype_labels": ["pat", "mat"] if trio else haps, "assembler_used": str(v.get("assembler") or "hifiasm"),
                        "read_aligner_used": str(v.get("read_aligner") or "minimap2")})
        if trio:
            files["trio_eval"] = [f"{sid}.asm.{h}.trioeval.txt" for h in ("pat", "mat")]
            strings.update({"hap1_parent": v.get("father_id"), "hap2_parent": v.get("mother_id")})
    elif stage == "assembly_call":
        labels = [str(x) for x in v.get("haplotype_labels", ["hap1", "hap2"])]  # type: ignore[union-attr]
        files["asm_bams"] = [f"{sid}.{h}.asm.{REF}.bam" for h in labels]
        files["asm_bam_indices"] = [x + ".bai" for x in files["asm_bams"]]  # type: ignore[union-attr]
        files["asm_pafs"] = [f"{sid}.{h}.asm.{REF}.paf.gz" for h in labels]
        files["chrom_coverage"] = f"{sid}.asm.chrom_coverage.tsv"
        files["karyotype_json"] = f"{sid}.asm.karyotype.json"
        files["regroup_log"] = f"{sid}.asm.regroup.tsv"
        f("dipcall_vcf", f"{sid}.dipcall.{REF}.vcf.gz")
        files["dipcall_vcf_stats"] = f"{sid}.dipcall.{REF}.vcf.gz.stats.txt"
        files["dipcall_raw_vcf"] = f"{sid}.dip.vcf.gz"
        files["dipcall_bed"] = f"{sid}.dip.bed"
        files["dipcall_hap_beds"] = [f"{sid}.hap1.bed", f"{sid}.hap2.bed"]
        f("pav_vcf", f"{sid}.pav.{REF}.vcf.gz")
        files["pav_vcf_stats"] = f"{sid}.pav.{REF}.vcf.gz.stats.txt"
        files["pav_raw_vcf"] = f"{sid}.pav.raw.vcf.gz"
        files["pav_raw_vcf_index"] = f"{sid}.pav.raw.vcf.gz.csi"
        files["pav_callable_beds"] = [f"{sid}.pav.callable_ref_{h}.bed" for h in ("h1", "h2")]
        files["call_spectra"] = f"{sid}.asm.call_spectra.tsv"
        if v.get("flagger_bed"):
            files["unreliable_beds"] = [f"{sid}.{h}.asm.unreliable.bed" for h in labels]
            files["reliable_bed"] = f"{sid}.asm.reliable.bed"
            files["reliable_summary"] = f"{sid}.asm.reliable.summary.tsv"
        if v.get("read_small_variant_vcf"):
            files["concordance"] = f"{sid}.asm.concordance.tsv"
        strings.update({"inferred_karyotype": "unknown", "haplotype_labels_out": labels})
    elif stage == "cohort_merge":
        f("cohort_sv_vcf", f"{sid}.merged.{REF}.structural_variants.vcf.gz")
        f("cohort_trgt_vcf", f"{sid}.merged.{REF}.trgt.vcf.gz")
        files["cohort_trgt_lps"] = f"{sid}.merged.{REF}.trgt.lps.tsv"
        if v.get("run_glnexus", True):
            f("cohort_small_variant_vcf", f"{sid}.merged.{REF}.small_variants.vcf.gz")
        if v.get("merge_mitochondria"):
            f("cohort_mt_small_variant_vcf", f"{sid}.merged.{REF}.mt_small_variants.vcf.gz")
            f("cohort_mt_sv_vcf", f"{sid}.merged.{REF}.mt_svs.vcf.gz")
            files["cohort_mt_haplogroups"] = f"{sid}.merged.{REF}.mt_haplogroups.tsv"
    elif stage == "cohort_pangenome":
        chroms = [str(c) for c in v.get("chromosomes", [])] or list(PANGENOME_CHROMS)  # type: ignore[union-attr]
        pre = f"{sid}.pangenome.{REF}"
        f("pangenome_vcf", f"{pre}.vcf.gz")
        f("pangenome_wave_vcf", f"{pre}.wave.vcf.gz")
        files["chrom_gbzs"] = [f"{pre}.{c}.gbz" for c in chroms]
        files["chrom_gfas"] = [f"{pre}.{c}.gfa.gz" for c in chroms]
        files["chrom_graph_stats"] = [f"{pre}.{c}.graph-stats.tsv" for c in chroms]
        files["chrom_logs"] = [f"{pre}.{c}.cactus-logs.tar.gz" for c in chroms]
        files["chrom_path_stats"] = [f"{pre}.{c}.path-stats.tsv.gz" for c in chroms]
        files["chrom_refgaps"] = [f"{pre}.{c}.refgaps.bed.gz" for c in chroms]
        files["chrom_genome_bp"] = [f"{pre}.{c}.genome-bp.tsv" for c in chroms]
        files["chrom_degree_stats"] = [f"{pre}.{c}.degree.tsv" for c in chroms]
        files["chrom_growth"] = [f"{pre}.{c}.growth.tsv" for c in chroms]
        files["chrom_construct_genomes"] = [f"{pre}.{c}.construct_genomes.txt" for c in chroms]
        if v.get("mask_rdna"):   # the optional masking: one task more, its table
            files["rdna_mask_table"] = f"{pre}.chr21.rdna_mask.tsv"
        full = chroms if v.get("full_graph") else []   # the optional full graph: one task more per chromosome, empty arrays otherwise
        files["chrom_full_gbzs"] = [f"{pre}.{c}.full.gbz" for c in full]
        files["chrom_full_gfas"] = [f"{pre}.{c}.full.gfa.gz" for c in full]
        files["chrom_full_graph_stats"] = [f"{pre}.{c}.full.graph-stats.tsv" for c in full]
        files["chrom_full_genome_bp"] = [f"{pre}.{c}.full.genome-bp.tsv" for c in full]
        files["chrom_full_logs"] = [f"{pre}.{c}.full.join.log" for c in full]
        files["member_stats_shards"] = [f"{pre}.wave.{c}.stats.txt" for c in chroms]
        files["member_stats"] = f"{pre}.members.tsv"
        files["name_map"] = f"{sid}.pangenome.name_map.tsv"
        files["split_log"] = f"{pre}.split.log"
        files["split_cactus_logs"] = f"{pre}.split.cactus-logs.tar.gz"
        files["contig_sizes"] = f"{pre}.contig_sizes.tsv"
        files["ambiguous_contigs"] = f"{pre}.ambiguous_contigs.tsv"
        f("freq_vcf", f"{pre}.freq.vcf.gz")
        files["freq_summary"] = f"{pre}.freq.summary.tsv"
        files["freq_samples"] = f"{pre}.freq.samples.tsv"
        if v.get("sv_vcf"):
            files["truvari_summary"] = f"{pre}.truvari.json"
            files["truvari_details"] = f"{pre}.truvari.tar.gz"
        strings["chromosomes_built"] = chroms
        strings["construct_members_built"] = int(v.get("construct_members") or len(v.get("sample_ids") or []))  # type: ignore[arg-type, call-overload]
    elif stage == "cohort_freq":
        if v.get("small_variant_vcf"):
            f("small_variant_freq_vcf", f"{sid}.freq.{REF}.small_variants.vcf.gz")
        f("sv_freq_vcf", f"{sid}.freq.{REF}.structural_variants.vcf.gz")
        if v.get("mt_small_variant_vcf"):
            f("mt_small_variant_freq_vcf", f"{sid}.freq.{REF}.mt_small_variants.vcf.gz")
        if v.get("mt_sv_vcf"):
            f("mt_sv_freq_vcf", f"{sid}.freq.{REF}.mt_svs.vcf.gz")
        files["freq_summary"] = f"{sid}.freq.{REF}.summary.tsv"
        files["freq_samples"] = f"{sid}.freq.{REF}.samples.tsv"
    elif stage == "cohort_qc":
        members = [str(m) for m in v.get("sample_ids", [])]  # type: ignore[union-attr]
        for name in ("qc_pairs", "qc_samples", "qc_groups", "qc_summary", "qc_members", "qc_related_pairs"):
            files[name] = f"{sid}.qc.{REF}.{name[3:]}.tsv"
        files["qc_html"] = f"{sid}.qc.{REF}.html"
        files["qc_ped"] = f"{sid}.qc.ped"
        if v.get("run_ancestry"):
            files["qc_ancestry"] = f"{sid}.qc.{REF}.somalier-ancestry.tsv"
            files["qc_ancestry_html"] = f"{sid}.qc.{REF}.somalier-ancestry.html"
        files["somalier_extracts"] = [f"{m}.somalier" for m in members]
    elif stage == "intake":
        f("aligned_hifi_reads", f"{sid}.{REF}.hifi_reads.bam")
        f("small_variant_vcf", f"{sid}.{REF}.small_variants.vcf.gz")
        f("sv_vcf", f"{sid}.{REF}.structural_variants.vcf.gz")
        if v.get("gvcf_in"):
            f("small_variant_gvcf", f"{sid}.{REF}.small_variants.g.vcf.gz")
        f("mosdepth_region_bed", f"{sid}.{REF}.mosdepth.regions.bed.gz")
        files["mosdepth_summary"] = f"{sid}.{REF}.mosdepth.summary.txt"
        files["mosdepth_depth_distribution_plot"] = f"{sid}.{REF}.mosdepth.depth_distribution.png"
        files["input_checks"] = f"{sid}.input_checks.tsv"
        files["input_provenance"] = f"{sid}.input_provenance.tsv"
        inferred = _inferred_sex(sid, v)
        strings.update({"inferred_sex": inferred, "stat_depth_mean": "30.1", "msg": []})
        _sex_outputs(sid, v, inferred, files, strings)
    elif stage == "cohort_methyl":
        members = [str(m) for m in v.get("sample_ids", [])]  # type: ignore[union-attr]
        files["cohort_background"] = f"{sid}.methyl.{REF}.background.tsv"
        files["methyl_collection"] = f"{sid}.methyl.{REF}.collection.tsv"
        files["scored_profiles"] = [f"{m}.{REF}.methbat.scored.tsv" for m in members]
        files["scored_profiles_annotated"] = [f"{m}.{REF}.methbat.scored.annotated.tsv" for m in members]
        files["comparisons"] = [f"{sid}.methyl.{REF}.compare.{str(pair).replace(':', '_vs_')}.tsv" for pair in (v.get("compare_pairs") or ["XX:XY"])]  # type: ignore[union-attr]
        files["member_reports"] = [f"{m}.{REF}.methbat.report.tsv" for m in members]
        for name in ("methyl_summary", "methyl_regions", "methyl_events", "methyl_imprinting", "methyl_samples"):
            files[name] = f"{sid}.methyl.{REF}.{name[7:]}.tsv"
        files["methyl_deconvolution"] = f"{sid}.methyl.{REF}.deconvolution.tsv"   # header only with run_deconvolve false
        if v.get("run_joint_segment"):
            files["joint_segments"] = f"{sid}.methyl.{REF}.joint.meth_regions.bed"
    elif stage == "cohort_mqtl":
        for name, suffix in (("mqtl_matrix", "matrix.tsv.gz"), ("mqtl_covariates", "covariates.tsv"), ("mqtl_pairs", "pairs.tsv.gz"),
                             ("mqtl_top", "top.tsv"), ("mqtl_islands", "islands.tsv"), ("mqtl_summary", "summary.tsv")):
            files[name] = f"{sid}.mqtl.{REF}.{suffix}"
    elif stage == "cohort_graph_gt":
        pre = f"{sid}.graph_gt.{v.get('graph_cohort_id')}.{REF}"
        readers = [str(m) for m in v.get("read_sample_ids", [])]  # type: ignore[union-attr]
        f("graph_gt_vcf", f"{pre}.vcf.gz")
        f("graph_gt_sites_vcf", f"{pre}.sites.vcf.gz")
        for name in ("graph_gt_members", "graph_gt_concordance", "graph_gt_skipped", "graph_gt_summary"):
            files[name] = f"{pre}.{name[9:]}.tsv"
        files["member_vcfs"] = [f"{m}.graph_gt.{v.get('graph_cohort_id')}.{REF}.vcf.gz" for m in readers]
        files["member_vcf_indices"] = [f"{m}.graph_gt.{v.get('graph_cohort_id')}.{REF}.vcf.gz.tbi" for m in readers]
        files["plups"] = [f"{m}.{REF}.plup.gz" for m in readers]
        files["plup_indices"] = [f"{m}.{REF}.plup.gz.tbi" for m in readers]
    elif stage == "cohort_tr":
        for name, suffix in (("tr_pathogenic_screen", "screen.tsv"), ("tr_screen_loci", "screen_loci.tsv"), ("tr_locus_summary", "loci.tsv.gz"),
                             ("tr_allele_spectrum", "spectrum.tsv.gz"), ("tr_outlier_pairs", "outliers.tsv.gz"), ("tr_outliers_top", "outliers_top.tsv"),
                             ("tr_samples", "samples.tsv"), ("tr_summary", "summary.tsv")):
            files[name] = f"{sid}.tr.{REF}.{suffix}"
    else:
        raise SystemExit(f"fake miniwdl: unknown stage {stage}")

    manifest_name = f"{sid}.{stage}.ugc_wgw_manifest.json"
    files["ugc_wgw_manifest"] = manifest_name
    out = run_dir / "out"
    outputs: dict[str, object] = {}
    members_of = [str(m) for m in v.get("sample_ids", [])] if isinstance(v.get("sample_ids"), list) else []  # type: ignore[union-attr]
    inferred_for_fixture = str(strings.get("inferred_sex") or "")
    pedigree: dict[str, set[str]] = {}   # child -> declared parents in the cohort (cohort_qc's father_ids/mother_ids)
    for key in ("father_ids", "mother_ids"):
        parents = v.get(key) if isinstance(v.get(key), list) else []
        for child, parent in zip(members_of, parents):  # type: ignore[arg-type]
            if parent and str(parent) in members_of:
                pedigree.setdefault(child, set()).add(str(parent))
    sex_info = {"declared": str(v.get("declared_sex") or "").upper(), "coverage": inferred_for_fixture, "somalier": str(strings.get("somalier_sex") or ""),
                "resolved": str(strings.get("resolved_sex") or ""), "source": str(strings.get("resolved_sex_source") or "")}
    # cohort_merge: the members collapsed in the stage (a non-null mitorsaw VCF input); cohort_freq: whether the mt sets came
    legacy_members = [m for m, x in zip(members_of, v.get("mitorsaw_vcfs") or []) if x] if isinstance(v.get("mitorsaw_vcfs"), list) else []
    if stage == "cohort_methyl":   # the members whose report the stage made (a null methbat_reports entry)
        legacy_members = [m for m, x in zip(members_of, v.get("methbat_reports") or []) if x is None]
    has_mt = bool(v.get("mt_small_variant_vcf")) or bool(v.get("merge_mitochondria"))

    def write_fixture(p: pathlib.Path, name: str, index: int, placeholder: str) -> None:
        fixture_members = members_of[:int(v["construct_members"])] if name == "chrom_construct_genomes" and v.get("construct_members") else members_of  # type: ignore[call-overload]
        content = fixture_bytes(name, sid, stage, inferred_for_fixture, index=index, members=fixture_members, pedigree=pedigree, sex=sex_info,
                                legacy=legacy_members, mt=has_mt, haplogroup=str(strings.get("mt_haplogroup") or "H5a7"),
                                imprinting=str(v.get("imprinting") or ""), labels=[str(x) for x in (v.get("sample_labels") or [])],
                                readers=[str(x) for x in (v.get("read_sample_ids") or [])], graph_cohort=str(v.get("graph_cohort_id") or ""))
        if content is None:
            p.write_text(placeholder)
        elif p.name.endswith(".gz"):
            p.write_bytes(gzip.compress(content))
        else:
            p.write_bytes(content)

    for name, val in files.items():
        if isinstance(val, list):
            width = max(1, math.ceil(math.log10(len(val)))) if len(val) > 1 else 1
            paths = []
            for i, fname in enumerate(val):
                p = out / name / str(i).rjust(width, "0") / fname
                p.parent.mkdir(parents=True, exist_ok=True)
                write_fixture(p, name, i, f"fake {name}[{i}] for {sid}\n")
                paths.append(str(p))
            outputs[ns + name] = paths
        else:
            p = out / name / str(val)
            p.parent.mkdir(parents=True, exist_ok=True)
            if name == "ugc_wgw_manifest":
                members = list(v.get("sample_ids", []))  # type: ignore[arg-type]
                if stage == "assembly" and strings.get("trio"):
                    members = [str(v.get("father_id")), str(v.get("mother_id"))]
                _write_json(p, {"schema": 1, "ugc_wgw_version": ugc_wgw_version, "stage": stage,
                                "subject": {"type": "cohort" if "cohort_id" in v else "sample", "id": sid},
                                "cohort_members": members, "host": "fake", "written_at": "now"})
            else:
                write_fixture(p, name, 0, f"fake {name} for {sid}\n")
            outputs[ns + name] = str(p)
    for name, val in strings.items():
        outputs[ns + name] = val
    outputs[ns + "ugc_wgw_workflow_version"] = os.environ.get("UGC_WGW_FAKE_VERSION", ugc_wgw_version)
    return outputs


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "--version":
        print("miniwdl v0.0.0-fake")
        return 0
    ap = argparse.ArgumentParser()
    ap.add_argument("command")
    ap.add_argument("wdl")
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-d", "--dir", required=True)
    ap.add_argument("-o", required=True)
    ap.add_argument("--cfg")
    ap.add_argument("--no-color", action="store_true")
    ap.add_argument("--log-json", action="store_true")
    a = ap.parse_args(argv)
    if a.command != "run":
        print(f"fake miniwdl: unsupported command {a.command}", file=sys.stderr)
        return 2
    stage = pathlib.Path(a.wdl).stem
    if not stage.startswith("ugc_wgw_"):
        print(f"fake miniwdl: unexpected wdl {a.wdl}", file=sys.stderr)
        return 2
    stage = stage[len("ugc_wgw_"):]
    run_dir = pathlib.Path(a.dir[:-2] if a.dir.endswith("/.") else a.dir).resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    inputs = json.loads(pathlib.Path(a.input).read_text())

    # input validation as miniwdl does it
    ns = f"ugc_wgw_{stage}."
    declared = declared_inputs(pathlib.Path(a.wdl))
    calls = declared_calls(pathlib.Path(a.wdl))
    bad = [k for k in inputs if not k.startswith(ns)
           or (k[len(ns):] not in declared and not ("." in k[len(ns):] and k[len(ns):].split(".", 1)[0] in calls))]
    missing = [n for n, req in declared.items() if req and ns + n not in inputs]
    if bad or missing:
        msg = f"check JSON input; unknown: {bad}; missing required: {missing}"
        print(msg, file=sys.stderr)
        _write_json(pathlib.Path(a.o), {"error": "InputError", "message": msg})
        return 2
    sid = str(inputs.get(ns + "sample_id") or inputs.get(ns + "cohort_id"))
    ugc_wgw_version = str(inputs.get(ns + "ugc_wgw_version"))

    (run_dir / "workflow.log").write_text(f"fake miniwdl run {stage} {sid}\n")
    log_lines = [{"level": "NOTICE", "message": f"fake miniwdl run {stage} {sid}"}]
    task_dir = run_dir / "call-fake"
    src = f"wdl.w:ugc_wgw_{stage}.t:call-fake"
    if os.environ.get("UGC_WGW_FAKE_TASK_LOG"):   # one task, as miniwdl logs it: setup (with its dir) and done
        now = time.time()
        log_lines += [{"level": "NOTICE", "message": "task setup", "name": "fake_task", "source": src, "dir": str(task_dir),
                       "timestamp": now},
                      {"level": "NOTICE", "message": "done", "source": src, "timestamp": now + 1.5}]
    shared_after = os.environ.get("UGC_WGW_FAKE_SHARED_AFTER")
    shared = [{"level": "NOTICE", "message": "finish", "job": f"call-{c}", "source": f"wdl.w:ugc_wgw_{stage}", "timestamp": time.time()}
              for c in (STAGES[stage].shared_calls if stage in STAGES else ())]
    if shared_after is None:
        log_lines += shared
    (run_dir / "workflow.log.json").write_text("".join(json.dumps(line) + "\n" for line in log_lines))
    (run_dir / "inputs.json").write_text(json.dumps(inputs, indent=2, sort_keys=True) + "\n")
    if os.environ.get("UGC_WGW_FAKE_SLURM_LOG") or os.environ.get("UGC_WGW_FAKE_STDERR") or os.environ.get("UGC_WGW_FAKE_TASK_LOG"):
        task_dir.mkdir(exist_ok=True)
        if os.environ.get("UGC_WGW_FAKE_SLURM_LOG"):
            (task_dir / "slurm_singularity.log.txt").write_text(os.environ["UGC_WGW_FAKE_SLURM_LOG"].replace("\\n", "\n") + "\n")
        if os.environ.get("UGC_WGW_FAKE_STDERR"):
            (task_dir / "stderr.txt").write_text(os.environ["UGC_WGW_FAKE_STDERR"].replace("\\n", "\n") + "\n")
    _trace(f"start {sid}")

    def fail(cls: str, message: str, code: int) -> int:
        cause: dict[str, object] = {"error": cls, "exit_status": code, "run": "call-fake", "node": "call-fake",
                                    "dir": str(task_dir)}
        if cls == "CommandFailed":  # miniwdl 1.15: no message key, but the stream files
            cause["stderr_file"] = str(task_dir / "stderr.txt")
            cause["stdout_file"] = str(task_dir / "stdout.txt")
        else:
            cause["message"] = message
        err = {"error": "RunFailed", "workflow": f"ugc_wgw_{stage}", "dir": str(run_dir), "from_dir": str(task_dir),
               "cause": cause}
        _write_json(run_dir / "error.json", err)
        _write_json(pathlib.Path(a.o), err)
        _trace(f"end {sid}")
        return code if code else 2

    if os.environ.get("UGC_WGW_FAKE_HANG") == "1":
        if os.environ.get("UGC_WGW_FAKE_IGNORE_TERM") == "1":
            signal.signal(signal.SIGTERM, signal.SIG_IGN)
        else:
            def on_term(signum: int, _frame: object) -> None:
                raise SystemExit(fail("Interrupted", f"terminated by signal {signum}", 143))
            signal.signal(signal.SIGTERM, on_term)
        while True:
            time.sleep(0.1)

    if shared and shared_after not in (None, "never"):
        time.sleep(float(shared_after))
        log_lines += shared
        (run_dir / "workflow.log.json").write_text("".join(json.dumps(line) + "\n" for line in log_lines))
    time.sleep(float(os.environ.get("UGC_WGW_FAKE_SLEEP", "0")))
    failing = set(filter(None, os.environ.get("UGC_WGW_FAKE_FAIL", "").split(",")))
    failing_stages = set(filter(None, os.environ.get("UGC_WGW_FAKE_FAIL_STAGES", "").split(",")))
    attempt_no = run_dir.name.split("-")[-1]
    attempts = set(filter(None, os.environ.get("UGC_WGW_FAKE_FAIL_ATTEMPTS", "").split(",")))
    if (sid.endswith("_FAIL") or sid in failing or stage in failing_stages) and (not attempts or attempt_no in attempts):
        resource = os.environ.get("UGC_WGW_FAKE_FAIL_RESOURCE", "")
        if resource in ("memory", "time"):
            esc = json.loads(os.environ.get("MINIWDL__UGC_WGW__ESCALATIONS") or "{}").get("fake_task", {})
            cured = (float(esc.get(f"{resource}_factor", 1)) > 1 or float(esc.get(f"{resource}_min", 0)) > 0) \
                and os.environ.get("UGC_WGW_FAKE_FAIL_RESOURCE_INCURABLE") != "1"
            # the task as miniwdl logs it, so the driver can name it from the log (escalate.task_name_for)
            now = time.time()
            if not os.environ.get("UGC_WGW_FAKE_TASK_LOG"):
                log_lines.append({"level": "NOTICE", "message": "task setup", "name": "fake_task", "source": src,
                                  "dir": str(task_dir), "timestamp": now})
            if cured:
                base = {"memory": ("memory_reservation", 8 * 1024 ** 3), "time": ("time_minutes", 120)}[resource]
                factor = float(esc.get(f"{resource}_factor", 1))
                new = max(int(base[1] * factor), int(esc.get(f"{resource}_min", 0)))
                log_lines.append({"level": "NOTICE", "message": "ugc-wgw resource escalation applied", "task": "fake_task",
                                  "summary": f"{resource} {base[1]}\u2192{new}", "changes": {base[0]: [base[1], new]},
                                  "spec": esc, "source": src, "timestamp": now + 0.5})
                if not os.environ.get("UGC_WGW_FAKE_TASK_LOG"):
                    # a task raised for time is a slow one here: it took more than the limit it had (one that finishes
                    # well under it is taken for a task that hung, and teaches nothing: escalate.learn)
                    took = base[1] * 60 * 1.25 if resource == "time" else 0.5
                    log_lines.append({"level": "NOTICE", "message": "done", "source": src, "timestamp": now + 0.5 + took})
                (run_dir / "workflow.log.json").write_text("".join(json.dumps(line) + "\n" for line in log_lines))
            else:
                log_lines.append({"level": "ERROR", "message": "task fake_task failed", "source": src, "timestamp": now + 1.0})
                (run_dir / "workflow.log.json").write_text("".join(json.dumps(line) + "\n" for line in log_lines))
                task_dir.mkdir(exist_ok=True)
                text = ("slurmstepd: error: Detected 1 oom_kill event in StepId=1.batch\n" if resource == "memory"
                        else "slurmstepd: error: *** JOB 1 ON n1 CANCELLED AT 2026-10-29T10:00:00 DUE TO TIME LIMIT ***\n")
                (task_dir / "slurm_singularity.log.txt").write_text("1\n" + text)
                return fail("CommandFailed", f"fake task ran out of {resource} for {sid}", 137 if resource == "memory" else 143)
        else:
            spec = os.environ.get("UGC_WGW_FAKE_FAIL_CLASS", "CommandFailed:1")
            cls, _, code = spec.partition(":")
            return fail(cls, f"fake task failed for {sid}", int(code) if code else 1)

    outputs = make_outputs(stage, inputs, run_dir, ugc_wgw_version)
    _write_json(run_dir / "outputs.json", outputs)
    _write_json(pathlib.Path(a.o), {"dir": str(run_dir), "outputs": outputs})
    _trace(f"end {sid}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
