"""`ugc-wgw stage-inputs`: every input of every entrypoint, who fills it, and the project's overrides (guide chapter 05).

An entrypoint's own inputs come from its `input {` block and `parameter_meta` (stages.py, stdlib). The
call-qualified inputs of the tasks and subworkflows inside it (`--nested`: `upstream.pbmm2.pbmm2_align_wgs.threads`)
come from miniwdl itself, run in the engine venv by wdl_available_inputs.py, because only the engine knows which
call inputs a workflow leaves unbound. Who fills what is the table below; tests/driver/test_stage_inputs.py pins it
to what the builders in inputs.py actually produce.
"""
from __future__ import annotations

import json
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .config import Config
from .engine import engine_python
from .inputs import PARABRICKS_GPUS_INPUT
from .stages import STAGES, declared_calls, declared_input_specs, input_descriptions, stage_spec, wdl_path
from .util import UgcError

DRIVER = "driver"            # built from the sheet, the cohort or earlier outputs: leave it alone
CONFIG = "config.json"       # a key of the project configuration
FREE = "stage_inputs"        # nobody: the WDL default applies unless the project sets it

Source = tuple[str, str]     # (who, from where / what a switch does)

_COMMON: dict[str, Source] = {
    "ugc_wgw_version": (DRIVER, "VERSION of the install"),
    "ref_map_file": (CONFIG, "ref_map_file"),
    "backend": (CONFIG, "backend"),
    "preemptible": (CONFIG, "preemptible"),
}
_SAMPLE: dict[str, Source] = {
    "sample_id": (DRIVER, "sample sheet"),
    "hifi_reads": (DRIVER, "sample sheet"),
    "fail_reads": (DRIVER, "sample sheet"),
}
_DEEPVARIANT: dict[str, Source] = {
    "use_gpu": (CONFIG, "deepvariant"),
    "use_parabricks_deepvariant": (CONFIG, "deepvariant"),
    "use_pbdv": (CONFIG, "deepvariant"),
    "aligner": (CONFIG, "aligner"),
}
_COHORT: dict[str, Source] = {
    "cohort_id": (DRIVER, "frozen cohort"),
    "sample_ids": (DRIVER, "frozen cohort, in its order"),
}
_REGISTRY: dict[str, Source] = {"ugc_wgw_container_registry": (CONFIG, "ugc_wgw_container_registry")}
_SEX: dict[str, Source] = {"declared_sex": (DRIVER, "sample sheet sex (MALE/FEMALE, normalised); omitted when blank")}
_MEMBER_VCFS = "singleton (standalone) or downstream (joint) outputs of the members"
_PER_SAMPLE = "singleton (standalone) or upstream (joint) outputs of the members"

SOURCES: dict[str, dict[str, Source]] = {
    "singleton": {**_COMMON, **_SAMPLE, **_DEEPVARIANT, **_SEX, **_REGISTRY},
    "upstream": {
        **_COMMON, **_SAMPLE, **_DEEPVARIANT, **_SEX, **_REGISTRY,
        "aligned_bam_in": (DRIVER, "sample sheet aligned_bam (the bam entry kind; hifi_reads is empty then)"),
        "aligned_bam_in_index": (DRIVER, "sample sheet aligned_bam_index, or the index found next to the BAM"),
    },
    "intake": {
        **_COMMON, **_SEX, **_REGISTRY,
        "sample_id": (DRIVER, "sample sheet"),
        "aligned_bam": (DRIVER, "sample sheet aligned_bam (the vcf entry kind)"),
        "aligned_bam_index": (DRIVER, "sample sheet aligned_bam_index, or the index found next to the BAM"),
        "small_variant_vcf_in": (DRIVER, "sample sheet small_variant_vcf"),
        "small_variant_vcf_in_index": (DRIVER, "sample sheet small_variant_vcf_index, or the index found next to the VCF"),
        "sv_vcf_in": (DRIVER, "sample sheet sv_vcf"),
        "sv_vcf_in_index": (DRIVER, "sample sheet sv_vcf_index, or the index found next to the VCF"),
        "gvcf_in": (DRIVER, "sample sheet gvcf, when given"),
        "gvcf_in_index": (DRIVER, "sample sheet gvcf_index, or the index found next to the gVCF, when given"),
    },
    "cohort_qc": {
        **_COMMON, **_COHORT, **_REGISTRY,
        "somalier_files": (DRIVER, _PER_SAMPLE + " (somalier_extract; null for a member whose run predates it)"),
        "aligned_bams": (DRIVER, _PER_SAMPLE + " (the aligned BAM of a member without an extract, null otherwise; only when one lacks it)"),
        "aligned_bam_indices": (DRIVER, _PER_SAMPLE + " (as aligned_bams)"),
        "sample_sexes": (DRIVER, "the resolved sex of each member's run (declared, else coverage, else somalier), as XX/XY"),
        "sample_sex_sources": (DRIVER, "declared, coverage, somalier or empty, per member"),
        "father_ids": (DRIVER, "sample sheet, empty where none"),
        "mother_ids": (DRIVER, "sample sheet, empty where none"),
        "run_ancestry": (FREE, "switch: the driver sets true when the reference map names an installed somalier_1kg_tar"),
    },
    "cohort_call": {
        **_COMMON, **_COHORT,
        "gvcfs": (DRIVER, "upstream outputs of the members"),
        "gvcf_indices": (DRIVER, "upstream outputs of the members"),
        "run_sawfish_joint_call": (FREE, "switch: when true the driver also gathers discover_tars and the aligned BAMs"),
        "discover_tars": (DRIVER, "upstream outputs, when run_sawfish_joint_call"),
        "aligned_bams": (DRIVER, "upstream outputs, when run_sawfish_joint_call"),
        "aligned_bam_indices": (DRIVER, "upstream outputs, when run_sawfish_joint_call"),
    },
    "downstream": {
        **_COMMON,
        "sample_id": (DRIVER, "sample sheet"),
        "sex": (DRIVER, "upstream outputs (resolved_sex; inferred_sex for an upstream run from before 0.14.0)"),
        "aligned_hifi_reads": (DRIVER, "upstream outputs"),
        "aligned_hifi_reads_index": (DRIVER, "upstream outputs"),
        "aligned_fail_reads": (DRIVER, "upstream outputs, when the sample has fail reads"),
        "aligned_fail_reads_index": (DRIVER, "upstream outputs, when the sample has fail reads"),
        "stat_depth_mean": (DRIVER, "upstream outputs"),
        "upstream_msg": (DRIVER, "upstream outputs (msg)"),
        "small_variant_vcf": (DRIVER, "cohort_call outputs, the member's slice"),
        "small_variant_vcf_index": (DRIVER, "cohort_call outputs, the member's slice"),
        "sv_vcf": (DRIVER, "cohort_call slice when it joint-called SVs, else upstream outputs"),
        "sv_vcf_index": (DRIVER, "cohort_call slice when it joint-called SVs, else upstream outputs"),
    },
    "cohort_merge": {
        **_COMMON, **_COHORT, **_REGISTRY,
        "sv_vcfs": (DRIVER, _MEMBER_VCFS),
        "sv_vcf_indices": (DRIVER, _MEMBER_VCFS),
        "trgt_vcfs": (DRIVER, _MEMBER_VCFS),
        "trgt_vcf_indices": (DRIVER, _MEMBER_VCFS),
        "run_glnexus": (FREE, "switch: the driver sets true in standalone, false in joint (cohort_call made the "
                              "cohort VCF); when true it also gathers the gVCFs"),
        "gvcfs": (DRIVER, "singleton (standalone) or upstream (joint) outputs, when run_glnexus"),
        "gvcf_indices": (DRIVER, "singleton (standalone) or upstream (joint) outputs, when run_glnexus"),
        "merge_phased_small_variants": (FREE, "switch: when true the driver also gathers the phased small-variant VCFs"),
        "phased_small_variant_vcfs": (DRIVER, "singleton or downstream outputs, when merge_phased_small_variants"),
        "phased_small_variant_vcf_indices": (DRIVER, "singleton or downstream outputs, when merge_phased_small_variants"),
        "merge_mitochondria": (DRIVER, "true when the members bring collapsed chrM sets or mitorsaw outputs; false from a stage_inputs override leaves the branch out"),
        "mt_small_variant_vcfs": (DRIVER, "singleton (standalone) or upstream (joint) outputs; null for a member whose run predates 0.15.0"),
        "mt_small_variant_vcf_indices": (DRIVER, "singleton or upstream outputs, aligned with mt_small_variant_vcfs"),
        "mt_sv_vcfs": (DRIVER, "singleton or upstream outputs, null where mt_small_variant_vcfs is null"),
        "mt_sv_vcf_indices": (DRIVER, "singleton or upstream outputs, aligned"),
        "mt_haplogroups": (DRIVER, "singleton or upstream outputs, null where the run has none"),
        "mitorsaw_vcfs": (DRIVER, "singleton or upstream outputs of the members without a collapsed set (the stage collapses them); only when one lacks it"),
        "mitorsaw_vcf_indices": (DRIVER, "singleton or upstream outputs, aligned with mitorsaw_vcfs; only when one lacks it"),
        "mitorsaw_hap_stats": (DRIVER, "singleton or upstream outputs, aligned with mitorsaw_vcfs; only when one lacks it"),
    },
    "cohort_freq": {
        **_COMMON, **_COHORT,
        "sv_vcf": (DRIVER, "cohort_merge outputs"),
        "sv_vcf_index": (DRIVER, "cohort_merge outputs"),
        "small_variant_vcf": (DRIVER, "cohort_call (joint) or cohort_merge (standalone, when it ran GLnexus) outputs"),
        "small_variant_vcf_index": (DRIVER, "cohort_call (joint) or cohort_merge (standalone, when it ran GLnexus) outputs"),
        "mt_small_variant_vcf": (DRIVER, "cohort_merge outputs, when it merged the mitochondrial sets"),
        "mt_small_variant_vcf_index": (DRIVER, "cohort_merge outputs, when it merged the mitochondrial sets"),
        "mt_sv_vcf": (DRIVER, "cohort_merge outputs, when it merged the mitochondrial sets"),
        "mt_sv_vcf_index": (DRIVER, "cohort_merge outputs, when it merged the mitochondrial sets"),
        "sample_sexes": (DRIVER, "the resolved sex of each member's run (declared, else coverage, else somalier), as XX/XY"),
        "sample_sex_sources": (DRIVER, "declared, coverage, somalier or empty, per member"),
        "sample_entry_kinds": (DRIVER, "reads, bam or vcf per member (the sheet-derived entry kind)"),
    },
    "cohort_tr": {
        **_COMMON, **_COHORT,
        "trgt_vcf": (DRIVER, "cohort_merge outputs (cohort_trgt_vcf)"),
        "trgt_vcf_index": (DRIVER, "cohort_merge outputs (cohort_trgt_vcf_index)"),
        "trgt_lps": (DRIVER, "cohort_merge outputs (cohort_trgt_lps)"),
        "sample_sexes": (DRIVER, "the resolved sex of each member's run (declared, else coverage, else somalier), as XX/XY"),
    },
    "cohort_mqtl": {
        **_COMMON, **_COHORT,
        "sample_sexes": (DRIVER, "the resolved sex of each member's run (declared, else coverage, else somalier), as XX/XY"),
        "scored_profiles": (DRIVER, "cohort_methyl outputs (scored_profiles_annotated)"),
        "methyl_deconvolution": (DRIVER, "cohort_methyl outputs (methyl_deconvolution), when the stage wrote it"),
        "sv_vcf": (DRIVER, "cohort_merge outputs (cohort_sv_vcf)"),
        "sv_vcf_index": (DRIVER, "cohort_merge outputs (cohort_sv_vcf_index)"),
        "trgt_vcf": (DRIVER, "cohort_merge outputs (cohort_trgt_vcf)"),
        "trgt_vcf_index": (DRIVER, "cohort_merge outputs (cohort_trgt_vcf_index)"),
        "ancestry": (DRIVER, "cohort_qc outputs (qc_ancestry) of the cohort, any version or mode, when a run has one"),
    },
    "cohort_graph_gt": {
        **_COMMON, **_COHORT, **_REGISTRY,
        "sample_sexes": (DRIVER, "the resolved sex of each member's run (declared, else coverage, else somalier), as XX/XY"),
        "read_sample_ids": (DRIVER, "the members whose per-sample run has a haplotagged alignment, in cohort order"),
        "read_sample_sexes": (DRIVER, "their sexes, in the same order"),
        "aligned_bams": (DRIVER, "singleton or downstream outputs (merged_haplotagged_bam) of those members"),
        "aligned_bam_indices": (DRIVER, "singleton or downstream outputs (merged_haplotagged_bam_index) of those members"),
        "graph_cohort_id": (DRIVER, "config.json graph_gt_cohort"),
        "graph_vcf": (DRIVER, "cohort_pangenome outputs (pangenome_wave_vcf) of config.json graph_gt_cohort, any version"),
        "graph_vcf_index": (DRIVER, "cohort_pangenome outputs (pangenome_wave_vcf_index) of config.json graph_gt_cohort, any version"),
    },
    "cohort_methyl": {
        **_COMMON, **_COHORT,
        "sample_labels": (DRIVER, "per member: the resolved sex group (XX/XY) and the values of the project's methyl_label_columns as column=value, ';'-joined"),
        "cpg_pileup_beds": (DRIVER, _MEMBER_VCFS.replace("outputs", "outputs (cpg_pileup_bed)")),
        "methbat_profiles": (DRIVER, _MEMBER_VCFS.replace("outputs", "outputs (methbat_profile)")),
        "methbat_reports": (DRIVER, _MEMBER_VCFS.replace("outputs", "outputs (methbat_report; null for a member whose run predates it: the stage makes it)")),
    },
    "assembly": {
        **_COMMON, **_REGISTRY,
        "assembler": (CONFIG, "assembler, when it is not hifiasm"),
        "read_aligner": (CONFIG, "assembly_aligner, when it is not minimap2"),
        "sample_id": (DRIVER, "sample sheet"),
        "hifi_reads": (DRIVER, "sample sheet"),
        "father_id": (DRIVER, "sample sheet, trios only (assembly_use_parents)"),
        "mother_id": (DRIVER, "sample sheet, trios only (assembly_use_parents)"),
        "father_hifi_reads": (DRIVER, "sample sheet, trios only (assembly_use_parents)"),
        "mother_hifi_reads": (DRIVER, "sample sheet, trios only (assembly_use_parents)"),
    },
    "assembly_call": {
        **_COMMON, **_REGISTRY,
        "sample_id": (DRIVER, "sample sheet"),
        "hap_fastas": (DRIVER, "assembly outputs"),
        "haplotype_labels": (DRIVER, "assembly outputs"),
        "trio": (DRIVER, "assembly outputs"),
        "flagger_bed": (DRIVER, "assembly outputs (HMM-Flagger's prediction), when present"),
        "read_small_variant_vcf": (DRIVER, "singleton (else downstream) outputs of the sample, any version, when one exists"),
        "read_small_variant_vcf_index": (DRIVER, "singleton (else downstream) outputs of the sample, any version, when one exists"),
    },
    "cohort_pangenome": {
        **_COMMON, **_COHORT,
        "hap1_fastas": (DRIVER, "assembly outputs of the members (hap_fastas[0])"),
        "hap2_fastas": (DRIVER, "assembly outputs of the members (hap_fastas[1])"),
        "trios": (DRIVER, "assembly outputs of the members (trio)"),
        "sample_sexes": (DRIVER, "assembly_call outputs of the members (inferred_karyotype XX/XY, else empty)"),
        "sample_sex_sources": (DRIVER, "karyotype or empty, per member"),
        "sv_vcf": (DRIVER, "cohort_merge outputs of config.json pangenome_sv_cohort (else this cohort), any version, when one exists"),
        "sv_vcf_index": (DRIVER, "cohort_merge outputs of config.json pangenome_sv_cohort (else this cohort), any version, when one exists"),
    },
}

# call-qualified inputs the driver sets (inputs.py); every other nested input is the task's own default
NESTED_SOURCES: dict[str, dict[str, Source]] = {
    "singleton": {PARABRICKS_GPUS_INPUT: (CONFIG, "parabricks_gpus, parabricks flavour only")},
    "upstream": {PARABRICKS_GPUS_INPUT: (CONFIG, "parabricks_gpus, parabricks flavour only")},
}

UNSET = "REQUIRED, unset"    # a required input nobody fills: a driver bug, never seen in a release


@dataclass
class Row:
    stage: str
    name: str
    type: str
    default: Optional[str]
    required: bool
    nested: bool
    set_by: str
    note: str
    description: str
    has_override: bool = False
    override: object = None
    override_source: str = ""        # "config.json" or "profile <name>"

    def as_dict(self) -> dict[str, object]:
        d: dict[str, object] = {"stage": self.stage, "input": self.name, "type": self.type, "default": self.default,
                                "required": self.required, "nested": self.nested, "set_by": self.set_by,
                                "from": self.note, "description": self.description}
        if self.has_override:
            d["override"] = self.override
            d["override_source"] = self.override_source
        return d

    def as_table_row(self) -> dict[str, object]:
        d: dict[str, object] = {"input": self.name, "type": self.type, "default": "-" if self.default is None else self.default,
                                "set_by": self.set_by, "from": self.note, "description": self.description}
        if self.has_override:
            d["override"] = json.dumps(self.override) + (" (profile)" if self.override_source.startswith("profile") else "")
        return d


# notes for inputs nobody fills (FREE) that deserve a word in the listing
FREE_NOTES: dict[str, str] = {
    "gpuType": "leave unset: the plugin applies config.json gpu_type at submit, outside the inputs, so a change keeps "
               "the call cache; an explicit value here wins and is cached (chapter 12)",
}


def source(stage: str, name: str, *, nested: bool) -> Source:
    table = NESTED_SOURCES if nested else SOURCES
    return table.get(stage, {}).get(name, (FREE, FREE_NOTES.get(name, "") if not nested else ""))


def own_rows(cfg: Config, stage: str) -> list[Row]:
    """The entrypoint's own inputs, in declaration order."""
    wdl = wdl_path(cfg.code_dir, stage)
    descriptions = input_descriptions(wdl)
    rows = []
    for spec in declared_input_specs(wdl):
        who, note = source(stage, spec.name, nested=False)
        if spec.required and who == FREE:
            who = UNSET
        rows.append(Row(stage, spec.name, spec.type, spec.default, spec.required, False, who, note,
                        descriptions.get(spec.name, "")))
    return rows


def available_inputs(cfg: Config, stages: list[str]) -> dict[str, list[dict[str, object]]]:
    """miniwdl's own list per stage (own and call-qualified inputs), from wdl_available_inputs.py in the engine venv."""
    if cfg.engine != "miniwdl":
        raise UgcError(f"--nested lists the call inputs with miniwdl's WDL package, which engine {cfg.engine} does not have; "
                       "use the driver of a project on miniwdl, or leave --nested out")
    python = engine_python(cfg)
    if not python.exists():
        raise UgcError(f"--nested lists the call inputs with miniwdl's WDL package, which needs the engine's Python; "
                       f"none at {python} (config.json venv_dir or the miniwdl executable's directory)")
    script = Path(__file__).with_name("wdl_available_inputs.py")
    wdls = [str(wdl_path(cfg.code_dir, s)) for s in stages]
    try:
        res = subprocess.run([str(python), str(script), *wdls], capture_output=True, text=True, timeout=600)
    except (OSError, subprocess.SubprocessError) as exc:
        raise UgcError(f"listing the call inputs with {python} failed: {exc}") from None
    if res.returncode != 0:
        tail = "\n".join(res.stderr.strip().splitlines()[-5:])
        raise UgcError(f"listing the call inputs failed ({python} exited {res.returncode}):\n{tail}")
    try:
        doc = json.loads(res.stdout)
    except json.JSONDecodeError as exc:
        raise UgcError(f"wdl_available_inputs.py wrote no JSON: {exc}") from None
    return {stage: list(doc[wdl]) for stage, wdl in zip(stages, wdls)}


def nested_rows(stage: str, listed: list[dict[str, object]], own: list[Row]) -> tuple[list[Row], list[str]]:
    """Rows for the call-qualified inputs, plus warnings where miniwdl and the driver's parser disagree on the
    entrypoint's own inputs (the parser is what `submit` checks with)."""
    rows, warnings = [], []
    by_name = {r.name: r for r in own}
    seen = set()
    for item in listed:
        name = str(item["name"])
        if "." in name:
            who, note = source(stage, name, nested=True)
            rows.append(Row(stage, name, str(item["type"]), item.get("default"), bool(item["required"]), True,  # type: ignore[arg-type]
                            who, note, str(item.get("description") or "")))
            continue
        seen.add(name)
        mine = by_name.get(name)
        if mine is None:
            warnings.append(f"{stage}: miniwdl lists input {name}, the driver's WDL parser does not (inputs.check would refuse it)")
        elif (mine.type, mine.required) != (str(item["type"]), bool(item["required"])):
            warnings.append(f"{stage}: input {name} is {item['type']} required={item['required']} to miniwdl but "
                            f"{mine.type} required={mine.required} to the driver's parser")
    for name in by_name.keys() - seen:
        warnings.append(f"{stage}: the driver's WDL parser lists input {name}, miniwdl does not")
    return rows, warnings


def check_overrides(cfg: Config, stage: str, rows: list[Row], *, nested: bool) -> list[str]:
    """Attach the project's stage_inputs values to the rows; warn about keys submit or miniwdl would refuse
    and about overrides of values the driver fills."""
    warnings: list[str] = []
    by_name = {r.name: r for r in rows}
    calls = declared_calls(wdl_path(cfg.code_dir, stage))
    wf = stage_spec(stage).wdl
    try:
        overrides = cfg.stage_overrides(stage)
    except UgcError:
        return warnings   # not an object: stage_key_warnings said so
    applied = {str(k) for k in (cfg.profile.get("applied") or [])}  # type: ignore[union-attr]
    for key, value in overrides.items():
        row = by_name.get(key)
        if row is not None:
            row.has_override, row.override = True, value
            from_profile = {f"stage_inputs.{stage}.{key}", f"stage_inputs.ugc_wgw_{stage}.{key}"} & applied
            row.override_source = f"profile {cfg.profile.get('name')}" if from_profile else "config.json"
            if row.set_by == DRIVER:
                warnings.append(f"stage_inputs.{stage}.{key} overrides a value the driver fills ({row.note})")
            continue
        if "." in key:
            first = key.split(".", 1)[0]
            if first not in calls:
                warnings.append(f"stage_inputs.{stage}.{key}: {first} is not a call of {wf}; submit would refuse it")
            elif nested:
                warnings.append(f"stage_inputs.{stage}.{key}: miniwdl lists no such input of {wf}; the run would fail at start")
            continue
        warnings.append(f"stage_inputs.{stage}.{key} is not an input of {wf}; submit would refuse it")
    return warnings


def stage_key_warnings(cfg: Config) -> list[str]:
    warnings = []
    for key, value in cfg.stage_inputs.items():
        bare = key[len("ugc_wgw_"):] if key.startswith("ugc_wgw_") else key
        if bare not in STAGES:
            warnings.append(f"stage_inputs key {key!r} names no stage (known: {', '.join(STAGES)})")
        elif not isinstance(value, dict):
            warnings.append(f"stage_inputs.{key} must be an object of input: value, not {type(value).__name__}")
    return warnings


def listing(cfg: Config, stages: list[str], *, nested: bool = False) -> tuple[list[Row], list[str]]:
    """Rows for the stages, in stage then declaration order, and the warnings about the project's overrides."""
    rows: list[Row] = []
    warnings = stage_key_warnings(cfg)
    listed = available_inputs(cfg, stages) if nested else {}
    for stage in stages:
        own = own_rows(cfg, stage)
        stage_rows = list(own)
        if nested:
            more, w = nested_rows(stage, listed[stage], own)
            stage_rows += more
            warnings += w
        for r in own:
            if r.set_by == UNSET:
                warnings.append(f"{stage}: required input {r.name} is not filled by the driver (bug: submit would fail)")
        warnings += check_overrides(cfg, stage, stage_rows, nested=nested)
        rows += stage_rows
    return rows, warnings


def summary(rows: list[Row], stages: list[str], *, nested: bool) -> str:
    own = [r for r in rows if not r.nested]
    n = {who: sum(1 for r in own if r.set_by == who) for who in (DRIVER, CONFIG, FREE)}
    text = (f"{len(stages)} stage{'s' if len(stages) != 1 else ''}, {len(own)} workflow inputs: {n[DRIVER]} filled by the "
            f"driver, {n[CONFIG]} from config.json keys, {n[FREE]} yours under stage_inputs")
    if nested:
        text += f"; {sum(1 for r in rows if r.nested)} call-qualified inputs of the tasks inside"
    else:
        text += " (--nested adds the call-qualified inputs of the tasks inside: thread counts, memory, tool options)"
    return text


COLUMNS_HELP = ("columns: default = the WDL default (- = none); set_by = who fills the value: driver (from the sheet, the "
                "cohort or earlier outputs: leave it), config.json (a key of the project config), stage_inputs (nobody: "
                "the default applies unless config.json's stage_inputs sets it); from = where the driver takes it, or "
                "what a switch does; override = the project's current stage_inputs value")
