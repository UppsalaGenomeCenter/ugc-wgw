"""Project configuration: `<project>/.ugc-wgw/config.json` and what `ugc-wgw init` derives from an install prefix.

See docs/DESIGN.md §8 (driver), §9.1 (layout), §14 (install prefix layout).
"""
from __future__ import annotations

import json
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from .log import LOGGER
from .util import UgcError, read_json, sha256_file, write_json

CONFIG_SCHEMA = 1
DEFAULT_REGISTRY = "ghcr.io/uppsalagenomecenter"
# small-variant caller of singleton/upstream (guide chapter 12): DeepVariant on CPUs or one GPU, Parabricks, or pblab's
# pbdv (preview) on one GPU or on CPUs
DEEPVARIANT_MODES = ("cpu", "gpu", "parabricks", "pbdv", "pbdv-cpu")
GPU_MODES = ("gpu", "parabricks", "pbdv")            # the flavours whose calling task asks for a GPU
ALIGNERS = ("pbmm2", "pbalign")                      # aligner of the HiFi reads; pbalign is pblab's (preview)
ALIGNER_ALIASES = {"pbweave": "pbalign"}             # pblab's aligner until its release 20261021: read as the tool it became
ASSEMBLERS = ("hifiasm", "pbhifiasm")                # assembler of the assembly stage; pbhifiasm is pblab's (preview, HiFi-only)
ASSEMBLY_ALIGNERS = ("minimap2", "pbalign")          # aligner of the reads to the sample's own assembly; pbalign is pblab's (preview)
PREVIEW_TOOLS = ("pbalign", "pbweave", "pbdv", "pbhifiasm")   # named as preview wherever a run's tools are shown
# the project keys a site profile may set (`ugc-wgw init --profile`, guide chapter 05); `description` is allowed and ignored
PROFILE_KEYS = ("max_inflight", "poll_interval", "assembly_use_parents", "pangenome_sv_cohort", "graph_gt_cohort", "methyl_label_columns", "methyl_genes_of_interest", "deepvariant", "aligner", "assembler", "assembly_aligner", "gpu_type",
                "parabricks_gpus", "stage_inputs", "prices", "summary_thresholds", "input_thresholds",
                "resource_retry_max", "resource_retry_factor", "learn_resources")


def _str_list(value: object, what: str) -> list[str]:
    """A list of non-empty strings (config.json / profile keys that name sheet columns or genes); None or [] is empty."""
    if value in (None, "", []):
        return []
    if not isinstance(value, list) or not all(isinstance(v, str) and v.strip() for v in value):
        raise UgcError(f"{what} must be a list of non-empty strings")
    return [v.strip() for v in value]


ENGINES = ("miniwdl", "ugc-wdl")   # the WDL engine of a project: miniwdl (the default), or ugc-wdl (DESIGN §18 2026-12-22)


@dataclass
class Config:
    project_dir: Path
    code_dir: Path
    miniwdl: Path                # the engine's executable (miniwdl, or ugc-wdl: both take the same command line)
    miniwdl_cfg: Path            # the engine's configuration file
    results_dir: Path
    ref_map_file: Path
    venv_dir: Path | None = None   # miniwdl's Python environment; None with ugc-wdl, which has none
    engine: str = "miniwdl"
    ugc_wgw_container_registry: str = DEFAULT_REGISTRY
    backend: str = "HPC"
    preemptible: bool = True
    max_inflight: int = 4
    poll_interval: float = 30.0
    assembly_use_parents: bool = True
    pangenome_sv_cohort: str = ""   # cohort whose cohort_merge SV VCF cohort_pangenome compares the graph with (empty: the same cohort)
    graph_gt_cohort: str = ""       # cohort whose cohort_pangenome graph cohort_graph_gt genotypes (empty: the stage is not planned)
    methyl_label_columns: list[str] = field(default_factory=list)      # sample-sheet columns whose values label members in cohort_methyl's background (besides the sex group)
    methyl_genes_of_interest: list[str] = field(default_factory=list)  # HGNC ids or symbols the cohort page lists methylation events for first
    auto_retry_max: int = 2
    backoff_seconds: float = 300.0
    resource_retry_max: int = 2        # automatic re-attempts of a task that ran out of time or memory, each with the limit multiplied
    resource_retry_factor: float = 2.0  # the multiplier per escalation (escalate.py)
    learn_resources: bool = True       # remember an escalated task's working request for the project's later runs (learned_resources.json)
    cancel_orphans: bool = True
    one_first: bool = True             # submit starts one run of a stage with steps every sample shares and holds the others until it has passed them (onefirst.py)
    lease_seconds: float = 900.0
    progress_interval: float = 300.0
    stage_inputs: dict[str, dict[str, object]] = field(default_factory=dict)
    summary_thresholds: dict[str, float] = field(default_factory=dict)   # ugc-wgw summary QC thresholds (docs/guide/07-results.md)
    input_thresholds: dict[str, float] = field(default_factory=dict)     # input BAM check floors (samples.INPUT_THRESHOLDS)
    project_url: str = ""                                                # link printed in the analysis summaries
    genes_bed: str = ""                                                  # a gene list (BED: chrom, start, end, name) for the pages' gene table; default: the reference map's medical_genes_bed
    deepvariant: str = "cpu"        # cpu | gpu (DeepVariant call_variants on 1 GPU) | parabricks (pbrun deepvariant) | pbdv | pbdv-cpu
    aligner: str = "pbmm2"          # pbmm2 | pbalign (pblab, preview; pbweave in an older config.json is read as pbalign)
    assembler: str = "hifiasm"      # hifiasm | pbhifiasm (pblab, preview; no trio binning)
    assembly_aligner: str = "minimap2"   # minimap2 | pbalign (pblab, preview): the reads on the sample's own assembly
    gpu_type: str = ""              # SLURM gres type (`a100`): --gres gpu:<type>:N; empty = gpu:N
    parabricks_gpus: int = 4        # GPUs per Parabricks task (the WDL's own default is 4)
    prices: dict[str, object] = field(default_factory=dict)   # unit prices for `usage`/`report` cost columns (guide chapter 07)
    accounting: bool = True         # read `sacct` for every finished run into accounting.json (no-op without sacct)
    accounting_timeout: float = 120.0   # seconds per sacct call
    profile: dict[str, object] = field(default_factory=dict)   # the site profile init applied: name, path, sha256, applied keys

    @property
    def ugc_wgw_dir(self) -> Path:
        return self.project_dir / ".ugc-wgw"

    @property
    def config_path(self) -> Path:
        return self.ugc_wgw_dir / "config.json"

    @property
    def db_path(self) -> Path:
        return self.ugc_wgw_dir / "state.sqlite"

    @property
    def logs_dir(self) -> Path:
        return self.ugc_wgw_dir / "logs"

    @property
    def lock_path(self) -> Path:
        return self.ugc_wgw_dir / "lock"

    @property
    def learned_path(self) -> Path:
        """The project's learned resources: task -> {time_minutes, memory} that an escalated attempt needed (escalate.py)."""
        return self.ugc_wgw_dir / "learned_resources.json"

    def stage_overrides(self, stage: str) -> dict[str, object]:
        """Per-stage input overrides from config.json, keyed `ugc_wgw_<stage>` (bare stage name also accepted)."""
        merged: dict[str, object] = {}
        for key in (stage, f"ugc_wgw_{stage}"):
            value = self.stage_inputs.get(key, {})
            if not isinstance(value, dict):
                raise UgcError(f"config.json stage_inputs.{key} must be an object of input: value, not {type(value).__name__}")
            merged.update(value)
        return merged

    def to_json(self) -> dict[str, object]:
        return {
            "schema": CONFIG_SCHEMA,
            "code_dir": str(self.code_dir),
            "miniwdl": str(self.miniwdl),
            "miniwdl_cfg": str(self.miniwdl_cfg),
            "venv_dir": str(self.venv_dir) if self.venv_dir else None,
            "engine": self.engine,
            "results_dir": str(self.results_dir),
            "ref_map_file": str(self.ref_map_file),
            "ugc_wgw_container_registry": self.ugc_wgw_container_registry,
            "backend": self.backend,
            "preemptible": self.preemptible,
            "max_inflight": self.max_inflight,
            "poll_interval": self.poll_interval,
            "assembly_use_parents": self.assembly_use_parents,
            "pangenome_sv_cohort": self.pangenome_sv_cohort,
            "graph_gt_cohort": self.graph_gt_cohort,
            "methyl_label_columns": self.methyl_label_columns,
            "methyl_genes_of_interest": self.methyl_genes_of_interest,
            "auto_retry_max": self.auto_retry_max,
            "resource_retry_max": self.resource_retry_max,
            "resource_retry_factor": self.resource_retry_factor,
            "learn_resources": self.learn_resources,
            "backoff_seconds": self.backoff_seconds,
            "cancel_orphans": self.cancel_orphans,
            "one_first": self.one_first,
            "lease_seconds": self.lease_seconds,
            "progress_interval": self.progress_interval,
            "stage_inputs": self.stage_inputs,
            "summary_thresholds": self.summary_thresholds,
            "input_thresholds": self.input_thresholds,
            "project_url": self.project_url,
            "genes_bed": self.genes_bed,
            "deepvariant": self.deepvariant,
            "aligner": self.aligner,
            "assembler": self.assembler,
            "assembly_aligner": self.assembly_aligner,
            "gpu_type": self.gpu_type,
            "parabricks_gpus": self.parabricks_gpus,
            "prices": self.prices,
            "accounting": self.accounting,
            "accounting_timeout": self.accounting_timeout,
            "profile": self.profile,
        }

    @classmethod
    def from_json(cls, project_dir: Path, doc: dict[str, object]) -> "Config":
        if doc.get("schema") != CONFIG_SCHEMA:
            raise UgcError(f"unsupported config schema {doc.get('schema')!r} in {project_dir / '.ugc-wgw' / 'config.json'}")
        for old in ("ugc_wgw_ref_map_file", "tertiary_map_file"):
            if doc.get(old):
                LOGGER.warning("config key %s is obsolete since ugc-pacbio-wgw 0.2.0 (one reference map, no tertiary analysis); ignored", old)

        def p(key: str) -> Path:
            return Path(str(doc[key]))

        def opt(key: str) -> Path | None:
            v = doc.get(key)
            return Path(str(v)) if v else None

        return cls(
            project_dir=project_dir,
            code_dir=p("code_dir"),
            miniwdl=p("miniwdl"),
            miniwdl_cfg=p("miniwdl_cfg"),
            results_dir=p("results_dir"),
            ref_map_file=p("ref_map_file"),
            venv_dir=opt("venv_dir"),
            engine=_engine(doc.get("engine")),
            ugc_wgw_container_registry=str(doc.get("ugc_wgw_container_registry", DEFAULT_REGISTRY)),
            backend=str(doc.get("backend", "HPC")),
            preemptible=bool(doc.get("preemptible", True)),
            max_inflight=int(doc.get("max_inflight", 4)),
            poll_interval=float(doc.get("poll_interval", 30.0)),
            assembly_use_parents=bool(doc.get("assembly_use_parents", True)),
            pangenome_sv_cohort=str(doc.get("pangenome_sv_cohort") or "").strip(),
            graph_gt_cohort=str(doc.get("graph_gt_cohort") or "").strip(),
            methyl_label_columns=_str_list(doc.get("methyl_label_columns"), "methyl_label_columns"),
            methyl_genes_of_interest=_str_list(doc.get("methyl_genes_of_interest"), "methyl_genes_of_interest"),
            auto_retry_max=int(doc.get("auto_retry_max", 2)),
            resource_retry_max=int(doc.get("resource_retry_max", 2)),
            resource_retry_factor=float(doc.get("resource_retry_factor", 2.0)),
            learn_resources=bool(doc.get("learn_resources", True)),
            backoff_seconds=float(doc.get("backoff_seconds", 300.0)),
            cancel_orphans=bool(doc.get("cancel_orphans", True)),
            one_first=bool(doc.get("one_first", True)),
            lease_seconds=float(doc.get("lease_seconds", 900.0)),
            progress_interval=float(doc.get("progress_interval", 300.0)),
            stage_inputs=dict(doc.get("stage_inputs", {})),  # type: ignore[arg-type]
            summary_thresholds=dict(doc.get("summary_thresholds", {}) or {}),  # type: ignore[arg-type]
            input_thresholds=dict(doc.get("input_thresholds", {}) or {}),  # type: ignore[arg-type]
            project_url=str(doc.get("project_url") or ""),
            genes_bed=str(doc.get("genes_bed") or ""),
            deepvariant=check_deepvariant(str(doc.get("deepvariant") or "cpu")),
            aligner=check_aligner(str(doc.get("aligner") or "pbmm2")),
            assembler=check_assembler(str(doc.get("assembler") or "hifiasm")),
            assembly_aligner=check_assembly_aligner(str(doc.get("assembly_aligner") or "minimap2")),
            gpu_type=str(doc.get("gpu_type") or "").strip(),
            parabricks_gpus=check_gpus(doc.get("parabricks_gpus", 4)),
            prices=dict(doc.get("prices") or {}),  # type: ignore[arg-type]
            accounting=bool(doc.get("accounting", True)),
            accounting_timeout=float(doc.get("accounting_timeout", 120.0)),
            profile=dict(doc.get("profile") or {}),  # type: ignore[arg-type]
        )


def check_deepvariant(mode: str) -> str:
    mode = mode.strip().lower()
    if mode not in DEEPVARIANT_MODES:
        raise UgcError(f"deepvariant must be one of {', '.join(DEEPVARIANT_MODES)}, not {mode!r}")
    return mode


def check_aligner(name: str) -> str:
    """The aligner's name as the workflows know it; `pbweave`, pblab's name for it until release 20261021, is pbalign."""
    name = name.strip().lower()
    name = ALIGNER_ALIASES.get(name, name)
    if name not in ALIGNERS:
        raise UgcError(f"aligner must be one of {', '.join(ALIGNERS)}, not {name!r}")
    return name


def check_assembler(name: str) -> str:
    name = name.strip().lower()
    if name not in ASSEMBLERS:
        raise UgcError(f"assembler must be one of {', '.join(ASSEMBLERS)}, not {name!r}")
    return name


def check_assembly_aligner(name: str) -> str:
    name = name.strip().lower()
    if name not in ASSEMBLY_ALIGNERS:
        raise UgcError(f"assembly_aligner must be one of {', '.join(ASSEMBLY_ALIGNERS)}, not {name!r}")
    return name


def check_gpus(value: object) -> int:
    try:
        n = int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        raise UgcError(f"parabricks_gpus must be a positive integer, not {value!r}") from None
    if n < 1:
        raise UgcError(f"parabricks_gpus must be a positive integer, not {value!r}")
    if n % 2:
        # upstream's task runs `pbrun deepvariant --run-partition` (no regions BED in our stages), and partition mode
        # refuses an odd GPU count: "Cannot run partition with 3 gpus, make gpu number mulitple of 2"
        raise UgcError(f"parabricks_gpus must be even (pbrun deepvariant --run-partition refuses an odd GPU count), not {n}")
    return n


def install_root(install: Path) -> Path | None:
    """`<root>/versions/<v>` or `<root>/current` -> `<root>`; None when the directory is not laid out that way."""
    real = Path(install).resolve()
    return real.parent.parent if real.parent.name == "versions" else None


def find_profile(spec: str, *, install: Path | None, code: Path) -> Path:
    """A profile by file path, else by name under `<root>/profiles/` of the install, else the code's
    `backends/hpc/profiles/` (the examples shipped with the bundle)."""
    p = Path(spec)
    if p.suffix == ".json" or "/" in spec:
        if p.is_file():
            return p.resolve()
        raise UgcError(f"profile file not found: {spec}")
    candidates: list[Path] = []
    root = install_root(install) if install else None
    if root is not None:
        candidates.append(root / "profiles" / f"{spec}.json")
    candidates.append(Path(code) / "backends" / "hpc" / "profiles" / f"{spec}.json")
    for c in candidates:
        if c.is_file():
            return c.resolve()
    raise UgcError(f"profile {spec!r} not found; looked for " + ", ".join(str(c) for c in candidates))


def load_profile(path: Path) -> dict[str, object]:
    """Read and check a site profile: the project keys that depend on the cluster and the sample set."""
    try:
        doc = read_json(path)
    except (OSError, ValueError) as exc:
        raise UgcError(f"profile {path}: {exc}") from None
    if not isinstance(doc, dict):
        raise UgcError(f"profile {path}: not a JSON object")
    out: dict[str, object] = {}
    for key, value in doc.items():
        if key == "description":
            continue
        if key not in PROFILE_KEYS:
            raise UgcError(f"profile {path}: unknown key {key!r} (known: {', '.join(PROFILE_KEYS)}, description)")
        out[key] = value
    if "deepvariant" in out:
        out["deepvariant"] = check_deepvariant(str(out["deepvariant"]))
    if "aligner" in out:
        out["aligner"] = check_aligner(str(out["aligner"]))
    if "assembler" in out:
        out["assembler"] = check_assembler(str(out["assembler"]))
    if "assembly_aligner" in out:
        out["assembly_aligner"] = check_assembly_aligner(str(out["assembly_aligner"]))
    if "parabricks_gpus" in out:
        out["parabricks_gpus"] = check_gpus(out["parabricks_gpus"])
    if "gpu_type" in out:
        out["gpu_type"] = str(out["gpu_type"]).strip()
    if "max_inflight" in out and (not isinstance(out["max_inflight"], int) or out["max_inflight"] < 1):
        raise UgcError(f"profile {path}: max_inflight must be a positive integer")
    if "poll_interval" in out and (not isinstance(out["poll_interval"], (int, float)) or out["poll_interval"] <= 0):
        raise UgcError(f"profile {path}: poll_interval must be a positive number")
    if "assembly_use_parents" in out and not isinstance(out["assembly_use_parents"], bool):
        raise UgcError(f"profile {path}: assembly_use_parents must be true or false")
    if "learn_resources" in out and not isinstance(out["learn_resources"], bool):
        raise UgcError(f"profile {path}: learn_resources must be true or false")
    if "resource_retry_max" in out and (not isinstance(out["resource_retry_max"], int) or out["resource_retry_max"] < 0):
        raise UgcError(f"profile {path}: resource_retry_max must be a non-negative integer")
    if "resource_retry_factor" in out and (not isinstance(out["resource_retry_factor"], (int, float))
                                          or out["resource_retry_factor"] <= 1):
        raise UgcError(f"profile {path}: resource_retry_factor must be a number above 1")
    for key in ("pangenome_sv_cohort", "graph_gt_cohort"):
        if key in out:
            if not isinstance(out[key], str):
                raise UgcError(f"profile {path}: {key} must be a cohort ID (string)")
            out[key] = out[key].strip()
    for key in ("methyl_label_columns", "methyl_genes_of_interest"):
        if key in out:
            out[key] = _str_list(out[key], f"profile {path}: {key}")
    for key in ("stage_inputs", "prices", "summary_thresholds", "input_thresholds"):
        if key in out and not isinstance(out[key], dict):
            raise UgcError(f"profile {path}: {key} must be an object")
    for stage, values in (out.get("stage_inputs") or {}).items():  # type: ignore[union-attr]
        if not isinstance(values, dict):
            raise UgcError(f"profile {path}: stage_inputs.{stage} must be an object of input: value")
    return out


def profile_meta(path: Path, profile: dict[str, object]) -> dict[str, object]:
    """What config.json records about the profile init applied: name, path, checksum and the keys it set."""
    applied = []
    for key, value in profile.items():
        if key == "stage_inputs" and isinstance(value, dict):
            applied += [f"stage_inputs.{stage}.{name}" for stage, inputs in value.items() for name in inputs]
        else:
            applied.append(key)
    return {"name": Path(path).stem, "path": str(path), "sha256": sha256_file(Path(path)), "applied": sorted(applied)}


def _engine(value: object) -> str:
    name = str(value or "miniwdl")
    if name not in ENGINES:
        raise UgcError(f"engine is {name!r}; it is one of {', '.join(ENGINES)}")
    return name


def derive_from_install(install: Path, engine: str = "miniwdl") -> dict[str, Path | None]:
    """Paths inside an install prefix version dir (`<root>/versions/<v>` or `<root>/current`), DESIGN §14: the
    code, and the engine's executable and configuration file. miniwdl lives in the version's Python environment;
    ugc-wdl is one file, `bin/ugc-wdl`, with `ugc-wdl.cfg` beside miniwdl's, and has no environment."""
    install = install.resolve()
    paths: dict[str, Path | None]
    if _engine(engine) == "ugc-wdl":
        paths = {"code": install / "code", "miniwdl": install / "bin" / "ugc-wdl", "cfg": install / "ugc-wdl.cfg", "venv": None}
    else:
        paths = {"code": install / "code", "miniwdl": install / "venv" / "bin" / "miniwdl", "cfg": install / "miniwdl.cfg",
                 "venv": install / "venv"}
    missing = [f"{k}: {v}" for k, v in paths.items() if v is not None and not v.exists()]
    if missing:
        raise UgcError(f"install prefix is incomplete for engine {engine}; missing " + ", ".join(missing)
                       + (" (a bundle from 1.6.0 on ships ugc-wdl)" if engine == "ugc-wdl" else ""))
    return paths


def driver_code_dir() -> Path:
    """The code directory this driver runs from (`<code>/bin/ugc_wgw/config.py`)."""
    return Path(__file__).resolve().parents[2]


def installed_version_dir(code_dir: Path) -> Path | None:
    """`<root>/versions/<v>` when `code_dir` is an installed version's code directory (its manifest.json sits next
    to it), else None (a repository checkout: the dev machine, the tests)."""
    code_dir = Path(code_dir).resolve()
    if code_dir.name == "code" and (code_dir.parent / "manifest.json").exists():
        return code_dir.parent
    return None


def foreign_driver(cfg: "Config") -> str | None:
    """This driver's version when it is not the project's (another installed version called by its path), else None."""
    mine = driver_code_dir()
    if cfg.code_dir.resolve() == mine:
        return None
    my_version = read_version(mine)
    return my_version if my_version != read_version(cfg.code_dir) else None


def check_engine_paths(cfg: "Config", *, pages: bool = False) -> str:
    """Refuse a project whose engine paths are not this driver's version: the WDLs are read from `code_dir`, the
    images from the `image_cache` of `miniwdl_cfg`, so a mix of versions fails late (a missing WDL, a registry pull
    on a cluster without network). Returns the project's version. The remedy is `upgrade --install`.

    `pages`: the command starts no run (summary, export, report, samples check). A driver of another version may then
    work on the project: it reads the results the project's own version made and leaves the project where it is, so
    that a project in the middle of a campaign gets a newer driver's pages without its later runs changing version."""
    version = read_version(cfg.code_dir)
    mine = driver_code_dir()
    if pages and foreign_driver(cfg):
        return version
    remedy = (f"move the project with `ugc-wgw --project {cfg.project_dir} upgrade --install <root>/current` (or "
              f"<root>/versions/<v>), or use the project's own driver, {cfg.code_dir / 'bin' / 'ugc-wgw'}")
    if cfg.code_dir.resolve() != mine:
        my_version = read_version(mine)
        if my_version != version:
            raise UgcError(f"this driver is ugc-wgw {my_version} ({mine}) but the project's code_dir is version {version} "
                           f"({cfg.code_dir}): {remedy}")
    vdir = installed_version_dir(cfg.code_dir)
    if vdir is not None:
        stray = [f"{k} = {v}" for k, v in (("miniwdl", cfg.miniwdl), ("miniwdl_cfg", cfg.miniwdl_cfg), ("venv_dir", cfg.venv_dir))
                 if v is not None and not Path(v).resolve().is_relative_to(vdir)]
        # the reference map: the site's own file anywhere is fine; one rendered under another version's directory is not
        rm = Path(cfg.ref_map_file).resolve()
        if rm.is_relative_to(vdir.parent) and not rm.is_relative_to(vdir):
            stray.append(f"ref_map_file = {cfg.ref_map_file}")
        if stray:
            raise UgcError(f"the project's code_dir is {vdir.name} but " + "; ".join(stray) + f" (not under {vdir}): every "
                           f"engine path must belong to one installed version, else the engine resolves images from another "
                           f"version's SIF directory and the workflows read another version's reference map; {remedy}")
    return version


def upgrade_project(cfg: "Config", install: Path, engine: str | None = None) -> tuple[str, str, dict[str, tuple[str, str]]]:
    """Point a project at another installed version: the four engine paths from `install` (DESIGN §14) and the
    reference map at the same relative place under the new code dir when it lived under the old one. `engine`
    changes the project's engine at the same time (to the same install: a change of engine alone); None keeps it.
    Writes config.json (a copy of the old one stays as config.json.<old version>). Returns (old, new, changes)."""
    new_engine = _engine(engine or cfg.engine)
    paths = derive_from_install(install, new_engine)
    old_version = read_version(cfg.code_dir)
    new_version = read_version(paths["code"])
    changes: dict[str, tuple[str, str]] = {}
    # the installer renders the map into <root>/versions/<v>/references/: a map under the old version dir (or, for a
    # checkout, under the old code dir) moves to the same place under the new one; a map elsewhere is the site's and stays
    ref_map = cfg.ref_map_file
    old_root = installed_version_dir(cfg.code_dir) or cfg.code_dir.resolve()
    new_root = installed_version_dir(paths["code"]) or paths["code"].resolve()
    try:
        rel = cfg.ref_map_file.resolve().relative_to(old_root)
    except ValueError:
        rel = None
    if rel is not None:
        candidate = new_root / rel
        if not candidate.exists():
            raise UgcError(f"the reference map {cfg.ref_map_file} lives under {old_root} but {candidate} does not exist "
                           f"(was the bundle installed with its references? install-bundle.sh renders it)")
        ref_map = candidate
    for key, old, new in (("code_dir", cfg.code_dir, paths["code"]), ("miniwdl", cfg.miniwdl, paths["miniwdl"]),
                          ("miniwdl_cfg", cfg.miniwdl_cfg, paths["cfg"]), ("venv_dir", cfg.venv_dir, paths["venv"]),
                          ("ref_map_file", cfg.ref_map_file, ref_map)):
        if (old is None) != (new is None) or (old is not None and new is not None and Path(old).resolve() != Path(new).resolve()):
            changes[key] = (str(old), str(new))
    if new_engine != cfg.engine:
        changes["engine"] = (cfg.engine, new_engine)
    if changes:
        backup = cfg.config_path.with_name(f"config.json.{old_version}")
        if not backup.exists():
            backup.write_bytes(cfg.config_path.read_bytes())
        cfg.code_dir, cfg.miniwdl, cfg.miniwdl_cfg, cfg.venv_dir, cfg.ref_map_file = (   # type: ignore[assignment]
            paths["code"], paths["miniwdl"], paths["cfg"], paths["venv"], ref_map)
        cfg.engine = new_engine
        save(cfg)
    return old_version, new_version, changes


def read_version(code_dir: Path) -> str:
    path = code_dir / "VERSION"
    try:
        version = path.read_text().strip()
    except OSError as exc:
        raise UgcError(f"cannot read {path}: {exc}") from None
    if not version:
        raise UgcError(f"{path} is empty")
    return version


def git_commit(code_dir: Path) -> str:
    """The commit of the code: from git for a checkout, else from the bundle's manifest.json next to
    the installed code dir (<prefix>/versions/<v>/manifest.json); "unknown" otherwise."""
    if (code_dir / ".git").exists():
        try:
            res = subprocess.run(
                ["git", "-C", str(code_dir), "rev-parse", "HEAD"],
                check=True, capture_output=True, text=True, timeout=30,
            )
            if res.stdout.strip():
                return res.stdout.strip()
        except (OSError, subprocess.SubprocessError):
            pass
    manifest = code_dir.parent / "manifest.json"
    if manifest.exists():
        try:
            doc = json.loads(manifest.read_text())
            commit = doc.get("ugc_pacbio_wgw", {}).get("git_commit")
            if isinstance(commit, str) and commit:
                return commit
        except (OSError, ValueError, AttributeError):
            pass
    return "unknown"


def init_project(
    project_dir: Path,
    *,
    code: Path,
    miniwdl: Path,
    cfg: Path,
    ref_map: Path,
    results: Path | None = None,
    venv: Path | None = None,
    engine: str = "miniwdl",
    registry: str = DEFAULT_REGISTRY,
    max_inflight: int = 4,
    poll_interval: float = 30.0,
    assembly_use_parents: bool = True,
    pangenome_sv_cohort: str = "",
    graph_gt_cohort: str = "",
    methyl_label_columns: list[str] | None = None,
    methyl_genes_of_interest: list[str] | None = None,
    resource_retry_max: int = 2,
    resource_retry_factor: float = 2.0,
    learn_resources: bool = True,
    auto_retry_max: int = 2,
    backoff_seconds: float = 300.0,
    cancel_orphans: bool = True,
    lease_seconds: float = 900.0,
    progress_interval: float = 300.0,
    deepvariant: str = "cpu",
    aligner: str = "pbmm2",
    assembler: str = "hifiasm",
    assembly_aligner: str = "minimap2",
    gpu_type: str = "",
    parabricks_gpus: int = 4,
    stage_inputs: dict[str, object] | None = None,
    prices: dict[str, object] | None = None,
    summary_thresholds: dict[str, object] | None = None,
    input_thresholds: dict[str, object] | None = None,
    profile: dict[str, object] | None = None,
) -> Config:
    project_dir = project_dir.resolve()
    config = Config(
        project_dir=project_dir,
        code_dir=code.resolve(),
        miniwdl=miniwdl.resolve(),
        miniwdl_cfg=cfg.resolve(),
        results_dir=(results or project_dir).resolve(),
        ref_map_file=ref_map.resolve(),
        venv_dir=venv.resolve() if venv else None,
        engine=_engine(engine),
        ugc_wgw_container_registry=registry,
        max_inflight=max_inflight,
        poll_interval=poll_interval,
        assembly_use_parents=assembly_use_parents,
        pangenome_sv_cohort=pangenome_sv_cohort.strip(),
        graph_gt_cohort=graph_gt_cohort.strip(),
        methyl_label_columns=_str_list(methyl_label_columns, "methyl_label_columns"),
        methyl_genes_of_interest=_str_list(methyl_genes_of_interest, "methyl_genes_of_interest"),
        resource_retry_max=resource_retry_max, resource_retry_factor=resource_retry_factor, learn_resources=learn_resources,
        auto_retry_max=auto_retry_max,
        backoff_seconds=backoff_seconds,
        cancel_orphans=cancel_orphans,
        lease_seconds=lease_seconds,
        progress_interval=progress_interval,
        deepvariant=check_deepvariant(deepvariant),
        aligner=check_aligner(aligner),
        assembler=check_assembler(assembler),
        assembly_aligner=check_assembly_aligner(assembly_aligner),
        gpu_type=gpu_type.strip(),
        parabricks_gpus=check_gpus(parabricks_gpus),
        stage_inputs=dict(stage_inputs or {}),  # type: ignore[arg-type]
        prices=dict(prices or {}),
        summary_thresholds=dict(summary_thresholds or {}),  # type: ignore[arg-type]
        input_thresholds=dict(input_thresholds or {}),  # type: ignore[arg-type]
        profile=dict(profile or {}),
    )
    if config.ugc_wgw_dir.exists():
        raise UgcError(f"{config.ugc_wgw_dir} already exists; refusing to re-initialise")
    for label, path in (("code dir", config.code_dir), ("miniwdl", config.miniwdl), ("ref map", config.ref_map_file)):
        if not path.exists():
            raise UgcError(f"{label} not found: {path}")
    read_version(config.code_dir)
    config.logs_dir.mkdir(parents=True)
    config.results_dir.mkdir(parents=True, exist_ok=True)
    save(config)
    return config


def device_of(path: Path) -> int | None:
    """The file system (st_dev) of a path, None when it cannot be stat-ed."""
    try:
        return os.stat(path).st_dev
    except OSError:
        return None


def fs_warnings(cfg: Config, device: Callable[[Path], int | None] = device_of) -> list[str]:
    """Warn when the results live on another file system than the install, where the call cache and the
    references sit by default: miniwdl hardlinks outputs, and one it cannot hardlink across (a cached output
    of a run on the other side, an input passed through) becomes a symlink (guide chapter 04)."""
    out: list[str] = []
    results, install = device(cfg.results_dir), device(cfg.code_dir)
    if results is not None and install is not None and results != install:
        out.append(f"results {cfg.results_dir} and the install {cfg.code_dir} are on different file systems: an output "
                   "miniwdl cannot hardlink across (a call-cache hit of a run on the other side, a passed-through "
                   "input) becomes a symlink into that tree, so keep it, or set [call_cache] get = false for this "
                   "project (guide chapter 04)")
    return out


def load(project_dir: Path) -> Config:
    project_dir = project_dir.resolve()
    path = project_dir / ".ugc-wgw" / "config.json"
    if not path.exists():
        raise UgcError(f"not a ugc-wgw project: {project_dir} (run `ugc-wgw init`)")
    doc = read_json(path)
    if not isinstance(doc, dict):
        raise UgcError(f"malformed {path}")
    return Config.from_json(project_dir, doc)


def save(config: Config) -> None:
    write_json(config.config_path, config.to_json())
