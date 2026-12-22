"""Launching `miniwdl run` and reading what it left behind (verified against miniwdl 1.15.0)."""
from __future__ import annotations

import configparser
import json
import os
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .config import GPU_MODES, Config
from .layout import run_files
from .outputs import error_info
from .stages import wdl_path
from .util import read_json


def miniwdl_cmd(cfg: Config, stage: str, attempt_path: Path) -> list[str]:
    files = run_files(attempt_path)
    return [
        str(cfg.miniwdl), "run", str(wdl_path(cfg.code_dir, stage)),
        "-i", str(files.inputs),
        "--dir", f"{attempt_path}/.",      # trailing /. = run exactly in this directory
        "-o", str(files.run_json),          # atomic success-or-error JSON (implies --error-json)
        "--cfg", str(cfg.miniwdl_cfg),
        "--no-color", "--log-json",
    ]


GPU_TYPE_ENV = "MINIWDL__UGC_WGW__GPU_TYPE"   # miniwdl's environment override of [ugc_wgw] gpu_type


def run_env(cfg: Config) -> dict[str, str]:
    """Environment the driver adds to every miniwdl run: the project's GPU type for the plugin (a GPU
    flavour only; '' = any GPU of the partition). Not a workflow input, so changing it keeps the call cache."""
    if cfg.deepvariant not in GPU_MODES:
        return {}
    return {GPU_TYPE_ENV: cfg.gpu_type}


def launch(cmd: list[str], attempt_path: Path, extra_env: dict[str, str] | None = None) -> subprocess.Popen:
    files = run_files(attempt_path)
    env = dict(os.environ)
    env["NO_COLOR"] = "1"
    env.update(extra_env or {})
    out = open(files.stdout, "ab")
    err = open(files.stderr, "ab")
    try:
        return subprocess.Popen(cmd, cwd=str(attempt_path), stdout=out, stderr=err, env=env, start_new_session=True)
    finally:
        out.close()
        err.close()


def _run(cmd: list[str]) -> str:
    try:
        res = subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    text = res.stdout.strip() or res.stderr.strip()
    return text.splitlines()[0] if text else "unknown"


def engine_python(cfg: Config) -> Path:
    """The engine venv's interpreter, where miniwdl's `WDL` package lives: `<venv>/bin/python3` (or `python`),
    else the miniwdl executable's sibling. Used by probe() and by `ugc-wgw stage-inputs --nested`."""
    base = (cfg.venv_dir / "bin") if cfg.venv_dir else cfg.miniwdl.parent
    for name in ("python3", "python"):
        if (base / name).exists():
            return base / name
    return base / "python"


HOOK_NAME = "ugc-wgw-task-hook"   # bin/ugc-wgw-task-hook: the resource policy under ugc-wdl ([task_runtime] hook)
NO_POLICY = {"miniwdl": "the engine venv has no ugc_wgw_resources task plugin: the policy rows will not apply",
             "ugc-wdl": f"[task_runtime] hook of the engine's configuration does not name {HOOK_NAME}: the policy rows will not apply"}


def task_hook(cfg_path: Path) -> list[str]:
    """`[task_runtime] hook` of a ugc-wdl configuration: the program and its arguments, [] when there is none."""
    cp = configparser.ConfigParser(interpolation=None, strict=False)
    try:
        cp.read(cfg_path)
        value = json.loads(cp.get("task_runtime", "hook", fallback="[]") or "[]")
    except (configparser.Error, ValueError, OSError):
        return []
    return [str(v) for v in value] if isinstance(value, list) else []


CLAIMS_FROM = (0, 3, 2)   # the ugc-wdl release from which a call cache key can be claimed ([call_cache] claim)


def ugc_wdl_version(line: str) -> tuple[int, ...]:
    """(0, 3, 2) from `ugc-wdl 0.3.2 (ced6eb1)`; () when the line is not ugc-wdl's."""
    m = re.match(r"^ugc-wdl v?(\d+)\.(\d+)\.(\d+)", line.strip())
    return tuple(int(x) for x in m.groups()) if m else ()


def claims(cfg: Config, engine_info: dict[str, str]) -> bool:
    """Whether the engine itself sees to it that runs started together compute a call they share once: ugc-wdl from
    CLAIMS_FROM with `[call_cache] claim`, `put` and `get` on in its configuration. The driver's "one sample first"
    (submit._may_start) is then not needed, and not applied."""
    if cfg.engine != "ugc-wdl" or ugc_wdl_version(engine_info.get("miniwdl", "")) < CLAIMS_FROM:
        return False
    cp = configparser.ConfigParser(interpolation=None, strict=False)
    try:
        cp.read(cfg.miniwdl_cfg)
        return all(cp.getboolean("call_cache", key, fallback=False) for key in ("claim", "put", "get"))
    except (configparser.Error, ValueError, OSError):
        return False


def probe(cfg: Config) -> dict[str, str]:
    """The versions of what runs the workflows, for the run manifest. The keys are miniwdl's whatever the engine:
    `miniwdl` holds the executable's own version line (ugc-wdl answers `ugc-wdl <version> (<commit>)`), and
    `ugc_wgw_miniwdl` says what applies the resource policy: the plugin's version under miniwdl, the hook under
    ugc-wdl, "unknown" when neither is in place."""
    info = {"engine": cfg.engine, "miniwdl": _run([str(cfg.miniwdl), "--version"]), "miniwdl_slurm": "unknown", "apptainer": "unknown",
            "ugc_wgw_miniwdl": "unknown"}
    if cfg.engine == "ugc-wdl":
        info["miniwdl_slurm"] = "built in"
        hook = task_hook(cfg.miniwdl_cfg)
        if any(Path(part).name == HOOK_NAME for part in hook):
            info["ugc_wgw_miniwdl"] = "task hook"
        info["apptainer"] = _run(["apptainer", "--version"])
        info["claims"] = "on" if claims(cfg, info) else "off"
        return info
    python = engine_python(cfg)
    if python.exists():
        info["miniwdl_slurm"] = _run([str(python), "-c",
                                      "import importlib.metadata as m; print(m.version('miniwdl-slurm'))"])
        info["ugc_wgw_miniwdl"] = _run([str(python), "-c",
                                    "import importlib.metadata as m; print(m.version('ugc-wgw-miniwdl'))"])
    info["apptainer"] = _run(["apptainer", "--version"])
    return info


@dataclass
class RunResult:
    status: str                      # "success" | "failed"
    exit_code: int | None
    error_class: str | None = None
    error_message: str = ""
    outputs: dict[str, object] | None = None
    task_dir: str | None = None    # failed task's directory, from miniwdl's error document
    node: str | None = None
    exit_status: int | None = None
    slurm_state: str | None = None   # the failed job's end state, when the engine's error document names it (ugc-wdl)


def _failed(doc: object, exit_code: int | None) -> RunResult:
    info = error_info(doc)
    return RunResult("failed", exit_code, info.error_class, info.message, task_dir=info.task_dir, node=info.node,
                     exit_status=info.exit_status, slurm_state=info.slurm_state)


def read_result(attempt_path: Path, exit_code: int | None) -> RunResult | None:
    """Decide from the run directory; None if undecidable (no run.json, outputs.json or error.json)."""
    files = run_files(attempt_path)
    run_doc: object = read_json(files.run_json) if files.run_json.exists() else None
    err_doc: object = read_json(files.error) if files.error.exists() else None
    failed_exit = exit_code not in (None, 0)
    if isinstance(run_doc, dict) and "outputs" in run_doc and files.outputs.exists() and not failed_exit:
        outputs = read_json(files.outputs)
        return RunResult("success", exit_code, outputs=outputs if isinstance(outputs, dict) else {})
    if isinstance(run_doc, dict) and "error" in run_doc:
        return _failed(run_doc, exit_code)
    if isinstance(err_doc, dict):
        return _failed(err_doc, exit_code)
    if files.outputs.exists() and not failed_exit:
        outputs = read_json(files.outputs)
        return RunResult("success", exit_code, outputs=outputs if isinstance(outputs, dict) else {})
    if failed_exit:
        return RunResult("failed", exit_code, "NoResult", f"the engine exited {exit_code} without run.json")
    return None
