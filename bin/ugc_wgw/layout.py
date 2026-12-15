"""The results layout (docs/DESIGN.md §9.1, attempt directories per §18 2026-09-10). Nothing else knows these paths."""
from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path

from .util import UgcError

_ATTEMPT_RE = re.compile(r"^attempt-(\d+)$")


def subject_root(results_dir: Path, subject_type: str, subject_id: str) -> Path:
    sub = "samples" if subject_type == "sample" else "cohorts"
    return Path(results_dir) / sub / subject_id


def stage_dir(results_dir: Path, subject_type: str, subject_id: str, ugc_wgw_version: str, stage: str) -> Path:
    return subject_root(results_dir, subject_type, subject_id) / ugc_wgw_version / stage


def attempt_dir(results_dir: Path, subject_type: str, subject_id: str, ugc_wgw_version: str, stage: str, attempt: int) -> Path:
    return stage_dir(results_dir, subject_type, subject_id, ugc_wgw_version, stage) / f"attempt-{attempt}"


def existing_attempts(stage_path: Path) -> list[int]:
    if not stage_path.is_dir():
        return []
    out = []
    for child in stage_path.iterdir():
        m = _ATTEMPT_RE.match(child.name)
        if m and child.is_dir():
            out.append(int(m.group(1)))
    return sorted(out)


def _version_key(name: str) -> tuple[tuple[int, object], ...]:
    """0.9.4 before 0.11.0; a part that is not a number sorts after the numbers, by its text."""
    return tuple((0, int(p)) if p.isdigit() else (1, p) for p in name.split("."))


def stable_path(path: str) -> str:
    """The earliest name of an output file among the subject's runs of the same stage.

    miniwdl keys its call cache on the text of input paths, and a run whose tasks all replay writes its outputs as hard
    links under its own attempt directory: the same bytes get a new path at every version, and the stage behind it
    misses the cache (docs/DESIGN.md §17, 2026-12-02). So a path `<subject>/<version>/<stage>/attempt-N/out/<rest>` is
    answered with the same `out/<rest>` of the earliest version and attempt of that stage whose file is this very file
    (same device and inode). A path of another shape, a file with one name only, or one that cannot be read comes back
    as it is."""
    parts = Path(path).parts
    at = next((i for i in range(len(parts) - 2, 3, -1) if parts[i] == "out" and _ATTEMPT_RE.match(parts[i - 1])), None)
    if at is None:
        return path
    try:
        st = os.stat(path)
    except OSError:
        return path
    if st.st_nlink < 2:
        return path
    subject_dir, stage, rest = Path(*parts[:at - 3]), parts[at - 2], Path(*parts[at:])
    found: list[tuple[tuple[tuple[int, object], ...], int, str]] = []
    try:
        versions = list(subject_dir.iterdir())
    except OSError:
        return path
    for vdir in versions:
        sdir = vdir / stage
        try:
            attempts = list(sdir.iterdir())
        except OSError:
            continue
        for adir in attempts:
            m = _ATTEMPT_RE.match(adir.name)
            if not m:
                continue
            cand = adir / rest
            try:
                cs = os.stat(cand)
            except OSError:
                continue
            if (cs.st_dev, cs.st_ino) == (st.st_dev, st.st_ino):
                found.append((_version_key(vdir.name), int(m.group(1)), str(cand)))
    return min(found)[2] if found else path


def stable_paths(value: object) -> object:
    """stable_path over a value of an outputs document: strings that are absolute paths, and lists of them."""
    if isinstance(value, str):
        return stable_path(value) if value.startswith("/") else value
    if isinstance(value, list):
        return [stable_paths(v) for v in value]
    return value


def make_attempt_dir(path: Path) -> Path:
    """Create the attempt directory; it must be empty (miniwdl refuses a directory holding an old out/)."""
    path.mkdir(parents=True, exist_ok=True)
    if any(path.iterdir()):
        raise UgcError(f"attempt directory is not empty: {path}")
    return path


def point_current(stage_path: Path, attempt: int) -> None:
    """Atomically (re)point `<stage>/current` at `attempt-<n>` with a relative symlink."""
    tmp = stage_path / ".current.tmp"
    if tmp.is_symlink() or tmp.exists():
        tmp.unlink()
    os.symlink(f"attempt-{attempt}", tmp)
    os.replace(tmp, stage_path / "current")


@dataclass(frozen=True)
class RunFiles:
    inputs: Path
    run_json: Path
    outputs: Path
    error: Path
    workflow_log: Path
    workflow_log_json: Path
    stdout: Path
    stderr: Path
    manifest: Path
    accounting: Path


def run_files(attempt_path: Path) -> RunFiles:
    p = Path(attempt_path)
    return RunFiles(
        inputs=p / "inputs.json",
        run_json=p / "run.json",
        outputs=p / "outputs.json",
        error=p / "error.json",
        workflow_log=p / "workflow.log",
        workflow_log_json=p / "workflow.log.json",
        stdout=p / "miniwdl.stdout",
        stderr=p / "miniwdl.stderr",
        manifest=p / "run_manifest.json",
        accounting=p / "accounting.json",
    )
