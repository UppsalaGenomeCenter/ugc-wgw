"""One run first: the steps every sample of a stage shares are computed once.

miniwdl looks a call up in the call cache before it runs it and stores it after. Runs that reach the same call (same
task, same inputs) before any of them has finished it each compute it and go on with their own copy; the cache keeps
one entry. At the next version every run is handed that entry's file, the paths differ from the ones the other runs
used, and whatever read the file computes again (docs/DESIGN.md §17 and §18, 2026-12-17). The stages that have such
calls name them (`StageSpec.shared_calls`); `submit` starts one run of such a stage, holds the others until that run's
log says the shared calls have finished (which is after their results were stored), and then starts the rest, which
replay them.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Iterable


def passed(workflow_log_json: Path, namespace: str, calls: Iterable[str]) -> bool:
    """True when the run's top-level workflow has logged `finish` for every one of `calls`: miniwdl writes that line
    when the call has returned, after its result went into the call cache (a task logs `done` just before)."""
    need = {f"call-{c}" for c in calls}
    if not need:
        return True
    top = f"wdl.w:{namespace}"
    try:
        fh = open(workflow_log_json, errors="replace")
    except OSError:
        return False
    with fh:
        for line in fh:
            if '"finish"' not in line:
                continue
            try:
                d = json.loads(line)
            except ValueError:
                continue
            if d.get("message") == "finish" and d.get("source") == top:
                need.discard(str(d.get("job")))
                if not need:
                    return True
    return False
