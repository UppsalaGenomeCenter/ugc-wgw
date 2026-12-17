#!/usr/bin/env python3
"""Which tasks did the samples' runs of one version compute more than once with the same inputs?

    shared-calls.py <results directory> <version>

Two runs that reach the same call before either has finished it each compute it, and at the next version the runs
whose copy the call cache did not keep compute what read it again (docs/DESIGN.md §17 and §18, 2026-12-17). `submit`
prevents it for the calls a stage names (`StageSpec.shared_calls`, bin/ugc_wgw/onefirst.py); this lists every task
that was nevertheless computed by two or more runs with identical inputs, so that a call nobody named is found by the
smoke and not at an upgrade. Exit 1 when there is one that is not known.

Known: the parents' reads as FASTA, which a parent's own assembly and its child's trio assembly both make
(`samtools_fasta_*`); a trio assembled beside its parents assembles them again at the next version.
"""
from __future__ import annotations

import hashlib
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from ugc_wgw.wdllog import parse_workflow_log  # noqa: E402

KNOWN = ("samtools_fasta",)   # task names (prefixes) whose double computation is known and accepted


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    results, version = Path(argv[0]), argv[1]
    groups: dict[str, list[tuple[str, str, str]]] = defaultdict(list)   # inputs digest -> (run, task name, call path)
    runs = 0
    for attempt in sorted(results.glob(f"samples/*/{version}/*/attempt-*")):
        tasks, _ = parse_workflow_log(attempt / "workflow.log.json")
        runs += bool(tasks)
        run = "/".join(attempt.parts[-4:])
        for t in tasks:
            if t.cached or t.end is None or not t.dir:
                continue
            try:
                doc = (Path(t.dir) / "inputs.json").read_bytes()
            except OSError:
                continue
            groups[t.name + ":" + hashlib.sha256(doc).hexdigest()].append((run, t.name, t.call_path))
    unknown = 0
    for key in sorted(groups):
        rows = groups[key]
        if len({run for run, _, _ in rows}) < 2:
            continue
        name = rows[0][1]
        known = name.startswith(KNOWN)
        unknown += not known
        print(f"{'known' if known else 'TWICE'}  {name}: computed by {len(rows)} runs with the same inputs")
        for run, _, path in rows:
            print(f"         {run}  {path}")
    print(f"shared-calls: {runs} runs of version {version}; {unknown} task(s) computed more than once that should replay")
    return 1 if unknown else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
