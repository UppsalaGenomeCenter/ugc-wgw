#!/usr/bin/env python3
"""The smoke's check of cohort_pangenome's mask_rdna: the table of the cohort's latest graph says that every
haplotype had the stand-in unit once on chr20, that the unit with its flanks was replaced by N and that no contig
was left out. usage: mask-rdna.py <results root> <cohort id>; exit 1 with the reasons when it does not hold."""
import csv
import sys
from pathlib import Path


def main() -> int:
    results, cohort = Path(sys.argv[1]), sys.argv[2]
    tables = sorted((results / "cohorts" / cohort).glob("*/cohort_pangenome/attempt-*/out/rdna_mask_table/*.rdna_mask.tsv"),
                    key=lambda p: p.stat().st_mtime)
    if not tables:
        print(f"mask-rdna: no rdna_mask table under {results}/cohorts/{cohort} (is stage_inputs.cohort_pangenome.mask_rdna set?)")
        return 1
    with open(tables[-1]) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    problems = []
    if not rows or len(rows) % 2:
        problems.append(f"{len(rows)} rows: two haplotypes per member are expected")
    for r in rows:
        copies, masked, out = int(r["rdna_copies"]), int(r["bp_masked"]), int(r["contigs_left_out"])
        # the unit (13,314 bp) with 32 kb at each end: 77 kb, less where a contig ends inside the flank
        if copies != 1 or not 40_000 <= masked <= 80_000 or out or r.get("note"):
            problems.append(f"{r['genome']}: {copies} copies, {masked} bp masked, {out} contigs left out{', ' + r['note'] if r.get('note') else ''}")
    for p in problems:
        print(f"mask-rdna: {p}")
    print(f"mask-rdna: {tables[-1].name}: {len(rows)} haplotypes, {sum(int(r['bp_masked']) for r in rows)} bp masked; {len(problems)} problem(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
