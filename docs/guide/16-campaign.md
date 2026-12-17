# 16 A large cohort from a fresh install

This chapter is the order of work for a cohort of about a thousand
genomes on one version: what to do first, what to measure before
submitting everything, and what not to change on the way. It adds no
command; every step points at the chapter that explains it. The figures
are from 864 genomes at 20 to 30x run with the default tools (chapter
15).

## What it costs

| Part | A genome | A thousand |
|---|---|---|
| Read-based track, joint mode, with its cohort stages | 84 core-hours, 0.9 GPU-hours | 84,000 core-hours, 900 GPU-hours |
| Assembly and its calls (`assembly`, `assembly_call`) | 230 core-hours, 28 GB kept | 230,000 core-hours, 28 TB |
| A graph of 100 members, whole genome (`cohort_pangenome`) | | 4,100 core-hours, three days |
| The graph's SVs genotyped in everyone (`cohort_graph_gt`) | 0.6 core-hours | 600 core-hours, two hours |

The assembly track is three quarters of the compute. A graph of
everyone is not planned for at this size: build it from a ranked subset
and genotype its structural variants in all (stage pages
`cohort_pangenome` and `cohort_graph_gt`).

## Before the first sample

1. **Install into a new prefix** (chapter 04) and read the three files
   the installer wrote: `site.cfg`, `miniwdl.cfg` and `resources.tsv`.
   The policy file comes with one-hour limits for the tasks that take
   minutes (chapter 12); add the rows your cluster needs (a partition
   for a task that wants a large-memory node, the cores that tile your
   nodes). `ugc-wgw resources --changed` shows what the caps and rows
   do to every task.
2. **One project, one version.** Create the project (chapter 05) with
   the tools you will use for all members. A tool changed halfway makes
   two kinds of member in one cohort.
3. **Decide the cohorts now:** the read-based cohort of everyone, and
   that the graph's cohort will be a prefix of the ranking (below), set
   as `graph_gt_cohort`.

## The rehearsal

Run three to five genomes through every stage you will use, as a cohort
of their own, before anything else:

```bash
ugc-wgw cohort freeze R1 --samples rehearsal.txt
ugc-wgw submit --mode joint --cohort R1
ugc-wgw submit --mode assembly --cohort R1
ugc-wgw usage --cohort R1 --by task --top 60
```

Read three things in `usage`: a task whose peak memory sits at its
request (it may need more on a deeper genome), a task far below its
request on a full partition (a row packs more of them on a node), and
the queue wait of the small tasks. Open one sample page and the cohort
page (chapter 14). The rehearsal's results count: a member's own
stages are done when the full cohort is submitted, and only the cohort
stages run for the larger cohort.

## The order of the campaign

```mermaid
flowchart LR
  a(["read-based track,<br/>all members"]):::sample --> b{{"cohort stages:<br/>cohort_qc, cohort_merge, ..."}}:::cohort
  a --> c(["assembly and assembly_call,<br/>all members, in rank order"]):::sample
  b --> r["cohort rank"]
  r --> c
  c --> g{{"cohort_pangenome<br/>of the first 100"}}:::optional
  g --> t{{"cohort_graph_gt<br/>in all members"}}:::optional
  classDef default fill:none,stroke:#8a8f95
  classDef sample fill:#2c6aa0,stroke:#2c6aa0,color:#ffffff
  classDef cohort fill:#1f7a70,stroke:#1f7a70,color:#ffffff
  classDef optional fill:none,stroke:#1f9a8c,stroke-width:2px,stroke-dasharray:5 3
```

Text version: the read-based track for all members; then its cohort
stages; `cohort rank` on their results; assembly and its calls for all
members in rank order; the graph of the first hundred; the graph's SVs
genotyped in all members.

1. **Read-based track first**, in waves if the queue is shared:
   `submit --mode joint --cohort C1 --max-inflight N` (chapter 06). It
   is where a swapped, contaminated or related sample is found
   (`cohort_qc`), before 230 core-hours are spent assembling it. One
   sample goes first through a small step every sample shares and the
   others follow when it has passed (chapter 06): expect a single run
   in the first minutes of `upstream` and of `downstream`.
2. **Look at the flags** (chapter 13) and settle the member list. A
   cohort is frozen: a member taken out makes a new cohort ID.
3. **Rank** (`ugc-wgw cohort rank C1`, chapter 06) and assemble in rank
   order, so that the graph's members are done first and the graph can
   start while the rest are assembled.
4. **The graph of the first hundred that pass** (`cohort rank --emit
   100 --pass-list`, stage page `cohort_pangenome`). Its chromosome
   tasks take up to 40 hours (chr21); the default limit of three days
   holds.
5. **Genotype the graph's SVs in everyone** (`graph_gt_cohort`, stage
   page `cohort_graph_gt`), then `summary`, `report` and `export`.

## While it runs

- `ugc-wgw progress` and `status --failed` once or twice a day; `retry`
  what failed for a reason outside the data (chapter 09).
- A task killed for memory or time is run again with more, inside the
  run, and the project remembers what it needed (chapter 12, "Learned
  requests"). `ugc-wgw resources --learned` after the first hundred
  members says which rows to make permanent.
- A job that hangs is ended at its limit and run again inside the run.
  With the one-hour rows that costs an hour for a small task. A large
  task that sleeps shows in `sacct` as a job that has used no CPU time
  for hours; it too is ended at its limit, and its doubled limit is
  not remembered when the second try finishes quickly.
- **Do not upgrade in the middle** unless a fix is needed. A patch
  release of the same minor version says in its notes whether it
  changes the command of a task that already ran; one that does not
  leaves finished stages alone and replays what is submitted again
  (chapter 10).

## When it is done

`ugc-wgw usage --sizes` for what the results keep, `ugc-wgw export
--cohort C1` for the tables (chapter 07), and the list of what can be
removed (the per-version run directories of stages that were run again;
chapter 10, "SIF cache and storage").
