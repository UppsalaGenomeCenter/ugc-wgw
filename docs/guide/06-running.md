# Running

## Where the driver runs

`ugc-wgw submit` is a foreground loop. It stays alive as long as runs are in
flight and needs to survive your terminal, so run it under `tmux` on a login
node, or as a SLURM job on a partition that allows jobs to submit jobs
(`examples/submit.sbatch`). The driver itself is light. Each miniwdl process
it launches is one Python process that waits on `sbatch --wait`; the heavy
work happens in the tasks' own jobs. Only one `submit` or `retry` per project
can run at a time, and a session walks one mode; to run assembly beside the
variant stages, use a second project (chapter 03).

```bash
tmux new -s cohort2026
cd /proj/ugc/projects/cohort2026
ugc-wgw -v submit --mode standalone --cohort C1 --max-inflight 40 --poll-interval 60
```

## What `submit` does

```mermaid
sequenceDiagram
  participant O as operator
  participant U as ugc-wgw submit
  participant D as state.sqlite
  participant M as miniwdl run (one per subject and stage)
  participant S as SLURM
  O->>U: ugc-wgw submit --mode M [--cohort C]
  U->>U: take .ugc-wgw/lock (lease), probe engine versions
  U->>D: reconcile runs left active by a previous driver
  loop every poll interval, until nothing is runnable or in flight
    U->>D: plan: done, active, blocked, runnable
    U->>U: preflight: the raw read files of a candidate are present, complete and unchanged
    U->>M: launch runnable candidates up to max_inflight (attempt-N/, inputs.json)
    M->>S: sbatch --wait per task, up to task_concurrency at once
    S-->>M: task exit
    M-->>U: run.json, outputs.json or error.json, exit code
    U->>D: finalize: classify the failure, status, run_manifest.json, current symlink
    U->>U: refresh the lease, then wait out a backoff when nothing is in flight
  end
  U-->>O: summary, then exit 0 (1 if a run failed, 130 if stopped)
```

In words: the driver takes the project lock, records the miniwdl,
miniwdl-slurm and Apptainer versions for the manifests, settles any run a
previous driver left active, then loops. Each iteration recomputes the whole
plan from the database, checks the raw read files a candidate names (present,
not empty, the size registration recorded, the BGZF end marker in place: a
problem fails the attempt with class `InputError` and kind `input` before any
SLURM job exists, see chapter 05), launches what is runnable until
`--max-inflight` processes are in flight, sleeps for the poll interval
(waking early when a child exits), and finalises every finished child:
classifies a failure,
writes `run_manifest.json`, records the status, repoints `current`. It
refreshes the project lease on every iteration. When nothing is in flight
but a subject is backing off after a transient failure, it waits for that
moment instead of exiting. It stops when nothing is runnable and nothing is
in flight, prints a summary listing every blocked subject with its reason and
every run still active elsewhere, and exits.

## Concurrency

```mermaid
flowchart LR
  d["ugc-wgw submit, max_inflight 40"] --> m1["miniwdl run S1 singleton"]
  d --> m2["miniwdl run S2 singleton"]
  d --> mn["... up to 40 processes"]
  m1 --> j1["SLURM jobs, up to task_concurrency 50"]
  m2 --> j2["up to 50"]
  mn --> jn["up to 50"]
  classDef default fill:none,stroke:#8a8f95
```

The SLURM pressure of one project is `max_inflight × task_concurrency` jobs,
the second number coming from the site file at install time. A `singleton`
run has a few dozen tasks, most of them short; DeepVariant's eight
`make_examples` shards and pbmm2's chunks run in parallel within one run. With
`task_concurrency = 50`, one run rarely holds more than 10 to 20 jobs at once,
so 40 runs in flight means several hundred jobs. Choose `--max-inflight` from
the partition's limits and the storage's appetite for concurrent 30 GB BAM
writes, not from CPU counts.

### One sample goes first

Three stages begin with a small step that is the same for every sample:
`singleton` and `upstream` prepare the tandem repeat catalog
(`process_trgt_catalog`), `downstream` filters it
(`filter_trgt_catalog`). The call cache stores a step when it has
finished, so runs that start together would each compute it and go on
with their own copy, and at the next version all but one of them would
compute again whatever read that copy: in standalone mode phasing and
everything after it, with the cohort stages behind; in joint mode the
fail-reads steps of `upstream` and what follows them, when the sheet
gives fail reads. (Joint mode without fail reads replays either way:
nothing in `upstream` reads the step's files then, and `downstream`
finds the catalog that `upstream` stored.)

So since 1.2.2 `submit` starts **one** run of such a stage, waits until
that run's log says the shared step has finished (a few minutes on a
busy queue: one small job), and then starts the others, which replay
the step from the cache. The log shows it:

```text
submit.one_first stage=upstream subject=S1 calls=['process_trgt_catalog'] waiting=39 ...
submit.one_first_passed stage=upstream subject=S1 reason=the shared steps are in the call cache
```

- It happens once per `submit` and stage. When the step is in the
  cache already, the first run replays it in seconds and nobody waits
  for longer than one poll interval.
- If the first run fails before the step has finished, the next sample
  goes first in its place.
- `"one_first": false` in `config.json` turns it off (chapter 11).
- It protects the runs that start from now on. Samples whose first
  runs began together under an earlier release keep their copies:
  chapter 10, "A stage run again after an upgrade".

Under the second engine this is not applied: ugc-wdl (from 0.3.2, with
`[call_cache] claim = true`, as the installer renders it) has each run
claim such a step before computing it, and the others wait for its
result, whichever run comes first. All runs then start together
(chapter 04, "The second engine").

## Selecting work

| Selector | Effect |
|---|---|
| `--mode M` | The stage sequence (default `standalone`). |
| `--stage S` | Only this stage of the mode; the others are still consulted for prerequisites. Required for `retry`. |
| `--samples ID ...` or `--samples-file F` | Only these samples; default all registered samples (or the cohort's members with `--cohort`). |
| `--cohort ID` | The cohort for the cohort stages; also restricts samples to its members. Required from the first stage on in `joint` mode, and for `cohort_pangenome` in `assembly` mode. |
| `--any-version` | Accept a prerequisite that succeeded at an older ugc-wgw version; the manifest records which. |
| `--max-inflight N`, `--poll-interval SEC` | Override the project defaults. |
| `--dry-run` | Compute the plan and print the first wave, change nothing. |
| `--takeover` | Take the project lease from a driver on another host that is known to be dead. |

Without `--cohort` a standalone `submit` runs `singleton` for every selected
sample and reports `cohort_merge needs --cohort <id>` as blocked, which is the
expected way to run per-sample work before the cohort is frozen. An
assembly-mode `submit` behaves the same: `assembly` and `assembly_call` run
and `cohort_pangenome needs --cohort <id>` is reported until the pangenome
cohort is frozen (below).

## Dry run

```bash
ugc-wgw submit --mode joint --cohort C1 --dry-run
```

prints the resource summary (caps and policy rows, chapter 12), a header
with the counts, then for each runnable candidate of the first wave the
attempt directory, the generated inputs JSON, the result of the input
preflight (`# inputs: 14 read file(s), 61.2 GB, present and complete`, or one
`# input problem:` line per file), for a GPU flavour the environment line
carrying the GPU type to the plugin, and the exact `miniwdl run` command line,
then the blocked list with reasons and the active list. It
also reconciles first, so the lists reflect what a real `submit` would see.
Use it to check overrides, paths and the plan before committing a cluster to a
cohort.

```
# resources: cpu_max=48 memory_max=375G policy=/proj/ugc/resources.tsv (2 rows) deepvariant=cpu
# ugc-wgw dry-run: mode=joint version=0.11.0 runnable=3 blocked=1 active=0 done=0

## sample S1 / upstream -> /proj/ugc/results/c26/samples/S1/0.11.0/upstream/attempt-1
{ "ugc_wgw_upstream.hifi_reads": [...], ... }
# inputs: 14 read file(s), 61.2 GB, present and complete
# env: MINIWDL__UGC_WGW__GPU_TYPE='l40s'  (the plugin's gres type; not an input, so not part of the call cache)
miniwdl run /proj/ugc/versions/0.11.0/code/workflows/ugc_wgw_upstream.wdl -i .../inputs.json \
    --dir .../attempt-1/. -o run.json --cfg /proj/ugc/versions/0.11.0/miniwdl.cfg --no-color --log-json
...
# blocked: cohort C1 / cohort_call: waiting for upstream of S1, S2, S3
```

## Watching

`ugc-wgw status --mode M [--cohort ID] [--failed] [--json]` prints one row per
sample with one column per sample stage of the mode, and a row for the cohort
when the mode has cohort stages. A cell is the status of the latest attempt at
the current version, with the attempt number in parentheses when it is not the
first: `success`, `failed(2)`, `running`, `-` for never run. `--failed` keeps
only rows with a failed or cancelled cell and adds two columns, the failure
`kind` and `message` of the first such cell; `--json` always includes them.

```
subject   type    singleton   cohort_merge  cohort_freq
S1        sample  success     
S2        sample  failed(2)   
S3        sample  running     
C1        cohort              -             -
```

`ugc-wgw samples list --mode M [--stage S] [--status failed,running]` is the
same view restricted to samples, with the sex column.

While it runs, the driver logs a progress summary whenever the counts change and
at least every `progress_interval` seconds (300), to `.ugc-wgw/logs/ugc-wgw.log`
and to the terminal with `-v`, and records it as a `submit.progress` event:

```
progress mode=standalone 12/41 (29%) eta≈6h10m
  singleton     done 12/40  active 2 (HG004 21/33 tasks, HG002ds 9/33 tasks)  median 2h05m  eta≈5h40m
  cohort_merge  done 0/1  waiting 1  median –  eta≈–
  cohort_freq   done 0/1  waiting 1  median –  eta≈–
```

Counts are exact: every subject and stage of the selection is done, active,
runnable, waiting for a prerequisite, backing off, or failed (needs retry).
The times are estimates: the median wall time of finished runs of that stage
at this version, times the waves left at the current concurrency, less the
share of tasks the active attempts have already finished (from
`workflow.log.json`, against the task count of a completed run). There is no
estimate before the first run of a stage has finished, and a stage that
replays from the call cache finishes far sooner than its median. The same
summary is available from another terminal: `ugc-wgw progress --mode M
[--cohort ID] [--samples ...] [--json]`.

`ugc-wgw logs <subject> --stage S [--attempt N] [--tail N] [--follow] [--json]`
prints a two-line header (run ID, status, attempt, directory, then the log
path) followed by the run's `workflow.log`, or `miniwdl.stderr` when miniwdl
did not get as far as writing a log. `workflow.log` is plain text;
`workflow.log.json` (`--json`) is the same log as JSON lines. `--follow`
keeps printing until the run ends, then prints its final status, error
class, kind and message. Each task's own stdout, stderr and SLURM submission
log are under the run directory's `call-<task>/` subdirectory until
`delete_work` reclaims a successful run (chapter 09).

Every command that reads run state (`status`, `samples list`, `--dry-run`)
first reconciles runs that the database still calls active but whose driver
is gone, so a crashed driver's runs are settled as soon as anyone looks.

## Run states

```mermaid
stateDiagram-v2
  [*] --> pending: attempt dir created, inputs.json written
  pending --> submitted: miniwdl process started
  pending --> failed: launch error
  submitted --> running: workflow.log appears
  submitted --> success: exit 0, outputs.json, version matches
  running --> success: exit 0, outputs.json, version matches
  submitted --> failed: error.json, non-zero exit, no result, version mismatch
  running --> failed: error.json, non-zero exit, no result, version mismatch
  submitted --> cancelled: SIGTERM from the driver
  running --> cancelled: SIGTERM from the driver
  running --> failed: driver_lost, found by reconcile
  failed --> pending: kind transient, backoff elapsed, attempt at most auto_retry_max (new row)
  failed --> pending: kind resource (time or memory), at once, the task's limit doubled, at most resource_retry_max times
  success --> [*]
  failed --> [*]
  cancelled --> [*]
```

Text version:

```
pending ──► submitted ──► running ──► success     (exit 0, outputs.json, version echo matches)
   │            │            ├──────► failed      (error.json / non-zero exit / no result /
   │            │            │                     version_mismatch / driver_lost)
   │            └────────────┴──────► cancelled   (SIGTERM from the driver: Ctrl-C, scancel)
   └──────────────────────────────► failed        (launch_error)
failed (kind transient, attempt ≤ auto_retry_max) ──backoff──► pending   (new row, attempt N+1)
failed (kind resource: time or memory, escalations < resource_retry_max) ──at once──► pending
                                                   (new row, that task's limit × resource_retry_factor)
Terminal rows never change. `ugc-wgw retry` inserts a new row: attempt N+1;
so does `ugc-wgw submit --stage S --rerun` after a success.
```

Every failure gets a **kind**: `transient` (a dead driver, a signal, node
failure or preemption), `resource` (exit status 137 or 253, or `oom_kill`,
`OUT_OF_MEMORY`, `DUE TO TIME LIMIT` in the task's SLURM log), `input`
(input errors, missing files), `tool` (any other command failure),
`version`, `cancelled`, `unknown`. The kind, a short message and the log
line that decided it are stored with the run, written into the manifest and
shown by `ugc-wgw status --failed`. Two kinds are re-attempted by the driver
itself: `transient`, after `backoff_seconds` (300) doubling with every
attempt while the attempt number is at most `auto_retry_max` (2); and
`resource` when the evidence names what ran out and the run itself has not
used the task's escalations up (below). Chapter 09 has the full rule table.

## Resource escalation

A task killed for wall time (`DUE TO TIME LIMIT`) or memory (exit 137 or
253, `oom_kill`) is run again with that limit multiplied by
`resource_retry_factor` (2), up to `resource_retry_max` (2) escalations
per task and resource: 40 GiB, 80, 160, then blocked.

Since 0.25.1 this happens inside the run. miniwdl retries a failed task
on its own, three times on this backend (upstream's setting), and asks
for the same request every time: before 0.25.1 a task that hit its two
hours ran four times at two hours before the driver saw the failure and
doubled the limit. Now the container backend looks at every failed try
before miniwdl retries it:

- **The job was killed for time or memory, and an escalation is left**:
  the request is raised first. One run goes 2 h, 4 h, 8 h without the
  driver in between, while the run's other tasks carry on.
- **Killed, and nothing is left** (the two escalations are used, memory
  is at the site cap, or `resource_retry_max` is 0): the tries miniwdl
  still has are answered without a job, and the run fails. A request that
  was killed is never submitted a second time.
- **`sbatch` refused the request** (a wall time above the partition's
  limit, a node shape that does not exist): not offered again either.
- **Any other failure**: retried by miniwdl as before, same request.

A kill is recognised from the try's own job: its `slurm-<jobid>.out` in
the task directory, its state from `scontrol` (`TIMEOUT`,
`OUT_OF_MEMORY`), and `sbatch`'s exit status. The request is not a
workflow input, so the task's call-cache key is unchanged. Memory stops
at the site cap (`TASK_MEMORY_MAX`); a task that a policy row put above
the cap, on a partition of its own, is not capped.

What is left for the driver is the end of the story. A run that still
failed on a kill ends with one of these in its message, shown by `status
--failed` and written to the manifest:

| Message ends with | Meaning |
|---|---|
| `escalation exhausted: <task> time already ×4 (2 of 2); a policy row or a stage input is needed` | Both escalations were used, inside the run or before it. Blocked. |
| `not escalated: <task> memory is at the site's cap (375G); a policy row is needed` | The cap, a refused request, or a task with no wall time to raise. Blocked. |
| `next attempt: <task> memory ×2 (escalation 1 of 2)` | The run did not use them all (miniwdl's retries went to other failures first): the driver starts the next attempt at once with that multiplier, handed to the plugin through `MINIWDL__UGC_WGW__ESCALATIONS` and applied after the policy rows; every other task replays from the cache. |

The run's `workflow.log` has a NOTICE per escalation (`ugc-wgw resource
escalation applied`, with the evidence line and the job id) and a WARNING
when a kill was not resubmitted; the run report lists the changes under
"Resource adjustments" as `time 02:00:00→04:00:00 (in run)`, and the
manifest records `escalation_next` and, on the attempt that carries it,
`escalations`. `ugc-wgw retry` starts from what the last attempt was
launched with: without a policy row it walks the same ladder again.

A blocked task needs a row in `resources.tsv` (chapter 12) with a limit
that fits, then `ugc-wgw retry`. Escalation finds a request that is a
little too small; it is not a way to size a task whose need is unknown.
Two doublings of two hours are eight, and a job that needs a day fails
after fourteen hours of trying.

What an escalated task needed is remembered: when a task that ran with an
escalation finished, the request it finished with goes into the project's
`.ugc-wgw/learned_resources.json`, and every later run of the project
starts that task at the learned value, so the second sample does not fail
where the first did (`learn_resources`, on by default). `ugc-wgw resources`
shows learned values as `(learned)` and prints them as rows of the site
policy with `--learned`, for promotion to every project (chapter 12). The
learned store is per project; a new project starts without it.

A wall time is learned only when the try that finished needed it. A task
that hung (its processes asleep, nothing written) is killed at its limit
like a slow one, and then finishes in minutes: when the try that finished
took less than three quarters of the limit that was raised, the raised
limit is not remembered, and the event `resources.not_learned` in
`logs/events.jsonl` says so. Otherwise every task that once hung would
make the next one wait twice as long.

How the driver reads a finished miniwdl process, in order: `run.json` with
`outputs` and an existing `outputs.json` and exit 0 is success; `run.json` with
`error`, or an `error.json`, is a failure with the error class and message taken
from the innermost cause; a non-zero exit with none of those is `NoResult`. A
successful run whose `ugc_wgw_workflow_version` output differs from the driver's
version is forced to `failed` with class `version_mismatch`.

## How the plan classifies a subject

```mermaid
flowchart TD
  a{"latest run of this stage and subject at this version?"}:::decision
  a -->|"none"| p
  a -->|"success"| done["done"]
  a -->|"pending, submitted, running"| act["active"]
  a -->|"failed or cancelled"| r{"is this a retry?"}:::decision
  r -->|"yes, attempts below --max-attempts"| p
  r -->|"yes, attempts at --max-attempts"| b2["blocked: after N attempts"]
  r -->|"no"| t{"failed with kind transient, attempt at most auto_retry_max?"}:::decision
  t -->|"no"| b1["blocked: run ugc-wgw retry --stage S"]
  t -->|"yes, backoff not elapsed"| b5["blocked: backing off until ts"]
  t -->|"yes, backoff elapsed"| p
  p{"every earlier stage of the mode succeeded for the subject, for a cohort for every member?"}:::decision
  p -->|"no"| b3["blocked: waiting for stage of ids"]
  p -->|"cohort stage without --cohort"| b4["blocked: stage needs --cohort"]
  p -->|"yes"| run["runnable"]
  classDef default fill:none,stroke:#8a8f95
  classDef decision fill:none,stroke:#8a8f95
```

Text version:

```
latest run at this version?  success ─────────────────────────────► done
                             pending/submitted/running ────────────► active
                             failed, transient, attempt ≤ auto_retry_max, backoff pending ► blocked: "backing off until <ts> after transient <class>"
                             failed, transient, attempt ≤ auto_retry_max, backoff elapsed ─┐  (runnable: auto-retry)
                             failed/cancelled otherwise, not a retry ► blocked: "failed (attempt 2, <class>, <kind>); run `ugc-wgw retry --stage S`"
                             failed/cancelled, retry at cap ───────► blocked: "failed after 3 attempts (max 3)"
                             none, or retry below cap ─────────────┤
prerequisites (every earlier stage of the mode; for a cohort: every member)
                             missing ──────────────────────────────► blocked: "waiting for upstream of S1, S2 (+N more)"
                             cohort stage without --cohort ────────► blocked: "cohort_merge needs --cohort <id>"
                             met ──────────────────────────────────► runnable
```

Blocked is bookkeeping only; nothing is written for a blocked subject. Each
distinct reason is reported once per `submit` session and again in the final
summary. A candidate whose inputs cannot be generated (an earlier stage's
output is missing from `outputs.json`) is reported as blocked with the member
and output name, and skipped.

## Freezing a pangenome cohort from the assembly QC

The cohort pangenome stage builds the graph from a frozen cohort, and a
frozen cohort is immutable, so the QC filter happens before the freeze, not
in the workflow. After `assembly` and `assembly_call` have run, write the
pass list and freeze from it:

```bash
ugc-wgw summary --pass-list /proj/ugc/projects/c26/pangenome.txt   # IDs without an assembly QC fail, in sheet order
ugc-wgw cohort freeze PG2026 --samples /proj/ugc/projects/c26/pangenome.txt
```

`summary` writes every sample's page as usual and, with `--pass-list`, the
file of sample IDs whose assembly has no `fail` flag among the `asm_*` checks
(chapter 11 lists the thresholds; `--threshold` overrides them for the
list). Samples left out keep their per-sample results; a later freeze under
another ID can include them. A sample without an assembly is never in the
list.

## Choosing the members of a graph, and how many

A graph does not need every member to hold the cohort's common variation,
and a graph of everyone is not always buildable. `cohort rank` orders the
members by what each adds, from results the read-based cohort already has,
before a single genome is assembled.

This is the one place where the assembly track needs the read-based one: the
command reads the cohort's `cohort_merge` (the merged SV calls) and
`cohort_qc` (related pairs, contaminated samples, ancestry) of a read-based
mode, and stops with a message when `cohort_merge` has not run (without
`cohort_qc` it ranks, but holds no relative back and leaves no contaminated
sample out). A project without read-based results has no ranking; it freezes
its graph cohorts from a list of its own (the `cohort_pangenome` page), and
chapter 01 says what it gives up.

```bash
ugc-wgw cohort rank C1 --mode joint            # reads C1's cohort_merge SV VCF and cohort_qc pairs
```

It reads the merged SV VCF (insertions, deletions, duplications and
inversions; a member without the call is `./.` there) and takes, at every
step, the member that carries the most SV alleles no earlier member carries,
counting first the alleles of 1% carrier frequency or more (`--common-min`),
then all of them. A member related to an earlier pick (`cohort_qc`
relatedness of 0.1 or more, `--related-min`) is held back and ranked after
everyone else, so the first members are unrelated. A member related that
way to ten members or more with no pedigree link in the sheet is not a
relative of them all: a contaminated or mixed sample shares heterozygous
sites with everybody, and somalier's relatedness rises with it. Such a
member is not ranked (`related_hub` in the table, the rule of the cohort
page's Identity section; `--threshold related_hub_min=N` moves the count)
and holds nobody back. Members with a read-based
QC `fail`, without a run, or below `--min-depth` or `--min-read-n50` are not
ranked; the table says why. The assembly's `asm_*` flags do not count here:
the ranking is made before the assemblies exist and must not change when
they do; the pass list applies them. `--first FILE` puts named members at
the top in the given order (trio children, whose assemblies are truly
phased; a control sample).

It writes four files to `<results>/reports/rank` (`--out-dir`):

| File | Holds |
|---|---|
| `C1.rank.tsv` | One row per member in rank order: tier (`first`, `unrelated`, `related`, `excluded`), the relative it waits behind, alleles added, the share of the sites of each frequency class covered so far, sex, depth, read N50, ancestry label and components. |
| `C1.rank.curves.tsv` | For n = 1 to all: the share of the sites covered by the first n members of the ranking, and the expectation for n members drawn at random, per frequency class (5% and above; common below 5%; rare with two carriers or more; one carrier). |
| `C1.rank.heldout.tsv` | For the first 20, 50, 100, 200 and 400: of every member outside, the share of its own alleles that the first members already carry (median, 5th percentile, lowest). |
| `C1.rank.html` | The curves, the outside-member table, the first hundred on the ancestry components, the ranking. |

Read the curves for where the common classes flatten: that is the size
beyond which another member adds rare alleles only. Read the ancestry
plot for what a greedy cover does, which is to reach for the edges of the
cloud. The ranking uses structural variants only; small variants follow
the same population structure and are not read.

Every graph cohort is then a prefix of the one saved ranking, so cohorts
of different sizes are nested and a larger one reuses what a smaller one
computed:

```bash
ugc-wgw cohort rank C1 --emit 0                               # the whole ranking as a list -> C1.all.txt
ugc-wgw submit --mode assembly --samples-file <results>/reports/rank/C1.all.txt   # assembled in rank order
ugc-wgw summary --mode assembly --pass-list asm-pass.txt      # assemblies without a QC fail
ugc-wgw cohort rank C1 --emit 100 --pass-list asm-pass.txt    # the first 100 that passed -> C1.top100.txt
ugc-wgw cohort freeze P100 --samples <results>/reports/rank/C1.top100.txt
```

`submit` starts the samples of a file in the file's order, so the members
the first cohorts need are assembled first.

`--emit K` does not rank again: it reads the saved `C1.rank.tsv` (`--from`)
and writes the first K ranked members that are in the pass list, skipping
the held-back relatives (`--include-related` keeps them). A member whose
assembly failed QC is replaced by the next in rank, so the lists stay
nested as long as the pass list only grows. `--emit 0` writes the whole
ranking, relatives included.

A cohort frozen from such a list keeps its order, and `cohort_pangenome`
can use it: with `construct_members` only the cohort's first members build
the graph's skeleton of large variation, the slow serial step of a
chromosome's graph, and everyone is mapped to it (the stage's page, "The
SV graph from the first members").

## Checking identity before a freeze

`cohort_qc` (chapter 08) runs by itself after the per-sample stage of both
read modes and never holds the stages after it up, so the usual way to use
it is a loop on a candidate cohort before the cohort you will keep:

```bash
ugc-wgw cohort freeze CAND --samples candidates.txt
ugc-wgw submit --mode standalone --cohort CAND --stage cohort_qc   # minutes; members without an extract are extracted here
ugc-wgw summary --cohort CAND --pass-list /proj/ugc/projects/c26/identity.txt --pass-on identity
ugc-wgw cohort freeze C1 --samples /proj/ugc/projects/c26/identity.txt
```

`--pass-on identity` keeps the members without an identity failure
(`duplicate`, `pedigree_mismatch`, `related_hub`, `sex_not_inferred`) and,
of every
*undeclared* related pair (relatedness at or above
`related_relatedness_max`, 0.2, with no pedigree link in the sheet:
siblings nobody registered, a re-delivered sample under a new ID), the one
that comes first in the sample sheet; each exclusion is printed with its
partner and the relatedness. A pair the sheet declares (parent and child)
stays whole: the pedigree is your statement about the cohort, the surprises
are the relatives it does not mention. `--pass-on all` also demands an
assembly without a QC fail. Read the Identity section of the cohort page
before trusting the list: a `pedigree_mismatch` is as often a sheet error
as a sample swap, and a frequency panel that must hold unrelated
individuals only still needs the declared families thinned by hand. Members
whose runs predate the extract are extracted inside the stage from
their aligned BAMs; nothing per sample re-runs (chapter 10).

## Retrying

```bash
ugc-wgw retry --mode standalone --stage singleton              # every failed/cancelled singleton run
ugc-wgw retry --mode standalone --stage singleton --samples S2 # one sample
ugc-wgw retry --mode joint --cohort C1 --stage cohort_call
```

`retry` is `submit` with two differences: `--stage` is required, and failed or
cancelled subjects of that stage become runnable again as a new attempt
whatever their kind and backoff, up to `--max-attempts` (default 3, counted
over all attempts of that stage and version). Plain `submit` re-runs only
transient failures, automatically and after their backoff. A retry re-uses every
task of the previous attempt that completed, through the call cache, so a run
that failed in its last task repeats only that task. Fix the cause first
(chapter 09); a retry with the same inputs and the same error class is a
retry wasted.

## Running a finished stage again

A stage that succeeded at this version is done: a plain `submit` leaves it
alone, whatever has changed since. `--rerun` asks for a new attempt of one
named stage:

```bash
ugc-wgw submit --mode joint --cohort C1 --stage cohort_tr --rerun --any-version
ugc-wgw submit --mode standalone --stage singleton --samples S2 S7 --rerun
ugc-wgw submit --mode joint --cohort C1 --stage cohort_merge --rerun --dry-run
```

Use it when something the stage reads has changed without a new version: a
`stage_inputs` value, a reference table or an override in the reference
map, a threshold of the stage itself, or when a result should be
reproduced. The rules:

- `--stage` is required: a rerun is one stage, never a whole mode. A
  per-sample stage also needs `--samples` or `--samples-file`, so nothing
  reruns every member of a cohort by default; a cohort stage needs
  `--cohort` as always.
- Each selected subject whose latest run succeeded gets one new attempt
  (`attempt-N+1`, the run row says `rerun_of`, the event is `run.rerun`).
  A subject whose latest run failed or was cancelled is not touched: that
  is `retry`'s work. The earlier attempt stays on disk and in the state
  database; `current` and every reader (later stages, `summary`,
  `export`) move to the new one when it succeeds.
- The call cache still decides what is computed: tasks whose inputs are
  unchanged replay in seconds, so a rerun after a changed threshold costs
  the tasks that read it and nothing else. A rerun with nothing changed
  replays every task from the cache; miniwdl computes a task again only
  when its cached output files are gone or were modified.
- The prerequisites are looked up like any submit's: at the running
  version, unless `--any-version` accepts earlier ones. A cohort whose
  members ran at an earlier version (every project that was upgraded)
  needs `--any-version`, with `--rerun` or without; the driver says so
  when the missing runs exist at another version. And when the stage
  itself has no run at the running version yet, a plain `submit --stage S
  --any-version` starts it: `--rerun` is for repeating at the same
  version.
- Later stages are not rerun for you. They keep the outputs of the
  replaced attempt until they run again, and the driver names them:
  `rerun of cohort_merge: these later stages already succeeded and keep
  the outputs of the attempt being replaced until they are rerun too, in
  this order: cohort_freq (cohort C1), cohort_tr (cohort C1), ...`.
  Rerun the ones that should see the new outputs, in that order. An
  optional stage (`cohort_qc`, `cohort_tr`, `cohort_mqtl`,
  `cohort_graph_gt`) holds no
  stage up, and `summary` and `export` read its new attempt on their
  next run. One optional stage is read by another: `cohort_mqtl` takes
  the ancestry components of `cohort_qc`, so a rerun of `cohort_qc`
  names `cohort_mqtl` when it has already succeeded.

## Stopping

Ctrl-C in the terminal, or `scancel` of the driver's job, sends the driver
SIGINT or SIGTERM. It prints `[ugc-wgw] signal N: stopping (terminating K
run(s), grace 120s)`, launches nothing more, forwards SIGTERM to every miniwdl
child's process group (so miniwdl cancels its SLURM steps), waits up to two
minutes, kills survivors, marks every child `cancelled`, writes their manifests,
runs `scancel` on the SLURM jobs of a child it had to kill (miniwdl cancels its
own jobs only on a clean stop) and exits 130. Cancelled runs block their subject
like failed ones; `ugc-wgw retry --stage S` starts them again, from the call
cache.

## Exit codes and the lock

| Exit | Meaning |
|---|---|
| `0` | Nothing left to do and no subject's latest attempt failed in this session (a subject recovered by an automatic retry counts as success). |
| `1` | A `[ugc-wgw] error: ...` was printed, or at least one subject's latest attempt failed in this session. |
| `130` | Stopped by a signal; children cancelled. |

`.ugc-wgw/lock` holds the driver's lease, one line: `pid=... host=... since=...
last_seen=...`, with `last_seen` rewritten on every poll. On the same host
the file is also flock-ed, so a second `submit` or `retry` prints `another
ugc-wgw submit/retry holds <path> (...)` and exits 1; if the holder died, the
flock died with it and nothing needs cleaning up. From another host the
flock cannot be trusted, so the lease decides: a `submit` refuses while
`last_seen` is younger than `lease_seconds` (900 by default) and takes over an
older lease with a warning. `--takeover` takes a fresh lease when you know the
holder is dead; a holder that is still alive notices on its next heartbeat and
stops itself. Read-only commands never take the lock. One project, one driver;
the state database is SQLite and must not live on plain NFS.

## After a driver crash

Runs that the database still calls active are settled by the next command
that looks at run state:

- If the run directory has a result (`run.json`, `outputs.json` or
  `error.json`), the run is finalised from it; `finished_at` is the file's
  modification time.
- If there is no result and the recorded driver PID is dead on this host, the
  run becomes `failed` with class `driver_lost` and kind `transient`; the
  SLURM jobs its miniwdl had submitted are cancelled with `scancel` (their
  ids come from the task directories), and the next `submit` re-attempts the
  subject after the backoff.
- If the run was recorded on another host, the lease decides: it is settled
  the same way when that host's lease has expired or this process now holds
  the lease (`--takeover`), and left alone with a warning while the other
  driver's lease is fresh.

## Versions and `--any-version`

The plan looks up "already done" at the current version only, so a new
version re-runs every stage. `--any-version` relaxes the prerequisite lookup
and the input generation: a `cohort_merge` at a later version may take the
`singleton` outputs produced at an earlier one, and the manifest's
`cohort_members` lists the version and run ID used for each member. Chapter
10 discusses when that is appropriate (never across a reference change such
as 0.1.0 to 0.2.0).
