# 12 Task resources

What every task asks SLURM for, how to fit those requests to the cluster
without editing WDL, and how to check what was actually asked.

## Why this exists

Every upstream task hard-codes its cores and memory as private WDL
declarations: `pbmm2_align_wgs` asks for 32 cores and 128 GB,
`deepvariant_call_variants_cpu` for 64 cores and 256 GB, whatever the
cluster looks like. No inputs file can reach those numbers, and a partition
whose nodes have 48 cores refuses the DeepVariant job outright:

```
sbatch: error: CPU count per node can not be satisfied
sbatch: error: Batch job submission failed: Requested node configuration is not available
```

The driver classifies that as a `resource` failure (chapter 09). The fix
belongs to the site, in two layers that sit between the WDL and `sbatch`.

## The three layers

```mermaid
flowchart LR
  wdl["declared in the WDL: cpu 64, memory 256 GiB"]
  cap["site caps: TASK_CPU_MAX, TASK_MEMORY_MAX"]
  pol["policy rows: #lt;prefix#gt;/resources.tsv"]
  sb["sbatch --cpus-per-task --mem --time --partition"]
  wdl --> cap --> pol --> sb
  inv["inventory: task-resources.md, resources.declared.tsv"] -.- wdl
  cmd["ugc-wgw resources: the result per task"] -.- pol
  classDef default fill:none,stroke:#8a8f95
```

Text version: the WDL declares a request; miniwdl rounds it down to the
site caps; the `ugc_wgw_resources` plugin then applies the policy rows for that
task; miniwdl-slurm turns the result into the `sbatch` arguments. The
inventory documents the first box; `ugc-wgw resources` prints the last.

1. **Declared.** What the task's `runtime` block says. The generated
   [inventory](task-resources.md) lists it for every task the nine
   entrypoints can call, with the expression when the value depends on the
   inputs (the N-scaled cohort memory) and a note when the task's command
   uses the same declaration.
2. **Site caps.** `TASK_CPU_MAX` and `TASK_MEMORY_MAX` in the site file
   (chapter 04) become miniwdl's `cpu_max` and `memory_max`: a larger
   request is rounded down, once, for every task, and miniwdl logs
   `runtime.cpu adjusted to host limit`. Set them to the node shape of the
   partition and nothing asks for more than a node has. On a cluster of
   48-core, 384000 MB nodes: `TASK_CPU_MAX=48`, `TASK_MEMORY_MAX=375G`.
3. **Policy rows.** `<prefix>/resources.tsv` names tasks (or globs) and the
   cores, memory, wall time, partition or constraint they should get
   instead. The `ugc_wgw_resources` miniwdl plugin, shipped in every bundle,
   applies the matching rows to each task after the caps and before the
   job is submitted. This is how hifiasm gets the large-memory partition
   and how a task that keeps dying gets a longer wall time.

Cohort tasks have a fourth option that comes first: their memory is a
workflow input (`glnexus_mem_gb`, `svx_mem_gb`, ... in chapter 08), set per
project under `stage_inputs` (chapter 05). Prefer it for them, because the
value also sizes the tool's own budget (`glnexus --mem-gbytes`); a policy
row changes only what SLURM allocates.

## The policy file

Tab-separated, header required, `#` lines ignored. The installer creates
`<prefix>/resources.tsv` from `backends/hpc/resources.tsv.example` when it
does not exist and never overwrites it; edit it in place and the next task
to start reads it (every task launch re-reads the file when it changed).
`examples/resources.tsv` is a complete policy for one cluster, explained
below under "A worked policy".

Since 1.0.0 the file the installer writes is not empty: thirty tasks
that take seconds or a few minutes on a whole genome (the mean of 864
genomes is five minutes at most) get a limit of one hour in the place
of the site default of three days. A short limit lets SLURM's backfill
start them in gaps, and it bounds a job that hangs: on a shared file
system a handful of two-second tasks slept to the three-day limit, and
a task that ends at its limit is run again with twice the limit inside
the run (chapter 06). Raise or remove a row for much deeper genomes. An
install from before 1.0.0 keeps its own file; the rows are in
`<prefix>/versions/<v>/code/backends/hpc/resources.tsv.example` to copy.

```
task	cpu	memory	time	partition	constraint
deepvariant_call_variants_cpu	48	-	-	-	-
ugc_wgw_hifiasm_assemble	-	-	2-00:00:00	fat	-
glnexus	-	200G	-	-	-
deepvariant_*	-	-	12:00:00	-	-
```

| Column | Meaning |
|---|---|
| `task` | A task name from the inventory, or a glob (`deepvariant_*`). |
| `cpu` | Cores (`--cpus-per-task`). |
| `memory` | With a unit; units are binary whatever the spelling (`256G`, `256GB` and `256GiB` all mean 256 GiB, the way the WDL declares and `--mem` counts). `1.5T` and `512M` work too. |
| `time` | `sbatch` syntax: minutes, `MM:SS`, `HH:MM:SS`, `D-HH`, `D-HH:MM` or `D-HH:MM:SS`; rounded up to whole minutes. |
| `partition` | `--partition` for this task. Needs `SLURM_PARTITION` in the site file, see below. |
| `constraint` | `--constraint` (a node feature such as `mem384GB`). |

A cell that is `-` or empty keeps what the task declared (after the caps).
Every row whose pattern matches a task applies, in file order, and a later
row's cells override an earlier row's: put a `*` or `deepvariant_*` row
first and the exceptions after it. Extra columns named `stages`, `source`
and `notes` are ignored, so rows of the inventory file
(`<prefix>/versions/<v>/code/backends/hpc/resources.declared.tsv`) can be
copied as they are and the cells edited.

A row's values are final: they are not capped by `TASK_CPU_MAX` or
`TASK_MEMORY_MAX`, so a row can send a 300 GB task to a fat partition. A
malformed file is refused by `ugc-wgw submit`, `ugc-wgw retry` and `ugc-wgw
resources` with the file and line before anything is launched; the installer
checks it too.

## What a row does and does not change

A row changes the SLURM allocation. The command inside the task is what
the WDL wrote:

- Lowering `cpu` below the declared value leaves `--threads ~{threads}` at
  the declared count: the tool oversubscribes its cores, which is slower
  but correct. The inventory marks these tasks `command uses threads`.
  DeepVariant's `call_variants` does not interpolate its thread count, so
  capping it to 48 costs nothing.
- Lowering `memory` below what a tool budgets for itself (`glnexus
  --mem-gbytes`, and the other tasks the inventory marks `command uses mem`:
  `deepvariant_make_examples`, `pbsamoa_merge`, `trgt_genotype`,
  `ugc_wgw_cactus_split`, the four `ugc_wgw_cactus_chrom_*` tasks) can get
  the task killed.
  Raise those through `stage_inputs` instead.
- Raising `cpu` or `memory` gives the tool room it may not use: a row with
  `cpu` 96 for `ugc_wgw_hifiasm_assemble` allocates 96 cores, and hifiasm
  still runs `-t 48`, because the command was rendered from the WDL's
  declaration before the plugin saw the task. Where the declaration is a
  workflow input (the inventory says `cpu input: <name>`), set that input
  per project instead; it sizes both the request and the command:

  ```json
  "stage_inputs": {"assembly": {"hifiasm_threads": 96, "hifiasm_mem_gb": 384}}
  ```

  `ugc-wgw resources` warns when a row sets `cpu` for a task marked
  `command uses threads` and names the input to use. Upstream's tasks
  (pbmm2, HiPhase, sawfish, ...) expose no such entrypoint input, but their
  thread count is a task input reachable as a call-qualified key:
  `ugc-wgw stage-inputs --nested --stage singleton` lists
  `upstream.pbmm2.pbmm2_align_wgs.threads` (default 32), and

  ```json
  "stage_inputs": {"singleton": {"upstream.pbmm2.pbmm2_align_wgs.threads": 24}}
  ```

  makes pbmm2 both ask for and use 24 cores. Prefer the policy row when
  only the allocation should change: the nested key changes the task's
  inputs and with them its call-cache entries.
- `time` replaces the site default `TASK_TIME_MINUTES` for that task.

## Partitions

`sbatch` keeps the last `--partition` it sees, and miniwdl-slurm appends
`[slurm] extra_args` after the per-task arguments. A partition in
`SLURM_EXTRA_ARGS` would therefore win over every row. Name the default
partition and account in `SLURM_PARTITION` and `SLURM_ACCOUNT` instead
(chapter 04); they become runtime defaults that a row can override. The
installer refuses a site file that keeps `--partition` or `--account` in
`SLURM_EXTRA_ARGS` next to those keys, and `ugc-wgw resources` warns when the
rendered config still has both.

With that in place, assembly beside variant calling needs no second
`miniwdl.cfg` (chapter 03): one row, `ugc_wgw_hifiasm_assemble` with
`partition` `fat`, sends hifiasm to the large-memory nodes in every project
that uses this install. A partition may allocate whole nodes whatever the
row asks: on the smoke cluster the `fat` partition gave hifiasm 96 cores
for a 48-core row.

## GPU tasks

Two tasks ask for GPUs, both alternatives to CPU DeepVariant in `singleton`
and `upstream`: `deepvariant_call_variants_gpu` (the `call_variants` step
on one GPU, 8 cores, 44 GiB; `make_examples` and `postprocess_variants`
stay on CPUs) and `run_parabricks_deepvariant` (NVIDIA Parabricks doing
all three steps on four GPUs, 48 cores, 192 GiB; needs 16 GB or more per
GPU). The 192 GiB are a floor: Parabricks' host memory grows with the
depth and the streams it opens per GPU, 126 GB at 19–25x and more than
192 GB on deeper samples, where it exits 255 with `cudaErrorMemoryAllocation`
in `stdout.txt` and no SLURM `OUT_OF_MEMORY` state; the worked policy below
gives it 256G. Which of them runs is one project switch, not a stage input:

```bash
ugc-wgw init ... --deepvariant gpu --gpu-type a100          # or: parabricks [--parabricks-gpus 4]
```

The Parabricks GPU count must be even: the task runs `pbrun deepvariant
--run-partition`, and partition mode refuses an odd count ("Cannot run
partition with 3 gpus"), so a 6-GPU node holds one job of 6, one of 4 plus
one of 2, or three of 2; the driver refuses an odd `parabricks_gpus`. The
task's `threads` (48) and `mem_gb` (192) are call-qualified stage inputs
(`upstream.parabricks_deepvariant.run_parabricks_deepvariant.threads`, the
same for `mem_gb`; `ugc-wgw stage-inputs --nested` lists them), so a
project can shape its jobs to share a node without touching the site's
policy. Measured on five 19–22x samples (a 6-GPU L40S node with 64 cores
and a 4-GPU A100 node): a 4-GPU job takes 11.5 minutes on the L40S node
and 16.7 on the A100 node, a 6-GPU job 11.8 minutes (1.5 times the
GPU-hours for nothing: above four GPUs the job waits on its serial phases
and the file system, with 31 of 48 cores busy), a 2-GPU job on 21 threads
26 minutes, and three of those give the 6-GPU node 6.9 samples an hour
against 5.3 with one 4-GPU job at a time. The calls were identical across
4 and 6 GPUs and both GPU models. So four GPUs per job with an empty
`gpu_type`, which lets a project use every GPU node, is the shape to run;
`--parabricks-gpus 2` with `threads` 21 and `mem_gb` 120 is the better use
of a 6-GPU node when the time per sample does not matter. Host memory
grows with the GPU count (81, 126 and 168 GB peak for 2, 4 and 6 GPUs at
this depth) as well as with depth, hence the 256G row for 4-GPU jobs. Keep
`threads` within `TASK_CPU_MAX`: the cap clamps the allocation, not the
command's `--threads`, so 64 threads under a 48-core cap oversubscribe the
job.

`config.json` keeps it as `deepvariant`, `gpu_type` and `parabricks_gpus`.
The driver fills `use_gpu`, `use_parabricks_deepvariant` and Parabricks'
GPU count (a call-qualified input the WDL does not expose otherwise) for
both stages; `stage_inputs` can still override them. The GPU type takes
another road: upstream's `RuntimeAttributes.gpuType` is an input of every
task, so a type passed as a workflow input is part of every task's
call-cache key, and switching a project from the L40S to the A100 nodes
would re-align every sample. The driver therefore hands `gpu_type` to the
`ugc_wgw_resources` plugin through the run's environment
(`MINIWDL__UGC_WGW__GPU_TYPE`, miniwdl's override of `[ugc_wgw] gpu_type`),
and the plugin sets it on every task that asks for GPUs just before
submission. Changing `gpu_type`, or leaving it empty so that a project
uses whichever GPU node is free, costs no cache hits; the workflow's own
`gpuType` input stays unset, and an explicit `stage_inputs` value for it
wins over the configuration. Two things in the install carry the request
to SLURM:

1. **The gres.** miniwdl-slurm turns the task's `gpuCount` and `gpuType`
   into `sbatch --gres gpu:<type>:N`, `gpu:N` when the type is empty, which
   SLURM satisfies with any GPU type in the partition. The type must be one
   of the partition's (`sinfo -o "%P %G"` prints `gpu:a100:4`). Upstream's
   HPC backend fills an unset type with `""`, which would render as
   `gpu::N`; the plugin drops it.
2. **The partition and `--nv`.** GPU jobs need the GPU partition:
   `SLURM_PARTITION_GPU` in the site file (chapter 04) becomes
   `slurm_partition_gpu`, which miniwdl-slurm uses for every task with a
   `gpuCount`; a policy row with a `partition` for the task overrides it
   (the plugin writes the row's value to both keys). Apptainer must bind
   the node's driver into the container: `SINGULARITY_NV=1` appends `--nv`
   to `[singularity] run_options`. Neither is set on a cluster without
   GPUs, which is the default.

`ugc-wgw resources` shows the outcome in the `gpus` column (`a100:1`,
`a100:4`) and the partition, names the flavour in its summary line, and
warns when `--nv` or the GPU partition is missing; `submit` prints the
same line. Under miniwdl-slurm (the backend that reads `gpuCount`) each
GPU task logs a `ugc-wgw gpu request` NOTICE with its gres in `workflow.log`,
and `tests/smoke/run.sh sacct` lists the allocated gres per job. The local
smoke (two consumer GPUs, plain Singularity backend, one run in flight
because every task there sees every GPU) exercises the `gpu` flavour; the
cluster comparison of all three follows.

Measured on the smoke cluster (chr20 data, 2026-09-23): GPU DeepVariant
gives the same calls as the CPU flavour within a few records and saves no
wall time there, because `call_variants` takes minutes on either and
`make_examples` runs on CPUs in both; it pays off only where the
`call_variants` step itself is the bottleneck. Parabricks finishes a sample
2.7 times sooner (its one task replaces the three DeepVariant steps) but
is a different build of the caller: 7 percent fewer small variants, mostly
hom-alt and indels, and a higher Ts/Tv on the same BAM. Treat it as a
flavour to validate against a truth set for your data before production
use, not as a drop-in accelerator.

## The pblab tools

A project that chose pblab's preview tools (chapter 05) runs other tasks
in `singleton`, `upstream` and `assembly`, all from one image of ours
(PacBio's release tarball on upstream's base image):

| Task | When | Default request | What it does |
|---|---|---|---|
| `ugc_wgw_pbalign_align` (`ugc_wgw_pbweave_align` before 0.27.0) | `aligner: pbalign` | 24 cores, 96 GiB | Builds the reference index (17 s and 10 GB for GRCh38), aligns all read files of the sample and sorts, in one task: no chunks, no merge. The sort is in memory up to the request less a margin, then spills to `TMPDIR` (the node's scratch when the site has one). Kinetics and an input's phase tags are removed in a second pass. |
| `ugc_wgw_pbhifiasm_assemble` | `assembler: pbhifiasm` | `hifiasm_threads` (48), `hifiasm_mem_gb` (192) | pbhifiasm in the place of hifiasm, same outputs; about half its threads were busy on chr20 reads. PacBio's figures for a genome: 78 GiB at 60 Gb of reads, 115 GiB at 90 Gb, minutes on 64 cores. A row for `ugc_wgw_hifiasm_assemble` in `resources.tsv` does not match it: give it its own. |
| `ugc_wgw_pbdv_call_gpu` | `deepvariant: pbdv` | 16 cores, 64 GiB, 1 GPU | pbdv with its networks on the GPU; `make_examples` stays on the cores. |
| `ugc_wgw_pbdv_call_cpu` | `deepvariant: pbdv-cpu` | 32 cores, 64 GiB | The same on CPUs alone. |

Their inputs are nested keys like any task's
(`upstream.ugc_wgw_pbalign_align.threads`, `…mem_gb`;
`upstream.ugc_wgw_pbdv_call_gpu.threads`), and policy rows apply by task
name. The GPU task needs what the other GPU tasks need (`--nv`, a GPU
partition; `ugc-wgw resources` warns when they are missing) and takes the
project's `gpu_type`; it used 6.7 GB of GPU memory on an 11 GB card here,
and PacBio's own runs are on an L4 and an RTX PRO 6000.

What is measured so far. PacBio's figures for a 60 Gb HG002 genome:
pbweave 30 s on 64 cores with 61 GB (pbmm2: 15 minutes), pbdv 2 min 45 s
on 16 cores and one L4 with 33 GB (DeepVariant on 64 cores: 23.5 minutes).
On the dev machine, chr20 of HG002 at 48.7x on 24 cores: the index 16 s
and 10 GB, alignment and sort 26 s; pbdv 52 to 128 s with a GPU (an RTX
2080 Ti) and 9 min 52 s without. The whole-genome figures on the
cluster's nodes are still to be measured: start from the defaults and read
`ugc-wgw usage --by task` after the first samples.

What the tools change in the results, on the same chr20 data against GIAB's
v5.0q benchmark: pbdv on a pbmm2 BAM scores as DeepVariant does (SNV F1
0.9985 with the same true and false counts; indel 0.9498 against 0.9499),
and its call set differs from DeepVariant's in 72 of 316,000 records.
pbweave followed by pbdv scores 0.9984 and 0.9502. pbdv's CPU and GPU runs
differ from each other in about 130 records of 400,000, and PacBio notes
last-digit differences between GPU models, so two runs of one sample on
different nodes are not byte-identical, as with Parabricks. Unlike
Parabricks, pbdv is the same model as DeepVariant 1.10.0 and behaves like
it: over four members its PASS calls differ from DeepVariant's in a
handful of records per 94,000 inside the benchmark regions, and every tool
after it (sawfish, TRGT, HiPhase, the methylation pileup) gives the same
result.

pbweave is a new aligner, 99.65% of whose confident placements are
pbmm2's. `tests/smoke/run.sh eval pblab` puts a pblab project beside the
production one member by member (chapter 15, "Evaluation profiles"). On chr20
of the GIAB trio: inside the benchmark regions (58 of the chromosome's 64
Mb) 99.0 to 99.2% of the PASS small variants are the same record and
genotype and the SV sets agree at F1 0.98; TRGT's allele lengths are
identical at 99.1% of the loci; phasing, CpG counts, MethBat's classes and
StarPhase's diplotypes are unchanged or within a percent. In the 6 Mb the
benchmark leaves out (centromere, satellites, segmental duplications) the
two aligners place reads differently: 54% of the small variants there are
shared, and over all SV calls the agreement falls to F1 0.82 to 0.88.
pbweave followed by DeepVariant gives the same picture to a few records,
so the difference is the aligner's alone. Nothing scores those regions, so
neither aligner is shown wrong; but a cohort's calls there will differ by
aligner, which is one more reason not
to mix the two in one cohort and the thing to look at when production
genomes are compared.

Those figures are pbweave's, from pblab 20261021. pbalign, the same
aligner in release 20261126b, was put through the same comparison
(0.27.0) and gives the same picture: against GIAB an SNV F1 of 0.9984
and an indel F1 of 0.9502 with pbdv; inside the benchmark regions 99.0
to 99.2% of the small variants shared and the SV sets at F1 0.98; 52 to
55% shared in the chr20 regions the benchmark leaves out; TRGT allele
lengths identical at 99.0 to 99.2% of the loci. On the dev machine
`ugc_wgw_pbalign_align` took 100 s per chr20 sample (pbmm2: 14 minutes)
and `ugc_wgw_pbdv_call_gpu` 112 s on an RTX 2080 Ti.

Release 20261201b (0.29.0), with the tie fix in pbalign, gives the same
picture once more, to the last digit of the scores: SNV F1 0.9984, indel
F1 0.9502, SV F1 after refine 0.9261; 99.0 to 99.2% of the small
variants shared inside the benchmark regions, 52 to 55% outside them on
chr20, SV sets at F1 0.98 inside, TRGT allele lengths identical at 99.0
to 99.2% of the loci. The fix concerns reads that fit two places
exactly equally, which are rare on GRCh38; the reads the two aligners
place differently are the ones without a confident place under either.

Release 20261204 changes no record: on the chr20 reads of HG003 every
primary alignment on GRCh38 has the contig, position and mapping
quality 20261201b gave it, and so does every record on the sample's own
assembly. pbalign is a little faster (8.5 s against 9.8 s for those
reads on the assembly), and the assembly's read alignment loses its two
tag passes (chapter 15). Release 20261210 (in 1.1.0) changes nothing
here either: the same scores against GIAB, the same shares against
production, the assembly's read alignment in 16 s per chr20 sample.
The two tasks took 29 s and 40 s per chr20 sample this time.

## A worked policy

`examples/resources.tsv` is a policy for one real cluster: 48-core, 384000
MB nodes on a shared partition, 96-core large-memory nodes of 2 and 4 TB on
the `fat` partition (14-day limit) and two GPU nodes, written after ten
20–25x samples had run with the defaults (`sacct` peaks and elapsed times
per task). What it does and why:

- **Cores that tile the node.** Upstream's pbmm2 and pbsamoa tasks ask for
  32 cores; on a 48-core node that leaves 16 idle unless small jobs
  backfill them. Two 24-core jobs fill the node. The command keeps its 32
  threads (`ugc-wgw resources` warns, deliberately here), a mild
  oversubscription that costs less than a third of every alignment node.
  A project that wants the command to follow sets the task's own input
  instead, `"singleton": {"upstream.pbmm2.pbmm2_align_wgs.threads": 24}`
  under `stage_inputs` (chapter 05): it sizes both and needs no row.
  DeepVariant's `call_variants` takes the whole node through the cap.
- **Memory near the observed peak.** HiPhase peaked at 5 GB against 96;
  minimap2 at 32 against 128. Rows at 32 and 64 GB let the scheduler pack
  them. `sawfish discover` needs about 4 GB since sawfish 2.3 (it peaked
  at 46 to 68 GB with 2.2.1, when its request was 128 GB); upstream's own
  default since v4.1.0 is 32 threads and 32 GB, and a row at 16 threads
  and 16 GB lets three run on a 48-core node. `pbsamoa_merge` goes the
  other way: 59 of 64 GB at 20x on the 864-member cohort, so 64 GB at
  least (upstream's input `pbsamoa_merge_mem_gb` defaults to 32; the
  policy row decides here).
- **Time limits that let backfill work.** The site default is three days
  for every job. SLURM's backfill scheduler fills gaps with jobs whose
  limit fits, so a two-minute task declared as three days waits behind
  everything; the ten-sample round spent an hour per alignment chunk in
  the queue for two minutes of work. The rows set limits at about three
  times the observed maximum; the catch-all `*` row (first, so that named
  rows override it) gives every small task two hours.
- **Assembly on standard nodes.** hifiasm asked 48 cores and 288 GB then (192 since 1.0.0), a whole
  standard node, and peaked at 81 GB; the `fat` partition is for outliers.
- **Assembly calling and the pangenome.** Time rows only, from the chr20
  smoke on the cluster (PAV 29 minutes, dipcall 5, the genome-wide split 57
  and the chr20 graph 58 at eight haplotypes): 6 hours for Flagger's
  alignment and PAV, 4 for dipcall, a day for the two Cactus tasks. Their
  memory stays as declared until the pilots ("The pangenome's sizes").

Adjust the limits to your queue and coverage; after the first cohort,
`sacct` on the manifests' job ids (below) says whether they hold.

## Checking what will be asked

The summary line of `ugc-wgw resources` ends with `scratch=TMPDIR` or
`scratch=off`: whether tasks get the node's local disk for their
temporaries (chapter 04, "Node-local scratch"). With it off, pbmm2's sort
spill files, GLnexus's database and every other temporary are written to
the shared file system next to the outputs.

```bash
ugc-wgw resources                      # every task: declared, caps, rows, result
ugc-wgw resources --changed            # only the tasks a cap or a row changes
ugc-wgw resources --stage assembly     # one stage
ugc-wgw resources --json
```

```
# resources: cpu_max=48 memory_max=375G policy=/proj/ugc/resources.tsv (2 rows) deepvariant=cpu
task                           stages              declared    cpu         memory  time                 partition     ...
deepvariant_call_variants_cpu  singleton,upstream  64 / 28G    48 (clamp)  28G     3-00:00:00           core
ugc_wgw_hifiasm_assemble           assembly            48 / 192G   48          192G    2-00:00:00 (policy)  fat (policy)
```

`(clamp)` marks a site cap, `(policy)` a row; the `rules` column names the
rows that applied. The same summary line is printed by `submit --dry-run`
and logged when `submit` starts. `ugc-wgw resources` also warns about rows that
match no task (a typo), a policy file the config names but that does not
exist, and an install whose engine has no `ugc_wgw_resources` plugin.

After a run, the evidence is in three places: the task's
`slurm_singularity.log.txt` has the `sbatch` line; `workflow.log` has one
NOTICE per changed task (`ugc-wgw resource policy applied` with
`cpu 64→48, partition -→fat`) and one WARNING per capped task; `ugc-wgw report`
tabulates both under "Resource adjustments", and `run_manifest.json`
records the policy file's path and sha256 (`resource_policy`). On the HPC,
`ugc-wgw usage --by task` shows the allocated cores and peak memory per
task against what was asked, from the accounting the driver reads with
`sacct` when each run finishes (chapter 07).

Two details worth knowing. A run whose every task comes from the call cache
never starts the plugin, and miniwdl then prints a harmless
"unused configuration" warning for `[ugc_wgw] resources`. Running `miniwdl run`
by hand applies the caps and the policy only with `--cfg` pointing at the
rendered `miniwdl.cfg`.

## Learned requests

A task that ran out of wall time or memory is retried with its limit
multiplied, inside the run (chapter 06, "Resource escalation"), and what
it finished with
is remembered in the project's `.ugc-wgw/learned_resources.json`: every
later run of the project starts that task at the learned value, applied by
the plugin after the policy rows (never below them), so a request found on
the first sample is not found again on the other 799. `ugc-wgw resources`
marks such values `(learned)` and

```bash
ugc-wgw resources --learned
```

prints them as rows for `<prefix>/resources.tsv`, where they apply to
every project of the install; paste the rows you want to keep. The learned
store is per project and never lowers a request; memory learned at the site
cap says that a row with a larger partition is needed, which no escalation
can supply.

Two things keep the store honest. A raised wall time is remembered only
when the try that finished took at least three quarters of the limit it
replaced: a task that hung and was killed at its limit finishes in
minutes the second time, and its doubled limit would only make the next
such task wait twice as long (the event `resources.not_learned` records
what was left out; a raised memory is always remembered). And a value
that should not be there is removed with

```bash
ugc-wgw resources --forget <task>
```

(repeatable; the task starts at its policy value again), not while a
`submit` of the project is running: the loop writes the same file.

## Finding the right numbers

The inventory gives the declared values; the cluster gives the truth.
`ugc-wgw usage --by task` lists, per task, the jobs, the elapsed and queue
times, the core-hours, the CPU-hours actually used and the peak memory
against the request (`mem use %`), from the accounting the driver keeps
per attempt (chapter 07); `tests/smoke/run.sh sacct` dumps the raw rows,
and so does `sacct` on the job ids a manifest records:

```bash
sacct -j <id> --format JobID,AllocCPUS,ReqMem,MaxRSS,Elapsed,Timelimit
```

A task whose peak memory sits far below its request can take a smaller
row, which lets more jobs run at once; one that ends near its limit needs a
larger one. The worked policy above was written that way from the first
ten samples; proposing rows from the accounting automatically stays a
manual step.

## Measured sizes

What the tasks actually used, on the smoke data and on the cluster, and
the comparisons behind each tool choice are in chapter 15: the cohort
VCF's concatenation and split, the pangenome's tasks, the tandem-repeat
and methylation stages, pblab's tools on production genomes, and the
evaluations (`run.sh eval`, `validate`). Use them to set a policy row or
to judge whether a request fits your nodes.
