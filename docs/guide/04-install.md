# Install

A bundle is one tarball made on the dev machine with `scripts/make-bundle.sh`.
It contains the code (with the vendored upstream), every container image as a
Singularity Image File, the workflow engine as wheels for one Python version,
and a manifest with the checksum of every file. Installing it on the HPC needs
no network. The reference data travels inside the bundle too, as PacBio's
reference data container: the installer copies it out once into a directory
shared by all versions.

## What arrives

| File | Purpose |
|---|---|
| `ugc-pacbio-wgw-<v>.tar` | The full bundle: code, every container image as a SIF (32 in 0.13.1, the reference data container among them), the engine's wheels. About 27 GB. The first install of a prefix needs one. |
| `ugc-pacbio-wgw-<v>-delta.tar` | A delta bundle: the same code and wheels, but only the SIFs that changed since the bundle it was built against (`base` in its manifest). About 10 MB when no image changed. It installs only on a prefix whose SIF store already holds the other images (section "The SIF store"). |
| `ugc-pacbio-wgw-<v>[-delta].tar.sha256` | Checksum of the tar; the installer verifies it when present. |
| `ugc-pacbio-wgw-<v>[-delta].manifest.json` | The tar's `manifest.json`, loose: what the bundle requires and what it ships; the next delta is built against it. |
| `install-bundle.sh` | The installer, shipped loose so it can run before anything is unpacked. It is also inside the tar. Use the one shipped with the bundle: an older installer refuses a delta bundle. |

## Prerequisites on the HPC

- `bash`, `tar`, `coreutils`, and a `python3` whose major.minor version equals
  the bundle's `python_version` (the installer prints both and refuses a
  mismatch; the dev machine then rebuilds with `--python-version X.Y`).
- `apptainer` on `PATH` on the submit host and the compute nodes; the
  installer runs it once to copy the reference data out of its container.
- A writable `<prefix>` on a filesystem that compute nodes can read.
- SLURM: a partition and account for the tasks. Jobs may submit jobs, since
  the driver and miniwdl run on a login node or in a job of their own.
- Optional, recommended: a node-local disk on the compute nodes with a
  per-job directory named by a job variable (`TMPDIR`, `SNIC_TMP`). With
  `TASK_SCRATCH_ENV` naming it, every task's temporaries leave the shared
  file system (section "Node-local scratch" below).

## Deployment picture

```mermaid
flowchart LR
  subgraph dev["dev machine, internet"]
    build["scripts/make-bundle.sh"]
    reg["registry and quay.io"]
    reg --> build
  end
  subgraph share["transfer share"]
    tar["bundle tar (code, wheels, the SIFs the site lacks), .sha256, manifest.json, install-bundle.sh"]
  end
  subgraph hpc["HPC, no network"]
    subgraph login["login node or workflow job"]
      inst["install-bundle.sh"]
      prefix["prefix/versions/v, prefix/sif (one copy of each image), prefix/current, prefix/call_cache, prefix/references"]
      drv["ugc-wgw submit"]
      mw["miniwdl run, one per subject and stage"]
    end
    subgraph nodes["compute nodes"]
      job["sbatch --wait per task, apptainer exec on a SIF from prefix/versions/v/sif (hardlinks into prefix/sif)"]
    end
    res["results/samples/id/v/stage/attempt-N"]
  end
  build --> tar --> inst --> prefix
  prefix --> drv --> mw --> job --> res
  classDef default fill:none,stroke:#8a8f95
  classDef box fill:#1f7a70,fill-opacity:0.10,stroke:#1f7a70,stroke-opacity:0.45
  class dev,share,hpc,login,nodes box
```

Text version:

```
dev machine (internet)      transfer share                 HPC (no network)
make-bundle.sh ───────────► bundle tar + .sha256 ─────────► install-bundle.sh
  pulls images to SIFs      + manifest.json                   ├─► <prefix>/versions/<v>/ (sif/ = hardlinks)
  (reference data container install-bundle.sh                 ├─► <prefix>/sif/ (one copy of each image)
   among them; a delta      (a delta tar ships only           └─► <prefix>/references/
   ships only what changed)  the SIFs the site lacks)             (copied out of the SIF once)
  downloads wheels
                                                            ugc-wgw submit (login node / job)
                                                              └─► miniwdl run ×N
                                                                    └─► sbatch --wait per task
                                                                          apptainer exec <sif>
                                                            <results>/samples/<id>/<v>/<stage>/
```

## Step by step

### 1. Decide where the references live

The installer's `--references` directory (default `<prefix>/references`) is
shared by all versions and must be readable from the compute nodes. On the
first install it copies the build's tree and its `manifest.json` out of the
reference data container's SIF (3.2 GB, a few minutes):

```
<references>/hifi-wdl-resources-v4.0.0-GRCh38_GIABv3/
├── GRCh38_GIABv3/      the fasta and its index, trgt/, sawfish/, methbat/
└── manifest.json       the container's own list of those files and three scalars
```

then verifies every file's md5 against `references.lock` and renders the
reference map. A later install finds the tree, verifies it and reuses it. The
installer also copies the files of the lock's other entries from
`<prefix>/versions/<v>/code/references/` when the directory is writable, and
warns otherwise: `scatter_regions.GRCh38_GIABv3.tsv` into
`<references>/ugc-wgw-extras-0.3.0/`, the assembly stages' contig lists
and PAR BED into `<references>/ugc-wgw-asm-0.1.0/`, somalier's sites and
labels into `<references>/ugc-wgw-qc-0.1.0/`, and the methylation layer's
files into `<references>/ugc-wgw-methyl-0.1.0/`: MethBat's imprinting
regions (`methbat_report_regions_tsv`), the CpG-island gene map
(`methbat_map`, generated from GENCODE 50 by `scripts/make-methbat-map.py`)
and the nanomix 39Bisulfite cell-type atlas (`methbat_atlas_tsv`); the
tandem-repeat stage's tables into `<references>/ugc-wgw-tr-0.2.0/`: the
73 named disease loci with STRchive's thresholds (`tr_disease_loci_tsv`;
STRchive v2.4.4, CC BY 4.0, generated by `scripts/make-strchive-map.py`)
and the ordinary catalog loci overlapping them (`tr_named_overlaps_tsv`).
The gene list of the summary pages' gene table goes to
`<references>/ugc-wgw-genes-0.1.0/` (`medical_genes_bed`; GIAB's 273
challenging medically relevant genes, a work of NIST; no workflow reads
it, `ugc-wgw summary` does).
The smoke test's truth data goes to `<references>/ugc-wgw-truth-0.1.0/`: the
chr20 slices of GIAB's HG002 v5.0q benchmark (3 MB; no workflow reads
them, `tests/smoke/run.sh validate` does).

In those directories it builds the derived reference files once, each with
the image and the exact command the lock names, verified against the lock's
md5 (the builds are deterministic). The reference's pbmm2 index (pbmm2
image; about a minute, 8 threads and 12 GB of memory on the login node,
5.8 GB on disk) is what every alignment reads through the map's
`pbmm2_index` key, where upstream's workflow would build the same file once
per input BAM. The decoy-free assembly reference
`human_GRCh38_GIABv3_asm.fasta` and its index (`pb_wdl_base` image,
`samtools faidx -r`, seconds) are the map's `asm_fasta` and
`asm_fasta_index`, read by `assembly_call` and `cohort_pangenome`. A later
install finds and verifies them. If the login node refuses a 12 GB process,
the installer's message gives the command to run in a job; run the installer
again afterwards. A bundle built without those images (`--images data`)
leaves the files to you and says how.
The archival form of the same data is PacBio's Zenodo tar named in
`references.lock`; extracting it under `<references>/` gives the same tree
and is only needed when a bundle was built without images.

One file system for the prefix, the references, the call cache and the
results is the simplest arrangement. miniwdl builds every run's `out/` with
hardlinks (so that the work directories of successful runs can be deleted),
and a hardlink cannot cross file systems. Two outputs can point across:
the cached output of an earlier run whose results live on another file
system, and an input file a workflow returns unchanged (none of the current
workflows does). The bundle's venv therefore carries a fallback
(`ugc_wgw_miniwdl.pth`, from the plugin's `crossdev` module): a hardlink
that fails with `Invalid cross-device link` becomes a symlink, logged as a
WARNING `ugc-wgw cross-device output` in the run's stderr and workflow
log. Such a result then points into the other tree, which must stay in
place. The installer warns when the prefix, the references directory or
the call cache directory are on different file systems, and `ugc-wgw init`
warns when a project's results are not on the install's file system
(chapter 05). For a project that must live elsewhere, a copy of
`miniwdl.cfg` with `[call_cache] get = false` recomputes instead of
linking across.

### 2. Write a site file

`KEY=VALUE` lines, no shell expansion; every key is optional. A copy to start
from is in `examples/site.cfg`; the reference is
`backends/hpc/site.cfg.example`.

| Key | Default | Becomes |
|---|---|---|
| `SLURM_PARTITION` | empty | `[task_runtime] defaults.slurm_partition`: `--partition` of every task job; a policy row can move single tasks elsewhere (chapter 12). |
| `SLURM_ACCOUNT` | empty | `[task_runtime] defaults.slurm_account`: `--account` of every task job. |
| `SLURM_EXTRA_ARGS` | empty | `[slurm] extra_args`: appended to every `sbatch` after the per-task arguments: qos, reservation, mail. Never the partition or account: `sbatch` keeps the last `--partition` it sees, which would defeat per-task rows, and the installer refuses that combination. |
| `SLURM_PARTITION_GPU` | empty | `[task_runtime] defaults.slurm_partition_gpu`: the partition of every task that asks for GPUs (miniwdl-slurm uses it instead of `slurm_partition` for those); needed when a project sets `deepvariant` to `gpu` or `parabricks` (chapter 12). |
| `SLURM_ACCOUNT_GPU` | empty | `[task_runtime] defaults.slurm_account_gpu`: same for the account, only when the GPU partition is billed differently. |
| `SINGULARITY_NV` | `0` | `1` appends `--nv` to `[singularity] run_options`, which binds the node's NVIDIA driver into every container; without it a GPU task finds no device. Harmless on nodes without a driver (Apptainer warns). |
| `TASK_CPU_MAX` | `0` | `[task_runtime] cpu_max`: no task asks for more cores than this; `0` = no cap. Set the node's core count (chapter 12). |
| `TASK_MEMORY_MAX` | `0` | `[task_runtime] memory_max`: same for memory, with a binary unit (`375G` = a 384000 MB node); `0` = no cap. |
| `TASK_RESOURCES` | `<prefix>/resources.tsv` | `[ugc_wgw] resources`: the per-task resource policy (chapter 12). Created from `backends/hpc/resources.tsv.example` when absent, validated when present; `examples/resources.tsv` is a worked policy for 48-core nodes. |
| `TASK_CONCURRENCY` | `50` | `[scheduler] task_concurrency`: SLURM jobs one miniwdl process keeps in flight. Total pressure is this times the driver's `--max-inflight`. |
| `TASK_TIME_MINUTES` | `4320` | `[task_runtime] defaults.time_minutes`: wall time for tasks that set none (all upstream tasks); three days. A policy row can set it per task. |
| `CALL_CACHE_DIR` | `<prefix>/call_cache` | `[call_cache] dir`, shared by all versions. Keep it on fast shared storage. |
| `TASK_SCRATCH_ENV` | empty | `[ugc_wgw] scratch_env`: the job environment variable naming the per-job directory on the node's local disk (`TMPDIR`, `SNIC_TMP`). Every task's container gets it bound at `/mnt/scratch` with `TMPDIR` pointing there (section "Node-local scratch"). Empty = temporaries stay in the work directory. |

### Node-local scratch

Every task runs in an Apptainer container whose working directory, and
whose `/tmp`, are directories under the task's run directory, on the
shared file system. `--containall` clears the environment, so a tool
inside the container does not see the job's `TMPDIR`; everything it writes
lands on the shared file system, including temporaries that never leave
the task: pbmm2's sort spill files (as large as the aligned BAM, 21 of
them at the default 4 GB sort memory), GLnexus's database, bcftools' sort
chunks. At twenty samples in flight that is a large share of the traffic a
campaign puts on the file system, and all of it is avoidable.

When the compute nodes have a local disk with a per-job directory that the
scheduler creates and removes (SLURM's `TmpDisk`; the variable is usually
`TMPDIR` or `SNIC_TMP`; check in a job with `echo $TMPDIR; df -h $TMPDIR`),
set `TASK_SCRATCH_ENV` to the variable's name. The rendered `miniwdl.cfg`
then selects the `ugc_slurm_singularity` backend of our plugin: on the
node, just before the container starts, the job's directory is bound at
`/mnt/scratch` and `TMPDIR=/mnt/scratch` is set inside the container, so
every tool that honours `TMPDIR` writes its temporaries to the local disk.
Nothing else changes: inputs are still read from and outputs still written
to the shared file system, the task's `stderr.txt`, `stdout.txt` and
`command` stay where they are, and a job whose variable is unset, or names
a directory that is not writable or is tmpfs (memory), runs as before.

One stage needs the scratch rather than merely benefiting from it when the
shared file system is Ceph: `cohort_pangenome`'s Cactus tasks run Toil,
which refuses to keep its lock files on Ceph and stops with "file locks are
known to break ceph filesystems". With `TASK_SCRATCH_ENV` set, Toil's work
directory, job stores and lock files go to the node's disk; without it they
stay in the task directory, which then has to be a local file system.
The decision is recorded as one line in the job's `slurm-<jobid>.out` in
the task directory:

```
[ugc-wgw] scratch: /scratch/14423300 -> /mnt/scratch (TMPDIR)
```

`ugc-wgw resources` shows `scratch=TMPDIR` or `scratch=off` in its summary
line. What the data flowing between tasks costs the file system, and which
tasks would need more than this, is in chapter 12.

### 3. Verify without installing

```bash
./install-bundle.sh --bundle ugc-pacbio-wgw-0.11.0.tar --prefix /proj/ugc --verify-only
```

This checks the tar's `.sha256`, unpacks into `<prefix>/.staging-<pid>/`,
verifies the size and sha256 of every file against `manifest.json` (an
unlisted file is an error), checks the Python version, builds a throwaway
virtual environment from the wheels, runs `miniwdl check --strict` on every
entrypoint, checks that the `ugc_wgw_resources` task plugin is registered in
that environment, prints the engine and plugin versions, says whether the
reference data container is in the bundle, and removes the staging
directory. For a delta bundle it also reports the images the bundle needs
but does not ship, as a line `images: 32 required; 0 shipped; 32 in the SIF
store /proj/ugc/sif (sha256 verified); 0 missing` (or `adoptable from the
installed versions` on a prefix from before the store existed, which costs
one read of every SIF); a missing image fails the verification, naming the
SIF, because a delta can only be installed where its base was. It ends with
`verify-only passed for ugc-pacbio-wgw-0.11.0`.

### 4. Install and activate

```bash
./install-bundle.sh --bundle ugc-pacbio-wgw-0.11.0.tar --prefix /proj/ugc \
    --references /proj/ugc/references --site site.cfg --activate
```

The site file is kept as `<prefix>/site.cfg`. A later install (a delta
for the next version) reads it when `--site` is not given and says so;
give `--site` again to change a value. A prefix that was installed with a
partition or an account before the file was kept refuses an install
without `--site`, rather than render a configuration without them.

The installer refuses to overwrite an existing `<prefix>/versions/<v>` unless
`--force` is given. `--activate` repoints `<prefix>/current`; without it the
version is installed but not current. Before anything is placed, the
installer settles the images (step 1b): every SIF the bundle ships is linked
into the store `<prefix>/sif/`, and every one it requires but does not ship
is linked from the store, or adopted into it from an installed version's
`sif/` (or a `--sif-source DIR`) after its sha256 was verified; an image
that is nowhere stops the install before `versions/<v>` exists. The last
lines of the output are the paths the driver needs and the `ugc-wgw init`
line to copy:

```
install_dir=/proj/ugc/versions/0.11.0
code=/proj/ugc/versions/0.11.0/code
miniwdl=/proj/ugc/versions/0.11.0/venv/bin/miniwdl
cfg=/proj/ugc/versions/0.11.0/miniwdl.cfg
sif_cache=/proj/ugc/versions/0.11.0/sif
sif_store=/proj/ugc/sif
references=/proj/ugc/references/hifi-wdl-resources-v4.0.0-GRCh38_GIABv3
ref_map=/proj/ugc/versions/0.11.0/references/ugc_wgw_ref_map.GRCh38_GIABv3.tsv
inputs_templates=/proj/ugc/versions/0.11.0/inputs
ugc_wgw=/proj/ugc/versions/0.11.0/code/bin/ugc-wgw
resources=/proj/ugc/resources.tsv
profiles=/proj/ugc/profiles
plugin=ugc-wgw-miniwdl 0.5.0
# next: /proj/ugc/versions/0.11.0/code/bin/ugc-wgw init <project_dir> --install /proj/ugc/versions/0.11.0 --ref-map ... [--profile cpu|parabricks|assembly]
```

The rendered map is checked against the container's `manifest.json`; a
mismatch or a missing file is an error. If the bundle carries no reference
data container and the tree is absent, the installer warns and renders the
map anyway; then extract the archival tar under `--references` and install
again with `--force`.

## The prefix after installation

```
<prefix>/
├── sif/                      the SIF store: one <sha256>.sif per distinct image content, shared by every
│                             version (INDEX.tsv lists what was added when and by which version)
├── versions/<v>/
│   ├── code/                 the repository at the tagged commit (workflows/, vendor/, bin/, docs/)
│   ├── sif/                  one .sif per container image this version uses, named by miniwdl's rule:
│                             a hardlink into <prefix>/sif (a relative symlink where hardlinks are refused)
│   ├── wheels/               miniwdl, miniwdl-slurm, their dependencies, pip, the ugc-wgw-miniwdl plugin
│   ├── venv/                 python3 -m venv with the wheels installed; venv/bin/miniwdl
│   ├── miniwdl.cfg           rendered from backends/hpc/miniwdl.cfg.template and the site file
│   ├── engine/, bin/ugc-wdl  the optional second engine as shipped (one static binary, its licence and
│                             notices) and where it is installed
│   ├── ugc-wdl.cfg           its configuration, rendered from backends/hpc/ugc-wdl.cfg.template
│   ├── references/           the rendered reference map for this version (ugc_wgw_ref_map.<build>.tsv)
│   ├── inputs/               rendered inputs templates, one per stage (for running a stage by hand)
│   ├── manifest.json         what the bundle contained, with checksums and image digests
│   └── install-bundle.sh
├── current -> versions/<v>   set by --activate only
├── resources.tsv             the site resource policy (chapter 12); created once, never overwritten
├── profiles/                 site profiles for `ugc-wgw init --profile` (chapter 05); installed once, never overwritten
├── call_cache/               miniwdl call cache shared by all versions
└── references/               hifi-wdl-resources-v4.0.0-GRCh38_GIABv3/, ugc-wgw-extras-0.3.0/ (scatter regions, pbmm2 index),
                              ugc-wgw-asm-0.1.0/ (the assembly stages' contig lists, PAR BED and decoy-free fasta)
```

Several versions coexist under `versions/`; a project's `config.json` records
the resolved version directory it was initialised against, so activating a
newer version does not move running projects (chapter 10).

## The rendered `miniwdl.cfg`

The driver passes `<prefix>/versions/<v>/miniwdl.cfg` to every run. These are
the settings an operator may need to know or change; edit the file in place
and the next run picks it up.

| Section and key | Value | Why |
|---|---|---|
| `[scheduler] container_backend` | `slurm_singularity` | Tasks become SLURM jobs running Apptainer. |
| `[scheduler] task_concurrency` | site value, default 50 | Jobs in flight per miniwdl process. |
| `[scheduler] fail_fast` | `false` | A failed task does not cancel the run's other tasks; the retry is then cheap through the call cache. |
| `[file_io] allow_any_input` | `true` | Required: the reference map names files that are not declared inputs. |
| `[file_io] copy_input_files` | `false` | Never copies the uBAMs. |
| `[file_io] output_hardlinks`, `delete_work` | `true`, `success` | Work directories of successful runs are reclaimed; failed runs keep theirs for diagnosis. A hardlink that would cross file systems becomes a symlink (section 1). |
| `[call_cache] dir` | site value | Shared across versions. |
| `[singularity] exe` | `["apptainer"]` | |
| `[singularity] image_cache` | `<prefix>/versions/<v>/sif` | Every image must already be here; miniwdl never pulls. The files are hardlinks into the store `<prefix>/sif`, so a version costs no image space of its own. |
| `[singularity] run_options` | `--containall --no-mount hostfs --env APPTAINER_BIND= --env SINGULARITY_BIND=`, plus `--nv` with `SINGULARITY_NV=1` | `--nv` is what lets the GPU DeepVariant and Parabricks tasks see a device (chapter 12). The two `--env` empty the bind list Apptainer exports into every container: miniwdl binds every input file, and past about 500 files that one string exceeds the kernel's 128 KB limit per environment string, so the container's `/bin/sh` cannot start ("argument list too long"). Nothing of ours reads the variables; `ugc-wgw resources` warns when they are missing. |
| `[scheduler] container_backend` | `ugc_slurm_singularity` | miniwdl-slurm's `slurm_singularity` plus the node-local scratch below; identical to it when `scratch_env` is empty. |
| `[ugc_wgw] scratch_env`, `scratch_mount` | `TASK_SCRATCH_ENV`, `/mnt/scratch` | The job variable naming the node's per-job scratch directory and where it is bound inside the containers. |
| `[ugc_wgw] gpu_type` | empty | The gres type of GPU tasks; the driver overrides it per run with the project's `gpu_type` (chapter 12), so it matters only for runs started by hand. |
| `[slurm] extra_args` | site value | Qos, reservation and the like; never the partition (chapter 12). |
| `[task_runtime] command_shell` | `/bin/bash` | Upstream commands use bash arrays. |
| `[task_runtime] cpu_max`, `memory_max` | site values, default `0` | Caps on any task's request; miniwdl rounds larger requests down and logs it (chapter 12). Memory is rendered in bytes. |
| `[task_runtime] defaults` | one JSON line: `docker ubuntu:20.04`, `maxRetries 1`, `time_minutes`, `slurm_partition`, `slurm_account`, `slurm_partition_gpu`, `slurm_account_gpu` (site values) | Wall time, partition and account for every task that sets none; the `_gpu` pair applies to tasks that ask for GPUs. The `docker` entry is miniwdl's own default and must stay: miniwdl reads it before every pull. Keep the dict on one line. |
| `[ugc_wgw] resource_retry_factor`, `resource_retry_max` | `2`, `2` | What a task killed for wall time or memory is retried with inside a run (chapter 06, "Resource escalation"); the driver overrides both per run with the project's values, so they matter only for runs started by hand. |
| `[ugc_wgw] resources` | site value | The per-task resource policy applied by the `ugc_wgw_resources` plugin (chapter 12). |

How a SIF is named: `docker://` plus the image reference with every `/` and
`:` replaced by `_`, plus `.sif`. `quay.io/pacbio/glnexus@sha256:ce6f...`
becomes `docker___quay.io_pacbio_glnexus@sha256_ce6f....sif`. The container
registry names written into the rendered inputs must therefore match the
names the images were cached under; the installer takes them from the bundle.

## The second engine: ugc-wdl (optional)

Since 1.6.0 a bundle also ships [ugc-wdl](https://github.com/iggyB/ugc-wdl),
a WDL runner in one static binary that takes miniwdl's command line,
configuration and run directories. A project uses it when it asks for
it; miniwdl stays the default, and nothing changes for a project that
does not ask.

```bash
ugc-wgw init <project> --install <prefix>/current --ref-map <map> --engine ugc-wdl     # a new project
ugc-wgw --project <project> upgrade --install <prefix>/current --engine ugc-wdl        # one that has run
ugc-wgw --project <project> upgrade --install <prefix>/current --engine miniwdl        # and back
```

**Changing engine computes nothing again.** For these workflows the
two engines give every task the same call-cache key and read each
other's entries, and `ugc-wdl.cfg` names the same cache directory. A
stage that ran under one engine replays under the other.

What differs, all of it in `<prefix>/versions/<v>/ugc-wdl.cfg`:

| | miniwdl | ugc-wdl |
|---|---|---|
| engine | a Python environment (`venv/`), wheels for the cluster's Python | one file, `bin/ugc-wdl` |
| SLURM | miniwdl-slurm: an `sbatch --wait` per job | built in: `sbatch`, and one `squeue` poller for all jobs of a run |
| `[scheduler] container_backend` | `ugc_slurm_singularity` | `slurm_singularity` |
| node-local scratch | `[ugc_wgw] scratch_env`, by our plugin | `[slurm] scratch_env`, built in |
| the resource policy (chapter 12) | the `ugc_wgw_resources` plugin | `[task_runtime] hook`: `bin/ugc-wgw-task-hook`, the same rules and the same log lines |
| a try killed for wall time or memory | tried again in the run with more (the plugin) | the same rules, applied by the hook before each retry (`hook_retries = true`; ugc-wdl from 0.3.2) |
| runs that start together and share a step | one run goes first (chapter 06, "One sample goes first") | the engine sees to it: a run claims a call before computing it and the others wait for the result (`[call_cache] claim = true`; from 0.3.2), so no run is held back by the driver |
| outputs across file systems | symlinked (our plugin) | symlinked (built in) |
| a failed job's end state | found in `slurm-<id>.out` | in the error document (`slurm_state`), which the driver reads first |

Not available under ugc-wdl: `ugc-wgw stage-inputs --nested`, which
lists call inputs with miniwdl's own library.

It is new: the comparison with miniwdl on these workflows (checks,
cache keys, a replay of every stage, failures) found the two alike,
and the SLURM side has not yet run on a cluster under this project.
Try it on a project of its own before a campaign.

## The SIF store

`<prefix>/sif/` holds one copy of each image for every version installed
in the prefix, named by its content: `<sha256>.sif`. A version's
`versions/<v>/sif/<miniwdl name>.sif` is a hardlink to that copy, so the
same image installed in seven versions takes the space of one, and an image
that a tag re-pushed with different content (the DeepVariant and Parabricks
tags) keeps both contents apart. `INDEX.tsv` in the store records what was
added when and by which install; the directory and each version's
`manifest.json` are the truth, the index is for reading.

That is what makes delta bundles possible. A release whose images did not
change ships about 10 MB (`ugc-pacbio-wgw-<v>-delta.tar`); the installer
links every required image from the store and refuses, before placing
anything, a delta whose images are not all on the site. A prefix installed
before the store existed is adopted at the first install with the new
installer: for every image the bundle does not ship, the installer looks
for a SIF of that name under `current`'s `sif/`, the other
`versions/*/sif/` (newest first) and any `--sif-source DIR`, hashes it, and
links a match into the store (copying it when the directory is on another
file system). The old version is untouched; the pass reads every SIF once
(26.85 GB in 74 s on the production login node, November 2026) and prints
how long it took.

Disk: a version from a delta costs its code, wheels and venv (about 100 MB)
plus the images that changed. Removing `versions/<old>/` frees what no
other version links; the store keeps an image until the last version using
it is gone, after which `find <prefix>/sif -maxdepth 1 -name '*.sif'
-links 1` lists the unreferenced copies, safe to delete. Older versions
that still carry their own copies are deduplicated by
`install-bundle.sh --prefix <prefix> --dedupe-sif` (no `--bundle`): every
`versions/*/sif/*.sif` with no other link is hashed and replaced by a
hardlink into the store, or adopted; it prints the bytes freed (a prefix
holding four pre-store releases gave back 94 GB from 109 copies). Deleting
the store itself is safe when every version holds hardlinks (the next
install re-adopts what it needs) and breaks every version that holds
symlinks, which the installer warned about.
