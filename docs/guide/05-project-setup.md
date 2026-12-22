# Project setup

A project is a directory with a `.ugc-wgw/` subdirectory: the configuration, the
state database and the driver's logs. Results go under the project directory
too unless `--results` points elsewhere. One project per campaign is the
intended shape; a project belongs to one installed version until you decide
otherwise (chapter 10).

## `ugc-wgw init`

```bash
ugc-wgw init /proj/ugc/projects/cohort2026 --install /proj/ugc/current \
    --ref-map /proj/ugc/current/references/ugc_wgw_ref_map.GRCh38_GIABv3.tsv \
    --results /proj/ugc/results/cohort2026
```

The installer prints this line with the right paths at the end of an install.
`--install` may be `<prefix>/current` or `<prefix>/versions/<v>`; the driver
resolves the symlink and stores the versioned paths, so the project stays on
that version even after another one is activated.

Add `--profile NAME` to start from a site profile instead of editing
`config.json` afterwards:

```bash
ugc-wgw init /proj/ugc/projects/cohort2026 --install /proj/ugc/current \
    --ref-map /proj/ugc/current/references/ugc_wgw_ref_map.GRCh38_GIABv3.tsv \
    --results /proj/ugc/results/cohort2026 --profile cpu
```

A profile is a JSON file with the project keys that depend on the cluster
and the sample set: `stage_inputs`, `deepvariant`, `gpu_type`,
`parabricks_gpus`, `max_inflight`, `poll_interval`, `assembly_use_parents`,
`pangenome_sv_cohort`, `graph_gt_cohort`, `methyl_label_columns`,
`methyl_genes_of_interest`,
`resource_retry_max`, `resource_retry_factor`,
`learn_resources`, `prices`, `summary_thresholds` and
`input_thresholds`, plus a `description`. `NAME` is looked
up as `<prefix>/profiles/NAME.json` (the installer places the examples
there once and never overwrites them, so a site edits them in place), then
as `backends/hpc/profiles/NAME.json` in the code; a path to a file works
too. The bundle ships `cpu` (no alignment chunking, pbmm2 on 24 threads so
two alignments share a 48-core node, 20 runs in flight), `parabricks`
(the same with Parabricks on 4 GPUs of any type and 256 GiB of host
memory) and `assembly` (the assembly track's pilot requests: PAV on 16
cores and 120 GiB, dipcall 64 GiB, the pangenome's genome-wide split 192
GiB, ten runs in flight because hifiasm holds a whole node; chapter 12,
"The pangenome's sizes"). Flags given on the command line win over the
profile. The
profile's values are copied into `config.json`, and `profile` there
records its name, path, checksum and the keys it set, so a project stays
self-contained while the site's profile evolves; `ugc-wgw stage-inputs`
marks the overrides that came from it, and the run report names it under
Provenance.

| Flag | Default | Meaning |
|---|---|---|
| `project_dir` | required | Where `.ugc-wgw/` is created. Refuses to run if it already exists. |
| `--install DIR` | | Install version directory; derives `code/`, `venv/bin/miniwdl`, `miniwdl.cfg` and `venv/` from it. All four must exist. |
| `--code`, `--miniwdl`, `--cfg` | | The three paths individually, for a checkout without an install prefix (dev machine). Either `--install` or all three. |
| `--venv DIR` | | Engine virtual environment, used only to report the miniwdl-slurm version in manifests. |
| `--engine miniwdl\|ugc-wdl` | `miniwdl` | The WDL engine. With `--install`, `ugc-wdl` takes `bin/ugc-wdl` and `ugc-wdl.cfg` of the version in the place of `venv/bin/miniwdl` and `miniwdl.cfg` (chapter 04, "The second engine"). |
| `--results DIR` | the project dir | Results root. |
| `--ref-map FILE` | required | The reference map rendered by the installer (`ref_map=` in its report): reference files, scalars and scatter regions of one build. Passed to every stage. |
| `--registry STR` | `ghcr.io/uppsalagenomecenter` | Registry prefix of the ugc-built images (hifiasm, minimap2, svx, trgt-lps), as they were cached. |
| `--profile NAME\|FILE` | none | A site profile applied before the flags below (above). |
| `--max-inflight N` | `4` | Default number of concurrent miniwdl runs for `submit`. |
| `--poll-interval SEC` | `30` | Default seconds between polls in `submit`. |
| `--no-assembly-parents` | off | Assembly mode never trio-bins. |
| `--deepvariant cpu\|gpu\|parabricks\|pbdv\|pbdv-cpu` | `cpu` | Small-variant caller of `singleton` and `upstream`: DeepVariant on CPUs, its `call_variants` step on one GPU, NVIDIA Parabricks, or pblab's pbdv (preview) on one GPU or on CPUs (chapter 12, "GPU tasks" and "The pblab tools"). |
| `--aligner pbmm2\|pbalign` | `pbmm2` | Aligner of the HiFi reads in `singleton` and `upstream`: pbmm2, or pblab's pbalign (preview; `pbweave`, its name until pblab 20261021, is read as `pbalign`). |
| `--assembler hifiasm\|pbhifiasm` | `hifiasm` | Assembler of the `assembly` stage: hifiasm, or pblab's pbhifiasm (preview; HiFi-only samples). |
| `--assembly-aligner minimap2\|pbalign` | `minimap2` | Aligner of the reads to the sample's own assembly in the `assembly` stage: minimap2, or pblab's pbalign (preview). |
| `--gpu-type TYPE` | empty | SLURM gres type of the GPU tasks (`a100`: `--gres gpu:a100:N`); empty asks for any GPU (`gpu:N`). |
| `--parabricks-gpus N` | `4` | GPUs per Parabricks task; even (Parabricks' partition mode refuses an odd count) and not more than one node's. |

The command checks that the code directory, the miniwdl executable and the
reference map exist and that `VERSION` in the code directory is non-empty. A
missing `miniwdl.cfg` is only a warning at this point; `submit` refuses to run
without it. It also warns when `--results` is on a different file system
than the install: a call-cache hit whose earlier output lives on the other
side is then symlinked into that tree rather than hardlinked (chapter 04,
"Decide where the references live").

## `.ugc-wgw/config.json`

Edit it with a text editor when a default has to change; the file is rewritten
sorted by key.

| Key | Default | Meaning |
|---|---|---|
| `schema` | `1` | Config schema version. A different value refuses to load. |
| `code_dir`, `miniwdl`, `miniwdl_cfg`, `venv_dir` | from `init` | Engine paths. `venv_dir` may be `null`. |
| `results_dir` | project dir | Results root. |
| `ref_map_file` | from `init` | The reference map. The 0.1.0 keys `ugc_wgw_ref_map_file` and `tertiary_map_file` are ignored with a warning. |
| `ugc_wgw_container_registry` | `ghcr.io/uppsalagenomecenter` | Passed to `cohort_merge`, `assembly` and `assembly_call`. |
| `backend` | `"HPC"` | Passed to every stage; selects upstream's HPC backend configuration. |
| `preemptible` | `true` | Passed to every stage; has no effect on the HPC. |
| `max_inflight` | `4` | Concurrency cap for `submit` unless overridden on the command line. |
| `poll_interval` | `30.0` | Seconds between polls. |
| `assembly_use_parents` | `true` | Master switch for trio binning in assembly mode. |
| `pangenome_sv_cohort` | `""` | The cohort whose `cohort_merge` SV VCF `cohort_pangenome` compares its graph with (truvari); empty = the pangenome cohort's own merge, when it has one. |
| `graph_gt_cohort` | `""` | The cohort whose `cohort_pangenome` graph `cohort_graph_gt` genotypes in every member of a read-based cohort; empty = the stage does not exist for the project. It may be the cohort itself. Edit `config.json` to set it once the graph is built. |
| `methyl_label_columns` | `[]` | Sample-sheet columns whose values label the members in `cohort_methyl`'s background, as `column=value`, after the sex group (chapter 08). A column no member has is refused at `submit`. |
| `methyl_genes_of_interest` | `[]` | Gene symbols the cohort page's Methylation section always lists, with or without events. |
| `deepvariant` | `"cpu"` | `cpu`, `gpu`, `parabricks`, `pbdv` or `pbdv-cpu`: fills `use_gpu`, `use_parabricks_deepvariant`, `use_pbdv` and Parabricks' GPU count for `singleton` and `upstream`; the GPU type goes to the plugin at submit (chapter 12). |
| `aligner` | `"pbmm2"` | `pbmm2` or `pbalign` (`pbweave` is read as `pbalign`): fills `aligner` for `singleton` and `upstream` (only when it is not the default, so an existing project's inputs do not change). |
| `assembler` | `"hifiasm"` | `hifiasm` or `pbhifiasm`: fills `assembler` for `assembly`, likewise only when it is not the default. |
| `assembly_aligner` | `"minimap2"` | `minimap2` or `pbalign`: fills `read_aligner` for `assembly`, likewise only when it is not the default. |
| `gpu_type`, `parabricks_gpus` | `""`, `4` | The gres type (applied by the plugin at submit, not an input: changing it keeps the call cache; empty = any GPU of the partition) and the Parabricks GPU count (even) behind that switch. |
| `stage_inputs` | `{}` | Per-stage input overrides, below. |
| `profile` | `{}` | The profile `init --profile` applied: `name`, `path`, `sha256`, `applied` (the keys it set). Informational. |

## Stage input overrides

Every workflow input that the driver does not fill from the sample sheet or
from earlier stages can be set per project under `stage_inputs`, keyed by the
stage name. The value is merged into the generated inputs file **after** the
driver's own values, so an override always wins, and the result is checked
against the workflow's input block: a key the workflow does not declare is an
error before anything is submitted.

`ugc-wgw stage-inputs` prints the complete list: every input of every stage
with its type, default and description, who fills it (the driver, a
`config.json` key, or nobody, which makes it yours to set here) and the
project's current override. It warns about keys `submit` would refuse and
about overrides of values the driver fills. `--stage S` or `--mode M`
narrows it, `--json` gives the same rows to a script.

```bash
ugc-wgw stage-inputs --stage cohort_merge          # the knobs of one stage
ugc-wgw stage-inputs --nested --stage singleton    # plus the tasks' own inputs
```

With `--nested` the list also holds the call-qualified inputs of the tasks
and subworkflows inside the entrypoint, `<call>.<task>.<input>`, exactly as
miniwdl accepts them: thread counts, memory and tool options such as
`upstream.pbmm2.pbmm2_align_wgs.threads` or
`downstream.hiphase.phase_singletons`. Cores and memory of upstream's tasks
are therefore settable, though only through these nested keys; the resource
policy (chapter 12) remains the tool for the SLURM allocation alone, and the
nested input is for when the tool's own thread count or memory budget must
follow. Wall time is never an input: it comes from the site default and the
policy. A nested input is a task input, so changing it invalidates the call
cache of that task.

```json
{
  "stage_inputs": {
    "cohort_merge": {"sv_merge_method": "bcftools", "svx_mem_gb": 24},
    "cohort_call": {"run_sawfish_joint_call": true, "glnexus_mem_gb": 200},
    "assembly": {"hifiasm_mem_gb": 384, "hifiasm_extra_params": "--hg-size 3g"},
    "upstream": {"use_alignment_chunking": false}
  }
}
```

Both `cohort_merge` and `ugc_wgw_cohort_merge` are accepted as keys; the
namespaced form wins when both exist. Chapter 08 lists every input per stage
with its default. A dotted key names an input of a call inside the
entrypoint (the driver itself sets
`upstream.parabricks_deepvariant.run_parabricks_deepvariant.gpuCount` for
Parabricks); the driver checks only that the first segment is a call of the
entrypoint, miniwdl checks the rest when the run starts, and
`ugc-wgw stage-inputs --nested` checks it before. The DeepVariant flavour is
not a stage input but the `deepvariant` key above, which sets `use_gpu` and
`use_parabricks_deepvariant` consistently for both stages (the GPU type
reaches the plugin outside the inputs, chapter 12); `stage_inputs` still
win over it. The same holds for the `aligner` key.

### Choosing pblab's tools (preview)

PacBio's pblab release (20261210 in this version) ships an aligner,
pbalign (called pbweave until release 20261021), pbdv, a reimplementation
of DeepVariant 1.10.0's PacBio model, and pbhifiasm, a reimplementation of
hifiasm. Its authors call it early access: a research project, not a
supported PacBio product, whose tools still change from release to
release. A project can use any of them in the place of pbmm2, DeepVariant,
hifiasm and, in the assembly stage, minimap2:

```bash
ugc-wgw init <project> ... --profile pblab                         # pbalign, pbdv on one GPU, pbhifiasm
ugc-wgw init <project> ... --aligner pbalign --deepvariant pbdv-cpu  # the read tools without a GPU
ugc-wgw init <project> ... --deepvariant pbdv                      # the caller alone
ugc-wgw init <project> ... --assembler pbhifiasm                   # the assembler alone
ugc-wgw init <project> ... --assembly-aligner pbalign              # the reads on the sample's own assembly
```

or, in an existing project, the keys in `config.json` (`"aligner":
"pbalign"`, `"deepvariant": "pbdv"`, `"assembler": "pbhifiasm"`,
`"assembly_aligner": "pbalign"`). The `pblab` profile does not set the
last one: it is the newest of the four and is chosen by itself. A
project whose `config.json` says `"aligner": "pbweave"` runs pbalign.
Nothing else changes: the stages, the outputs and their names are the
same, and every later tool reads the new BAM, VCF and contigs as it read
the old ones. What to know before choosing them:

- The defaults stay pbmm2, DeepVariant and hifiasm. The evidence for the
  pblab tools is PacBio's own HG002 figures and this pipeline's
  comparisons on chr20 of the GIAB trio (chapter 12); production
  genomes compared on the cluster are what would make them the default.
- A sample is recomputed from the changed step on: with pbalign from the
  alignment (everything), with pbdv alone from the small-variant call
  (alignments and SV discovery replay from the cache), with pbhifiasm the
  whole assembly stage and everything that reads the assembly.
- pbhifiasm has no trio binning. A sample whose parents' reads are
  registered is refused with it (`pbhifiasm has no trio binning`):
  assemble trios in a project with hifiasm, or set
  `assembly_use_parents` false to assemble the child alone.
- Every run records which aligner and caller it used (`tools` in its
  manifest; pbdv writes DeepVariant's own VCF header, so nothing in the
  files says it), and the assembly stage's outputs name the assembler.
  The sample page names them, and a cohort whose members were made with
  different sets shows the warning `mixed_tools` (aligner and caller) or
  `mixed_assemblers`: nothing is refused, but joint calls, frequencies
  and a graph can show the difference as a batch effect, so keep a
  cohort on one set unless you are comparing.
- Until pblab 20261126b pbalign sent a read that fits two sequences of
  the reference equally well to the one that comes first in the FASTA.
  On a diploid assembly that is every stretch the haplotypes share, which
  is why the assembly stage kept minimap2. Since 20261130b ties are
  broken by a per-read hash, the reads spread over both haplotypes as
  minimap2's do, and Flagger reads the two alignments alike:
  `assembly_aligner` now offers pbalign for that step. The `aligner` key
  does not reach it; the two are chosen separately.
- The filter before Flagger reads the `MD` and `de` tags of the reads on
  the assembly. pbalign writes them when asked (`--MD`, `--de`, since
  pblab 20261204), and that task asks; until then the task added them
  in two passes of its own. For the reads on GRCh38 nothing in the
  pipeline reads them and they are not written.
- The fail-reads path of `upstream` (a few tandem-repeat loci) keeps pbmm2;
  a sample that enters as an aligned BAM skips the aligner whatever the key.

```mermaid
flowchart TD
  sample[/"sample or cohort record, state.sqlite"/]:::data --> b["stage builder"]
  cfg[/"config.json: ref maps, registry, backend"/]:::data --> b
  prior[/"outputs.json of the earlier stages"/]:::data --> b
  b --> merge["merge: overrides replace builder values"]
  ov[/"stage_inputs of config.json"/]:::data --> merge
  merge --> drop["drop null values, keep empty strings"]
  drop --> ns["prefix every key with ugc_wgw_stage."]
  ns --> chk{"every key declared, every required input present?"}:::decision
  chk -->|"no"| err["error, nothing submitted"]
  chk -->|"yes"| file[/"attempt-N/inputs.json"/]:::result
  classDef default fill:none,stroke:#8a8f95
  classDef data fill:#5d6875,stroke:#5d6875,color:#ffffff
  classDef result fill:#2f7d4a,stroke:#2f7d4a,color:#ffffff
  classDef decision fill:none,stroke:#8a8f95
```

`ugc-wgw inputs <subject> --stage <stage> [--mode M] [--cohort ID]` prints the
inputs JSON that `submit` would write, so you can see the effect of an override
before running anything. For a stage that reads earlier outputs it fails with
the name of the member and output that is missing.

## Registering samples

```bash
ugc-wgw samples add samples.tsv
ugc-wgw samples list
```

The sample sheet is tab-separated with a header row. `examples/samples.tsv`
is a complete example.

| Column | Required | Content |
|---|---|---|
| `sample_id` | yes | Matches `[A-Za-z0-9._-]+`; it becomes a directory name and the sample name in every VCF and BAM. |
| `hifi_reads` | one of the two | One or more unaligned HiFi BAM paths, comma-separated. All are aligned and merged (the `reads` entry kind). |
| `aligned_bam` | one of the two | An aligned, coordinate-sorted and indexed BAM to the installed reference, used as is: alignment is skipped and everything after it runs (the `bam` entry kind). Index from `aligned_bam_index` or `<file>.bai`/`.csi` next to it. |
| `small_variant_vcf`, `sv_vcf` | no (together, with `aligned_bam`) | The sample's pre-called small-variant and SV VCFs (one sample column each, BGZF, indexed: `<column>_index` or `.tbi`/`.csi` next to the file): calling is skipped too and the sample enters at phasing (the `vcf` entry kind, stage `intake`). |
| `gvcf` | no (with the VCFs) | The sample's gVCF, so it can join a joint-mode cohort's `cohort_call`; without it the member is refused in joint mode unless `--allow-standalone-members`. |
| `sex` | no | `MALE`/`FEMALE`, `M`/`F`, `XX`/`XY` or PLINK's `1`/`2`, case-insensitive; blank = unknown (PLINK's `0` is not accepted: leave the cell empty). Stored as `MALE`/`FEMALE`. The first source of the sex a run uses (chapter 02); a disagreement with the coverage or somalier evidence is a QC flag, not a correction. |
| `fail_reads` | no | Fail-reads BAMs, comma-separated, for upstream's TRGT baiting. |
| `father_id`, `mother_id` | no | Pedigree. Drive trio binning in assembly mode; otherwise informational. |
| anything else | no | Kept as metadata on the sample record (`meta_json`), not used by any stage. |

A sample's **entry kind** is derived from which of those columns are filled,
never declared: `reads` (`hifi_reads`), `bam` (`aligned_bam` alone) or `vcf`
(`aligned_bam` with both VCFs). The sheet is refused when a row gives reads
and an aligned BAM, VCFs without the BAM, one VCF without the other, a gVCF
without the VCFs, or fail reads with a non-reads kind. `samples list` shows
the kind; a `bam` member runs `upstream` and `downstream` in both cohort
modes, a `vcf` member `intake` and `downstream` (chapter 08), and both join
the cohort stages like any member. The checks that need the reference
(contigs, methylation tags) are the stages' first task, before any job is
spent (chapter 08, `intake`). `samples rebase <id> --from-run RUN_ID
[--with-vcfs]` registers a member's own earlier aligned BAM (and VCFs) as its
inputs, so that a tool change after alignment costs one `downstream` per
member (chapter 10).

Rules:

- Paths are made absolute and symlinks resolved. Every path must exist unless
  `--no-check` is given (useful for a sheet prepared before the data lands).
- Every BAM is opened (below); an aligned BAM must have `@SQ` lines and a
  read group whose sample name (`@RG SM`) is the `sample_id`: sawfish and
  TRGT name their outputs after the read group, HiPhase and pbmm2 after the
  sample id, and upstream's per-sample tree takes the two for one name.
  Register the sample under the read group's name, or rewrite the header
  first (`samtools reheader -c 'sed s/SM:old/SM:new/' in.bam > out.bam`,
  a header-only pass, then `samtools index`). Every VCF is opened too
  (BGZF, complete, exactly one sample column, renamed to the `sample_id` by
  `intake` when it differs; its header's contigs and `##source` lines are
  recorded). A file that is empty, truncated or has no
  reads is an error and nothing is registered; `--drop-empty` registers the
  sample without its empty or read-less files instead (a truncated file is
  always refused); `--no-inspect` skips the inspection but keeps the
  existence check.
- A sample already registered is an error unless `--replace` is given, which
  overwrites its record and reads; its runs are kept.
- A duplicate `sample_id` inside one sheet is an error. A blank `sample_id`
  skips the row.
- A `father_id` or `mother_id` that is not a registered sample (nor in the same
  sheet) is a warning, recorded as a `sample.warning` event.

### What the input check looks at

A delivery sometimes contains a BAM that exists but holds little or nothing:
an interrupted copy, a header-only file from a failed run of the instrument
software. Upstream's alignment reads such a file hours into a sample's run
and fails there, after the other files have been aligned. The driver
therefore looks at every read file when it is registered, with the standard
library alone (a BAM is a series of gzip blocks), in about a tenth of a
second per file:

| Check | Finding | Result |
|---|---|---|
| Size | 0 bytes | error (`--drop-empty`: the file is dropped) |
| Last 28 bytes | the BGZF end-of-file marker is missing | error: an incomplete copy; never dropped |
| Header | not a BAM, or unreadable | error |
| Header | reference sequences present (an aligned BAM) | warning; upstream strips the alignments and disables chunking, as its own check does |
| Header | no `@RG` read group | warning |
| First records | none | error (`--drop-empty`: dropped) |
| First 1000 records and the bytes they occupied | an estimate of the read count and bases (exact when a `.pbi` index sits next to the BAM) | recorded per file; a warning below `file_reads_min` |
| Per sample | HiFi bases over all its files, as a coverage of GRCh38 (3.1 Gb) | a warning below `sample_gbases_min` |

The two floors come from `config.json` `input_thresholds`: `file_reads_min`
(default 1000 reads; a Revio BAM holds millions) and `sample_gbases_min`
(default 30 Gb, about 10x). Set them in `config.json`,

```json
"input_thresholds": {"file_reads_min": 100000, "sample_gbases_min": 45}
```

or in a site profile under the same key, so every project made with the
profile checks its inputs alike (applied at `init` since 0.20.0; earlier
versions accepted the key in a profile and left the defaults in place). They
warn, they never refuse: a low-coverage sample stays registered and the
analyst decides. `0` disables a floor. What was found (bytes, reads, bases,
movies; since 1.3.1, where a `.pbi` index lies beside the BAM, the exact
bases, the read N50 and the median read quality from it) is kept with the
sample record and shown by:

```bash
ugc-wgw samples check                 # read every registered file again; exit 1 on a problem
ugc-wgw samples check S1 S2 --stored  # what registration recorded, without touching the files
```

Both commands show their progress while they read (`inspecting read files
312/1344 (23%), 1m02s elapsed, about 3m25s left: study_0023 m84999_...bam`,
rewritten in place on a terminal, one line every ten seconds otherwise)
and end with `inspected N read file(s) in T`; with `-v` the yield of every
sample is logged as it is inspected. A plate of a thousand BAMs takes a few
minutes on a cluster file system.

Run `samples check` when a sheet was registered with `--no-check` before the
data landed, or when files were re-copied: it refreshes the record. The
pages use the record to follow a sample's reads through the uses of its
SMRT cells (chapter 14, "Sequencing batches"); a project registered before
1.3.1 gets the exact figures per file by one `samples check`. In its table
a `~` marks an estimate. `submit`
repeats the cheap part of the check (present, same size as registered, end
marker in place) just before each run that reads raw BAMs starts (chapter
06).

A sequencing facility usually delivers one row per BAM file, with a
PLINK-style pedigree (`family_id`, `paternal_id`, `maternal_id`, sex coded
1/2/0). `scripts/manifest-to-samples.py` turns such a manifest, CSV or TSV,
into this sheet: one row per sample, its files joined in manifest order
(a file named `*.fail_reads.*` goes to `fail_reads`), sex recoded, `0`/`NA`
parents blanked, every other column kept as metadata, and it refuses a
manifest whose rows disagree about a sample's sex, parents or metadata.

```bash
python3 scripts/manifest-to-samples.py delivery.csv -o samples.tsv [--project study_plates1-8] [--check]
ugc-wgw samples add samples.tsv
```

`ugc-wgw samples list --mode M` shows every sample with its latest run status
per sample stage of the mode; `--status failed,running` filters, `--json` gives
the same as JSON. Listing reconciles runs left active by a crashed driver first
(chapter 06).

## Freezing a cohort

```bash
ugc-wgw cohort freeze C1 --samples cohort.txt
```

The file has one sample ID per line; `#` comments and blank lines are ignored
and only the first token of a line is read. `examples/cohort.txt` shows the
format. Every ID must be a registered sample; duplicates and an empty list are
errors. The cohort ID matches `[A-Za-z0-9._-]+`.

When a `cohort_qc` run of the project has already reported two of the new
members as the same individual (relatedness at or above
`duplicate_relatedness_min`, 0.9), `freeze` prints a warning naming the pair
and the cohort it was seen in, and freezes anyway: the list is yours. The
usual loop is a candidate cohort, `submit --stage cohort_qc`, the cohort
page's Identity section, `summary --pass-list --pass-on identity`, then the
real freeze from that list (chapter 06).

Freeze when the membership is final. The cohort is immutable and the order is
the order of every array the cohort stages receive. A joint-mode `submit`
needs `--cohort` from the first stage on, because the plan for `downstream`
depends on it; a standalone `submit` needs it only when `cohort_merge` should
run, and an assembly-mode `submit` only when `cohort_pangenome` should run
(chapter 06 shows how that cohort is frozen from the assembly QC). There is
no unfreeze; a changed membership is a new cohort ID, and the cohort stages
run again for it while the per-sample stages are re-used.

## Assembly mode and the pedigree

`assembly` and `assembly_call` have no cohort, and `assembly` has no
prerequisites; `cohort_pangenome` needs a frozen cohort and every member's
`assembly` and `assembly_call` at the current version (or `--any-version`).
When a sample is submitted in assembly mode, the driver decides between trio
binning and sample mode from the pedigree at input-generation time:

```mermaid
flowchart TD
  a{"assembly_use_parents in config.json?"}:::decision
  a -->|"false"| s["sample mode"]
  a -->|"true"| b{"father_id and mother_id both set?"}:::decision
  b -->|"neither"| s
  b -->|"only one"| w1["sample mode, warning: only one parent given"]
  b -->|"both"| c{"child, father, mother all different?"}:::decision
  c -->|"no"| w2["sample mode, warning: pedigree is not a trio"]
  c -->|"yes"| d{"both parents registered with hifi_reads?"}:::decision
  d -->|"no"| w3["sample mode, warning: parent is not a registered sample with reads"]
  d -->|"yes"| t["trio mode: parents' reads and IDs passed, yak tables built, hap1 = father, hap2 = mother"]
  classDef default fill:none,stroke:#8a8f95
  classDef decision fill:none,stroke:#8a8f95
```

The parents need no assembly run of their own, only registration with reads.
Parents and children can be submitted in the same wave. The warnings go to
`.ugc-wgw/logs/ugc-wgw.log` (and to the terminal with `-v`).
