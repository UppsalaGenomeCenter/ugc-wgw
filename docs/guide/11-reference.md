# Reference

## `ugc-wgw` command line

Global options come before the command: `--project DIR` (default `.`) selects
the project, `-v` (`--verbose`) streams INFO log lines to stderr as well as to
the log file. `--color auto|always|never` colours the stderr copy of the log by
meaning (green `run.success`, red failures, cyan submissions, dimmed waiting
lines, magenta driver actions, bold `subject=`/`stage=` values, red failure
details); `auto` (the default, or the `UGC_WGW_COLOR` variable) colours only
when stderr is a terminal and `NO_COLOR` is unset. The file log
`.ugc-wgw/logs/ugc-wgw.log` is never coloured.

### `ugc-wgw init <project_dir>`

| Flag | Default | Meaning |
|---|---|---|
| `--install DIR` | | Install version directory (`<prefix>/versions/<v>` or `<prefix>/current`); derives the code, miniwdl, config and venv paths. |
| `--code DIR`, `--miniwdl EXE`, `--cfg FILE` | | The paths individually; either `--install` or all three. |
| `--venv DIR` | | Engine venv, for version probing only. |
| `--engine miniwdl\|ugc-wdl` | `miniwdl` | The WDL engine of the project (chapter 04, "The second engine"). `upgrade --install DIR --engine NAME` changes it for a project that has run; the call cache is shared, so nothing is computed again. |
| `--results DIR` | project dir | Results root. |
| `--ref-map FILE` | required | The rendered reference map (`ref_map=` in the installer's report). |
| `--registry STR` | `ghcr.io/uppsalagenomecenter` | Registry prefix of the ugc-built images. |
| `--profile NAME\|FILE` | none | Site profile applied before the flags below: `<prefix>/profiles/NAME.json`, else `backends/hpc/profiles/NAME.json`, or a file (chapter 05). |
| `--max-inflight N` | `4` | Default concurrency for `submit`. |
| `--poll-interval SEC` | `30` | Default poll period. |
| `--no-assembly-parents` | off | Assembly never trio-bins. |
| `--deepvariant cpu\|gpu\|parabricks\|pbdv\|pbdv-cpu` | `cpu` | Small-variant caller of `singleton`/`upstream`; `pbdv` and `pbdv-cpu` are pblab's preview caller on one GPU or on CPUs (chapters 05, 12). |
| `--aligner pbmm2\|pbalign` | `pbmm2` | Aligner of the HiFi reads; `pbalign` is pblab's preview aligner, `pbweave` its earlier name and read as the same (chapters 05, 12). |
| `--assembler hifiasm\|pbhifiasm` | `hifiasm` | Assembler of the `assembly` stage; `pbhifiasm` is pblab's preview reimplementation of hifiasm, for HiFi-only samples (chapter 05). |
| `--assembly-aligner minimap2\|pbalign` | `minimap2` | Aligner of the reads to the sample's own assembly in the `assembly` stage; `pbalign` is pblab's (preview; chapter 05). |
| `--gpu-type TYPE` | empty | SLURM gres type of the GPU tasks; empty = any GPU. |
| `--parabricks-gpus N` | `4` | GPUs per Parabricks task; even. |

### `ugc-wgw samples add <tsv>`

| Flag | Meaning |
|---|---|
| `--no-check` | Do not require read paths to exist (nothing is inspected). |
| `--no-inspect` | Require the paths to exist but do not open the BAMs. |
| `--drop-empty` | Register a sample without its empty or read-less BAMs instead of refusing the sheet; truncated files are always refused. |
| `--replace` | Overwrite samples that are already registered. |

Every BAM is otherwise opened: end-of-file marker, header, first records,
yield estimate (chapter 05). Floors: `config.json` `input_thresholds`.

### `ugc-wgw samples check [ID ...]`

| Flag | Meaning |
|---|---|
| `--stored` | Show what registration recorded instead of reading the files. |
| `--json`, `--tsv` | Output format. |

One row per registered read file (sample, kind, file, size, reads, bases,
n50, quality, movie, status; `~` before an estimate); the files are read
again and the record refreshed; warnings
and problems on stderr; exit 1 when a file has a problem.

### `ugc-wgw samples remove <ID>...`

| Flag | Meaning |
|---|---|
| `--force` | Also delete the samples' run rows. |

Refused for a member of any cohort, for a sample with an active run, and,
without `--force`, for a sample with recorded runs. Results on disk are never
touched. Every id is checked before anything is deleted.

### `ugc-wgw samples list`

| Flag | Default | Meaning |
|---|---|---|
| `--mode M` | `standalone` | Which sample stages become columns. |
| `--stage S` | | Only this stage. |
| `--status a,b` | | Keep rows whose latest status is one of these. |
| `--any-version` | off | Latest run at any version. |
| `--json` | off | JSON instead of the table. |

### `ugc-wgw cohort freeze <cohort_id> --samples <file>`

Freezes the ordered ID list in the file; every ID must be registered. No
flags besides `--samples`. Warns (and freezes anyway) when a `cohort_qc`
run of the project reported two of the IDs as the same individual
(relatedness at or above `duplicate_relatedness_min`).

### `ugc-wgw cohort rank <cohort_id>`

Orders the cohort's members by the structural variants each adds to the
ones before it and writes the ranking, the saturation curves and a page
(chapter 06). With `--emit` it writes a member list from a saved ranking
instead.

| Flag | Default | Meaning |
|---|---|---|
| `--mode standalone\|joint` | `standalone` | Whose `cohort_merge` (the SV VCF) and `cohort_qc` (related pairs, ancestry) runs to read. |
| `--any-version` | off | Runs of every version. |
| `--out-dir DIR` | `<results>/reports/rank` | Where the files go. |
| `--first FILE` | none | Members placed at the top, in the file's order. |
| `--min-depth X`, `--min-read-n50 BP` | none | Members below are not ranked. |
| `--common-min F` | `0.01` | Carrier frequency from which an SV counts as common and decides the order. |
| `--related-min R` | `0.1` | Relatedness from which a member waits behind an earlier pick. A member related that way to `related_hub_min` (10) members or more is left out as contaminated and holds nobody back. |
| `--jobs N`, `--threshold KEY=VALUE` | `1`, none | As for `summary`: missing digests are built, QC thresholds overridden. |
| `--emit K` | none | Do not rank: write the first K members of the saved ranking; `0` writes all of it. |
| `--pass-list FILE` | none | With `--emit`: only members named in the file. |
| `--from FILE`, `--out FILE` | `<out-dir>/<cohort_id>.rank.tsv`, `<out-dir>/<cohort_id>.top<K>.txt` | With `--emit`: the ranking read and the list written. |
| `--include-related` | off | With `--emit K`: do not skip the held-back relatives. |

### `ugc-wgw submit` and `ugc-wgw retry`

| Flag | Default | Meaning |
|---|---|---|
| `--mode M` | `standalone` | `standalone`, `joint` or `assembly`. |
| `--stage S` | all stages of the mode | One stage. Required for `retry`. |
| `--samples ID ...` / `--samples-file FILE` | all | Sample selection (mutually exclusive). |
| `--cohort ID` | | Cohort context; required from the first stage in `joint`, and for `cohort_pangenome` in `assembly` (without it the per-sample stages run and the cohort stage is reported blocked). |
| `--max-inflight N` | config | Concurrent miniwdl runs. |
| `--poll-interval SEC` | config | Seconds between polls. |
| `--any-version` | off | Accept prerequisites from any version. |
| `--dry-run` | off | Print the first wave and the plan; change nothing. |
| `--takeover` | off | Take the project lease from a driver on another host that is known to be dead. |
| `--max-attempts N` | `3` | `retry` only: refuse a new attempt at or past this count. |
| `--rerun` | off | `submit` only, with `--stage`: a new attempt for each selected subject whose latest run of the stage succeeded (chapter 06, "Running a finished stage again"). A per-sample stage needs `--samples` or `--samples-file`. Later stages are named, not rerun. |

### `ugc-wgw status`

| Flag | Default | Meaning |
|---|---|---|
| `--mode M` | `standalone` | Stage columns. |
| `--cohort ID` | | Members of this cohort plus the cohort row. |
| `--failed` | off | Only rows with a failed or cancelled cell, plus `kind` and `message` columns. |
| `--any-version` | off | Latest run at any version. |
| `--json` | off | JSON; rows carry `kind` and `message`. |

### `ugc-wgw logs <subject_id> --stage S`

| Flag | Default | Meaning |
|---|---|---|
| `--attempt N` | latest | Which attempt. |
| `--tail [N]` | all; `50` when given without a number | Last N lines. |
| `-f`, `--follow` | off | Keep printing until the run ends, then print its final status, class, kind and message. |
| `--json` | off | Show `workflow.log.json` (JSON lines) instead of the plain `workflow.log`. |

### `ugc-wgw progress`

| Flag | Default | Meaning |
|---|---|---|
| `--mode M`, `--stage S`, `--samples`, `--samples-file`, `--cohort ID`, `--any-version` | as for `submit` | The selection to summarise. |
| `--json` | off | The summary as JSON (what the `submit.progress` event carries). |

### `ugc-wgw report`

| Flag | Default | Meaning |
|---|---|---|
| `--mode M` | all | Only runs of this mode. |
| `--cohort ID` | all | Only the cohort and its members. |
| `--any-version` | current | Runs of every ugc-wgw version. |
| `--sizes` | off | Measure each run's `out/` and whole directory (walks the results tree). |
| `--price KEY=VALUE` | config.json `prices` | Unit price for the cost figures; repeatable. Keys `cpu_hour`, `gpu_hour`, `mem_gb_hour`, `storage_gb_month`, `currency`. |
| `--basis allocated\|requested` | `allocated` | Core-hours charged: the CPUs SLURM allocated, or the CPUs the task requested. |
| `--out FILE` | `<results>/reports/ugc-wgw-report-<stamp>.html` | Output file; the path is printed. Cohort summary pages in the same folder are linked from its side list. |

### `ugc-wgw usage`

Core-hours, GPU-hours, memory GB-hours, queue wait, disk usage and a cost
estimate per stage, task and subject, with the mean per sample (chapter
07), from each attempt's `accounting.json` or, without one, estimated from
the workflow log.

| Flag | Default | Meaning |
|---|---|---|
| `--mode M`, `--cohort ID`, `--samples`, `--samples-file`, `--any-version` | all, current version | The runs to count. |
| `--by stage\|task\|subject\|attempt\|all` | `all` | The tables to print (`all` = stage, task, subject). |
| `--top N` | `20` | Tasks shown, by core-hours. |
| `--sizes` | off | Measure each attempt's `out/` and whole directory. |
| `--price KEY=VALUE`, `--basis` | as for `report` | Cost figures. |
| `--collect` | off | First read `sacct` for finished runs without `accounting.json` or with a partial one; needs `sacct`. |
| `--refresh` | off | Re-read `sacct` for every finished run (implies `--collect`). |
| `--json`, `--tsv` | off | Machine-readable output. |

### `ugc-wgw summary`

| Flag | Default | Meaning |
|---|---|---|
| `--samples ID...` / `--samples-file F` | every registered sample | Samples to summarise. |
| `--cohort ID` | none | Also write the cohort page; covers the cohort's members. |
| `--mode M` | `standalone` | `standalone` (singleton), `joint` (upstream + downstream) or `assembly` (the assembly stages alone, and the cohort page from `cohort_pangenome`). The assembly stages join every mode's pages. |
| `--any-version` | current | Runs of every ugc-wgw version. |
| `--out-dir DIR` | `<results>/reports/summary` | Where `<id>.summary.html` and `<id>.summary.json` go. |
| `--force` | off | Rebuild the per-sample digests even when their runs are unchanged. |
| `--threshold KEY=VALUE` | config or defaults | QC threshold override; repeatable. Keys: `depth_mean_min`, `mapped_read_percent_min`, `read_quality_median_min`; `sex_unknown_fails` (1: a sample no source could sex fails `sex_not_inferred`; 0: it warns); assembly: `asm_flagger_err_pct_max` (10), `asm_hap_length_min` (2.5e9), `asm_hap_length_max` (3.5e9), `asm_reliable_fraction_min` (0.5), `asm_het_loss_max` (0.2), `asm_switch_error_max` (0.05), `asm_genotype_concordance_min` (0.90; a sample swap scores 0.5–0.7); pangenome: `pg_member_call_rate_min` (0: no floor; lists members on the cohort page, no sample flag); `cohort_graph_gt`: `graph_gt_missing_excess_max` (0.05; lists members on the cohort page, no sample flag); placeholders until the per-sample pilot sets them; mitochondria: `mito_unexplained_max` (0.02, mitorsaw's own passing criterion); identity (`cohort_qc`, somalier relatedness): `duplicate_relatedness_min` (0.9), `pedigree_relatedness_min` (0.35), `pedigree_relatedness_max` (0.65), `related_relatedness_max` (0.2), `related_hub_min`, `related_hub_relatedness_min` (0.1: from which relatedness a hub's partners are counted) (10: a member with that many undeclared relatives fails `related_hub`), `het_ratio_mad_max` (3); methylation (`cohort_methyl`): `methyl_events_mad_max` (3), `cell_composition_mad_max` (4), `cell_composition_distance_min` (0.25); tandem repeats (`cohort_tr`): `tr_outlier_count_mad_max` (3). |
| `--run-report` | off | Also write the run report as `run-report.html` into the output directory; the cohort page links to it and it links back (chapter 07). |
| `--pass-list FILE` | none | Also write the IDs that pass `--pass-on`, in sample-sheet order: the input of `cohort freeze` (chapter 06). |
| `--pass-on assembly\|identity\|all` | `assembly` | What the pass list gates on: `assembly` = no `fail` among the `asm_*` flags (a pangenome cohort); `identity` = no identity failure in the cohort's `cohort_qc` run (`duplicate`, `pedigree_mismatch`, `sex_not_inferred`) and no undeclared relative or duplicate earlier in the sheet (of each pair at or above `related_relatedness_max` without a pedigree link the later member is dropped, each exclusion printed with its partner; a declared pair stays); needs `--cohort` and exits 1 without a `cohort_qc` run; `all` = both. |
| `--jobs N` | `1` | Build digests in N processes. |

Exit 1 when nothing could be written (no sample has a successful run of the
mode), on an unknown sample, cohort or threshold key.

### `ugc-wgw export --cohort ID`

The cohort's tables as TSV files, one per domain, from the members' digests
and the cohort stages' outputs (chapter 07, "Cohort tables").

| Flag | Default | Meaning |
|---|---|---|
| `--cohort ID` | required | The frozen cohort. |
| `--domains D[,D...]` | all | `members`, `coverage`, `variants`, `phasing`, `cn`, `pgx`, `hla`, `mito`, `identity`, `tr`, `methyl`, `mqtl`, `graph_gt`, `assembly`; repeatable. |
| `--mode M` | `standalone` | Which runs the digests come from, as for `summary`. |
| `--any-version` | current | Runs of every ugc-wgw version. |
| `--out DIR` | `<results>/cohorts/<ID>/<version>/export` | Output directory; refused when it holds files but no `export_manifest.json`, unless `--force`. |
| `--summary-dir DIR` | `<results>/reports/summary` | Where the per-sample digests live (shared with `summary`). |
| `--strata none\|sex\|ancestry\|all` | `all` | Frequency strata besides `ALL`: sex groups, `cohort_qc`'s ancestry projection, both or none; a missing ancestry table is a note, not an error. |
| `--force` | off | Rebuild the digests even when current; write into a non-empty `--out`; remove the cohort's stale tables the export does not write. |
| `--threshold KEY=VALUE` | config or defaults | QC threshold override, as for `summary`. |
| `--jobs N` | `1` | Build digests in N processes. |
| `--json` | off | Print `export_manifest.json` instead of the file paths. |

Prints the files written, one per line; skipped domains (a cohort stage
that has not run, no member with an assembly) and notes on stderr. Exit 1
when nothing could be written, on an unknown cohort or domain.

### `ugc-wgw resources`

| Flag | Default | Meaning |
|---|---|---|
| `--stage S` | all | Only tasks of this stage. |
| `--changed` | off | Only tasks a site cap, a policy row or a learned request changes. |
| `--learned` | off | Print the project's learned requests (escalations that worked) as rows of the site policy, for promotion. |
| `--forget TASK` | | Remove what the project learned for this task (repeatable); later runs start it at its policy value. |
| `--json` | off | Rows as JSON. |

Prints, per task, the declared request, the effective cores, memory, wall
time, partition and constraint with `(clamp)` or `(policy)` marks, the GPU
request of the two GPU tasks (`gpus`: `[type:]N`), the rows that applied
and the inventory's notes; the summary line names the project's
`deepvariant` flavour. Warns about rows that match no task, a missing
policy file, a partition defeated by `[slurm] extra_args`, an engine
without the plugin, and, when a GPU flavour is selected, `run_options`
without `--nv` or no GPU partition. Exit 1 on a malformed policy (chapter
12).

### `ugc-wgw inputs <subject_id> --stage S`

| Flag | Default | Meaning |
|---|---|---|
| `--mode M` | `standalone` | Affects the wiring of `downstream`, `cohort_merge` and `cohort_freq`. |
| `--cohort ID` | | Cohort context. A cohort subject without `--cohort` is looked up by its own ID. |
| `--any-version` | off | Read earlier outputs at any version. |

### `ugc-wgw stage-inputs [--stage S | --mode M] [--nested] [--json]`

Every input of every stage (or of one stage, or of a mode's stages) with
its type, WDL default, `parameter_meta` description, who fills it (`driver`;
`config.json` with the key; `stage_inputs`: nobody, so the project may) and
the project's current override. Warns about `stage_inputs` keys that name no
stage or no input (`submit` would refuse them) and about overrides of values
the driver fills. `--nested` adds the call-qualified inputs of the tasks and
subworkflows inside each entrypoint, listed by miniwdl itself in the engine
venv (`config.json` `venv_dir`), and checks dotted overrides against that
list. Needs no state database. Exit 1 when `--nested` finds no engine
Python.

### Exit codes

`0` success; `1` an error was printed or a run failed in this session;
`2` a command-line usage error (unknown command or flag); `130` stopped by
SIGINT or SIGTERM.

## Files of a project

| Path | Content |
|---|---|
| `<project>/.ugc-wgw/config.json` | Configuration; keys below. |
| `<project>/.ugc-wgw/state.sqlite` | Samples, cohorts, runs, events. Never edit. |
| `<project>/.ugc-wgw/lock` | The lease of the running `submit` or `retry`: `pid= host= since= last_seen=`, flock-ed on its host, `last_seen` refreshed every poll. |
| `<project>/.ugc-wgw/logs/ugc-wgw.log` | Human log, UTC. |
| `<project>/.ugc-wgw/logs/events.jsonl` | One JSON event per line. |

## `config.json` keys

| Key | Default | Meaning |
|---|---|---|
| `schema` | `1` | Config schema version. |
| `code_dir` | | Installed code directory; `VERSION` is read from it. |
| `miniwdl` | | miniwdl executable. |
| `miniwdl_cfg` | | Config passed as `--cfg` to every run. |
| `venv_dir` | `null` | Engine venv. |
| `results_dir` | project dir | Results root. |
| `ref_map_file` | | Every stage. |
| `ugc_wgw_container_registry` | `ghcr.io/uppsalagenomecenter` | `singleton`, `upstream`, `cohort_qc`, `cohort_merge`, `assembly`, `assembly_call`. |
| `backend` | `"HPC"` | Every stage. |
| `preemptible` | `true` | Every stage; no effect on the HPC. |
| `max_inflight` | `4` | |
| `poll_interval` | `30.0` | |
| `assembly_use_parents` | `true` | |
| `pangenome_sv_cohort` | `""` | Cohort whose `cohort_merge` SV VCF `cohort_pangenome` compares the graph's variants with (truvari); empty = the pangenome cohort's own merge, when it has one. A profile key. |
| `graph_gt_cohort` | `""` | Cohort whose `cohort_pangenome` graph `cohort_graph_gt` genotypes in every member; empty = the stage is not planned. A profile key. |
| `methyl_label_columns`, `methyl_genes_of_interest` | `[]`, `[]` | `cohort_methyl`'s extra labels (sheet columns) and the genes its page section always lists (chapters 05 and 08). Profile keys. |
| `auto_retry_max` | `2` | Automatic re-attempts of transient failures while the attempt number is at most this; `0` disables. |
| `backoff_seconds` | `300` | Wait before the first automatic re-attempt; doubles per attempt, capped at 3600. |
| `resource_retry_max` | `2` | Escalations of a task killed for wall time or memory, each with that task's limit multiplied, inside a run and across attempts together; `0` disables, and a killed task is then not submitted again (chapter 06, "Resource escalation"). |
| `resource_retry_factor` | `2.0` | The multiplier per escalation. |
| `learn_resources` | `true` | Remember an escalated task's working request in `.ugc-wgw/learned_resources.json` and start it there in the project's later runs. |
| `cancel_orphans` | `true` | Run `scancel` on the SLURM jobs of runs settled as `driver_lost` or killed after the stop grace. |
| `one_first` | `true` | `submit` starts one run of `singleton`, `upstream` or `downstream`, and the others when that run has finished the step every sample shares, so that the step is in the call cache once (chapter 06, "One sample goes first"). |
| `lease_seconds` | `900` | A lease older than this is expired; a driver on another host may then take the project. |
| `progress_interval` | `300` | Seconds between progress summaries in the log while `submit` runs (also logged when the counts change); `0` disables. |
| `stage_inputs` | `{}` | `{"<stage>": {"<input>": value}}`; `ugc_wgw_<stage>` also accepted and wins. `ugc-wgw stage-inputs` lists every input and checks these. |
| `summary_thresholds` | `{}` | `ugc-wgw summary` QC thresholds, e.g. `{"depth_mean_min": 25}` (chapter 07). |
| `input_thresholds` | `{}` | Floors of the input BAM check at `samples add` and `samples check`: `file_reads_min` (1000), `sample_gbases_min` (30); `0` disables one (chapter 05). |
| `project_url` | the public repository | Repository link printed in the analysis summaries. |
| `genes_bed` | the reference map's `medical_genes_bed` | The gene list of the summary pages' gene table: a BED of chromosome, start, end, name (chapter 14). Digests built before the change keep the old list until `summary --force`. |
| `deepvariant` | `"cpu"` | `cpu`, `gpu`, `parabricks`, `pbdv` or `pbdv-cpu`: the small-variant caller of `singleton` and `upstream` (chapter 12). |
| `aligner` | `"pbmm2"` | `pbmm2` or `pbalign` (pblab, preview; `pbweave` is read as `pbalign`): the aligner of the HiFi reads in `singleton` and `upstream`. |
| `assembler` | `"hifiasm"` | `hifiasm` or `pbhifiasm` (pblab, preview; no trio binning): the assembler of the `assembly` stage. |
| `assembly_aligner` | `"minimap2"` | `minimap2` or `pbalign` (pblab, preview): the aligner of the reads to the sample's own assembly in the `assembly` stage. |
| `gpu_type` | `""` | SLURM gres type behind `--gres gpu:<type>:N`; empty = `gpu:N`, any GPU of the partition. Passed to the plugin per run (`MINIWDL__UGC_WGW__GPU_TYPE`), not a workflow input, so changing it keeps the call cache (chapter 12). |
| `parabricks_gpus` | `4` | GPUs per Parabricks task; even (partition mode). |
| `prices` | `{}` | Unit prices for `usage` and `report` cost figures, e.g. `{"cpu_hour": 0.04, "gpu_hour": 2.5, "currency": "EUR"}` (chapter 07). |
| `accounting` | `true` | Read `sacct` for every finished run into `accounting.json` (nothing happens without `sacct`). |
| `accounting_timeout` | `120` | Seconds allowed per `sacct` call. |
| `profile` | `{}` | The site profile `init --profile` applied: `name`, `path`, `sha256`, `applied` keys (chapter 05). |

## Sample sheet

Tab-separated, header row required. Columns `sample_id` (required,
`[A-Za-z0-9._-]+`), `hifi_reads` (required, comma-separated uBAM paths),
`sex` (`MALE`/`FEMALE`, `M`/`F`, `XX`/`XY`, `1`/`2`, or blank; stored as
`MALE`/`FEMALE`), `fail_reads`, `father_id`, `mother_id`;
other columns are kept as metadata. Example: `examples/samples.tsv`.
`scripts/manifest-to-samples.py` writes one from a per-file delivery
manifest with a PLINK-style pedigree (chapter 05).

## Cohort list

One sample ID per line; `#` comments and blank lines ignored; only the first
token of a line is read; order is significant. Example: `examples/cohort.txt`.

## Site file

`KEY=VALUE` lines for `install-bundle.sh --site`: `SLURM_PARTITION`,
`SLURM_ACCOUNT`, `SLURM_EXTRA_ARGS` (never the partition or account),
`SLURM_PARTITION_GPU`, `SLURM_ACCOUNT_GPU`, `SINGULARITY_NV` (0),
`TASK_CPU_MAX` (0), `TASK_MEMORY_MAX` (0), `TASK_RESOURCES`
(`<prefix>/resources.tsv`), `TASK_CONCURRENCY` (50), `TASK_TIME_MINUTES`
(4320), `CALL_CACHE_DIR` (`<prefix>/call_cache`), `TASK_SCRATCH_ENV` (empty;
the node's per-job scratch variable, `TMPDIR` or `SNIC_TMP`). Example:
`examples/site.cfg`; details in chapter 04.

## Resource policy

`<prefix>/resources.tsv` (the site file's `TASK_RESOURCES`), tab-separated
with the header `task cpu memory time partition constraint`; `#` lines
ignored; `-` or empty keeps the declared value. `task` is a name from
`backends/hpc/resources.declared.tsv` or a glob; every matching row applies
in file order, later cells win. `memory` needs a unit, binary whatever the
spelling (`256G` = 256 GiB); `time` is `sbatch` syntax (minutes, `HH:MM:SS`,
`D-HH:MM:SS`). Extra columns `stages`, `source`, `notes` are ignored. Rows
are applied after `cpu_max`/`memory_max` and are not capped by them.
Chapter 12.

## `install-bundle.sh`

| Flag | Meaning |
|---|---|
| `--bundle TAR` | Required. |
| `--prefix DIR` | Required. Install root. |
| `--references DIR` | Default `<prefix>/references`. |
| `--site FILE` | Site values. |
| `--python EXE` | Default `python3`; must match the bundle's Python minor version. |
| `--verify-only` | Verify, check the workflows, install nothing. |
| `--activate` | Repoint `<prefix>/current`. |
| `--force` | Overwrite an existing `versions/<v>`. |
| `-h`, `--help` | Print the header comment of the script. |

## `miniwdl.cfg` keys an operator may touch

`[scheduler] task_concurrency`; `[task_runtime] cpu_max`, `memory_max`
(bytes, `0` = none); `[task_runtime] defaults` (`time_minutes`,
`maxRetries`, `slurm_partition`, `slurm_account`, `slurm_partition_gpu`,
`slurm_account_gpu`; one JSON line); `[slurm] extra_args`;
`[singularity] run_options` (`--nv` for the GPU tasks, from
`SINGULARITY_NV`); `[call_cache] dir`; `[ugc_wgw] resources`,
`scratch_env` (from `TASK_SCRATCH_ENV`), `scratch_mount` and `gpu_type`
(empty; the driver overrides it per run from the project). Everything
else, `[scheduler] container_backend = ugc_slurm_singularity` included, is
required as rendered (chapter 04).

## Attempt directory

`inputs.json`, `miniwdl.stdout`, `miniwdl.stderr`, `workflow.log` (plain),
`workflow.log.json`, `run.json`, `outputs.json`, `error.json`, `out/`,
`call-<task>/` (with `slurm_singularity.log.txt`), `run_manifest.json`,
`accounting.json` (the SLURM accounting of the attempt's jobs, on a
cluster); `current` in the stage directory points at the latest finished
attempt (chapter 07).

## Run states, error classes, events

States: `pending`, `submitted`, `running` (active); `success`, `failed`,
`cancelled` (terminal). Driver error classes: `driver_lost`,
`version_mismatch`, `NoResult`, `launch_error`, `killed`; miniwdl classes as
reported in `error.json` (`CommandFailed` and others). Failure kinds:
`transient`, `resource`, `input`, `tool`, `version`, `cancelled`, `unknown`
(chapter 09). Events: `sample.added`, `sample.warning`,
`sample.input_dropped`, `sample.removed`, `cohort.frozen`, `submit.start`,
`submit.stop`, `run.created`, `run.preflight`, `run.submitted`,
`run.running`, `run.blocked`, `run.auto_retry`, `run.rerun`,
`run.terminating`, `run.success`, `run.failed`, `run.cancelled`,
`run.reconciled`, `run.scancel`, `run.accounting`, `submit.progress`,
`submit.one_first`, `submit.one_first_passed`.
miniwdl log lines the report reads: `runtime.cpu adjusted to host limit`
(a site cap), `ugc-wgw resource policy applied` (a policy row) and
`ugc-wgw gpu request` (the gres of a GPU task).

## Blocked reasons

| Text | Meaning |
|---|---|
| ``failed (attempt N, <class>, <kind>); run `ugc-wgw retry --stage S` `` | A terminal failure of a kind the driver does not retry on its own; `, auto-retries exhausted` when it was transient but past `auto_retry_max`. |
| `backing off until <ts> after transient <class> (attempt N)` | The driver will re-attempt at that time. |
| `...; next attempt: <task> <time\|memory> ×F (escalation N of M)` (in the failure message) | The task ran out of time or memory and the run did not use every escalation; the next attempt is created at once with the limit multiplied (chapter 06). |
| `...; escalation exhausted: <task> <resource> already ×F (M of M); a policy row or a stage input is needed` | `resource_retry_max` escalations, inside the run or before it, did not suffice: chapter 12. |
| `...; not escalated: <task> memory is at the site's cap (<size>); a policy row is needed` | The task was killed at `TASK_MEMORY_MAX`; likewise `sbatch refused the request (...)` and `the task has no wall time request to raise`. |
| `...; not escalated: <reason>` | The resource failure is a refused request, the task could not be named from the log, or `resource_retry_max` is 0. |
| `failed after N attempts (max M)` | The retry cap was reached. |
| `waiting for <stage> of <ids> (+N more)` | An earlier sample stage has not succeeded for these samples. |
| `waiting for <stage> of cohort <id>` | An earlier cohort stage has not succeeded. |
| `<stage> needs --cohort <id>` | A cohort stage was selected without a cohort. |

`cohort_qc` never appears in a later stage's reason: it is the one stage the
rule skips (chapter 02).

## Environment assumptions

`python3` 3.9 or newer on `PATH` for the driver (`bin/ugc-wgw` uses
`/usr/bin/env python3`); `apptainer` on `PATH`; SLURM `sbatch` (and `scancel`,
optional) on the host running the driver; the results root, `<prefix>` and the
reference directory readable from compute nodes; one driver per project,
whose `.ugc-wgw/state.sqlite` is not on plain NFS. Recommended: a local disk
on the compute nodes with a per-job directory (`TASK_SCRATCH_ENV`), large
enough for pbmm2's sort spill (the aligned BAM's size) and GLnexus's
database.
