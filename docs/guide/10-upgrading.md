# Upgrading

## Versions side by side

```mermaid
flowchart LR
  subgraph prefix["prefix"]
    v1["versions/0.9.4: code, sif (hardlinks), venv, miniwdl.cfg, references, inputs"]
    v2["versions/0.11.0: code, sif (hardlinks), venv, miniwdl.cfg, references, inputs"]
    cur["current -> versions/0.11.0, after --activate"]
    store["sif: one copy of each image, shared"]
    cc["call_cache, shared"]
    refs["references, shared"]
    pol["resources.tsv, shared"]
  end
  subgraph proj["project A"]
    cfgA["config.json: code_dir, miniwdl, miniwdl_cfg = versions/0.9.4 paths"]
  end
  subgraph proj2["project B"]
    cfgB["config.json = versions/0.11.0 paths"]
  end
  subgraph res["results"]
    r1["samples/S1/0.9.4/singleton/current"]
    r2["samples/S1/0.11.0/singleton/current"]
  end
  cfgA --> v1
  cfgB --> v2
  v1 --> store
  v2 --> store
  v1 --> cc
  v2 --> cc
  v1 --> refs
  v2 --> refs
  v1 --> pol
  v2 --> pol
  cfgA --> r1
  cfgB --> r2
  classDef default fill:none,stroke:#8a8f95
  classDef box fill:#1f7a70,fill-opacity:0.10,stroke:#1f7a70,stroke-opacity:0.45
  class prefix,proj,proj2,res box
```

A bundle installs into its own `versions/<v>/` with its own image
directory (hardlinks into the prefix's SIF store, chapter 04), engine and
rendered configuration; `install-bundle.sh` never touches another
version, and every version's rendered config names the same
`<prefix>/resources.tsv`, so the resource policy carries over (a new
version's inventory may list new tasks: check `ugc-wgw resources` for rows that
no longer match). `--activate` only moves `current`. A project records the
resolved version directory it was initialised against, so an existing
project keeps running on its version after a newer one is activated.
Results paths carry
the version, so two versions never overwrite each other's attempts.

## Before upgrading

Stop every `ugc-wgw submit` of the project (Ctrl-C; the runs are cancelled and
retried later from the call cache). The first command of a newer driver on a
project migrates its state database forward and says so
(`migrated ... to schema N`); an older driver refuses a database migrated by
a newer one, so do not point an old install at a project that a new one has
touched.

## Moving a project to a new version

A project is pinned to the version it was initialised with: the four engine
paths in `.ugc-wgw/config.json` (`code_dir`, `miniwdl`, `miniwdl_cfg`,
`venv_dir`) and the reference map (`ref_map_file`) name one
`versions/<v>/` directory, and installing a newer version changes nothing in
existing projects. Move a project with

```bash
ugc-wgw --project /proj/ugc/projects/cohort2026 upgrade --install /proj/ugc/current
```

(or `--install <root>/versions/<v>`): it rewrites the four engine paths to
that version, moves the reference map to the same place under the new
version's directory when it lived under the old one (the installer renders
it into `versions/<v>/references/`; a reference map elsewhere is the site's
and is kept as it is), keeps the previous file as `config.json.<old
version>`, migrates the state database and records a `project.upgraded`
event. The driver reads `VERSION` from `code_dir` on every command, so after
the move every subject is "not done" at the new version and `submit` starts
from the first stage (or takes the old results with `--any-version`, below).

The driver refuses a project whose engine paths are not its own version's,
before it opens anything: `this driver is ugc-wgw 0.15.0 … but the
project's code_dir is version 0.12.6` when `current/bin/ugc-wgw` is run on
a project that was never moved (the WDLs are read from `code_dir`, so a
stage that did not exist at the old version has no workflow file there),
and `every engine path must belong to one installed version` when the paths
mix versions (then miniwdl resolves images from another version's
`image_cache`, finds a newer image missing and tries the registry, which
the cluster cannot reach; a reference map rendered under another version's
directory is refused the same way, and `submit` also refuses a map that
lacks a key the stage's workflow reads, naming the keys, where the engine
would have failed late with `Map key not found`). Both messages name the
`upgrade` command; the
alternative is always the project's own driver,
`<root>/versions/<v>/code/bin/ugc-wgw`. A new project against the new
install (chapter 05) with the same sheet and cohort list also works, at the
price of the run history in the database.

What actually re-runs is decided by miniwdl's call cache, not by the driver:
a task whose inputs, command and image digest are unchanged replays from the
cache in seconds. An upstream bump that changes an image digest re-runs every
task using that image and everything downstream of it. The changelog names
what changed in each release.

## Re-using older results

`--any-version` on `submit` accepts an earlier stage's success at any version
as a prerequisite and reads its outputs. Use it to run `cohort_merge` at
version 0.11.0 over `singleton` results produced at 0.9.4 without re-running
the samples, or to `downstream` old `upstream` results after a phasing-only
change. The run manifest records, per member, the version and run ID whose
outputs were used, so the mixture is traceable. Do not use it across an
upstream change that alters the earlier stage's outputs in a way the later
stage cares about; the changelog says when that is the case.

## Members from before 0.14 in `cohort_qc`

`cohort_qc` wants one somalier extract per member, an output `singleton`
and `upstream` make since 0.14. For a member whose latest run predates it
the driver passes the aligned BAM instead and the stage extracts the sketch
itself (minutes, cached), with one warning naming those members. So the
stage runs on an existing cohort at once: `submit --mode <mode> --cohort
<id> --stage cohort_qc --any-version`, no per-sample re-run. Such a member
has no somalier sex in its own run; the cohort page takes the stage's chrX
call for it, and the sex its run used stays what 0.13 used (the coverage
inference). Re-running `singleton` or `upstream` for an old member at 0.14
replays every task but the three new ones from the call cache; sawfish
onward recomputes only where the resolved sex differs from the coverage
inference (rare: none in a cohort of several hundred), and `downstream`
then takes the resolved sex.

## Members from before 0.15 in `cohort_merge`

`cohort_merge` merges the collapsed mitochondrial call sets that
`singleton` and `upstream` make since 0.15. For a member whose latest run
predates them the driver passes mitorsaw's VCF and JSON instead (every run
since v4.0.0 has them) and the stage collapses and classifies the member
itself, seconds per member, naming them in one warning. So a cohort merged
at 0.15 with `--any-version` gets its mitochondrial VCFs, frequencies and
haplogroups without any per-sample re-run; the export marks such
haplogroups `cohort_merge` in `haplogroup_source`. Re-running `singleton`
or `upstream` for an old member replays every task but the two new ones
from the call cache. The cohort small-variant VCF loses its chrM records at
0.15 (GLnexus skips the shard): a result change for anyone who read chrM
from it.

## Members from before 0.16 in `cohort_methyl`

`cohort_methyl` tabulates the imprinting report (`methbat report`) that
`singleton` and `downstream` make since 0.16. For a member whose latest run
predates it the driver passes a null and the stage makes the report from
the member's 5mC pileup itself (seconds), marking it `stage` in
`report_source`; the background, the scoring and the comparisons read the
pileups and profiles every run since v4.0.0 has. So a cohort run through
`cohort_methyl` at 0.16 with `--any-version` gets the whole methylation
layer without any per-sample re-run. Re-running `singleton` or `downstream`
for an old member replays every task but the report from the call cache.

## Re-processing a member from its own earlier results

A tool change after alignment (HiPhase, TRGT, MethBat) used to cost the
whole per-sample stage, replayed from the call cache but re-planned and
re-recorded. `ugc-wgw samples rebase <id> --from-run <run_id>` registers
the aligned BAM of one of the member's successful `singleton`, `upstream`
or `intake` runs as its input (the `bam` entry kind; `--with-vcfs` takes its
small-variant and SV VCFs and gVCF too: the `vcf` kind), and records the
reads it replaced in the sample's metadata. The next `submit` runs the
member's new sequence (`upstream` and `downstream`, or `intake` and
`downstream`) and reuses the files by path; the manifests name them with
their size and modification time. The member's older runs stay on disk and
in the database; its summaries read the new runs.

## Assemblies across versions

A new version re-gates every stage: `submit` only counts runs of the current
version as done. For the read-based modes that costs little, because the
call cache replays unchanged tasks. For `assembly` it is cheap only while the
hifiasm command is unchanged, and expensive otherwise: a change to the hifiasm
command line (its options, its image) recomputes every sample's assembly, up
to a day each. The changelog marks such a release **EXPENSIVE: invalidates
the assembly call cache**; 0.11.0 is one, and no later release touches the
hifiasm command.

When only the stages after the assembly changed (calling, QC, the graph), run
them with `--any-version`, so that `assembly` successes of the previous version
satisfy the prerequisite instead of being redone:

```bash
ugc-wgw submit --mode assembly --stage assembly_call --any-version
```

The run's manifest records which `assembly` run, and of which version, the
stage read (`cohort_members` in `run_manifest.json`).

0.24.0 is such a release for a second reason: it follows upstream v4.1.0,
which changed the text of every upstream task, among them the one that
turns the reads into FASTA for hifiasm. The hifiasm command is the same and
earlier assemblies stay valid, but an `assembly` submitted again at 0.24.0
or later does not replay: it assembles again. So after that upgrade, never
submit the `assembly` stage for samples that have one; name the stage that
follows, with `--any-version`, as above.

## Upstream v4.1.0 (0.24.0) and earlier per-sample results

Per-sample results of earlier versions stay valid and are read with
`--any-version`. A sample submitted again at 0.24.0 or later recomputes its
whole per-sample stage, because every upstream task has a new cache key,
and comes out with sawfish 2.3.1 and Paraphase 4.1.0. Paraphase 4.1.0
assigns haplotypes to genes differently in TNXB, OTOA, CHRNA7 and CATSPER2
and adds CLCNKB and TPSAB1, so a cohort that mixes members of both versions
mixes two schemes in those regions; the cohort page's tool table shows the
mixture. Keep an existing cohort on the results it has unless there is a
reason to redo all of its members.

Two things on the site, once:

- Delete `<prefix>/profiles/eval-sawfish23.json` (profiles are never
  overwritten by an install). A project that was initialised with it has
  `sawfish_image` keys under `stage_inputs` in its `config.json`; remove
  them, the input no longer exists.
- `<prefix>/resources.tsv`: the `sawfish_discover` row. The task's own
  request is now 32 threads and 32 GB; sawfish 2.3 peaks near 4 GB, and
  `sawfish_discover	16	16G	3:00:00	-	-` lets three run on a 48-core
  node.

## The chromosome graph's four tasks (0.26.0)

`cohort_pangenome` builds a chromosome in four tasks where it had one:
`ugc_wgw_cactus_chrom_construct`, `_map`, `_align` and `_join`. A graph
built before is not rebuilt, and its page reads as before. A cohort
submitted again at 0.26.0 replays its members' mappings and its split
from the call cache and runs the chromosome's tasks anew.

One thing on the site: a row `ugc_wgw_cactus_chrom` in
`<prefix>/resources.tsv` matches no task any more, and the four tasks
would run with the catch-all's limit. Replace it:

```
ugc_wgw_cactus_chrom_*	-	-	3-00:00:00	-	-
```

or give the tasks rows of their own (the construct and the align step are
the long ones). `chrom_mem_gb_floor` in a project's `stage_inputs` keeps
its meaning; the request now also grows with the cohort
(`chrom_mem_gb_per_gb`). In 0.26.0 that rule is too low from about 200
members on (136 GB for 200 members of chr20, where the step peaked at
145 GiB on 48 cores): keep a raised floor until 0.27.0, whose rule is
twice as steep. `construct_members` is unset unless you set it: every member
builds the SV graph, as before.

## pblab 20261126b (0.27.0): pbweave is pbalign, and an assembler

The optional pblab tools moved to PacBio's release 20261126b. Projects
that never chose them are not touched.

- `"aligner": "pbweave"` in a project's `config.json` keeps working and
  now runs pbalign, the same aligner under its new name and a newer
  build. Results made with pbweave stay valid and are read with
  `--any-version`; a sample submitted again is aligned and called anew
  (a new image is a new cache key), and a cohort that holds members of
  both builds shows `mixed_tools`.
- Nested stage inputs and policy rows that name the task change with it:
  `upstream.ugc_wgw_pbweave_align.threads` is
  `upstream.ugc_wgw_pbalign_align.threads`, and a row
  `ugc_wgw_pbweave_align` in `resources.tsv` matches nothing.
- `pbdv` needs a GPU of compute capability 7.5 or newer in this release
  (7.0 before).
- New and optional: `"assembler": "pbhifiasm"` (chapter 05). A project
  initialised with the `pblab` profile before 0.27.0 does not have the
  key; the profile sets it only at `init`.

## Cactus 4 (0.30.0): graphs are built anew

The `cohort_pangenome` stage moved from Cactus 3.3.0 to 4.0.0. Nothing
else changed, and the read-based and assembly stages replay as before.

- **A graph is not continued across the two versions.** Every task of
  the stage has a new image: a cohort submitted again maps each member
  to the reference again (about ten core-hours per member on the
  cluster), splits and builds. Graphs made with 3.3.0 stay valid and
  readable (`--any-version`); they are a different graph of the same
  genomes, not an earlier state of the new one.
- **`cohort_graph_gt`** genotypes whichever graph `graph_gt_cohort`'s
  newest run made: after a rebuild at 0.30.0 that is the new one, and
  the stage is run again for it.
- Haplotype names in the stage's tables are `SAMPLE#1` where they were
  `SAMPLE.1`; scripts of your own that read `ambiguous_contigs`,
  `contig_sizes` or `chrom_construct_genomes` need both spellings.
- A run of the same cohort twice now gives identical files, which makes
  a comparison between two settings (a subset construct, say) exact.

## pblab 20261201b and the assembly stage's aligner (0.29.0)

Projects that never chose pblab's tools are not touched: no default
changed, and their results replay.

- A project that did choose them gets PacBio's release 20261201b: a new
  image, so a sample submitted again is computed anew from the pblab
  step on, and a cohort holding members of both builds shows
  `mixed_tools`. Results made with the earlier build stay valid and are
  read with `--any-version`.
- What the new build changes in results: pbalign now spreads the reads
  that fit two places equally; on GRCh38 that moved one
  read in four hundred on chr20. pbhifiasm's contigs and pbdv's calls
  are the same by PacBio's account, and the contigs were the same in
  our test.
- New and optional: `"assembly_aligner": "pbalign"` in `config.json`
  (`ugc-wgw init --assembly-aligner pbalign`) puts pbalign in the place
  of minimap2 for the reads on the sample's own assembly. The `pblab`
  profile does not set it. A sample whose assembly exists gets a new
  read alignment, Flagger and pileup when it is submitted again with
  the key; the contigs replay.
- New stage input `pbhifiasm_memory_preset` for `assembly`
  (`LOW_MEMORY` halves pbhifiasm's memory at some cost in time).

## The full graph (0.28.0)

Nothing to do for an existing project: the graph the stage delivers is
what it was (Cactus's clip graph, which the guide now says), no task of
an earlier version changed, and results replay as before. New and
optional: `"full_graph": true` under `stage_inputs.cohort_pangenome`
writes the graph before the clip beside it. For a cohort whose graph is
built, set it and submit the stage again with `--rerun`: the new task
runs on the align task's cached graph and everything else replays. The
`cohort_pangenome` stage page has the section.

## A stage run again after an upgrade, and the stages behind it

Running a finished stage again at a new version is harmless: its tasks
replay from the call cache and the run takes seconds. Until 0.30.0 the
stages *behind* it did not replay. The replayed run writes its outputs
as hard links under the new version's directory, miniwdl keys the cache
on the text of an input's path, and the next stage, given the new path
for the same bytes, computed everything again (the assembly calls after
a replayed assembly, a graph's mappings after replayed assemblies).

From the next release on the driver hands a later stage each file under
its **earliest** name: the path of the first run of that stage, for the
same subject, in which this very file exists. The same bytes give the
same inputs at every version, and the later stage replays.

- Nothing to do, and nothing changes for a stage whose prerequisite was
  not run again: it was already given the original path.
- A stage's `inputs.json` may now name files under an older version's
  directory than the run it lists as its source. They are the same
  files.
- **Tidying old versions:** removing the oldest run directory of a
  stage is safe for the data (the newer run holds the same files under
  its own names) but changes what "earliest" is, so the stages behind
  it are computed once more the next time they run. Keep a stage's
  first run for as long as you want later stages to replay.
- **Runs that started together under 1.2.1 or earlier.** Until 1.2.2
  such runs each computed the steps they share (the repeat catalog that
  every sample prepares; a parent's reads in its own assembly and in
  its child's trio assembly), and the call cache kept one of them. At
  the next version the other runs are handed that one's files, and what
  read their own copy computes once more. Who is touched:
  **standalone mode** (phasing and everything after it, for all but one
  of the samples that started together), **joint mode with fail
  reads** (the fail-reads steps of `upstream` and what follows), and
  **a parent assembled beside its child's trio assembly**. Joint mode
  without fail reads is not: such a cohort replayed in full after an
  upgrade (three genomes, every stage in under a minute). Since 1.2.2
  `submit` lets one sample go first through the catalog step (chapter
  06), so a cohort that starts on 1.2.2 or later replays in every
  mode. For standalone samples from before: `submit` a finished cohort
  after an upgrade only when the release asks for it, or accept that
  once; `summary` and `export` never compute. The trio case is not
  fixed: assemble the parents before the child's trio assembly starts,
  or expect the parents' assemblies to run again at the next version.

## An install and the call cache (0.27.1)

miniwdl's call cache replays a task only while none of its input files
is newer than the cached result. Up to 0.27.0 the installer copied the
small reference files it ships (under `<prefix>/references/ugc-wgw-*/`:
the list of graph chromosomes, the scatter regions, the catalogs) at
every install, so each got a new modification time, and after an upgrade
every task that reads one ran once more: the split of a cohort graph,
for one, which is hours on a large cohort. From 0.27.1 a file whose
content has not changed is left as it is.

- Run the `install-bundle.sh` that comes with the bundle, as always: the
  fix is in the installer, not in the installed tree.
- Results made before the last install by an older installer are still
  taken for stale, because the file is already newer than they are. To
  have such a task replay, set the file's time back to before the run,
  for example

  ```bash
  touch -d '2026-01-01' <prefix>/references/ugc-wgw-asm-0.1.0/asm_graph_chromosomes.GRCh38.txt
  ```

  Do this only for a file that has not changed since those results were
  made. The files in a versioned directory do not change (new content
  comes as a new directory), so that holds for all of them.

## 1.0.0: defaults from the first large cohort

1.0.0 changes no tool. It sets thresholds and requests from the
assemblies of a large cohort and a hundred-member whole-genome graph:

- **Assembly QC thresholds are tighter** (chapter 13): a haplotype's
  length 2.7 to 3.2 Gb, Flagger's flagged share at most 5 %, the
  reliable fraction at least 0.80, het loss at most 0.10, concordance
  with the reads at least 0.98. None of that cohort's assemblies is
  beyond them;
  pages made again at 1.0.0 judge earlier assemblies by them. The
  genotyping's missing-rate list starts at 3 points above the median.
  A project that wants the old values sets them under
  `summary_thresholds` (chapter 11).
- **Memory requests follow what was used:** hifiasm 192 GB (288),
  `flagger_mem_gb` 16 (32), `align_mem_gb` 40 (32), `dipcall_mem_gb` 64
  (48), `pav_mem_gb` 80 (40), five small tasks 4 GB (8 or 16), the
  genotyping's join 16 (8); the graph's construct 16 cores and 48 GB
  (4 and 32), its alignment rule 3 GB per Gb of haplotype sequence (8).
  A value in the project's `stage_inputs`, a policy row or a learned
  request still wins over a default.
- **A changed default is a changed task for the call cache.** A member
  whose `assembly` or `assembly_call` is submitted again at 1.0.0
  computes those tasks again. Finished stages are not submitted again
  by an upgrade (`--any-version`, above); a cohort meant to be of one
  version is best run from a fresh project.
- **`resources.tsv` is yours and stays as it is.** The one-hour rows
  for small tasks that a fresh install gets (chapter 12) are in
  `code/backends/hpc/resources.tsv.example` of the new version.

## 1.1.0: the pages' new look

1.1.0 changes how the pages look and nothing a workflow computes.

- **No task of the default tools changes.** The one image that changed
  is the optional pblab tools' (release 20261210): a project that
  chose pbalign, pbdv or pbhifiasm computes those tasks again when
  their stage is submitted.
- **What replays when a stage is submitted again at 1.1.0.** In joint
  mode (`upstream`, `downstream`, the cohort stages) and in the
  assembly stages: everything. In standalone mode a `singleton` run
  replays alignment and calling and computes phasing and everything
  after it again, and the standalone cohort stages with it: the read
  part of the workflow imports the pblab tasks, their image changed,
  and inside one run the steps after it then read from the new run's
  folder. This holds for every release that changes the pblab image.
  A submit at the new version goes through every stage (chapter 06,
  "Versions and `--any-version`"), so a standalone project that
  submits its cohort at 1.1.0 computes those steps for every member.
  To keep the members' results as they are, submit the cohort stages
  with `--any-version`.
- **Pages are made again with `ugc-wgw summary`**, for any results,
  whatever version made them. Nothing is recomputed for it: the page
  code reads the same per-sample digests. Chapter 14 says what the new
  marks mean.
- **Two things read differently on a page made again.** A table sorts
  its number columns correctly (before, `3,971,501` sorted as 3). And
  the outliers of the four sex-chromosome rows of the distributions
  are looked for within each sex, so a cohort that listed every member
  of one sex there lists only the odd ones.
- **An install into a prefix that was installed without `--site`** and
  activated is no longer refused when the next install also has no
  `--site` (the check mistook a comment of the configuration for a
  site value).

## 1.2.0: pages to work with

1.2.0 changes the pages and adds one small reference file. No workflow
changes: a stage submitted at 1.2.0 replays every task of 1.1.0 (with
the one exception 1.1.0 already has, a standalone run after a new pblab
image, which 1.2.0 does not add to).

- **The install brings the gene list**
  (`<references>/ugc-wgw-genes-0.1.0/`, chapter 04) and the new
  version's reference map names it. A project moved with `upgrade`
  reads the new map. A project that stays on an older map has no gene
  table and loses nothing else.
- **Every sample's digest is built anew at the next `ugc-wgw summary`**
  (schema 6): as long as the first time, 30 to 40 s a whole-genome
  sample on one process, so give a large cohort `--jobs`. An
  interrupted run resumes where it stopped.
- **The pages are larger**: a whole-genome sample page with an
  assembly is about 650 kB; with them come `<cohort>.explore.html`
  and `<cohort>.summary.members.js`. Copy the folder, not single
  files, when the previous and next links should follow a filter.
- **A page made without `--cohort`** has no cohort context, no
  previous and next member, and no batches: those are the cohort's.
- **Your own gene list**: `genes_bed` in `config.json` (chapter 11),
  then `summary --force` once.
- **1.2.1** changes how results are read and nothing else. The five
  chrY regions of Paraphase in a sample without a Y chromosome are
  absent, not failed, so such a sample no longer warns `tool_status`
  for them; `cn.tsv` of `ugc-wgw export` has a new last column,
  `absent`. Sequencing runs are the cells started together, not single
  cells. The homozygosity total that the cohort page compares is the
  autosomes' (with one X, chrX is one run of 150 Mb). The digests keep
  each movie's instrument run and SMRT cell id, so every digest is
  built once more at the next `summary` (schema 7; 30 to 40 s a
  genome, `--jobs` for a large cohort). A cell that is used again
  shows as its first, second and third use (chapter 14, "Sequencing
  batches"). **No `submit` is needed:** install, then `summary`.

## 1.3.0: a sample's reads by use of a cell

Driver only: no workflow changes, nothing computes, no digest is built
again. New on the pages (chapter 14, "Sequencing batches"): the uses of
the SMRT cells compared, each movie's reads, bases and share on a
sample's page, and the shares as explorer metrics, all from what the
project recorded about each read file at registration.

- **A project in the middle of a run does not have to be moved.**
  Install 1.3.0 without `--activate` and call its driver by its path
  for the pages; the project stays on its version, and so do the runs
  that `submit` is still starting:

  ```bash
  bash install-bundle.sh --bundle ugc-pacbio-wgw-1.3.0-delta.tar --prefix <root>
  W13=<root>/versions/1.3.0/code/bin/ugc-wgw
  $W13 --project <project> summary --cohort C1 --mode joint --jobs 8
  ```

  The driver says `this driver is ugc-wgw 1.3.0; the project runs
  1.2.2 and stays there` and reads the results of the project's own
  version. Four commands work this way, the ones that start no run:
  `summary`, `export`, `report` and `samples check`. Everything else
  (`submit`, `status`, `samples add`, ...) is refused from another
  version's driver, as before, and so are these four when the newer
  driver's database layout differs from the project's (a release's
  notes say so). Move the project (`upgrade`) when its runs have
  finished.
- **Exact figures per file from 1.3.1 on.** Where a `.pbi` index lies
  beside a BAM, `samples check` takes every read's length and quality
  from it: bases, read N50 and read quality per file are exact, and
  the uses are compared by bases. 1.3.0 estimated them from each
  file's first 1,000 reads, which on whole genomes were 7 to 20 %
  longer than the file. For a project registered before 1.3.1 (or
  registered without reading the files, which leaves no record at
  all): `$W13 --project <project> samples check` once, under a second
  a file beyond the file system's own time, then `summary`.
- **Where the numbers come from, and how exact they are:** chapter 14.
- **1.3.2: a cell's uses are counted over every registered file, and
  Paraphase's regions without coverage inform.** Until 1.3.2 a use was
  counted among the members that had results, so with a tenth of a
  cohort through, a cell's second use could be called its first.
  Registration now keeps each file's run and SMRT cell, and the count
  is over all registered files. An existing project: `samples check`
  once more with the 1.3.2 driver (it can run beside `submit`), then
  `summary`. And one or two Paraphase regions failed for coverage,
  which one member in ten has at 20x, are the information flag
  `paraphase_coverage` and no longer a `tool_status` warning (chapter
  13); the flags are evaluated at every `summary`, so nothing is built
  again for it.

## 1.7.0: the second engine catches up with the plugin

Driver, installer and bundle only; no workflow change, and nothing
changes for a project on miniwdl. The bundle ships ugc-wdl 0.3.2, and
the installer renders `ugc-wdl.cfg` with two things on (chapter 04,
"The second engine"): a try killed for wall time or memory is tried
again inside its run with more, as under miniwdl; and runs that start
together compute a step they share once, so "one sample goes first"
is not applied under ugc-wdl.

A project that already runs on ugc-wdl with 1.6.0 gets both by moving
to 1.7.0 (`upgrade --install <dir>`); its stages replay.

## 1.6.0: a second engine, as an option

The bundle ships ugc-wdl beside miniwdl (chapter 04, "The second
engine"): one static binary with its own SLURM backend that takes
miniwdl's command line, configuration and run directories. miniwdl
stays the default; a project uses ugc-wdl only when asked to
(`init --engine ugc-wdl`, or `upgrade --install <dir> --engine
ugc-wdl` for a project that has run, and `--engine miniwdl` to go
back). The two share the call cache, so a change of engine computes
nothing again.

- No workflow change: every task's inputs are those of 1.5.0.
- The installer writes `bin/ugc-wdl` and `ugc-wdl.cfg` into the
  version's directory; a site that does not use them needs nothing.
- `config.json` gains `engine`; a project without the key runs
  miniwdl, as before.
- Under either engine the driver now reads a failed job's end state
  from the engine's error document when it is there.

## 1.5.0: ribosomal DNA masked before the graph, as an option

One workflow change, in `cohort_pangenome` only, and off unless you
turn it on: `"mask_rdna": true` under `stage_inputs.cohort_pangenome`
replaces the members' rDNA arrays by N on the reference's rDNA
chromosome (chr21 with GRCh38) before that chromosome's graph is
built. In a graph of many genomes chr21 is otherwise the slowest
chromosome by far (stage page `cohort_pangenome`, "Ribosomal DNA").

- **Without the setting nothing changes**: the stage's task inputs
  are the same, so a graph built before replays.
- **With it** every chromosome's tasks of a cohort compute again (they
  receive the tars of all chromosomes); the per-member mappings and
  the split replay. To compare, build the one chromosome with
  `"chromosomes": ["chr21"]` beside a graph you have.
- No image, reference or plugin change; the other stages' tasks are
  untouched, so a project in the middle of its runs can stay on its
  version and use this one's driver for the pages, as since 1.3.0.

## 1.4.0: the run report in the pages' layout

Driver only: no workflow changes, nothing computes, no digest is built
again. The run report has the side list and the marks of the summary
pages and begins with "Needs attention" (chapter 07, "Run report").
`summary --run-report` writes it beside the pages, linked both ways.
A project in the middle of its runs uses the 1.4.0 driver by its path
for `summary`, as since 1.3.0, and stays on its version.

## When to re-initialise instead

- The new bundle changes `config.json`'s schema (the driver refuses to load
  and says so).
- The reference data changed (`references.lock` in the changelog): the
  installer copies the new tree under `<prefix>/references/` next to the old
  one, and a new project's `--ref-map` points at the new rendered map; old
  projects keep the old map. Results made against different builds (0.1.0 on
  GRCh38, 0.2.0 on GRCh38_GIABv3) must not be mixed with `--any-version`.
- You want a clean state database for a new campaign.

## SIF cache and storage

The prefix holds one copy of each image in `<prefix>/sif/` (about 27 GB
for every image of a release; 32 SIFs in 0.13.1); a version's `sif/` is
hardlinks into it, so a new version adds only the images that changed,
and a release whose images did not change ships as a delta bundle of
about 10 MB (chapter 04, "The SIF store"). A delta installs only where
its base was installed; the installer checks that before placing anything.
Prefixes from before 0.14.0 carry a full copy per version: the first
install with the new installer adopts the active version's SIFs into the
store (a read of every SIF, minutes), and `install-bundle.sh --prefix
<prefix> --dedupe-sif` replaces the older versions' copies by hardlinks and
prints what it freed (161 GB for six old versions on the smoke cluster).

Remove `versions/<old>/` when no project references it any more
(`grep -l versions/<old> */.ugc-wgw/config.json` across your projects) and
its results have their manifests; it frees what no other version links,
and `find <prefix>/sif -maxdepth 1 -name '*.sif' -links 1` then lists the
store's unreferenced copies, safe to delete. The call cache grows with
every distinct task execution; it is safe to delete entries, at the price
of recomputation. Successful runs' work directories are already reclaimed
by `delete_work = success`; failed attempts keep theirs until you remove
the attempt directory by hand, which the driver never does.
