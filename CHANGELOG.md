# Changelog

Release notes of the public copy. Each version corresponds to a verified
offline bundle. An entry opens with the upstream tag it is built on and a
short summary, with anything an existing project has to do; the rest is
under Details.

## 1.7.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. No workflow change. The bundle ships ugc-wdl 0.3.2.

**The optional second engine, ugc-wdl, now does inside a run what the
miniwdl plugin does, and keeps runs that start together from computing
a step they share twice.** Nothing has to be done by a project on
miniwdl, the default. A project on ugc-wdl gets both with the install:
its `ugc-wdl.cfg` is rendered with them on (guide chapter 04, "The
second engine").

<details>
<summary>Details</summary>

- A try killed for wall time or memory is tried again inside its run
  with more, by the project's factor and up to its maximum; one that
  cannot be raised, or that `sbatch` refused, is not submitted again.
  ugc-wdl asks `bin/ugc-wgw-task-hook` before each retry
  (`[task_runtime] hook_retries`), and the hook applies the plugin's
  own rules and writes the same log lines.
- With `[call_cache] claim`, a run claims a step's cache key before
  computing it and the others wait for the result. The driver's "one
  sample goes first" is then not applied: all runs start together.
- ugc-wdl 0.3.2 is pinned by the checksum of its release archive
  (`bundle/ugc-wdl.lock`).

</details>

## 1.6.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. No workflow change.

**A second WDL engine can be chosen per project:
[ugc-wdl](https://github.com/iggyB/ugc-wdl), one static binary with
its own SLURM backend that takes miniwdl's command line, configuration
and run directories.** miniwdl stays the default and nothing has to be
done. To try it: `ugc-wgw init ... --engine ugc-wdl`, or `ugc-wgw
upgrade --install <dir> --engine ugc-wdl` for a project that has run
(and `--engine miniwdl` to go back). The two engines share the call
cache, so a change of engine computes nothing again. It is new; try it
on a project of its own first (guide chapter 04, "The second engine").

<details>
<summary>Details</summary>

- The bundle ships ugc-wdl 0.3.1, pinned by the checksum of its
  release archive (`bundle/ugc-wdl.lock`); the installer writes
  `bin/ugc-wdl` and `ugc-wdl.cfg` beside miniwdl's files.
- The resource policy is applied by `bin/ugc-wgw-task-hook`, ugc-wdl's
  task hook: the same rules and the same log lines as the miniwdl
  plugin.
- Under ugc-wdl a try killed for memory is tried again in its run with
  more; one killed for wall time is given more at the run's next
  attempt. `ugc-wgw stage-inputs --nested` needs miniwdl.
- With either engine the driver reads a failed job's end state from
  the engine's error document when it is there.

</details>

## 1.5.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. One change, in the graph stage, and off unless it is turned on.

**The members' ribosomal DNA can be masked before the graph is
built** (`"mask_rdna": true` under `stage_inputs.cohort_pangenome`).
GRCh38 has rDNA on chr21 only, so the rDNA contigs of all five
acrocentric chromosomes are assigned to chr21, where they make it the
slowest chromosome of a graph of many genomes and add next to nothing
to it. Nothing has to be done: without the setting a graph is built as
before and an existing one replays. With it, every chromosome's tasks
of a cohort are computed again (guide chapter 10; stage page
`cohort_pangenome`, "Ribosomal DNA").

<details>
<summary>Details</summary>

- Why chr21: once one haplotype's rDNA contigs are in minigraph's
  graph, each rDNA unit of a later contig is chained across the
  reference's run of N beside its own copies and pays a base
  alignment of over a hundred kb on one core, in the construct and
  again in the mapping. On public sequence: GRCh38's chr21 with
  T2T-CHM13's takes the construct command 320 seconds, chr22's pair
  54.
- The new task aligns the reference's unit (`rdna_unit`, default
  GRCh38's RNA45SN2 at `chr21:8205988-8219301`) to every haplotype's
  contigs of that chromosome, replaces the arrays it finds by N and
  leaves out the contigs that are then almost all N. The sequence
  beside the arrays stays; the other chromosomes and the assemblies
  are not touched.
- `rdna_mask_table` says per haplotype what was found, masked and
  left out; the cohort page gives the totals.
- The smoke runs the option on a stand-in unit of chr20.

</details>

## 1.4.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. Driver only: no workflow changes, nothing computes, no digest is
built again.

**The run report has the layout of the summary pages and begins with
what needs attention.** Nothing has to be done: `ugc-wgw report` as
before, or `ugc-wgw summary --run-report` to have it beside the pages
with links both ways. A project in the middle of its runs can use this
version's driver by its path for the pages and stay on its own version
(guide chapter 10).

<details>
<summary>Details</summary>

- **Needs attention**: who failed and was not run again with success;
  task tries that failed and were run again inside their run; tasks
  killed for time or memory and run again with more; runs settled
  after their driver was lost; what got through at a later attempt;
  tasks that wait an hour or more in the queue; interrupted sessions;
  runs under way. Each row says what it means and what to do.
- The side list of sections with a mark where a section holds a
  failure or a warning; provenance moved to the end.
- `summary --run-report` writes `run-report.html` into the folder of
  the pages; the cohort page links to it, and a run report lists the
  cohort pages that lie beside it.

</details>

## 1.3.3

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0.

**Wording only: comments, descriptions and guide passages.** No
workflow logic, command, default or result changes. But the
descriptions of a task's inputs are part of what the call cache keys
on, and six tasks have a reworded one: hifiasm, PAV, dipcall and the
two Flagger tasks of the assembly stages, the joint call's split and
the trgt-lps gather. **A project in the middle of a cohort should stay
on 1.3.1 or 1.3.2**: on 1.3.3 those tasks compute again where their
stage is submitted again. A new project, and a project whose runs are
finished, lose nothing.

<details>
<summary>Details</summary>

- A list of sample ids that is not there (`--samples-file`) ends in a
  message, not a Python traceback.

</details>

## 1.3.2

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. Driver only: no workflow changes, nothing computes, no digest is
built again.

**A SMRT cell's uses are counted over every registered read file,
and Paraphase's regions without coverage inform.** While a cohort was
under way a cell's second use could be called its first, because the
samples of its first load were not finished; the count no longer
depends on which members have results. One or two Paraphase regions
failed for coverage no longer warn. An existing project: `ugc-wgw
samples check` once, then `summary`.

<details>
<summary>Details</summary>

- **A SMRT cell's uses are counted over every read file registered in
  the project**, not over the members that have results. While a
  cohort was under way a cell's second use could be called its first,
  because the samples of its first load were not finished.
  Registration now keeps each file's run and cell (they are in the
  BAM header), and the SMRT cells table says how many of a load's
  registered samples have results. An existing project: `ugc-wgw
  samples check` once, then `summary`.
- **Paraphase regions failed for coverage are information**, the new
  flag `paraphase_coverage`, no longer a `tool_status` warning: one
  or two of 166 regions without the coverage is what a 20x genome
  has.

</details>

## 1.3.1

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. Driver only: no workflow changes, nothing computes, no digest is
built again.

**A read file's bases, read N50 and read quality are exact where its
`.pbi` index has them.** 1.3.0 estimated them from each file's first
1,000 reads; on whole genomes those reads turned out 7 to 20 % longer
than the file, differently from file to file. The index that SMRT Link
26 writes holds every read's length and quality, and `ugc-wgw samples
add` and `samples check` now read them from it. An existing project:
one `ugc-wgw samples check`, then `summary`.

<details>
<summary>Details</summary>

- The uses of a SMRT cell are compared by what is exact: bases where
  every file's are, reads where only the counts are, estimated bases
  otherwise. The pages say which and mark every estimate; the tables
  gain the read N50.
- A project whose files were registered without being read has no
  record: the cohort page says so and names `samples check`.

</details>

## 1.3.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. Driver only: no workflow changes, nothing computes, no digest is
built again. A project in the middle of a run need not be moved: the
1.3.0 driver, called by its path, makes the pages of a 1.2.x project
(guide chapter 10).

**A sample's reads by use of a SMRT cell.** Where barcoded samples are
spread over the uses of reusable cells, a sample's metrics mix the
uses. Each registered read file is one movie, so one use of one cell,
and the project already records each file's reads and bases; the pages
follow them. Nothing has to be done: make the pages again with
`ugc-wgw summary`.

<details>
<summary>Details</summary>

- **Cohort page, "Sequencing batches": the uses compared.** Per use
  the bases, what one sample got from one use of a cell, mean read
  length and read quality, and for the same sample and cell the later
  use over the first (the median over all such pairs).
- **Sample page, Reads:** each movie with its run, cell and use, and
  the reads, bases, share, mean read length and read quality the
  sample got from it; the sample's share of bases by use.
- **Explorer:** each member's share of bases from every use.
- **Read quality per file** is sampled at registration from now on;
  `ugc-wgw samples check` adds it to an existing project.

Read counts are exact with a `.pbi` index beside the BAM and estimated
from the file's size without; bases, read length and quality come from
each file's first 1,000 reads and are estimates. The sample page sets
the files' sum beside the count over the aligned reads.

Also corrected: the notes of 1.2.2 said that in joint mode every
sample but one would compute TRGT again after an upgrade. Joint mode
without fail reads was never exposed (see 1.2.2 below, as corrected).

</details>

## 1.2.2

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0. Driver only: no workflow changes, nothing computes for it.

**One sample goes first.** `singleton`, `upstream` and `downstream`
begin with a small step that is the same for every sample (the tandem
repeat catalog). Runs that started together each computed it and went
on with their own copy; the call cache kept one, and at the next
version every other sample computed again what had read its copy: in
standalone mode phasing and everything after it, in joint mode the
fail-reads steps when fail reads are given. (Joint mode without fail
reads replays either way; these notes first said otherwise.)
`submit` now starts one run of such a stage and the others when that
run has finished the shared step, so that they replay it. It costs the
first minutes of a `submit`; `"one_first": false` turns it off. See
chapter 06 of the guide, "One sample goes first", and chapter 10 for
samples whose first runs started together under an earlier release.

<details>
<summary>Details</summary>

Not covered: a trio assembled at the same time as its parents' own
assemblies (the parents' reads are converted in both).

</details>

## 1.2.1

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references and images as
1.2.0.

**A fix for a warning on every sample without a Y chromosome.**
Paraphase reports its five chrY regions (BPY2, CDY1, CDY2A, HSFY1,
PRY) as failed for coverage in a female sample, and the pages turned
that into a `tool_status` warning. Those regions are now counted as
absent, not failed: in the flag, on the pages and in the export
(`cn.tsv` has a new last column, `absent`). No task changes: make the
pages again with `ugc-wgw summary` (each sample's digest is built once
more).

<details>
<summary>Details</summary>

Also from the first whole-genome pages:

- **Sequencing batches are loads**: the SMRT cells an instrument
  started together (1.2.0 took every cell for a run). Where the read
  groups carry them (SMRT Link 26), the instrument's run id and each
  SMRT cell's own id are read, and a cell that is used again shows as
  its first, second and third use.
- **Homozygosity is compared on the autosomes**: with one X chromosome
  all of chrX counts as one run, which made the total depend on sex.

Also: the explanation of the assembly's chrX and chrY fractions on the
pages was wrong (the value is both haplotypes' sequence over the
chromosome's length: about 2 with two X chromosomes).

</details>

## 1.2.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; images as 1.1.0. One small
reference file is new (a gene list for the pages).

**The summary pages become something to work with.** No workflow
changes and every task replays; make the pages again with `ugc-wgw
summary` (each sample's digest is rebuilt once, about as long as
before).

<details>
<summary>Details</summary>

- **A sample among its cohort**: every metric of the cohort's
  distributions with the sample on the cohort's spread and its
  percentile.
- **The genome in one picture** per sample: depth, copy number, phase
  blocks, runs of homozygosity, large structural variants and the
  reliably assembled share, chromosome by chromosome on one axis.
- **A gene table**: for each gene of a list (default: GIAB's 273
  challenging medically relevant genes; `genes_bed` in `config.json`
  for your own), depth, phasing, copy number, structural variants and
  assembly in the sample, and the share of members covered in the
  cohort. A research aid: it raises no flag.
- **Needs attention** on the cohort page: each flag with what it means,
  what to do and who carries it; the members' ids to save.
- **Sequencing batches**: the members by sequencing run, read from the
  BAMs' read groups; metrics against the run date; a run apart from
  the others is marked.
- **An explorer page** (`<cohort>.explore.html`): any two metrics
  against each other, coloured by a grouping.
- Mark a member (or a run's members) in every chart; step through the
  members of a filter with the keys `j` and `k`; save any table as
  TSV; explanations of every flag and metric on the page.

Guide chapter 14 describes all of it.

The gene list is the reference entry `ugc-wgw-genes` 0.1.0
(`references/medical_genes.cmrg-1.00.GRCh38.bed`, GIAB's CMRG v1.00
gene coordinates unchanged; a work of NIST), installed with the
references and named in the reference map as `medical_genes_bed`. No
task reads it. The per-sample digest is at schema 6; a sample page is
about three times its former size.

</details>

## 1.1.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; references as 1.0.1. One
image changed: the optional pblab tools are release 20261210.

**A new look for the pages, and tables that sort correctly.** No task
of the default tools changes; make the pages again with `ugc-wgw
summary`. A stage submitted again at 1.1.0 replays from the call cache
in joint mode and in the assembly stages. A standalone run
(`singleton`) submitted again computes phasing and what follows it
again, because the new image of the optional pblab tools changes the
engine's key for the read part of the workflow; a standalone project
that does not want that submits its later stages with `--any-version`
and keeps the members' results it has.

<details>
<summary>Details</summary>

- The summary pages, the run report and the ranking page share one
  design with a light and a dark theme (a switch; the system setting by
  default). The list of sections is drawn as a banded chromosome whose
  bands show which sections hold a failure or a warning and for how
  many members. A status is never told by colour alone: fail is a full
  pill, warn an outlined one; in charts an outlier is a ring. Guide
  chapter 14 has the legend.
- **Fix:** tables sorted number columns with a separator or a unit
  wrongly (`3,971,501` as 3; `2.0 Mb` below `648 kb`).
- **Fix:** outliers of the chrX and chrY ratios are looked for within
  each sex; a cohort with more members of one sex listed every member
  of the other.
- **Fix:** long labels in the distribution charts were cut off.
- **Fix:** the installer refused a second install without `--site`
  into an activated prefix that had been installed without one.

pblab 20261210 (pbalign `ef4d30c`, pbhifiasm `3e6762c`, pbdv
unchanged) gives the figures of 20261204 in the three evaluations of
the smoke test; the tools stay optional.

</details>

## 1.0.1

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`; images and references as
1.0.0.

**A fix for `cohort_qc`.** The stage failed for a cohort in which no
two samples are related (`File/Directory path not found in task output
groups`): somalier writes its groups file only when it finds such a
pair. The task now leaves an empty table. Only that one task's command
changes; everything else replays from the call cache. After the
upgrade: `ugc-wgw retry --stage cohort_qc`. The stage is optional, so
nothing else waited for it.

## 1.0.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.30.0. One image changed:
the optional pblab tools are release 20261204.

**The first frozen version.** No tool and no result changes; the
defaults are set from a large cohort at 20 to 30x. A changed default is
a changed task for the call cache: assembly tasks compute again where
their stage is submitted again at 1.0.0. Finished stages are left
alone by an upgrade.

<details>
<summary>Details</summary>

- **Assembly QC thresholds that mean something.** Haplotype length 2.7
  to 3.2 Gb, Flagger's flagged share at most 5 %, reliable fraction at
  least 0.80, het loss at most 0.10, concordance with the sample's
  reads at least 0.98. All 861 assemblies are inside them; a swap, a
  collapsed or a partial assembly is not. A project overrides each
  with `summary_thresholds`.
- **Memory requests from what was used:** hifiasm 192 GB (288), the
  assembly's smaller tasks down, three tasks that had been too low up
  (`align_mem_gb` 40, `dipcall_mem_gb` 64, `pav_mem_gb` 80).
- **The graph stage sized for Cactus 4.0.0:** the construct on 16
  cores, the alignment's memory rule at a third. A hundred members on
  the whole genome build in under three days (4,100 core-hours).
- **One-hour limits for small tasks** in the policy a fresh install
  writes: a job that hangs on a shared file system is ended after an
  hour and run again, not after the site default. An existing install
  keeps its own file; the rows are in
  `backends/hpc/resources.tsv.example`.
- **Since 0.30.0 also:** a raised wall time is remembered only when the
  retry needed it (`ugc-wgw resources --forget` removes one); a stage
  run again at a new version no longer makes the stages behind it
  compute again; pbalign writes its own `MD` and `de` tags.
- **Guide:** a new chapter 16, "A large cohort from a fresh install".

</details>

## 0.30.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.29.1. One image changed:
Minigraph-Cactus is **4.0.0** (3.3.0 before).

**The `cohort_pangenome` stage runs Cactus 4.0.0.** Every other stage is
untouched and replays. Nothing of a 3.3.0 graph replays: a cohort
submitted again maps every member to the reference again and rebuilds.

<details>
<summary>Details</summary>

- **Graphs are reproducible.** Two runs of one input give the same
  bytes; with 3.3.0 two builds of a cohort differed in up to 0.4 % of a
  member's SV alleles.
- **It is faster.** On four chr20 genomes a chromosome's four tasks took
  27 minutes where they took 59 (the join most of all), and a member's
  mapping to the reference 29 minutes for 40.
- **The graph is a different graph.** Away from satellite-rich stretches
  both versions describe the same variation; inside them 4.0.0 describes
  fewer SV bases and leaves fewer genotypes missing. HG002's genotypes
  in the graph score alike against GIAB v5.0q (SV F1 0.879 for 0.867
  before refine, 0.967 after in both; SNV 0.998, indel 0.948).
- **Nothing of a 3.3.0 graph replays**: a cohort submitted again maps
  every member to the reference again and rebuilds. Graphs made with
  3.3.0 stay readable; do not compare the two record by record.
- Haplotype names in the stage's tables (`ambiguous_contigs`,
  `contig_sizes`, `chrom_construct_genomes`) are `SAMPLE#1` where they
  were `SAMPLE.1`. The VCFs' sample columns do not change.

- The scoring model Cactus 4 trains per chromosome travels from the
  construct task through the map task's tar to the align task; the SV
  graph before allele zipping and the zip table are kept as task
  outputs; the clip's calibration notes are in the log tar.
- New stage input `cons_retain_pages` (`auto`, `0`, `1`):
  `cactus-align --consRetainPages`. With `auto`, Cactus's default, the
  alignment job keeps freed memory when its request has room and uses
  more of the request than 3.3.0 did.
- The clip graph of Cactus 4 also drops edges spanning more than 10 Mb
  of the reference, trims the fringe around clipped stretches and keeps
  chromosome ends by anchoring telomeres (the stage page).
- The measurements of the guide made on a cluster are 3.3.0's unless
  they say otherwise.

</details>

## 0.29.1

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.29.0; images, reference
entries and the miniwdl plugin (0.7.0) unchanged.

**Fix: `cohort_pangenome` failed on large chromosomes of a large
cohort.** The construct task of a chromosome stopped at once with
`InsufficientSystemResources: The job 'minigraph_construct' ... is
requesting ... bytes of memory, more than the maximum of 32000000000`.
Anyone building a graph of whole genomes with about a hundred members
or more should take this version; graphs of one small chromosome, and
small cohorts, were not affected. A chromosome's tasks run again for a
cohort that is submitted again; the mappings to the reference and the
split replay.

<details>
<summary>Details</summary>

- Cactus sizes the minigraph construction job from its inputs and
  triples the figure after bounding it by the limit it was given, and
  Toil refuses a job that asks more than the limit. With 200 haplotypes
  that is every chromosome longer than about 100 Mb at the task's
  32 GB, although minigraph uses a few GB. The task now passes
  `construct_mem_gb` as the job's own request (`--mgMemory`).
- The same kind of estimate would have made a large chromosome's
  mappings to the SV graph run one after another (Cactus asks 37 GB per
  mapping on chr1 and Toil starts only what fits its limit). The map
  task now gives Toil 48 GB per mapping at once as its budget; the
  task's request to the scheduler is unchanged.
- Present since the chromosome graph became four tasks (0.26.0). The
  commands of the two tasks changed, so a chromosome's tasks run again
  for a cohort that is submitted again; the mappings to the reference
  and the split replay.

</details>

## 0.29.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.28.0. One image changed:
`pblab` is PacBio's pblab release 20261201b.

**The optional pblab tools follow PacBio's release 20261201b, and
pbalign can now also align the reads to the sample's own assembly.**
Projects that never chose pblab's tools are not affected: no default
changed and their results replay.

<details>
<summary>Details</summary>

- pbalign no longer sends every read that fits two sequences equally to
  the first one (fixed upstream in 20261130b after our report). On a
  diploid assembly the reads of stretches the haplotypes share now
  spread over both, as minimap2's do.
- New and optional: `assembly_aligner: pbalign` (`ugc-wgw init
  --assembly-aligner pbalign`, or the key in `config.json`) puts pbalign
  in the place of minimap2 in the `assembly` stage. On four chr20
  genomes HMM-Flagger's haploid share is within 0.1 percentage point of
  the minimap2 route's, the 5mC pileup finds the same sites, and the
  alignment task takes 41 s for 6 min 49 s. The `pblab` profile does
  not set it.
- pbhifiasm gives the same contigs as the release before it, faster;
  `pbhifiasm_memory_preset` (stage input of `assembly`) exposes its new
  low-memory modes.
- A project that uses the pblab tools computes a re-submitted sample
  anew from the pblab step on (a new image); a cohort that holds members
  of both builds shows `mixed_tools`.

pblab's authors describe it as early access: a research project, not a
supported PacBio product, still changing from release to release. The
defaults of this pipeline remain pbmm2, DeepVariant, hifiasm and
minimap2.

- pbalign writes no `MD`, `cs` or `de` tag. secphase's `correct_bam`,
  the read filter before HMM-Flagger, stops without `MD` or `cs` and
  crashes without `de`; `ugc_wgw_pbalign_align_asm` adds `MD` with
  `samtools calmd` and computes `de` from the CIGAR as minimap2 defines
  it. The two passes take longer than the alignment.
- Evaluated with pblab 20261201b on chr20 of the GIAB trio: pbalign with
  pbdv scores as before against GIAB v5.0q (SNV F1 0.9984, indel 0.9502)
  and agrees with the default route as before (99.0 to 99.2 % of small
  variants shared inside the benchmark regions, 52 to 55 % outside
  them); pbhifiasm's contigs are hifiasm's for two members and one
  contig apart for the third.
- `tests/smoke/run.sh eval pbalign-asm`; `run.sh init
  --assembly-aligner`.

</details>

## 0.28.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.27.1; images, reference
entries and the miniwdl plugin (0.7.0) unchanged.

**`cohort_pangenome` can also write the full graph, and the guide now
says which graph the stage delivers.** Nothing changes for an existing
project.

<details>
<summary>Details</summary>

- The graph of this stage is, and has always been, Minigraph-Cactus's
  **clip** graph: haplotype sequence that stays unaligned to the SV
  graph over 10 kb or more is cut out (about 3 Mb per chr20 haplotype in
  our measurements); nothing is filtered by allele frequency. The stage
  page has a section on what that means for a member's call rate and for
  large insertions, and the cohort page says so beside its tables.
- New and optional: `"full_graph": true` under
  `stage_inputs.cohort_pangenome` adds the graph before the clip per
  chromosome (`chrom_full_gbzs`, `chrom_full_gfas`, with its size and
  the bases per haplotype in it). The VCFs, frequencies, statistics and
  growth curves remain those of the clip graph.
- It is a task of its own on the align step's graph, and no existing
  task changed: cached results stay valid, and a cohort that is built
  gets its full graph by submitting the stage again with `--rerun`,
  everything else replaying.

- `ugc_wgw_cactus_chrom_join_full`: `cactus-graphmap-join --gfa full
  --gbz full --clip 0 --filter 0` on the align task's graph; on four
  chr20 genomes 2 min 44 s, 3.4 GB, 85.0 Mb of graph against the clip
  graph's 65.5 Mb. It asks the join's cores and memory; nothing larger
  has been measured.
- The driver refuses a `full_graph` that is not true or false before a
  job is submitted. The smoke test sets the option.

</details>

## 0.27.1

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.27.0; images, reference
entries, workflows and the miniwdl plugin (0.7.0) unchanged.

**Fix: an install no longer voids the call cache of the tasks that read
the small reference files it ships.** `install-bundle.sh` copied those
files (the list of graph chromosomes, the scatter regions, the catalogs)
at every install; miniwdl's call cache takes an input file newer than
its entry for a changed one, so after every upgrade each task that reads
such a file ran once more instead of replaying. Seen on a cohort graph
of 100 members: the split step (2 h 40 min) ran again while the hundred
mappings replayed. A file with the same content is now left as it is.
Use the `install-bundle.sh` that comes with this version: the fix is in
the installer.

<details>
<summary>Details</summary>

- Entries made before the last install by an older installer stay void.
  The upgrade chapter of the guide says how to revive them.

- A measurement added to the guide (the page of the `cohort_pangenome`
  stage): a chr20 graph of 100 members built with
  `construct_members` 20 beside the same cohort's graph with every
  member in the construct. Three times faster; a member left out of the
  construct keeps what a member in it keeps; away from satellite-rich
  stretches the two graphs hold the same variation; inside them the
  subset graph describes 18 % fewer SV bases, for every member.
  `construct_members` stays unset by default.

</details>

## 0.27.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.26.0. One image changed:
`pblab` is PacBio's pblab release 20261126b.

**The optional pblab tools follow PacBio's new release: `pbalign`
replaces `pbweave`, and `pbhifiasm` is a second assembler.** Projects
that never chose pblab's tools are not affected.

- `aligner: pbalign` is the aligner's new name; `pbweave` in an existing
  project's `config.json` is read as `pbalign`. Its scores against GIAB
  on chr20 are those of pbweave (with pbdv: SNV F1 0.9984, indel 0.9502).
- New project key `assembler` (`hifiasm` by default, `pbhifiasm`
  optional; `ugc-wgw init --assembler`, and part of the `pblab`
  profile). pbhifiasm is PacBio's preview reimplementation of hifiasm:
  on four chr20 samples its contigs were sequence-identical to hifiasm
  0.25.0's for two members and one 47 kb contig apart for a third, in
  about half the wall time. It has no trio binning: a sample whose
  parents' reads are registered is refused with it.
- pbalign sends a read that fits two sequences of the reference equally
  well to the one that comes first in the FASTA. On GRCh38 such ties are
  rare; on a diploid assembly they are every stretch the haplotypes
  share, so the assembly stage keeps aligning reads to their own
  assembly with minimap2.

**`cohort_pangenome`: the memory of a chromosome's align task grows twice
as fast with the cohort** (32 GB plus 8 per Gb of haplotype sequence),
and the join task has a smaller rule of its own. A cohort of 200 members
on chr20 peaked at 145 GiB, above what 0.26.0 would have asked.

**Upgrading.** Nested stage inputs and policy rows that name
`ugc_wgw_pbweave_align` now name `ugc_wgw_pbalign_align`. pbdv needs a
GPU of compute capability 7.5 or newer. A `chrom_mem_gb_floor` raised
for a large graph cohort can go.

<details>
<summary>Details</summary>

- pbalign has neither `--strip` nor `--min-length`; the task removes the
  kinetics tags and, from a haplotagged input, `HP`/`PS`/`PC` in a
  `samtools view` pass.
- `ugc_wgw_pbhifiasm_assemble` has the hifiasm task's outputs and
  prefix; `hifiasm_threads` and `hifiasm_mem_gb` are its request. A
  cohort page warns `mixed_assemblers` when a graph cohort's members
  were assembled by both.
- The tie rule, measured: one sample's chr20 reads on its own diploid
  assembly give 17,361 MAPQ-0 reads on the first haplotype and 204 on
  the second with pbalign (minimap2: 8,922 and 8,704); with the
  haplotypes swapped in the FASTA, 446 and 17,132.
- New input `chrom_join_mem_gb_per_gb` (2); `chrom_mem_gb_per_gb` is 8
  (was 4). The third rung of the chr20 ladder (200 members): 30 hours
  on 48 cores, the serial construct step linear at about 170 s per
  haplotype.
- The smoke harness gained `run.sh eval pbalign` and `eval pbhifiasm`.

</details>

## 0.26.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.25.1; images, reference
entries and the miniwdl plugin unchanged.

**`cohort_pangenome` builds a chromosome's graph in four tasks, and the
SV graph can come from the cohort's first members.** One task ran
Cactus's four commands for a chromosome. On a cohort of 100 members (200
haplotypes of chr20) that was one job of 19 hours without a checkpoint,
more than half of it minigraph's construct, which adds one haplotype
after another and cannot be divided.

- The four commands are four tasks now, `ugc_wgw_cactus_chrom_construct`,
  `_map`, `_align` and `_join`, each with its own request. A task that
  fails or is killed is run again alone; the ones before it replay from
  the call cache. No Cactus command changed, and the default graph is
  the graph of before.
- New input `construct_members`: the first so many members, in the
  cohort's order, build minigraph's SV graph; every member is still
  mapped to it, aligned and joined. Unset, every member builds it. On
  four chr20 assemblies a member left out of the construct kept 99 % of
  its alleles of 50 bp or more outside satellite-rich stretches, which
  resolve differently for every member; that is one family and one
  chromosome, so compare on your own data before relying on it (the
  stage's page says how).
- The memory request of the align and join tasks grows with the cohort.
- The cohort page lists the members whose call rate in the graph VCF is
  low for their own cohort, not those below 0.90: the rate falls as a
  cohort grows, and a fixed limit listed half of a cohort of 100.

**Upgrading.** A row `ugc_wgw_cactus_chrom` in the site's `resources.tsv`
matches no task any more: replace it by `ugc_wgw_cactus_chrom_*`, or the
four tasks run with the catch-all's limit. An existing graph is not
rebuilt. A cohort submitted again replays its members' mappings and its
split from the call cache and builds the chromosome's tasks anew.

<details>
<summary>Details</summary>

- Requests: the construct 4 cores and 32 GB (`construct_cpu`,
  `construct_mem_gb`); the map task `chrom_cpu` cores, 16 GB plus 10 per
  mapping at once; align and join `chrom_cpu` cores and the largest of
  `chrom_mem_gb_floor`, `chrom_mem_gb_per_100mb` times the chromosome's
  length and 32 GB plus `chrom_mem_gb_per_gb` (4) per Gb of haplotype
  sequence in the chromosome's graph. Measured for chr20: the align step
  peaks at 33 GiB with 40 haplotypes and 55 GiB with 200.
- `construct_members` counts the cohort's first members; a cohort frozen
  from `ugc-wgw cohort rank --emit` has the ranking's order. It is
  refused outside 1 to the cohort's size before a job is submitted.
  Where none of those members has sequence on a chromosome, every
  haplotype of that chromosome builds its SV graph.
- What a run did is recorded: outputs `chrom_construct_genomes` and
  `construct_members_built`, the VCF header line
  `##ugc_wgw_cohort_pangenome_construct`, and a paragraph on the cohort
  page when the construct is not everyone.
- The members' call-rate listing: below the cohort's median by more than
  three scaled MADs (`low_outliers`, `low_bound` in the summary JSON).
  `pg_member_call_rate_min` stays as an absolute floor and defaults to 0;
  `--threshold pg_member_call_rate_min=0.9` gives the old listing. The
  page says what the rate is: the share of sites where both haplotypes
  of the member have sequence.
</details>

## 0.25.1

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.25.0; images and
reference entries unchanged. The miniwdl plugin is 0.7.0.

**Fix: a task killed for wall time or memory is no longer retried with
the request that was killed.** miniwdl retries a failed task on its own,
three times on the HPC backend, and asks SLURM for the same wall time and
memory each time. A task that needed three hours under a two-hour limit
therefore ran four times, eight hours in all, before the driver saw the
failure and doubled the limit; on a cohort that is every sample in
flight. Now the container backend looks at every failed try:

- Killed for time or memory: the limit is multiplied (by 2) before
  miniwdl's retry, so one run goes 2 h, 4 h, 8 h. At most
  `resource_retry_max` (2) escalations per task, counting those of
  earlier attempts.
- Killed with no escalation left, or at the site's memory cap, or
  refused by `sbatch`: no further job is submitted, and the failure
  message says which (`escalation exhausted`, `memory is at the site's
  cap`). Give the task a row in `resources.tsv`, then `ugc-wgw retry`.
- Any other failure is retried by miniwdl as before.

The request a task finished with is still learned for the project.
Nothing to do on upgrade, and no workflow changed: nothing recomputes.
Tested with miniwdl run through the backend against stand-ins for
`sbatch` and `scontrol`, not yet on a cluster.

<details>
<summary>Details</summary>

- A kill is recognised from the try's own job: its `slurm-<jobid>.out`
  (`DUE TO TIME LIMIT`, `oom_kill`), its state from `scontrol show job`
  (`TIMEOUT`, `OUT_OF_MEMORY`), `sbatch`'s exit status (253, 137).
- Memory escalation now stops at `TASK_MEMORY_MAX`; under miniwdl-slurm
  it had no limit and a doubling past the node was left for `sbatch` to
  refuse. A request a policy row put above the cap is not capped.
- `resource_retry_max` 0 also means a killed task runs once.
- New keys `[ugc_wgw] resource_retry_factor`, `resource_retry_max` in
  the rendered `miniwdl.cfg`; the driver passes the project's values per
  run.
- The run's `workflow.log` has `ugc-wgw resource escalation applied`
  per escalation and `ugc-wgw resource kill not resubmitted` when one
  was not possible; the run report marks such changes `(in run)`.

</details>

## 0.25.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, as 0.24.0; the miniwdl plugin
(0.6.0) and the reference entries unchanged. Images: kanpig 2.0.2 is new
(ours, mirrored); the bundle ships it.

**New: the structural variants of a pangenome graph genotyped in every
member of a cohort** (stage `cohort_graph_gt`, optional). A graph is
built from a subset of a cohort, so its variants have genotypes for the
assembled members only. This stage takes the graph's sequence-resolved SV
alleles (50 bp to 10 kb) as a fixed list of sites and genotypes every
member at them from the alignment the read-based track already wrote,
with kanpig. It writes one cohort VCF with a column per member and allele
frequencies over the whole cohort, and, for the members that are in the
graph, compares the genotype from the reads with the genotype from the
assembly.

- Nothing changes for a project until its `config.json` names
  `graph_gt_cohort`, the cohort whose graph is genotyped. The stage then
  runs like any other (`submit --stage cohort_graph_gt`) once that
  cohort's `cohort_pangenome` has succeeded.
- A member's pileup index is kept by the call cache: genotyping the same
  cohort against a later graph reads no BAM again.
- It is genotyping, not discovery, and a table with a measured error, not
  a truth set. On the test data the reads and the assemblies agree at 92%
  of the genotypes outside tandem repeats and excluded regions, and at
  about 80% inside tandem repeats, where the two write the same allele
  differently. The stage reports the comparison by context.
- No per-sample task changed: nothing recomputes on upgrade.

<details>
<summary>Details</summary>

- Outputs: `graph_gt_vcf`, `graph_gt_sites_vcf`, `graph_gt_members`,
  `graph_gt_concordance`, `graph_gt_skipped`, `graph_gt_summary`,
  `member_vcfs`, `plups`; a section on the cohort page; `ugc-wgw export
  --domains graph_gt`.
- Every site carries `IN_TR` (inside a tandem repeat of the TRGT
  catalogue) and `IN_EXCL` (inside a region of the SV caller's exclusion
  list). Alleles over 10 kb are listed with `SKIP=too_long` and not
  genotyped.
- The planner's first prerequisite outside a stage's own cohort; the
  guide's chapter 01 describes how the read-based and the assembly track
  relate.
- A new summary threshold, `graph_gt_missing_excess_max` (0.05): the
  cohort page lists members whose share of uncalled sites stands out.
- Why kanpig and not an alignment to the graph: on the test data the two
  were equally accurate on ordinary sites and the graph route cost about
  340 times the CPU.

</details>

## 0.24.0

Built on PacBio HiFi-human-WGS-WDL **v4.1.0** (`89c813a1`) and its
reference data container `GRCh38_GIABv3`, unchanged from v4.0.0; the
miniwdl plugin (0.6.0) and the reference entries unchanged. Images: sawfish
2.3.1, paraphase 4.1.0 and fibertools 0.13.0 are new; the bundle ships
them.

This release follows upstream's v4.1.0. Nothing changes for results that
exist; a sample processed with it gets the new tool versions.

**Upgrading**

- Results of earlier versions stay valid and are read with
  `--any-version`. Every upstream task has a new call-cache key, so a
  sample submitted again recomputes its whole per-sample stage.
- **Do not submit the `assembly` stage again for samples that have an
  assembly**: it would assemble again. Submit what follows by its stage
  name with `--any-version`.
- Paraphase 4.1.0 assigns haplotypes to genes differently in TNXB, OTOA,
  CHRNA7 and CATSPER2 and adds two targets. A cohort that mixes members
  of 0.23 and 0.24 mixes two schemes in those regions.
- Delete `<prefix>/profiles/eval-sawfish23.json`, and `sawfish_image`
  keys in a project that used it: the input no longer exists.
- `sawfish_discover` now asks for 32 threads and 32 GB by itself (16 and
  128 before). A site policy row written for the old request should be
  lowered: sawfish 2.3 peaks near 4 GB.

<details>
<summary>Details</summary>

- **Upstream v4.1.0** reformatted every workflow file, bumped sawfish
  (2.3.1) and paraphase (4.1.0), added an optional fibertools step, memory
  inputs for the BAM merge and the joint sawfish call, and a new Google
  Cloud backend name. Its reference data is that of v4.0.0.
- **Fibertools** (`run_fibertools`, default false; for Fiber-seq data, the
  reads must carry m6A calls) is mirrored as upstream wires it: the tagged
  BAM is `aligned_hifi_reads` and feeds HiPhase and what follows; the
  callers before it keep the untagged BAM, which the `upstream` stage then
  also writes as `discover_aligned_bam`, and which a joint sawfish call is
  given. It works on a BAM given instead of reads and with pbweave too.
  Not verified on data with m6A calls; on reads without them the step
  succeeds and adds nothing, and nothing checks for them.
- **`pbsamoa_merge_mem_gb`** (32) is upstream's new input for the BAM
  merge; a site policy row for `pbsamoa_merge` still decides on the HPC.
- **The sawfish override is gone.** Our copy of the sawfish tasks made the
  image an input (2.3.0 by default since 0.17.0); upstream's own task now
  pins 2.3.1. A sample page's tool table names the sawfish that ran (it
  showed 2.2.1 since 0.17.0).
- `ugc_wgw_singleton` records `humanwgs_singleton` 4.1.0.

</details>

## 0.23.4

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

Two changes for sites in production: the identity check finds mildly
contaminated samples, and the installer no longer renders a configuration
without the site's values. No workflow changed; nothing has to be run
again, the pages and pass lists change at the next `ugc-wgw summary`.

**Upgrading:** pass `--site <site file>` to `install-bundle.sh` once more.
It is kept as `<prefix>/site.cfg` and read from there afterwards.

<details>
<summary>Details</summary>

- **`related_hub` counts a member's partners from a relatedness of 0.1**
  (new threshold `related_hub_relatedness_min`; it was 0.2, the level of
  the `related` warning). A contaminated or mixed sample looks related to
  many members; a mild one has its partners between 0.1 and 0.2 and was
  only warned as `related`, with an innocent partner beside it. The pass
  lists (`--pass-on identity`, `all`) change accordingly. `ugc-wgw cohort
  rank` counted from 0.1 already.
- **A sample page's "closest relative"** is the closest member that is
  not such a hub, or none, with a line naming the hub. A contaminated
  sample is otherwise the closest relative of nearly everyone.
- **`install-bundle.sh` keeps the site file** as `<prefix>/site.cfg` and
  reads it when `--site` is not given. An install without `--site` into a
  prefix that was installed with a partition or an account, and has no
  kept file yet, is refused: until now it rendered `miniwdl.cfg` without
  account, partition, scratch variable and task limits, silently.

</details>

## 0.23.3

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

A driver fix for projects that have been upgraded: with `--any-version`
a stage could be given the outputs of an older run of the stage before
it. No workflow changed.

<details>
<summary>Details</summary>

- Across versions the driver chose the successful run with the highest
  attempt number, and attempts start at 1 in every version. A stage with
  three attempts at an old version and one at a new version was read
  from the old one. The latest run across versions is now the one that
  ended last; within a version the attempt number decides as before.
- `ugc-wgw summary` and `ugc-wgw export` chose by end time already and
  were not affected.
- A cohort stage that was run with `--any-version` after the stage it
  reads had been run again at a newer version should be run once more.

</details>

## 0.23.2

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

A fix for large cohorts: `cohort_methyl` could not submit its summary
task for 864 members (`sbatch: error: Batch job submission failed:
Pathname of a file, directory or other parameter too long`). Its outputs
are unchanged; a failed run is submitted again and replays its per-member
tasks from the call cache.

<details>
<summary>Details</summary>

- miniwdl binds every input file of a task into its container, and the
  bind list is part of the command line given to `sbatch`. Slurm refuses a
  submit line above 1 MB by default (`max_submit_line_size`), which at
  this pipeline's path lengths is about 3,400 files in one task. The
  summary took four small files per member.
- New task `ugc_wgw_files_bundle`: one array of files as one tar whose
  entries keep the array's order. The members' events, counts, reports
  and cell-type estimates reach the summary as four tars.
- The troubleshooting chapter describes the limit: about 3,400 members
  for a task with one file per member, about 1,700 for one with a VCF and
  its index per member.

</details>

## 0.23.1

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

`cohort_mqtl` reports what a first whole cohort showed it should: islands
instead of pairs, a null to judge inflation by, and repeat effects in a
unit a repeat spans. Only this stage and its page section changed; a
result of 0.23.0 stays valid and is drawn the new way.

<details>
<summary>Details</summary>

- **`mqtl_islands`**: one row per CpG island with a pair at the
  false-discovery rate, its lead pair and how many of its pairs stand.
  Variants on one haplotype are in linkage, so pairs overcount; the
  cohort page lists islands.
- **A null from far pairs.** Each tested island is also tested against
  ten variants at least 5 Mb away on its chromosome. Their inflation
  factor (`lambda_far`) and share beyond the 5 % point (`far_p05_share`)
  say whether relatives, population structure or a batch inflate the
  test. The factor of the tested pairs stays in the summary; real
  associations raise it too.
- **A repeat's effect is in methylation points per base pair** of the
  member's mean allele length (`points per bp`), no longer per 100 bp.
- The page warns when the blood cell fractions or the ancestry
  components are not in the model (a `cohort_methyl` run from before
  0.20.0 has no cell-type table: rerun it, then this stage), and says
  that small variants are not tested, so a lead variant marks a
  haplotype.
- `gather_mem_gb` defaults to 8.

</details>

## 0.23.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

A new optional cohort stage, `cohort_mqtl`: are structural variants and
tandem-repeat lengths associated with the methylation of the CpG islands
next to them? It runs last in both read-based modes from what
`cohort_merge` and `cohort_methyl` wrote; no other stage waits for it and
nothing changes for existing results. A research screen, not a diagnostic
result.

<details>
<summary>Details</summary>

- **The methylation matrix.** One table, a row per CpG island and a
  column per member, from the members' scored profiles (`mqtl_matrix`),
  with the covariates beside it (`mqtl_covariates`).
- **The test.** Per region shard, every autosomal island with enough
  covered members and some spread, against every structural variant
  (carrier dosage) and tandem repeat (mean allele length) within 100 kb
  that enough members carry. Methylation is rank-normalised; sex, the
  ancestry components of `cohort_qc` and the blood cell fractions of the
  deconvolution are covariates where every member has them; Student's t
  and Benjamini-Hochberg over the run. Standard-library Python and
  bcftools in an existing image.
- **Outputs.** Every tested pair with r, t, p, q and the effect in
  methylation points (`mqtl_pairs`), the pairs at the false-discovery
  rate (`mqtl_top`), and a summary with the inflation factor
  (`mqtl_summary`); a section on the cohort page; `ugc-wgw export
  --domains mqtl`.
- **Limits.** Nothing is tested below 40 members with a profile (the
  tables then hold their headers and a note); autosomes only; cis only;
  CpG islands only. Relatives and population structure raise the
  inflation factor shown on the page; `exclude_ids` leaves members out.

</details>

## 0.22.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

`cohort_pangenome` maps each member in a job of its own and measures how
the graph grows. A graph cohort nested in a larger one no longer maps its
members twice, so graphs of several sizes can be built from one cohort,
and no large-memory node is needed for the mapping. Only this stage
changed; a project that set `split_cpu`, `split_map_cores` or
`split_mem_gb` for the old split task should remove them.

`ugc-wgw cohort rank` is fixed for cohorts with a contaminated sample: a
ranking made with 0.21.0 should be made again.

<details>
<summary>Details</summary>

- **One mapping job per member.** `ugc_wgw_cactus_refgraph` builds the
  reference-only graph once per reference; `ugc_wgw_cactus_map` maps one
  member's two haplotypes to it (8 cores, 60 GB plus 15 times the member's
  gzipped FASTAs; about 85 GB for a whole genome); `ugc_wgw_cactus_split`
  gathers the alignments and bins the contigs by chromosome. The result
  is the same as when one task mapped every haplotype: contig table,
  split log, per-chromosome FASTAs and alignments were compared file by
  file. A member's mapping is kept in the call cache for every cohort it
  is in. `split_map_cores` (default 8) is now the mapping job's cores,
  `map_mem_gb` is new, and `split_cpu` and `split_mem_gb` default to 16
  and 64.
- **Growth curves.** `ugc_wgw_pangenome_growth` runs panacus (in the
  Cactus image) on every chromosome's graph: how many base pairs and nodes
  exactly c members carry, for all their sequence and for what the
  reference lacks, and the cumulative amount in the cohort's order
  (`chrom_growth`). The cohort page draws the expected growth for members
  drawn at random, the core, and the cohort's own order, with a table of
  what one more member adds at a few sizes.
- **`cohort rank` leaves contaminated samples out.** A contaminated or
  mixed sample has a raised relatedness to everyone of its population and
  the most structural-variant alleles, so the ranking took it first and
  held most of the cohort back as its relatives. A member related (0.1 or
  more, `--related-min`) to ten members or more without a pedigree link
  is now not ranked and holds nobody back, as the cohort page's
  `related_hub` flag already said; `--threshold related_hub_min=N` moves
  the count.
- **A ladder of nested graph cohorts** is described on the
  `cohort_pangenome` page of the guide: cohorts frozen as prefixes of
  `ugc-wgw cohort rank`'s ranking, built on one chromosome first.

</details>

## 0.21.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

The `assembly` stage keeps more of what it computes, and a new command
chooses the members of a pangenome graph. The stage's two expensive tasks
change, so **a sample assembled with an earlier version is assembled
again at 0.21.0**; this is the one such change, made before the stage is
run on whole cohorts. The read-based stages are untouched.

<details>
<summary>Details</summary>

- **`assembly` keeps the primary contigs.** hifiasm writes them beside
  the two haplotypes in the same run; they are now outputs
  (`primary_fasta`, `primary_stats`): one more contiguous assembly per
  person that switches between the haplotypes. HiFi-only samples; hifiasm
  writes none when it trio-bins.
- **The reads on the sample's own assembly, kept, with methylation.** The
  stage aligns the reads back to the two haplotypes for HMM-Flagger. They
  are now taken from the read BAMs as FASTQ with their `MM`/`ML` tags, so
  the alignment has base qualities and 5mC; it is an output by default
  (`read_alignment_bam`, about the size of the read BAMs;
  `keep_read_alignment = false` turns that off), without minimap2's
  secondary alignments. The placements, and Flagger's result, are the
  same as before. `methbat pileup` writes `asm_cpg_pileup_bed` from it:
  5mC per CpG in assembly coordinates, including sequence the reference
  lacks.
- **`ugc-wgw cohort rank <cohort_id>`.** Orders a cohort's members for a
  pangenome graph by the structural variants each adds to the ones before
  it, from the read-based SV merge the cohort already has: common alleles
  first, relatives of an earlier pick held back, chosen members (trio
  children, a control) placed first on request. It writes the ranking,
  saturation curves (the ranking against members drawn at random, per
  frequency class), how much of a member outside the first 20 to 400 is
  already covered, and a page. `--emit K --pass-list FILE` writes the
  first K that passed assembly QC, so graph cohorts of different sizes
  are nested.
- **Measured and not adopted:** pbweave for the alignment to the own
  assembly. It is 35 times faster there, but where the two haplotypes are
  identical it sends every read to the first one, which distorts both
  Flagger and a methylation pileup.

</details>

## 0.20.1

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

A documentation release: the frames around grouped steps in the guide's
diagrams lose Mermaid's default pale-yellow fill. Workflows, driver and
results are those of 0.20.0; a site that runs 0.20.0 has no reason to
install this one, and a site still on 0.19.0 can install it in place of
0.20.0 with the same commands.

<details>
<summary>Details</summary>

- **Diagram frames.** A frame (a scatter, a conditional section, a mode,
  a machine) now has a grey border and no fill, in the hand-written
  diagrams and in the generated call graphs, on light and dark pages.
  `scripts/wdl-graph.py` writes the class for every section it draws, and
  its test checks that none is left out.

</details>

## 0.20.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0), the
images and the reference entries unchanged.

Cell-type composition becomes a result of `cohort_methyl`: a table, a
section on the cohort and sample pages, and a flag for a member whose
composition is unlike the cohort's. The guide is reorganised (a page per
stage, a QC flag reference, a chapter on reading the pages) and its
diagrams are coloured. An existing project runs `ugc-wgw upgrade
--install`, then `submit --stage cohort_methyl --any-version` once per
cohort to get the composition; commands on a project whose samples ran at
an earlier version need `--any-version`, and the driver now says so.

<details>
<summary>Details</summary>

- **Cell-type composition.** `cohort_methyl` runs `methbat deconvolve` for
  every member by default (`run_deconvolve`; a minute and 2.5 GB per
  member, measured on 50 genomes) against the shipped atlas of 39 cell
  types, and writes `<cohort>.methyl.<ref>.deconvolution.tsv`: a row per
  member, a column per cell type, with MethBat's residual and raw
  fraction sum. The cohort page shows a ribbon with one column per member,
  the cohort's composition per cell type, the members' spread and the
  members far from the cohort; a member's page shows its fractions beside
  the cohort's medians; `ugc-wgw export --domains methyl` copies the
  table. New advisory flag `cell_composition_outlier` (thresholds
  `cell_composition_mad_max` 4 and `cell_composition_distance_min` 0.25):
  another tissue or sample type, a cell line, contamination or an unusual
  blood picture; relative to the cohort, so a saliva cohort is judged
  against saliva. Checked on both sides: whole-blood samples come out as
  granulocytes, T cells and monocytes, and the Genome in a Bottle
  lymphoblastoid lines as 59 to 78% B cells. An estimate for research,
  not a blood count: fractions of a few percent in unrelated tissues are
  the method's noise. The per-sample digests are untouched.
- **pblab on production genomes** (measured with 0.19.0 on 50 genomes at
  about 20x): the whole joint run cost 20.5 core-hours per sample against
  about 83 with pbmm2 and Parabricks; pbweave 4 min 15 s and 1.7
  core-hours per sample, pbdv 5 min 52 s on 16 cores and one GPU. A
  fourth comparison on chr20 (pbweave with DeepVariant) scores and
  differs exactly as pbweave with pbdv: what the route changes is the
  aligner's, and pbdv reproduces DeepVariant. The defaults stay pbmm2 and
  DeepVariant.
- **Driver fixes.** A stage blocked on runs that exist only at another
  version says so and names `--any-version`. `submit --rerun` started a
  stage twice when the stage had no run at the running version; it starts
  once. A profile's `input_thresholds` reach the project (they were
  accepted and dropped).
- **Guide.** One page per stage under `docs/guide/stages/` with chapter 08
  as the index; chapter 13, every QC flag in tables (what raises it, the
  threshold, what to do); chapter 14, reading the cohort and sample pages
  section by section; an operator and an analyst path in the index.
  Diagrams carry colour as well as shape (per-sample stage blue, cohort
  stage amber, optional dashed, data grey, result green, decision violet;
  in the generated call graphs this pipeline's tasks teal, upstream's
  grey), readable on light and dark pages.

</details>

## 0.19.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0)
unchanged; one new image of ours, `pblab` (PacBio's pblab release 20261021
on upstream's base image); the reference entry `ugc-wgw-tr` moves to 0.2.0.

PacBio's preview aligner and small-variant caller, pbweave and pbdv, can be
chosen per project in the place of pbmm2 and DeepVariant; the defaults do
not change. The tandem-repeat stage is corrected after its first cohort of
864 genomes, and a finished stage can be run again with `submit --rerun`.
An existing project runs `ugc-wgw upgrade --install` (the reference map
names a new table) and, where `cohort_tr` has run, `submit --stage
cohort_tr --any-version` once.

<details>
<summary>Details</summary>

- **pblab's tools as a project choice.** PacBio's pblab release 20261021
  (every tool marked Preview) ships pbweave, an aligner, and pbdv, a
  reimplementation of DeepVariant 1.10.0's PacBio model. New project key
  `aligner: pbmm2|pbweave` (`init --aligner`) and two more values of
  `deepvariant`, `pbdv` (one GPU) and `pbdv-cpu`; either works alone, and
  the profile `pblab` sets pbweave and pbdv. They run inside `singleton`
  and `upstream` with the same outputs and names, so every later tool
  reads their BAM and VCF unchanged; a default project's inputs and call
  cache do not change. Each run's manifest records the aligner and caller
  (`tools`), the sample page names them, and a cohort that mixes sets
  shows the warning `mixed_tools`. Measured on chr20 of the GIAB trio:
  against the HG002 v5.0q truth, SNV F1 0.9985 (DeepVariant), 0.9985
  (pbdv on the same alignments) and 0.9984 (pbweave + pbdv), indel 0.950
  for all three, SV 0.928; pbdv's calls differ from DeepVariant's in a
  handful of records per 94,000. With pbweave, calls agree inside the
  benchmark regions (99% of small variants, SV F1 0.98) and differ in the
  centromeric and duplicated sequence no benchmark scores (54% of small
  variants shared there), so one cohort should stay on one aligner. Speed,
  from PacBio's figures for a 60 Gb genome: alignment 30 s instead of 15
  minutes on 64 cores, calling under 3 minutes on one GPU. The defaults
  stay pbmm2 and DeepVariant until whole genomes have been compared.
  `tests/smoke/run.sh eval pblab` and `tests/smoke/compare_runs.py` make
  that comparison.
- **`cohort_tr` after its first production cohort.** The cohort page
  listed every screen row with any class, note or borderline value (30,482
  rows for 864 members); it now lists the pathogenic and intermediate rows
  and the calls in doubt, and counts the rest per locus. A locus can be
  `not_assessable`: ADTKD_MUC1's thresholds count a cytosine tract inside
  one repeat unit, not units, so its alleles are reported and nothing is
  classed (reference table columns `assessable`, `assessable_note`). The
  per-locus table separates `below_pathogenic` (loci without a benign
  maximum) from "above benign" and marks a locus
  `threshold_or_frame_suspect` when more than a fifth of the alleles fall
  above or below the benign range. `hom_call` is written only on a
  homozygous pathogenic or intermediate call. `tr_outlier_count_high` uses
  scaled MADs (62 flagged members of 864 become 29); the count follows
  ancestry and depth before it says anything about a sample. Measured
  cost at 864 members: half a core-hour.
- **`ugc-wgw submit --stage S --rerun`** starts a new attempt of one stage
  for the selected subjects whose latest run succeeded (a changed
  `stage_inputs` value, reference or threshold). A per-sample stage needs
  `--samples`; the call cache still replays unchanged tasks; later stages
  that already succeeded are named in order and left alone.
- **The cohort page's side list holds every member** (it stopped at 200),
  each with a dot for its QC status, under a box that narrows the list by
  id, status or flag name.
- Release notes: each version is now a "Built on" paragraph, a short
  summary with anything an existing project has to do, and the details
  folded.

</details>

## 0.18.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0)
unchanged; two new reference entries (`ugc-wgw-tr`, `ugc-wgw-truth`); one
new image, used by the smoke test only.

A new optional stage, `cohort_tr`, screens the 73 disease loci of the TRGT
catalog per member against STRchive's thresholds, gives every locus its
allele-length distribution and lists expansion outliers across the cohort;
it is a research screen, not a diagnostic result. `tests/smoke/run.sh
validate` scores the smoke's HG002 against the Genome in a Bottle v5.0q
benchmark on chr20 (SNV F1 0.9985, indel 0.950, SV 0.928). An existing
project runs `ugc-wgw upgrade --install` first, since the stage reads two
new reference-map keys; no per-sample run or digest is rebuilt.

<details>
<summary>Details</summary>

- **A new stage, `cohort_tr`**, from the merged TRGT VCF and trgt-lps table
  of `cohort_merge` alone (no per-sample task, optional: nothing waits for
  it). The 73 named disease loci of the TRGT catalog are screened per
  member against STRchive's thresholds (STRchive v2.4.4, CC BY 4.0): copies
  of the pathogenic motif per allele, a class (`normal`, `intermediate`,
  `pathogenic`, the gaps by name), the fit to the locus's inheritance,
  notes such as an expansion of another motif. Every locus of the catalog
  gets its allele-length distribution and spectrum, an in-house resource,
  and the members whose longer allele is far above the cohort's and rare
  in it are listed as expansion outliers (at least 50 bp and 5 scaled MADs
  above the median, never less than five repeat units, a common long
  allele listing nobody). The cohort page gains a Tandem repeats section
  and the advisory flag `tr_outlier_count_high`; `ugc-wgw export --domains
  tr` copies the tables. A research screen, not a diagnostic result: no
  flag is raised for a class. The per-sample digests are untouched, so
  nothing is rebuilt. trgt-denovo is not part of the stage.
- **`tests/smoke/run.sh validate`** scores the smoke's HG002 against the
  Genome in a Bottle HG002 v5.0q benchmark on chr20, small variants with
  aardvark and structural variants with truvari (bench, then refine), for
  the standalone and the joint route, and `tests/smoke/VALIDATION.md`
  keeps the rows per release. First scores (DeepVariant 1.10.0, sawfish
  2.3.0, 48.7x): SNV F1 0.9985 for DeepVariant's own call set and 0.9977
  for the member's slice of the GLnexus joint VCF, indel F1 0.950 and
  0.939, SV F1 0.928. The chr20 truth slices ship as a reference entry.

</details>

## 0.17.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0) and the
reference entries unchanged; no new image.

Fixes from the first production cohort of 864 members, and sawfish 2.3.0 as
the default structural-variant caller (calls identical to 2.2.1's on three
genomes, at a fraction of the time and memory). Identity QC gains
`related_hub`, which fails a contaminated sample instead of excluding
everyone it resembles; haplogroups are counted for runs that predate 0.15.0;
`upgrade` moves the reference map too, and `submit` refuses a map that lacks
a key. Existing results are untouched: run `ugc-wgw upgrade --install`, then
`summary` and `export` again.

<details>
<summary>Details</summary>

- **sawfish 2.3.0 is the default** for structural-variant discovery and
  calling (upstream v4.0.0 pins 2.2.1). On three whole genomes the call
  sets were identical to 2.2.1's, record for record, with `discover` at
  6 minutes and 3.6 GB instead of 28 minutes and 68 GB. Every per-sample
  run started after the upgrade uses it; existing results are untouched.
- **Identity: `related_hub`.** A member related, without a pedigree link,
  to ten or more others (`related_hub_min`) is a contaminated or mixed
  sample, not kin: it fails, and its pairs no longer count against its
  partners. On an 864-member cohort two such samples had excluded about
  600 members from the identity pass list.
- **Mitochondria.** For members whose runs predate 0.15.0 the most
  abundant mitorsaw haplotype is the major one, so the haplogroups that
  `cohort_merge` classifies for them are counted on the cohort page and in
  `mito.freq.tsv`.
- **Methylation.** `ugc-wgw export --domains methyl` copies the comparison
  files, and the cohort page says where each comparison's differing regions
  lie (chrX, chrY, autosomes): the default `XX:XY` pair is a check as much
  as a result.
- **Moving a project to a new version.** `ugc-wgw upgrade --install` now
  moves the rendered reference map with the engine paths; every command
  refuses a project whose paths or map belong to another installed
  version, and `submit` refuses a reference map that lacks a key the
  stage's workflow reads, naming the keys, instead of failing inside the
  engine.
- **Summaries.** `summary` and `export` write each per-sample digest as it
  is built and show progress, so an interrupted rebuild of a large cohort
  resumes where it stopped (`--jobs N` builds in parallel).

</details>

## 0.16.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0)
unchanged; no new image; one new reference entry, `ugc-wgw-methyl` 0.1.0
(MethBat's imprinting regions, a CpG-island gene map generated from GENCODE
50, the nanomix cell-type atlas).

A new stage, `cohort_methyl`, builds the cohort's methylation background
with MethBat and scores every member against it: outlier regions by gene,
group comparisons, an imprinting screen. Samples can now enter as an aligned
BAM or as pre-called VCFs, each kind with its own stage sequence. `ugc-wgw
upgrade --install` moves a project to another installed version. On first
use the state database moves to schema 4, and every per-sample digest
rebuilds once.

<details>
<summary>Details</summary>

- **A new stage, `cohort_methyl`.** MethBat 1.1.0's cohort layer, from
  upstream's image: a background profile of the cohort from the members'
  MethBat profiles, labelled by the resolved sex group and any sample-sheet
  columns the project names (`methyl_label_columns`); every member's 5mC
  pileup scored against it (Hypo- and Hyper-methylated regions, allele-
  specific methylation gained or lost, with z-scores); group comparisons
  (`XX:XY` by default); the imprinting regions of every member labelled by
  `methbat report` (made per sample since this release, inside the stage
  for older runs: no per-sample re-run); every region annotated with its
  genes and type from the shipped map; optional joint segmentation and
  cell-type deconvolution. The analyst's file is
  `<cohort>.methyl.<ref>.events.tsv`, every member's events sorted by gene;
  the cohort page gets a Methylation section (labels, events per member,
  the genes with the most members carrying an event, recurrent regions, the
  imprinting screen, comparisons), the sample page its imprinting table;
  `ugc-wgw export --domains methyl` copies the stage's tables. New advisory
  flags `imprinting_anomalous` and `methyl_outlier`. Digest schema 5: every
  per-sample digest rebuilds once.
- **Three entry kinds, derived from the sample sheet.** `hifi_reads` as
  before (`reads`); `aligned_bam` alone (`bam`): alignment is skipped, the
  BAM is checked against the installed reference (contigs and lengths,
  index, sort order, a read group named after the sample id, methylation
  tags) and used by every caller;
  `aligned_bam` with `small_variant_vcf` and `sv_vcf` (and `gvcf`; `vcf`):
  calling is skipped too, the new stage `intake` makes what phasing needs
  (checks, depth, the sex resolution, the VCFs' sample column renamed) and
  the sample enters at `downstream`. The sheet rules are explicit refusals;
  each member runs its own stage sequence in both cohort modes; joint mode
  needs a gVCF from every member unless `--allow-standalone-members`.
  `samples rebase <id> --from-run RUN [--with-vcfs]` registers a member's
  own earlier aligned BAM (and VCFs) as its inputs, so a tool change after
  alignment costs one `downstream` per member. Run manifests name the
  external files and the producing programs; the pages mark
  `external_input`. The database schema moves to 4 on first open.
- **`ugc-wgw upgrade --install <root>/current`** moves a project to another
  installed version (the engine paths and the reference map; the previous
  `config.json` is kept), and every command first checks that the project's
  paths are one installed version, the running driver's, stopping with the
  remedy instead of failing late in a stage.

</details>

## 0.15.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0)
unchanged; one new image, haplogrep3 3.3.2, and one image for evaluation
only, PacBio's sawfish 2.3.0_build1.

Each sample gets a diploid mitochondrial call set and a haplogroup
(mitorsaw's haplotypes collapsed, haplogrep3 for the classification), and
the cohort stages merge and count them. A result change: chrM leaves the
cohort small-variant VCF and its frequencies, and the mitochondrial sets
take its place. A tool version ahead of upstream can be tried on a copy of
the data first (`run.sh eval`, here sawfish 2.3.0). An existing cohort needs
no per-sample re-run; every per-sample digest rebuilds once.

<details>
<summary>Details</summary>

- **A diploid mitochondrial call set per sample.** mitorsaw writes one
  genotype entry per haplotype it finds (`0|1|1|1`), which no VCF consumer
  merges or counts. After mitorsaw, `singleton` and `upstream` collapse
  those entries to a diploid genotype (nallo's rule: every haplotype
  alternate `1/1`, mixed `0/1` heteroplasmic, `VAF` the read fraction),
  split the records at 50 bp into small variants and SVs, and write one
  haploid column per haplotype for haplogrep3, which assigns each a
  haplogroup against PhyloTree 17's forensic update (`phylotree-fu-rcrs@1.3`;
  PhyloTree 17 is also installed). The sample's haplogroup is its most
  abundant haplotype's; the sample page shows every haplotype with its
  haplogroup and quality. A re-run of an older sample replays everything
  but the two new tasks from the call cache.
- **chrM leaves the cohort small-variant VCF.** GLnexus no longer merges
  DeepVariant's diploid chrM records (they counted heteroplasmies as
  nuclear alleles): a result change for anyone who read chrM from the
  cohort set or from `cohort_freq`. Instead `cohort_merge` merges the
  members' collapsed mitochondrial sets (`cohort_mt_small_variant_vcf`,
  `cohort_mt_sv_vcf`; a member without the variant is `0/0`, stated in the
  header) and gathers every member's haplogroups into one table; a member
  whose run predates this release is collapsed and classified inside the
  stage from its mitorsaw outputs, so an existing cohort needs no
  per-sample re-run. `cohort_freq` counts the mitochondrial sets without
  sex strata (`AC_Het` heteroplasmic members, `AC_Hom` homoplasmic) and
  the frequency summary gains the `mt_small_variants` and `mt_svs`
  resources; the cohort page gets a Mitochondria block with the haplogroup
  counts and the heteroplasmic sites per member; `ugc-wgw export` fills
  `mito.tsv`'s haplogroup columns and writes `mito.freq.tsv` (haplogroups
  and macro-haplogroups per stratum). Digest schema 4: every per-sample
  digest rebuilds once.
- **Evaluating a tool version ahead of upstream.** `workflows/overrides/sawfish.wdl`
  is upstream's sawfish task file with the image as a task input, and the
  profile `eval-sawfish23` sets PacBio's sawfish 2.3.0_build1 for
  `singleton`, `upstream` and `cohort_call`; `tests/smoke/run.sh eval
  sawfish23` runs a second project on the smoke data with it and compares
  the SV sets (truvari) and the sawfish tasks' resources with the
  production project's. Production behaviour is unchanged; the override
  changes the sawfish task digest once, so a re-run of an older sample
  recomputes sawfish onward (guide 12).
- The identity pass list (`summary --pass-on identity`) keeps a pair the
  sheet declares (parent and child); only undeclared relatives and
  duplicates drop their later member.

</details>

## 0.14.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0)
unchanged; one new image, somalier 0.3.7, and one new reference bundle,
`ugc-wgw-qc` 0.1.0.

A new stage, `cohort_qc`, relates every pair of members with somalier,
checks the pedigree and the sex and projects ancestry; it never blocks the
stages after it. The sex a run uses is resolved from the sheet, the coverage
and chrX before sawfish and TRGT see it. `ugc-wgw export` writes the
cohort's numbers as TSV tables, one per domain. Releases can ship as delta
bundles that carry only the images the previous one lacked.

<details>
<summary>Details</summary>

- **A new stage, `cohort_qc`.** somalier relates every pair of members from
  one 200 KB genotype sketch per member (made by `singleton`/`upstream`
  since this release, or by the stage itself from the aligned BAM for
  members whose run predates it), checks the sheet's pedigree, calls sex
  from chrX heterozygosity and projects the members onto the 1000 Genomes
  superpopulations when that set is installed. Minutes at any cohort size,
  first of the cohort stages in both read modes, and the one stage that
  never blocks the stages after it. The cohort page gets an Identity
  section and the flags `duplicate` and `pedigree_mismatch` (fail),
  `related` and `het_outlier` (warn); `summary --pass-list --pass-on
  identity` writes the members to freeze from; `cohort freeze` warns about
  known duplicates.
- **The sex a run uses is resolved before sawfish.** The sample sheet's sex
  (now also `M`/`F`, `XX`/`XY`, `1`/`2`) is taken when given, else
  mosdepth's coverage inference, else somalier's chrX call; sawfish and
  TRGT take that value, so an XY sample whose coverage inference came back
  empty is no longer called as XX silently. Every source is kept: the
  manifest's `sex` block, the digest's identity block, the pages' sex
  columns; `sex_mismatch` names the disagreeing sources and
  `sex_not_inferred` fails when no source could sex the sample. A re-run of
  an older sample replays every other task from the call cache.
- **`ugc-wgw export --cohort ID`** writes the cohort's numbers as TSV files,
  one per domain (members, coverage, variants, phasing, Paraphase copy
  number, StarPhase diplotypes, HLA alleles, mitochondria, assembly, and
  copies of `cohort_qc`'s tables), with frequencies per stratum (`ALL`, sex,
  the ancestry projection) and an `export_manifest.json`. The cohort page's
  new "Targeted callers" section draws from the same computation. Digest
  schema 3 carries the per-gene rows; `mito_unexplained_high` warns on
  mitorsaw's unexplained fraction; StarPhase's `./.`, `NO_MATCH` and
  `Multiple` count as uncalled.
- **Delta bundles and one copy of each SIF per prefix.** `make-bundle.sh
  --images delta --base <previous manifest>` ships only the images the
  previous bundle did not carry (about 10 MB plus the changed SIFs instead
  of 27 GB); the installer keeps a content-addressed SIF store under the
  prefix and hardlinks every version's images into it (`--dedupe-sif`
  converts older versions; `--verify-only` reports what is shipped, in the
  store or missing). A delta needs its base installed; the full tar stays
  on the share for new sites.

</details>

## 0.13.1

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin (0.6.0) and the
image manifest unchanged.

Fixes from the first full-size joint run (864 samples, 1,772 runs). A task
killed at its time limit is now classified as a resource failure, so the
0.13.0 escalation fires. trgt-lps runs per merge shard instead of once over
the cohort VCF (13h52m before), the per-sample split uses 16 threads, and
the report pages scale to hundreds of members and thousands of runs.

<details>
<summary>Details</summary>

- **Time-limit kills are now classified as resource failures.** SLURM
  writes its "DUE TO TIME LIMIT" and "oom_kill" lines to the job's own
  `slurm-<jobid>.out` in the task directory, which the failure classifier
  did not read; a task killed at its wall time (exit 143) was reported as a
  tool failure and the 0.13.0 escalation did not fire. The classifier reads
  that file first (newest job first), then the sbatch log and every try's
  stderr and stdout. The accounting also takes job ids from those files, so
  a retried task's earlier jobs are counted.
- **trgt-lps runs per TRGT merge shard.** One trgt-lps over the 864-sample
  cohort VCF took 13h52m; `ugc_wgw_cohort_merge` now runs it on every
  shard's VCF (`trgt_lps_threads`, default 4) and a gather task joins the
  tables. Each table is put into its VCF's record order first, so the result
  equals the one-task table byte for byte.
- **The per-sample split uses 16 threads** by default (`split_threads`; 2h14m
  at 8 threads for 864 samples) and `split_mem_gb` scales with them.
- **The reports scale to hundreds of members and thousands of runs.** The
  SUPP histogram bins by share of the cohort with a cumulative line and
  cards for singletons and variants in every member; the distribution and
  sex strips become bands (whisker, interquartile box, median, density, and
  only outliers as points) from 150 members; tables of 100 rows or more fold
  into a collapsed block with a type-to-filter box, failures first; the run
  report's timeline above 200 runs is one lane per stage, with runs in
  flight as an area and failures as ticks. The 864-member cohort page went
  from 2.1 to 0.7 MB; the pages stay self-contained HTML without a charting
  library.
- Docs: the 864-sample run's task sizes and durations in chapter 12; chapter
  09 names `slurm-<jobid>.out` among the evidence and miniwdl's side-by-side
  retry layout (`stderr2.txt`, `work2/`).

</details>

## 0.13.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.6.0 and
the image manifest unchanged.

A task that runs out of wall time or memory is re-attempted at once with
that limit doubled, up to twice per task and resource, while every other
task of the run replays from the call cache. The request that worked is
learned per project, so later runs start there; `ugc-wgw resources
--learned` prints the learned values as policy rows. The miniwdl plugin
moves to 0.6.0.

<details>
<summary>Details</summary>

- **A task that ran out of wall time or memory is re-attempted with its
  limit raised, and the working request is learned.** The failure
  classifier now says which resource ran out; the driver re-attempts the
  run at once with that task's limit multiplied by `resource_retry_factor`
  (2), up to `resource_retry_max` (2) escalations per task and resource.
  The multiplier reaches the `ugc_wgw_resources` plugin through the
  environment and is applied after the policy rows, so the task's
  call-cache key is unchanged and every other task of the run replays from
  the cache; memory stops at the site cap, and a refused `sbatch` request is
  never escalated. What an escalated task finished with goes into the
  project's `.ugc-wgw/learned_resources.json` and every later run starts
  the task there, so one sample's lesson covers the rest of the cohort;
  `ugc-wgw resources` marks learned values and `--learned` prints them as
  rows of the site policy for promotion (chapters 06, 09, 11 and 12). The
  manifest records the escalations, the run report counts them and lists
  the applied changes, and `ugc-wgw retry` carries the last escalation on.
- Plugin ugc-wgw-miniwdl 0.6.0: `[ugc_wgw] escalations`, the driver's
  per-run factors and minimums, applied after the policy rows.

</details>

## 0.12.6

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0 and
the image manifest unchanged.

The concatenation of the cohort VCF and its per-sample split no longer parse
every genotype. On an 800-sample `cohort_call` each took about four hours;
expect minutes and tens of minutes. The records are byte-identical to the
previous commands'.

<details>
<summary>Details</summary>

- **The cohort VCF's concatenation and per-sample split stop parsing every
  genotype.** On an 800-sample `cohort_call` both took about four hours on
  four threads, one after the other, between the last GLnexus shard and
  the first `downstream` run: `bcftools concat` parses every record unless
  told not to, and `bcftools +split` parses every record in one thread and
  writes one single-threaded bgzip stream per sample. The concat task gains
  `naive` (`bcftools concat --naive`: compressed blocks joined, sample
  columns checked), on for the GLnexus shards, the frequency shards and
  the phased small-variant shards. The split task runs `+split` once per
  contig that holds records, `split_threads` (default 8) at a time with
  its pieces on the node-local scratch, then one concatenation per sample
  in contig order; `split_mem_gb` defaults to 8 + 0.04 GB per sample.
  Records byte-identical to the one-pass commands' in both filter modes
  (chapter 12). Expect minutes and tens of minutes instead of four hours
  each.

</details>

## 0.12.5

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0 and
the image manifest unchanged.

The pangenome's Cactus tasks map several haplotypes at once instead of one
at a time (`split_map_cores`, `chrom_map_cores`). On the chr20 smoke the
split went from 75 to 55 minutes and the chromosome task from 51 to 39, with
identical contig assignment. `ugc_wgw_chrom_coverage` no longer needs
`bgzip`, whose absence had turned the public CI of 0.12.4 red.

<details>
<summary>Details</summary>

- **The pangenome's Cactus tasks map several haplotypes at once.** Both
  tasks passed all their cores to minigraph's mapping, so Toil mapped one
  haplotype at a time while minigraph used a few cores of it (15 and 22 %
  CPU efficiency on the first whole-genome run; chr21 spent 4h43m of its
  5h51m mapping ten haplotypes' satellite-rich contigs one after another).
  New inputs `split_map_cores` (default: the task's cores, unchanged
  behaviour) and `chrom_map_cores` (default 4: four at once on 16 cores);
  the `assembly` profile gives the split a whole standard node with three
  mappings at once, each holding the reference graph's index (65–80 GB).
  On the chr20 smoke the split went from 75 to 55 minutes and the
  chromosome task from 51 to 39, with identical contig assignment; a
  chromosome graph's node count varies by about 0.1 % between any two
  builds, concurrency or not (chapter 12). The split keeps its three Toil
  step logs as a new output.
- `ugc_wgw_chrom_coverage` writes the regrouped haplotype copies with
  Python's gzip at level 4: 0.12.4's `bgzip` is not on every machine the
  tests run on (the public CI of v0.12.4 is red for that), and level 4 is
  25 times faster than 0.12.3's level 9 for a fifth more bytes.

</details>

## 0.12.4

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0 and
the image manifest unchanged.

Two fixes from the first whole-genome run of the assembly track (five 20x
samples, every chromosome). The haplotype regrouping of a non-trio XY sample
takes minutes instead of an hour and a half, and `sex_not_inferred` no
longer warns on assembly-only cohorts. Chapter 12 records the run's task
sizes.

<details>
<summary>Details</summary>

- `ugc_wgw_chrom_coverage` writes the regrouped haplotype copies of a
  non-trio XY sample through `bgzip` instead of Python's gzip at level 9:
  an hour and a half per sample before, minutes now, with byte-identical
  output; the task gains a `threads` input (default 2).
- `sex_not_inferred` needs read-based data: every page of an assembly-only
  cohort carried the warning.
- Chapter 12 holds the run's sizes: the per-sample tasks on 20x genomes
  (hifiasm 67 GB on 48 cores, PAV 42 GB at 8 cores, dipcall 41.5 of 48 GB),
  the genome-wide split at 82 GB and 23 minutes per haplotype, the
  chromosome task at a quarter of its formula's request. The split's time
  per haplotype means the mapping has to be sharded before cohorts of
  hundreds of samples; a long-limit partition carries the smaller ones.

</details>

## 0.12.3

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0 and
the image manifest unchanged.

A fix release for cohorts of hundreds of samples and for the pangenome's sex
chromosomes (0.12.2 was cut and superseded the same day, unpublished). Every
container now runs with Apptainer's exported bind list emptied: an
800-sample `cohort_call` had failed with "argument list too long". The
pangenome's cohort VCF carries every member on every chromosome, chrY
included. An existing install needs a four-word patch of its `miniwdl.cfg`
(chapter 09); a new site profile, `assembly`, carries the assembly track's
requests.

<details>
<summary>Details</summary>

- **The pangenome's cohort VCF has every member on every chromosome.**
  Cactus writes a sample column only for the members with sequence in a
  chromosome's graph, so the chrY VCF of the first real-sample cohort
  carried the XY members alone and the gather step's `bcftools concat`
  refused the mixed sample sets. `ugc_wgw_pangenome_vcf_post` now brings
  every chromosome VCF to the cohort's columns first: an absent member
  gets missing genotypes, every column in cohort order. A missing
  genotype keeps its one meaning, no assembled sequence there; the
  chromosome graphs replay from the cache on a retry.
- **Every container runs with Apptainer's exported bind list emptied.** The
  first 800-sample `cohort_call` failed in every `glnexus` shard before any
  tool ran, with "exec /bin/sh failed: argument list too long". Apptainer
  exports `APPTAINER_BIND` and `SINGULARITY_BIND` into the container with
  the whole bind list, miniwdl binds every input file (1,600 per shard),
  and past about 500 files that one environment string exceeds the kernel's
  128 KB limit. The rendered `miniwdl.cfg` now adds `--env APPTAINER_BIND=
  --env SINGULARITY_BIND=` to `[singularity] run_options`; nothing reads
  the variables. `ugc-wgw resources` warns when a SLURM install lacks the
  override, and chapter 09 says how to patch an existing install (four
  words in the installed `miniwdl.cfg`, then `ugc-wgw retry`). The next
  ceiling is the total argument size, about 4,000 samples.
- A third site profile, `assembly`, carries the assembly track's pilot
  requests from the first cluster run (PAV on 16 cores and 120 GiB, dipcall
  64 GiB, the pangenome's genome-wide split 192 GiB, ten runs in flight).
  Chapter 12 explains why the split's wall time, not its memory, grows with
  the cohort, the two routes for large cohorts (a long-limit partition, or
  sharding the mapping), and how memory above the standard node reaches a
  task (a policy row; the site cap rounds the workflow's own request down).

</details>

## 0.12.1

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0 and
the image manifest unchanged.

A fix release for `cohort_pangenome` on clusters whose shared file system is
Ceph. The Cactus tasks keep Toil's directories and lock files on the
node-local scratch, since Toil refuses to keep them on Ceph. Without scratch
configured they stay in the task directory, which then has to be a local
file system.

<details>
<summary>Details</summary>

- **The Cactus tasks keep Toil's directories on the node-local scratch.**
  The first cluster run of `cohort_pangenome` failed in the genome-wide
  split: Toil, the engine inside Cactus, refuses to keep its lock files on
  Ceph ("file locks are known to break ceph filesystems"), and both Cactus
  tasks had put every Toil directory in the task directory on the shared
  file system. They now honour the `TMPDIR` the scratch backend sets
  (`TASK_SCRATCH_ENV`, chapter 04): with scratch, Toil's work directory, job
  stores, temporaries and lock files go to the node's disk and vanish with
  the job; without it they stay in the task directory, which then has to be
  a local file system. Both tasks' cache keys change; a graph is rebuilt per
  frozen cohort anyway.
- Docs: the assembly track's first cluster run is recorded
  (`tests/smoke/README.md`): `assembly` and `assembly_call` at the first
  attempt, the chr20 graph after the fix. Chapter 12 holds the first
  measured sizes of the two Cactus tasks (the split at 82 of 128 GB with
  eight haplotypes, the chromosome task at 4.5 of 64 GB), and the worked
  policy gains time rows for the assembly-track tasks: the catch-all's two
  hours would kill the split.

</details>

## 0.12.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0,
unchanged.

The assembly track's reporting. The sample and cohort pages read every
assembly-track output: contiguity, Flagger's composition, both callers, the
pangenome's structure and the members' genotypes in it. New QC flags catch
an assembly that disagrees with its read-based SNVs (`asm_concordance_low`).
No expensive task is touched; every per-sample digest rebuilds once.

<details>
<summary>Details</summary>

- **The analysis summaries read every assembly-track output.** The sample
  page's Assembly section shows contiguity with the NGx curve and hifiasm's
  low-quality regions, Flagger's composition overall and per haplotype, a
  sequence QC table (GC, N bases, telomeric contig ends) with the contigs
  carrying the most non-Hap bases, trio QC with the contigs carrying the
  most switches, the chromosomes (assembled fraction per haplotype and a
  track of `reliable.bed` against `dip.bed`), the karyotype's evidence, both
  callers with Ts/Tv, het/hom, spectra, the PASS-versus-masked split and
  PAV's structural variants by size, the reliable region and the concordance
  in full. The cohort page draws the assembly metrics as distributions with
  outliers and threshold failures, lists one row per member, counts
  karyotypes, and for the pangenome shows the reference length and
  haplotype sequence per chromosome, the graph's structure (reference gaps,
  node degrees, nesting levels, vcfwave types and allele lengths), truvari's
  genotype concordance and the members' genotypes in the graph. Digest
  schema 2: every per-sample digest rebuilds once.
- New QC: `asm_concordance_low` fails a sample whose assembly disagrees with
  its read-based SNVs (`asm_genotype_concordance_min`, 0.90: a sample swap
  scores 0.5–0.7), `asm_karyotype_unknown` warns, and
  `pg_member_call_rate_min` (0.90) lists members with little assembled
  sequence in the graph on the cohort page.
- New small tasks on existing outputs, none of the expensive tasks touched:
  `assembly` writes a per-contig QC table (`contig_qc`: GC, N bases and
  runs, telomeric bases at each end, Flagger's bases per label; seqtk in the
  Flagger image), `assembly_call` the callers' spectra (`call_spectra`),
  `cohort_pangenome` the members' genotype statistics (`member_stats`) and,
  per chromosome, the join's path statistics and reference gaps, the bases
  per genome and the node degree histogram; its frequency summary counts
  records by nesting level, vcfwave type and allele length.
- The image manifest drops the retired `align_hifiasm` image (32 images in
  the bundle); the smoke harness drives `assembly_call` and `cohort_pangenome`
  as single stages; the masking task's pipeline passes shellcheck 0.9.0 (the
  0.11.0 tag's CI failure).

</details>

## 0.11.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0,
unchanged. There was no 0.10.0.

The assembly track: the `assembly` mode becomes `assembly → assembly_call →
cohort_pangenome`, with assembly-based calling (dipcall, PAV) and a
Minigraph-Cactus pangenome per cohort. Breaking: the `assembly` stage ends
at a new output contract and several old outputs are gone. Expensive:
hifiasm's command changes, so every sample's assembly is recomputed once.
The tree at tag v0.11.0 fails its own CI on a shellcheck 0.9.0 finding in a
task command; public commit 50a73a0 on main carries the one-line fix.

<details>
<summary>Details</summary>

- **Breaking, `assembly`.** The stage ends at an output contract
  (`assembler_used`, `assembler_version`, `haplotype_labels`, `hap_fastas`,
  statistics, graphs); `haplotypes`, `zipped_assembly_fastas`, `asm_bams`,
  `merged_asm_bam` and the `paftools_*` outputs are gone; the paftools call is
  gone with them, while the `align_hifiasm` image, now unused, still ships in
  this release's manifest.
- **Expensive.** hifiasm runs with `--telo-m CCCTAA` (`hifiasm_telomere_motif`,
  empty = off) and writes its version file, so every sample's assembly is
  recomputed once on this version; no later release touches the hifiasm
  command. HMM-Flagger v1.2.0 (own tasks around the published images) and,
  for trio-binned samples, `yak trioeval` give per-assembly QC.
- New stage `assembly_call` (per sample): minimap2 2.31 aligns each
  haplotype to a decoy-free GRCh38 (BAM and PAF), the stage reports assembled
  bases per chromosome, infers the karyotype, and calls with dipcall v0.3 and
  PAV 3. Primary VCFs carry the sample's name, unphased genotypes unless
  trio-binned, and `FILTER=ASM_UNRELIABLE` outside the Flagger-reliable
  region (added, never dropped); with a read-based VCF a concordance table.
- New stage `cohort_pangenome` (per cohort): a Minigraph-Cactus v3.3.0 graph
  of the members' assemblies, built per chromosome behind one genome-wide
  split (`chromosomes` under `stage_inputs` limits the build); the cohort
  VCFs (raw and vcfwave) under the sample IDs with non-trio members
  unphased, allele frequencies with karyotype strata, GBZ and GFA per
  chromosome, optional `truvari bench` against the cohort's read-based SV
  merge (`pangenome_sv_cohort`, a profile key). The graph's paths of members
  that were not trio-binned are not haplotypes: no LD, imputation or
  PanGenie-style use without statistical phasing (guide chapter 02).
- References: the `ugc-wgw-asm` 0.1.0 lock entry (the decoy-free contig list,
  the chromosome list, dipcall's PAR BED; the installer derives the FASTA and
  index from the data container); the map gains `asm_fasta`,
  `asm_fasta_index`, `asm_par_bed`, `asm_graph_chromosomes`.
- Images: a new `minimap2` image of ours (minimap2 2.31, samtools 1.24,
  paftools.js) and the published dipcall, HMM-Flagger, secphase, PAV,
  Minigraph-Cactus and Truvari images pinned by digest.
- Summary: assembly QC thresholds and flags, an "Assembly QC" block per
  sample, QC columns in the cohort table, `summary --pass-list` for freezing
  a QC-gated pangenome cohort, and `summary --mode assembly` with the cohort
  page's pangenome section.

</details>

## 0.9.4

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0,
unchanged.

The `parabricks` profile asks for 4 GPUs of any type and gives Parabricks
DeepVariant 256 GiB, after the GPU shapes were measured on five samples.
Site copies of the profile under `<prefix>/profiles/` are never overwritten
by the installer and need the same edit. The only workflow change is a
parameter description.

<details>
<summary>Details</summary>

- The `parabricks` profile asks for 4 GPUs of any type (`gpu_type` empty)
  and gives `run_parabricks_deepvariant` 256 GiB through the `mem_gb` stage
  input of `singleton` and `upstream`, after measuring the GPU shapes on
  five samples: four GPUs per job with an empty type use every GPU node,
  six GPUs take as long as four, three 2-GPU jobs give a 6-GPU node its
  best throughput, and the calls do not depend on the GPU count or model.
  Site copies of the profile under `<prefix>/profiles/` are never
  overwritten by the installer and need the same edit. Chapter 12 and the
  HPC checklist carry the numbers.
- The `gpuType` descriptions of `ugc_wgw_singleton` and `ugc_wgw_upstream`
  say the plugin applies the type at submit; they still described the
  behaviour before 0.9.3.

</details>

## 0.9.3

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.5.0. No
workflow changed since 0.9.1.

The GPU type is applied by the plugin at submit instead of being a workflow
input, so it is no longer part of every call-cache key and one project can
use nodes of different GPU types. Projects created before this release align
once more. `parabricks_gpus` must be even and is refused otherwise before a
job is submitted.

<details>
<summary>Details</summary>

- The GPU type is applied by the plugin at submit instead of being passed
  as the workflow's `gpuType` input. That input reached every task through
  `RuntimeAttributes`, so the type was part of every call-cache key and
  moving a project between GPU node types re-aligned every sample. The
  driver now hands the project's `gpu_type` to the plugin per run
  (`MINIWDL__UGC_WGW__GPU_TYPE`, miniwdl's override of `[ugc_wgw]
  gpu_type`); an empty type requests any GPU of the partition, so one
  project can use nodes of different GPU types; alignments are shared across
  flavours. The run manifest records `gpu_type`; `--dry-run` prints the
  environment line. Projects created before this release align once more.
- `parabricks_gpus` must be even: upstream's task runs `pbrun deepvariant
  --run-partition`, which refuses an odd GPU count; `init`, `config.json`
  and profiles refuse it before a job is submitted. Chapter 12 explains the
  shapes a 6-GPU node allows and how a project shapes its Parabricks jobs
  through stage inputs.

</details>

## 0.9.2

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.4.0,
unchanged since 0.9.0. No workflow changed since 0.9.1.

The run report's Provenance names the container backend, the node-local
scratch and the resource policy file. `tests/bundle.sh` runs without
Apptainer again, which is what had failed the CI of 0.9.0 and 0.9.1.

<details>
<summary>Details</summary>

- The run report's Provenance names the container backend, the node-local
  scratch (`scratch_env` and its mount, or `off`) and the resource policy
  file of the install's `miniwdl.cfg`, so a report says whether tasks had
  the node's local disk.
- `tests/bundle.sh` runs without Apptainer again: its check of the
  `ugc_slurm_singularity` backend resolves the class through miniwdl's
  plugin registry instead of constructing it, whose initialisation probes
  `apptainer --version`. This is what failed the CI of 0.9.0 and 0.9.1
  after every other step had passed.

</details>

## 0.9.1

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.4.0,
unchanged since 0.9.0.

The pbmm2 reference index is built once at install instead of once per input
BAM, where a campaign's first wave started hundreds of identical 5.8 GB
builds. The reference map gains `pbmm2_index`. Alignment inputs change, so a
sample replayed into a project on this version aligns once more.

<details>
<summary>Details</summary>

- The pbmm2 reference index is built once at install instead of once per
  input BAM. Upstream's alignment subworkflow and its fail-reads path build
  the same 5.8 GB index for every BAM; the call cache catches it only after
  the first build, so a campaign's first wave starts hundreds of identical
  builds. `install-bundle.sh` builds it once with the bundled pbmm2 image
  (about a minute, 12 GB of memory, verified against the md5 in
  `references.lock`; it says how to build it in a job when the login node
  cannot), the reference map gains `pbmm2_index`, and two derived files,
  `workflows/overrides/pbmm2.wdl` and `workflows/overrides/upstream.wdl`,
  pass it to every alignment in the `singleton` and `upstream` stages;
  without an index they behave as upstream. Alignment inputs change, so a
  sample replayed into a project on this version aligns once more.

</details>

## 0.9.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.4.0.

Node-local scratch for tasks: when the site key `TASK_SCRATCH_ENV` names the
node's per-job scratch variable, every task's container gets that directory
as `TMPDIR`, so sort spill files and GLnexus's database leave the shared
file system. A job without usable scratch runs as before and says so in its
SLURM log. The miniwdl plugin moves to 0.4.0.

<details>
<summary>Details</summary>

- Node-local scratch for tasks. The plugin registers a container backend,
  `ugc_slurm_singularity`, which the rendered `miniwdl.cfg` selects: it is
  miniwdl-slurm's `slurm_singularity`, and when the new site key
  `TASK_SCRATCH_ENV` names the node's per-job scratch variable (`TMPDIR`,
  `SNIC_TMP`) it binds that directory at `/mnt/scratch` inside every task's
  container and sets `TMPDIR` to it, so pbmm2's sort spill files, GLnexus's
  database and other TMPDIR-aware temporaries leave the shared file system.
  A job whose variable is unset, unwritable or tmpfs runs as before, and
  one `[ugc-wgw] scratch:` line in the job's `slurm-<jobid>.out` says which.
  The installer validates the key and prints the setting; `ugc-wgw
  resources` shows `scratch=` in its summary line. Until now `TMPDIR` was
  never set inside a container, so GLnexus's database had always been on
  the shared work directory; the guide is corrected.

</details>

## 0.8.2

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.3.0,
unchanged since 0.8.0.

A CUDA host-memory failure of Parabricks is classified as a resource
failure: it logs to stdout, exits 255 and leaves no SLURM out-of-memory
state. The worked resource policy gives `run_parabricks_deepvariant` 256G,
since 192 GiB failed on deeper samples.

<details>
<summary>Details</summary>

- Failure classification reads the failed task's `stdout.txt` as well
  (after the SLURM log and `stderr.txt`) and counts a CUDA host-memory
  failure (`cudaErrorMemoryAllocation`, `CUDA_ERROR_OUT_OF_MEMORY`) as kind
  `resource`: Parabricks logs to stdout, leaves stderr empty and exits 255
  without a SLURM out-of-memory state when a pinned allocation does not
  fit.
- The worked resource policy gives `run_parabricks_deepvariant` 256G: the
  declared 192 GiB held at 19–25x and failed on deeper samples. Chapters 09
  and 12 explain where Parabricks' log is and why SLURM shows nothing.

</details>

## 0.8.1

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.3.0,
unchanged since 0.8.0.

`samples add` and `samples check` show the progress of the input check. The
guide's examples and quick start are brought up to date.

<details>
<summary>Details</summary>

- `samples add` and `samples check` show the progress of the input check
  (`inspecting read files N/M (p%), elapsed, about T left`, rewritten in
  place on a terminal, one line every ten seconds otherwise) and end with
  `inspected N read file(s) in T`; `-v` logs each sample's yield.
- Guide: the examples show the current version and the installer's current
  report; the quick start describes the input check, `--profile cpu` and
  `ugc-wgw usage`; the command reference lists exit code 2.

</details>

## 0.8.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is 0.3.0.

`ugc-wgw samples add` checks every input BAM and refuses an empty, truncated
or read-less one; `samples check` lists size, reads and bases per file.
`submit` checks the raw read files again just before each run and fails the
attempt without a SLURM job when they do not hold. Outputs that cannot be
hardlinked across file systems become symlinks with a warning. The miniwdl
plugin moves to 0.3.0.

<details>
<summary>Details</summary>

- Input BAM check: `ugc-wgw samples add` opens every read file with a
  stdlib BGZF reader. An empty, truncated or read-less BAM is refused
  (`--drop-empty` registers the sample without its empty or read-less
  files; `--no-inspect` keeps only the existence check); aligned inputs and
  missing read groups warn; the read count and bases are estimated from
  the first records (exact from a `.pbi`) and recorded with the sample;
  `input_thresholds` (`file_reads_min`, `sample_gbases_min`; a config and
  profile key) warn about thin files and samples. New `ugc-wgw samples
  check [ID...] [--stored]` lists size, reads, bases, movie and problems
  per file.
- `submit` checks the raw read files just before each run that names them
  (present, same size as registered, BGZF end marker) and fails the attempt
  as an input error without a SLURM job when they do not hold; `--dry-run`
  prints the result.
- Outputs across file systems: a hardlink miniwdl cannot make across file
  systems (a cached output of a run whose results live elsewhere, an input
  passed through) becomes a symlink with a warning instead of
  `Invalid cross-device link`; the installer writes `ugc_wgw_miniwdl.pth`
  into the venv for it and warns when the prefix, references and call cache
  are on different file systems, as `ugc-wgw init` does for the results.

</details>

## 0.7.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is unchanged.

Site profiles: `ugc-wgw init --profile` applies a JSON profile of the
project keys that depend on the cluster and the sample set. Two profiles
ship, `cpu` and `parabricks`. The installer fills `<prefix>/profiles/` once
and never overwrites it.

<details>
<summary>Details</summary>

- Site profiles: `ugc-wgw init --profile NAME|FILE` applies a JSON profile
  of the project keys that depend on the cluster and the sample set
  (`stage_inputs`, the DeepVariant flavour and GPU choice, `max_inflight`,
  prices, QC thresholds) from `<prefix>/profiles/`, which the installer
  fills from `backends/hpc/profiles/` once and never overwrites, or from
  the shipped examples; flags win over the profile; `config.json` records
  the profile's name, checksum and the keys it set, `ugc-wgw stage-inputs`
  marks its overrides and the report names it.
- Shipped profiles `cpu` and `parabricks`: no alignment chunking, pbmm2 on
  24 threads so two alignments share a 48-core node, 20 runs in flight.

</details>

## 0.6.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is unchanged.

`ugc-wgw usage` and a Resource usage section in the run report: core-hours,
CPU efficiency, GPU-hours, memory, queue wait, disk and a cost estimate from
prices you supply. The driver reads `sacct` for every run's jobs when the
run finishes; `usage --collect` does it later for older runs.

<details>
<summary>Details</summary>

- `ugc-wgw usage` and a "Resource usage" section in the run report:
  core-hours (allocated and requested), CPU-hours used with the efficiency,
  GPU-hours, memory GB-hours, queue wait, jobs, disk usage (`--sizes`) and a
  cost estimate from prices you supply (`--price KEY=VALUE`, `config.json`
  `prices`; `--basis allocated|requested`), per stage, task and subject,
  with the mean per sample (clean and as run).
- The driver reads `sacct` for every run's jobs when the run finishes and
  keeps it as `accounting.json` next to the manifest (compute time without
  the queue wait, the wait itself, CPUs, `TotalCPU`, peak memory, GPUs,
  disk); `usage --collect` reads it later for older runs; attempts without
  accounting are estimated from the workflow log and labelled so.
- The smoke harness's `sacct` step also prints the driver's per-task table.

</details>

## 0.5.0

Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`) and its reference
data container `GRCh38_GIABv3`, as 0.4.0; the miniwdl plugin is unchanged.

`ugc-wgw stage-inputs` lists every input of every stage with its type,
default, who fills it and the project's override; `--nested` adds the inputs
of the tasks inside each entrypoint. Upstream's task thread counts are
settable as such nested keys. The guide gains a worked site resource policy.

<details>
<summary>Details</summary>

- `ugc-wgw stage-inputs`: every input of every stage with its type, default,
  description, who fills it (the driver, a `config.json` key, or nobody, so
  it is yours under `stage_inputs`) and the project's current override; it
  warns about overrides `submit` would refuse. `--nested` adds the
  call-qualified inputs of the tasks inside each entrypoint (thread counts,
  memory, tool options), listed by miniwdl itself, and checks dotted
  overrides against them.
- Upstream's task thread counts are settable as such nested keys
  (`upstream.pbmm2.pbmm2_align_wgs.threads`), which size both the SLURM
  request and the command. `ugc-wgw resources` says so when a policy row
  sets `cpu` for a task that interpolates its thread count, and names the
  entrypoint input where one exists (`hifiasm_threads`); the task inventory
  records those inputs.
- Guide: `examples/resources.tsv`, a worked site policy for 48-core, 384 GB
  nodes with its reasoning in chapter 12; every entrypoint input now carries
  a `parameter_meta` description.
- Smoke harness: `run.sh init --hifiasm-threads N`; the drivers it tees run
  with `--color never`.
- A non-object `stage_inputs.<stage>` in `config.json` is a clean error.

</details>

## 0.4.1

Patch release: the shell scripts pass shellcheck 0.9.0, which the CI runs.
No workflow or driver change; a 0.4.0 bundle stays valid.

## 0.4.0

First public release. Built on PacBio HiFi-human-WGS-WDL v4.0.0 (`15e82cb9`)
and its reference data container `GRCh38_GIABv3`.

Seven workflow entrypoints over PacBio's HiFi-human-WGS-WDL in standalone,
joint and assembly modes, with the cohort stages scattered by region at
every cohort size. The `ugc-wgw` driver plans, submits and retries runs and
writes provenance, reports and analysis summaries. Everything installs from
an offline bundle with digest-pinned containers.

<details>
<summary>Details</summary>

- Seven entrypoints: `singleton`, `upstream`, `cohort_call`, `downstream`,
  `cohort_merge`, `cohort_freq`, `assembly`; standalone, joint and assembly
  modes; cohort stages scattered over 26 region shards at every cohort size.
- The `ugc-wgw` driver: sample sheet and frozen cohorts, plan and submit with
  a concurrency cap, automatic retries of transient failures, orphan
  cancellation, SQLite state, per-run provenance manifests, `status`,
  `progress`, `logs`, `report` and `summary`.
- Offline bundle build and install with digest-pinned containers, engine
  wheels and the reference data container; site caps and a per-task resource
  policy applied by a miniwdl plugin; GPU DeepVariant and Parabricks as a
  project switch.
- Per-sample and per-cohort HTML analysis summaries with QC flags; a
  self-contained run report.
- `scripts/manifest-to-samples.py` turns a per-file delivery manifest into
  the sample sheet.

</details>
