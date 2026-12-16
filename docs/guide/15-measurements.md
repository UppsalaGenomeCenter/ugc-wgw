# 15 Measurements and evaluations

What the pipeline's tasks used when they ran, and the comparisons that
decided which tools it runs. Chapter 12 explains how requests are set and
capped; this chapter is the evidence to set them from. Every figure names
where it was measured: the chr20 smoke data on the development machine,
or whole genomes on the cluster.

## The pblab tools on 50 production genomes

Measured on the cluster (2026-11-12; 50 genomes at about 20x, joint mode,
A100 and L40S nodes): `ugc_wgw_pbweave_align` 4 min 15 s on its 24 cores
with a peak of 58.8 GB (96 asked), 1.7 core-hours per sample where pbmm2
took 46; `ugc_wgw_pbdv_call_gpu` 5 min 52 s on 16 cores and one GPU with
31.8 GB (64 asked), 1.6 core-hours and 0.1 GPU-hours per sample where
Parabricks took 11 and 0.9, and a median queue wait of 12 minutes. The
whole joint run cost 20.5 core-hours per sample against about 83 before;
HiPhase (8.4 core-hours per sample) is now the largest task. The defaults
fit; `mem_gb` of the pbdv task could go to 48 to pack six jobs on a
64-core, six-GPU node (with `threads` 10).

## The cohort VCF's concatenation and split

On the 800-sample `cohort_call` of 2026-10-26, `ugc_wgw_bcftools_concat`
(the 134 GLnexus shards into the cohort VCF) and `ugc_wgw_bcftools_split`
(the cohort VCF into 800 single-sample VCFs) took about four hours each on
four threads, one after the other, between the last GLnexus shard and the
first `downstream` run. Neither tool used the threads for the work that
cost: `bcftools concat` parsed every record, about a microsecond per
genotype, and only recompressed in parallel; `bcftools +split` parsed every
record in one thread and wrote one single-threaded bgzip stream per sample,
having no thread option at all. Since 0.12.6 the concat task joins
same-source shards with `bcftools concat --naive` (compressed blocks copied,
sample columns checked), minutes instead of hours, and the split task runs
`+split` once per contig that holds records, `split_threads` (default 8) at
a time, with its pieces on the node-local scratch, then one concatenation
per sample in contig order. On the 864-sample cohort (2026-10-30) the naive
concat took 22 minutes and the split 2h14m at 8 threads, so `split_threads`
now defaults to 16 and `split_mem_gb` to 8 + 0.005 GB per sample per thread
(every `+split` process holds one output stream per sample): about an hour
for 864 samples, 77 GB. The records are byte-identical to the one-pass
commands' (verified on the joint smoke's GLnexus VCF in both filter modes).

The same run's `cohort_merge` spent 13h52m in one `trgt-lps` task over the
whole cohort TRGT VCF (and its first attempt died at the catch-all two
hours). Since 0.13.1 trgt-lps runs once per TRGT merge shard, `trgt_lps_threads`
(4) each, and a gather task joins the tables in the cohort VCF's record
order; with 26 shards the step is about half an hour.

The cohort tasks of that run, for the policy's rows: GLnexus 54 minutes
median and 89.7 of 119 GB at 864 samples (the formula 32 + 0.1 GB per
sample held); the gVCF slices 10 minutes each (864 small jobs, queue-bound);
svx 34 minutes per shard at 15.3 of 52 GB; the TRGT merge 20 minutes per
shard. The campaign's clock was the GPU queue: Parabricks ran 14 minutes
per sample and waited 48h39m in the median.

## The tandem-repeat stage

`cohort_tr` scatters one `ugc_wgw_tr_locus_stats` per shard of
`scatter_regions` (2 cpu, `stats_mem_gb` 2 GB): `bcftools query` streams
the shard's records of the merged TRGT VCF, and the script holds one line
at a time (a line is about 200 bytes per member, 10 kB and more at
hundreds of members), so the task's time is bcftools's reading time and
its memory flat. `ugc_wgw_tr_screen` (1 cpu, `screen_mem_gb` 2 GB) reads
135 records and one pass of the trgt-lps table; `ugc_wgw_tr_gather` (2 cpu,
`gather_mem_gb` 4 GB) concatenates and bgzips, holding the outlier pairs in
memory. On the chr20 smoke cohort the whole stage is under two minutes.
Measured on 864 whole genomes (2026-11-11): 26 `ugc_wgw_tr_locus_stats`
jobs of 32 s on average with a peak of 444 MB, 0.46 core-hours together;
the screen 26 s; the gather 32 s with 57 MB and 590 MB written. The
defaults are generous by a factor of four and can stay.

## The methylation layer and the intake stage

`cohort_methyl`'s tasks are small: `ugc_wgw_methbat_build` reads every
member's profile (about 3 MB each; `build_mem_gb`, 8 GB, covers thousands),
each `ugc_wgw_methbat_profile_bg` reads one 5mC pileup like upstream's
`methbat_profile` (1 cpu, `profile_mem_gb` 4 GB), `ugc_wgw_methbat_compare`
and the summary are seconds. The one task whose size grows with the cohort
is `ugc_wgw_methbat_joint_segment` (off by default): it loads every
member's pileup sites into memory (343 MB for four chr20 pileups;
`joint_segment_threads` 8, `joint_segment_mem_gb` 32 are first guesses
until a whole-genome cohort has measured it). The per-sample
`ugc_wgw_methbat_report` is 1 cpu, 4 GB, seconds. `intake` runs mosdepth
(upstream's request), the somalier extract and the checks (1 cpu, 2 GB,
minutes on a whole-genome BAM: the checks read the header and the first
2,000 reads, the VCF headers and sample lists).

`cohort_mqtl` on 861 members (2026-11-16, 0.23.0): 25,708 islands against
569,169 variants within 100 kb, 2.41 million pairs.

| task | jobs | cores | peak RSS | wall time (mean) |
|---|---|---|---|---|
| `ugc_wgw_mqtl_matrix` | 1 | 1 | 1.4 GB | 4 min |
| `ugc_wgw_mqtl_shard` | 26 | 1 | 1.1 GB | 3 min |
| `ugc_wgw_mqtl_gather` | 1 | 1 | 3.2 GB | 1 min |

`cohort_graph_gt` on the cluster has its own sections below (twenty
whole genomes, then the 864). On the dev machine
(2026-11-19; four members, chr20 reads at 19 to 38x, the 1,694 SV alleles
of a two-genome chr20 graph): a member's pileup index took 23
CPU-seconds and 0.1 GB (1.7 MB for a 1.5 GB BAM), its genotypes 2
CPU-seconds, the whole stage 23 seconds of wall time. The same reads
mapped to the graph with vg Giraffe and genotyped with `vg call` took
2.4 CPU-hours for one member, with the same accuracy on ordinary sites;
that comparison is why the stage genotypes from the alignment it has.

## The pangenome's sizes

The figures of this section up to the ladder were measured before 0.26.0,
when one task, `ugc_wgw_cactus_chrom`, ran a chromosome's four Cactus
steps; they are four tasks now (`ugc_wgw_cactus_chrom_construct`, `_map`,
`_align`, `_join`), and "the chromosome task" below is their sum.

`cohort_pangenome` has two tasks whose rows the chr20 scaling pilot sets
(design brief, WP4): `ugc_wgw_cactus_split` maps every haplotype of the
cohort genome-wide in one job (`split_cpu`, `split_mem_gb`, `split_disk_gb`
as workflow inputs), and `ugc_wgw_cactus_chrom` builds one chromosome per
job (`chrom_cpu`; memory the larger of `chrom_mem_gb_floor` and
`chrom_mem_gb_per_100mb` per 100 Mb of the chromosome). The measured sizes
per cohort size go here as the pilots run; the first row is the cluster
smoke of 2026-10-22 (four samples, eight chr20-only haplotypes mapped
against the whole decoy-free GRCh38):

| task | haplotypes | cores | request | peak RSS | wall time |
|---|---|---|---|---|---|
| `ugc_wgw_cactus_split` | 8 (chr20 only) | 32 | 128 GB | 82.2 GB (64 %) | 57 min |
| `ugc_wgw_cactus_chrom` chr20 | 8 (chr20 only) | 16 | 64 GB (the floor) | 4.5 GB (7 %) | 58 min |
| `ugc_wgw_cactus_split` | 10 (whole genomes, 2026-10-26) | 32 | 128 GB | 81.9 GB (64 %) | 3h49m, 23 min per haplotype |
| `ugc_wgw_cactus_chrom`, 24 chromosomes | 10 (whole genomes) | 16 | 64–80 GB (the formula) | 19.9 GB (25 % of chr1's) | 56 min median; chr21 5h51m, chr1 1h46m, chr14 33 min |

The split's peak is the same with eight chr20 haplotypes and ten whole
genomes: its memory is minigraph's index of the reference graph plus Toil,
not the haplotype sequence, and 128 GB holds one mapping. Its wall time was
the haplotype count times 23 minutes at 32 cores, because both Cactus
tasks mapped one haplotype at a time (`--mapCores` equal to the cores) and
minigraph uses only a few cores of one haplotype's mapping: the split ran
at 22 % CPU efficiency, the chromosome task at 15 %. The chromosome task's
time does not follow the chromosome's length either: chr21, 47 Mb, took
5h51m where chr1 took 1h46m and chr14 33 minutes, and its logs say why:
4h43m of it was minigraph mapping the ten haplotypes' chr21 contigs one
after another, 73 and 58 minutes for the two slowest (satellite and rDNA
arrays of the acrocentric short arm; the current Minigraph-Cactus
documentation ignores softmasking and advises against hardmasking, so
masking is no remedy), half a minute for the reference.

Since 0.12.5 the two tasks take the cores per mapping as inputs
(`split_map_cores`, default the task's cores; `chrom_map_cores`, default 4)
and Toil runs `cores / map_cores` mappings at once, within the memory: a
chromosome's mappings are small, so the default already maps four haplotypes
at once on 16 cores (chr21 of five samples: an expected 2h20m instead of
5h51m, the construct step then the larger part); the split's mappings each
hold the reference graph's index, 65–80 GB, so the `assembly` profile gives
it a whole standard node (48 cores, 360 GiB) with `split_map_cores` 16,
three at once. The pilot builds every chromosome at its first point rather
than extrapolating from chr20, and measures how both tasks grow with the
haplotype count. Give both tasks a day of wall time (the rows of the worked
policy): the catch-all two hours would kill the split.

Since 0.22.0 the mapping has left the split task: `ugc_wgw_cactus_map` maps
one member's two haplotypes, one after the other, on 8 cores, and the
split only partitions the gathered alignments. The figures above for one
mapping still hold (65 to 80 GB and 23 minutes per whole haplotype); they
now belong to a job per member on a standard node, as many at once as the
cluster gives, and a member mapped for one cohort is not mapped again for
another. Measured on the dev machine with chr20-only haplotypes against
the whole reference: 31 minutes and 55 GB per haplotype (the reference
graph's index dominates), 4 minutes for the reference-only graph, 17
minutes and 3.3 GB for the split of eight haplotypes; its output equalled
the one-task run's.

The smoke run of the stage as shipped (four members, chr20):

| task | jobs | wall time | note |
|---|---|---|---|
| `ugc_wgw_cactus_refgraph` | 1 | 4 min | once per reference |
| `ugc_wgw_cactus_map` | 4 | 39 min each | two haplotypes one after the other, 8 cores |
| `ugc_wgw_cactus_split` | 1 | 17 min | byte-identical tables, FASTAs and alignments to the one-task run |
| `ugc_wgw_cactus_chrom` chr20 | 1 | 39 min | 564,391 nodes (the one-task run: 564,404) |
| `ugc_wgw_pangenome_growth` chr20 | 1 | 20 s | |

A second cohort of two of the four members then took the reference graph
and both members' mappings from the call cache in two seconds and ran
only the split and the chromosome task: what a ladder of nested cohorts
relies on.

The same four members at 0.26.0, the chromosome in four tasks (the dev
machine was running tests beside it, so the times are upper bounds):

| task | every member in the construct | `construct_members` 2 |
|---|---|---|
| `ugc_wgw_cactus_chrom_construct` | 15 min | 7 min |
| `ugc_wgw_cactus_chrom_map` | 10 min | 7 min |
| `ugc_wgw_cactus_chrom_align` | 5 min | 4 min |
| `ugc_wgw_cactus_chrom_join` | 25 min | 18 min |
| nodes | 564,724 | 555,589 |

The first column is the graph of before (564,401 and 564,731 nodes in two
one-task runs of the same input; of a member's alleles of 50 bp or more,
99.6 to 100 % are found again, which is what those two runs differ by).
A run interrupted during the align task and retried took everything
before it from the call cache.

The growth table of that chr20 graph, as the cohort page reads it: one
member carries 0.71 Mb that is not on the reference's path, two 0.86 Mb,
three 0.94 Mb, all four 1.01 Mb; 61.4 Mb is in all four. (The four are a
trio and a copy of the child, so the curve flattens faster than a
cohort's will.)

### The ladder on chr20

Nested cohorts of one study's assemblies in ranking order (chapter 06),
chr20 only, on the production cluster at 0.23.4, where one task
(`ugc_wgw_cactus_chrom`) ran the chromosome's four steps. Every member is
mapped once (`ugc_wgw_cactus_map`: 1 h 20 min on 8 cores, peak 60 GB) and
never again: the rung of 100 mapped 80 members, the rung of 200 another
hundred, the rest came from the call cache. What follows the mappings:

| | 20 members | 100 members | 200 members |
|---|---|---|---|
| haplotypes | 40 | 200 | 400 |
| `ugc_wgw_cactus_split` | 51 min | 2 h 34 min | 5 h 16 min |
| the chromosome's four steps; cores | 2 h 37 min; 16 | 18 h 47 min; 16 | 29 h 56 min; 48 |
| of it: minigraph adds the haplotypes, one after another | 1 h 18 min | 10 h 18 min | 19 h 15 min |
| of it: every haplotype mapped to that graph | 28 min, 4 at once | 4 h 45 min, 4 at once | 2 h 40 min, 12 at once |
| of it: `cactus-align` | 12 min | 1 h 47 min | 3 h 39 min |
| of it: the join (indexes, VCF, vcfwave) | 37 min | 1 h 57 min | 4 h 21 min |
| peak memory (`cactus_consolidated`, as Toil measured it) | 33 GiB | 55 GiB | 145 GiB |
| the join's largest step (`vg convert`) | 4 GiB | 17 GiB | 36 GiB |
| CPU efficiency of the job | 6 % | 21 % | 12 % |
| graph: nodes | 1,115,493 | 1,807,312 | 2,226,582 |
| graph: length; of it not on the reference's path | 67.3 Mb; 2.9 Mb | 69.6 Mb; 5.1 Mb | 71.4 Mb; 6.9 Mb |
| vcfwave records; of 50 bp or more | 303,450; 1,488 | 489,046; 2,849 | 604,093; 4,129 |
| records one member carries alone | 27 % | 37 % | 40 % |
| records inside another record (level 1 or deeper) | 2 % | 18 % | 19 % |
| members' call rate, median (lowest) | 0.949 (0.918) | 0.925 (0.818) | 0.909 (0.778) |
| what the last member adds | 40 kb | 16 kb | 10 kb |

How to read it:

- **The first step is linear, and it is the long one.** minigraph adds one
  haplotype to the graph after another: 115 s each at 40 haplotypes, 182 s
  at 200, 170 s at 400, with one or two cores busy whatever the task has.
  That is about 19 hours per 400 haplotypes of chr20: a day and a half
  for 400 members, three and a half days for 861. `construct_members`
  (the stage's page) limits this step to the cohort's first members.
- **Memory grows faster than the first two rungs said.** The peak is one
  program, `cactus_consolidated`: 33, 55 and 145 GiB for 2.6, 12 and 24 Gb
  of haplotype sequence in the chromosome's graph, the last on 48 cores
  where the others had 16. A line through the first two points gave
  84 GiB for the third; whether the rest is the cohort or the threads,
  one rung does not say. Since 0.27.0 the align task asks 32 GB plus 8
  per Gb of sequence (`chrom_mem_gb_per_gb`; 0.26.0: 4, which is 136 GB
  for 200 members and would have been killed), and the join, whose
  largest step grew in proportion (4, 17, 36 GiB), has a rule of its own.
  Cactus's own estimate (761 GiB, then 2 TiB) is cut to the task's
  `--maxMemory`. From about 300 members a chromosome of this size is
  likely to need more than a 375 GB node: give
  `ugc_wgw_cactus_chrom_align` a policy row on the large-memory
  partition.
- **`chrom_cpu` buys the mappings and the alignment.** The mappings to
  the chromosome's graph run `chrom_cpu / chrom_map_cores` at a time:
  twelve at once on 48 cores took 2 h 40 min for 400 haplotypes where
  four at once took 4 h 45 min for 200. `cactus-align` doubled for twice
  the haplotypes on three times the cores. The first step does not use
  them, which the job's CPU efficiency shows; as separate tasks (0.26.0)
  only the steps that use the cores ask for them.
- **One vcfwave chunk decides the join.** The VCF is realigned in chunks,
  and the one over the graph's most complex region took 25 minutes, then
  68, then 2 h 31 min of the join's 4 h 21 min.
- **One haplotype can hold a step, every time.** The same haplotype took
  85 minutes in the first step of the rung of 100 (the median: two
  minutes) and 116 in the rung of 200, and 103 and 127 minutes in the
  second step, where the job waited for it alone at the end. Nothing in
  its assembly statistics sets it apart.
- **The graph keeps growing, more slowly.** The sequence the reference
  lacks, as the graph of 200 has it: 0.9 Mb with one member, 2.1 with
  five, 2.8 with ten, 3.6 with twenty, 4.7 with fifty, 5.7 with a
  hundred, 6.9 Mb with two hundred, about N to the power 0.28; 58.2 Mb is
  in all two hundred. A larger graph also holds more of the same
  members' sequence: the first hundred have 5.1 Mb in their own graph and
  5.9 Mb in the graph of 200.
- **The SV graph from a subset of the members.** The rung of 100 was
  built a second time at 0.27.0 with `construct_members` 20:

  | | every member in the construct | the first 20 |
  |---|---|---|
  | construct | 10 h 18 min | 1 h 27 min |
  | mappings | 4 h 45 min, 4 at once | 47 min, 12 at once |
  | align; join | 1 h 47 min; 1 h 57 min | 1 h 20 min; 2 h 24 min |
  | peak memory (align) | 55 GiB, 16 cores | 118 GB, 48 cores |
  | nodes; sequence the reference lacks | 1,807,312; 5.13 Mb | 2,073,993; 4.69 Mb |
  | records; of 50 bp or more (alleles) | 489,046; 17,257 | 518,730; 17,689 |

  Whether a member was in the construct makes no difference to it: of
  the SV genotypes it has in the first graph, 80.9 % are found again in
  the second for the 20 members of the construct and 80.8 % for the 80
  others. That 81 % is the description, not the content: the same
  insertion is cut into other records. Counted without regard to the
  records, as inserted minus deleted bases per member and 100 kb window,
  the two graphs agree within 50 bp in 99.6 % of the windows outside the
  centromere's flank (25 to 32 Mb) and the chromosome's last 3.4 Mb, and
  describe the same 26.9 Mb of SV bases for the 80 members. Inside those
  stretches 92 % of the windows agree and the subset graph describes
  18 % fewer SV bases (21.7 against 26.6 Mb), again alike for members in
  and out of the construct; half of the alleles of 10 kb or more have no
  counterpart, most of them versions of one 50 kb insertion at the
  centromere's edge. A smaller SV graph costs a graph its
  satellite-rich stretches, for everyone, and nothing else that was
  measured.
- **The same test at 100 of 200.** The rung of 200 built again at
  0.27.0 with `construct_members` 100, against its graph with every
  member in the construct:

  | | 20 of 100 | 100 of 200 |
  |---|---|---|
  | chromosome in all | 5 h 58 min for 18 h 47 min | 22 h 25 min for 29 h 56 min |
  | a member's SV genotypes found again, in / outside the construct | 80.9 / 80.8 % | 88.4 / 88.6 % |
  | 100 kb windows of equal net length, away from the hard stretches | 99.6 % | 99.7 % |
  | SV bases described there | the same | 0.5 to 1 % fewer |
  | windows of equal net length in the hard stretches | 92 % | 96 % |
  | SV bases described there | 18 % fewer | 5 % fewer |
  | alleles of 10 kb or more without a counterpart | 123 of 253 | 23 of 420 |

  With a hundred members in the construct the loss is a few per cent,
  confined to the satellite-rich stretches, and the large alleles are
  there again; the member call rate is the full graph's (0.9125 against
  0.9086) and each haplotype has as much sequence in the graph. The four
  tasks took 11 h 11 min (construct), 2 h 45 min, 3 h 41 min and 4 h
  48 min. Not known: whether the loss follows the share of members in
  the construct or their number; the two tests differ in both.
- **The align task's memory follows its cores, not the construct.** The
  rung of 200 peaked at 139 GB with a construct of 100 and at 144 GB
  with every member, both on 48 cores; the rung of 100 took 55 GiB on
  16 cores and 118 GB on 48. The request (32 GB plus 8 per Gb of
  haplotype sequence: 239 GB at 200 members) has been ample at 48
  cores so far.
- **What the clip removes.** The graph is Cactus's clip graph (the
  `cohort_pangenome` page). Of the 64.3 Mb a haplotype brings to chr20
  on average in the cohort of 100, 60.9 Mb are in the graph: 3.4 Mb
  (5.3 %) are cut as unaligned stretches of 10 kb or more. For the four
  chr20 genomes of the dev machine it is 3.0 Mb of 64.6 Mb, and the
  graph before the clip (`full_graph`) is 85.0 Mb long against 65.5 Mb,
  because what the clip cuts is shared with no other genome. Making that
  graph took 2 min 44 s and 3.4 GB there; nothing larger was measured.
- **A member's call rate falls with the cohort, then levels.** The same
  twenty members have 0.949 in the graph of 20, 0.914 in the graph of 100
  and 0.912 in the graph of 200: the sites further members add are rare
  ones in regions fewer haplotypes cross. Within a cohort the rate
  follows contiguity (correlation −0.5 with the member's contig count on
  chr20). The cohort page therefore lists the low outliers of the
  cohort, not the members below a fixed number (chapter 13).

The per-sample tasks on five 20x genomes (2026-10-26, the `cpu` profile):

| task | cores | request | peak RSS | wall time |
|---|---|---|---|---|
| `ugc_wgw_hifiasm_assemble` | 48 | 288 GiB (a whole node) | 67 GB | 1h39m median |
| `ugc_wgw_flagger_align` | 32 | 64 GiB | 47 GB (73 %) | 1h37m |
| `ugc_wgw_minimap2_align_asm` | 16 | 32 GiB | 22 GB | 17 min per haplotype |
| `ugc_wgw_dipcall` | 8 | 48 GiB | 41.5 GB (87 %) | 47 min |
| `ugc_wgw_pav` | 8 | 40 GiB, then 80 | 41.7 GB | 3h19m; 40 GiB failed |
| `ugc_wgw_chrom_coverage` | 2 | 8 GiB | 93 MB | 1h31m before 0.12.4 |

The `assembly` profile's PAV (16 cores, 120 GiB) and dipcall (64 GiB)
requests rest on these peaks.

The `assembly` profile (chapter 05) carries the pilots' requests: PAV on 16
cores and 120 GiB (its two alignment jobs hold the whole reference's index,
about 16 GiB each, whatever the assembly's size, and the calling steps grow
with the variant count), dipcall 64 GiB, the split 192 GiB. Both the split
and the chromosome task read their sizes from workflow inputs
(`split_cpu`, `split_mem_gb`, `chrom_cpu`, `chrom_mem_gb_floor`,
`chrom_mem_gb_per_100mb`), not from policy rows.

What grows with the cohort is the split's wall time, not its memory: the
mappings run one after another, each with every core of the task, and on
the smoke each chr20-only haplotype took about six minutes at 32 threads,
most of it indexing the 3.1 Gb reference graph anew. A whole-genome
haplotype took 23 minutes on the first whole-genome cohort (five samples,
2026-10-26, one mapping at a time): 200 haplotypes were about three days
in one job and 1,600 about 26 days. Three mappings at once on a whole
standard node (the `assembly` profile) divide that by about three, and a
fat node with 2 TB holds twenty mappings at once, which brings 1,600
haplotypes to about two days. Beyond that, two routes exist. A
partition with a long limit and large nodes (on the smoke cluster `fat`:
96 cores, 2 or 4 TB, 14 days) takes the serial job as it is, through a row
`ugc_wgw_cactus_split` with that partition and limit plus `split_cpu` 96
in the profile; the whole mapping restarts if the node fails or the limit
hits, since miniwdl reruns the task; it carries cohorts of up to a few
hundred samples. Sharding the mapping into one job per haplotype on
standard nodes turns weeks of serial work into a day of parallel work and
is what the full cohort needs; it is a workflow change, planned.

The same nodes are the answer for a chromosome whose graph outgrows a
standard node: with 2 and 4 TB the design's gate (chr1 at 1,600 haplotypes
must fit the largest node) is about time, not memory. Two mechanics
matter there. `TASK_MEMORY_MAX` rounds a workflow's own request down to
the standard node, so a `chrom_mem_gb_per_100mb` that asks above it is
silently capped; a policy row is not capped, so memory above 375 GiB goes
through a row `ugc_wgw_cactus_chrom_align` that also names the partition.
And a
row matches the task's name, not the chromosome, so it moves every
chromosome's job to that partition, whole nodes each; a smaller cohort
graph stays on standard nodes with the formula.

## P100 on the whole genome (0.29.1, Cactus 3.3.0)

The first graph of every chromosome: the hundred members of P100, all of
them in the construct, 16 cores per chromosome task (4 for the
construct, where 3.3.0's minigraph uses one). It ran from 2026-12-02 to
2026-12-07, 4 days 17 hours, without a failed task.

**The graph.** 3.235 Gb over a reference of 3.088 Gb: 146 Mb of
sequence the reference lacks; 66.9 million nodes, 93.0 million edges;
217 Mb of the reference in 234 gaps of the clip graph. 20,127,679
records in the vcfwave VCF, of them 111,476 of 50 bp and more; a
member's call rate has median 0.946 (0.908 to 0.971). The hundredth
member adds 0.43 Mb of new sequence over the whole genome (0.33 Mb in
the ranked order), and the sequence every member has stands at
2.762 Gb.

**Time does not follow length.**

| chromosome | reference (Mb) | graph (Mb) | construct | map | align | join | all four | align, largest command (GiB) |
|---|---|---|---|---|---|---|---|---|
| chr1 | 249 | 268 | 38 h 09 min | 10 h 21 min | 5 h 16 min | 4 h 45 min | 58 h 33 min | 96 |
| chr2 | 242 | 250 | 5 h 28 min | 1 h 46 min | 4 h 26 min | 10 h 07 min | 21 h 49 min | 91 |
| chr3 | 198 | 204 | 15 h 56 min | 4 h 03 min | 3 h 17 min | 4 h 09 min | 27 h 27 min | 83 |
| chr4 | 190 | 197 | 5 h 51 min | 1 h 42 min | 3 h 08 min | 4 h 23 min | 15 h 05 min | 84 |
| chr5 | 182 | 190 | 85 h 36 min | 20 h 21 min | 3 h 02 min | 2 h 55 min | 111 h 56 min | 81 |
| chr6 | 171 | 176 | 4 h 04 min | 1 h 07 min | 2 h 56 min | 3 h 40 min | 11 h 48 min | 71 |
| chr7 | 159 | 172 | 9 h 16 min | 2 h 32 min | 3 h 38 min | 3 h 24 min | 18 h 51 min | 79 |
| chr8 | 145 | 150 | 13 h 19 min | 3 h 08 min | 3 h 16 min | 2 h 33 min | 22 h 18 min | 60 |
| chr9 | 138 | 143 | 3 h 26 min | 1 h 05 min | 3 h 05 min | 3 h 21 min | 10 h 58 min | 67 |
| chr10 | 134 | 141 | 8 h 50 min | 2 h 51 min | 2 h 43 min | 8 h 26 min | 22 h 51 min | 60 |
| chr11 | 135 | 140 | 3 h 49 min | 1 h 16 min | 3 h 16 min | 2 h 30 min | 10 h 53 min | 56 |
| chr12 | 133 | 137 | 3 h 32 min | 1 h 00 min | 3 h 00 min | 5 h 01 min | 12 h 35 min | 54 |
| chr13 | 114 | 117 | 3 h 08 min | 0 h 47 min | 1 h 45 min | 3 h 50 min | 9 h 31 min | 43 |
| chr14 | 107 | 110 | 3 h 03 min | 0 h 51 min | 1 h 54 min | 1 h 43 min | 7 h 32 min | 45 |
| chr15 | 102 | 108 | 3 h 16 min | 1 h 00 min | 2 h 01 min | 2 h 36 min | 8 h 54 min | 46 |
| chr16 | 90 | 96 | 18 h 34 min | 6 h 44 min | 3 h 16 min | 2 h 05 min | 30 h 40 min | 57 |
| chr17 | 83 | 87 | 3 h 44 min | 1 h 17 min | 3 h 02 min | 5 h 37 min | 13 h 42 min | 43 |
| chr18 | 80 | 83 | 4 h 35 min | 1 h 24 min | 1 h 29 min | 5 h 35 min | 13 h 05 min | 40 |
| chr19 | 59 | 69 | 7 h 20 min | 2 h 26 min | 2 h 56 min | 1 h 58 min | 14 h 42 min | 53 |
| chr20 | 64 | 70 | 10 h 56 min | 4 h 12 min | 1 h 54 min | 2 h 12 min | 19 h 16 min | 40 |
| chr21 | 47 | 51 | 50 h 16 min | 26 h 35 min | 2 h 50 min | 1 h 50 min | 81 h 32 min | 53 |
| chr22 | 51 | 54 | 4 h 56 min | 1 h 00 min | 1 h 37 min | 1 h 08 min | 8 h 42 min | 32 |
| chrX | 156 | 162 | 3 h 30 min | 1 h 01 min | 2 h 15 min | 3 h 05 min | 9 h 52 min | 74 |
| chrY | 57 | 60 | 2 h 21 min | 0 h 48 min | 0 h 08 min | 1 h 31 min | 4 h 49 min | 28 |
| all 24 | | | 313 h 06 min | 99 h 27 min | 66 h 22 min | 88 h 37 min | 567 h 33 min | |

- chr5 takes 4 days 16 hours and is the whole run's length; chr21, a
  fifth of chr1's size, takes longer than chr1. Nine chromosomes are
  done in half a day.
- It is the chromosome, not a few assemblies: on chr5 the median
  haplotype takes 17.8 minutes in the construct (19 of 200 over an
  hour, the five slowest 10 % of the time), on chr21 11.8 minutes, on
  chr1 6.8; on chr2 1.3 and on chr6 0.9. The mapping to the SV graph
  follows the construct (chr21 26 h 35 min, chr5 20 h 21 min).
- chr20 is what it was alone (construct 10 h 56 min, all four 19 h
  16 min; 18 h 47 min in one task at 0.23.4).
- The construct is 55 % of the 567 chromosome-hours, the mapping 18 %.

**Memory.** By Cactus's own log, the largest single command is the
alignment's `cactus_consolidated`: 96 GiB on chr1 at 16 cores, 40 on
chr20, 53 on chr21 and chr19, 28 on chrY. The join's largest is 59 GiB
(chr1), the construct's and the mapping's 13. SLURM's accounting of the
whole job says more (alignment 225 GB, join 115 of the 117 asked,
construct 32 of 32): it counts everything in the job's memory group,
the file cache with it, and a job at its limit there was not killed.
The alignment asked 375 GB for chr1 where 96 GiB were used by the
command that decides.

**Core-hours** (16 cores asked, 4 for the construct): construct 1,363,
mapping 1,722, join 1,537, alignment 1,131; 5,750 for the 24
chromosomes, with 25 to 41 % of the asked cores busy.

What it means for the next run is in the runbook of the cluster: the
time limit of a chromosome task was five days and chr5 used 4 days
16 hours of it.

## P100 on the whole genome with Cactus 4.0.0 (0.30.0)

The same hundred members, every one in the construct, 16 cores per
chromosome task and 16 threads for the construct. It ran from
2026-12-12 to 2026-12-14, 2 days 20 hours (4 days 17 hours with
3.3.0), without a failed task.

**The graph.** 3.222 Gb over the reference's 3.088 Gb: 134 Mb of
sequence the reference lacks (146 with 3.3.0); 64.7 million nodes
(66.9), 89.7 million edges. 19,836,445 records in the vcfwave VCF
(20,127,679), of them 107,225 of 50 bp and more (111,476). A member's
call rate has median 0.954 (0.946) and runs from 0.919 to 0.976 (0.908
to 0.971); a haplotype has 2.814 Gb of its sequence in the graph
(2.811). The hundredth member of the ranked order adds 0.26 Mb (0.33).
A smaller graph that holds a little more of every haplotype and leaves
fewer genotypes missing.

| chromosome | graph (Mb) | construct | map | align | join | all four | all four, 3.3.0 | minigraph's peak (GB) | align, largest command (GiB) |
|---|---|---|---|---|---|---|---|---|---|
| chr1 | 266 | 7 h 11 min | 7 h 27 min | 3 h 57 min | 3 h 40 min | 22 h 15 min | 58 h 33 min | 15 | 68 |
| chr2 | 249 | 2 h 07 min | 1 h 35 min | 3 h 16 min | 4 h 54 min | 11 h 53 min | 21 h 49 min | 10 | 66 |
| chr3 | 204 | 2 h 45 min | 1 h 32 min | 2 h 36 min | 2 h 42 min | 9 h 35 min | 27 h 27 min | 9 | 54 |
| chr4 | 197 | 1 h 38 min | 1 h 00 min | 2 h 13 min | 2 h 41 min | 7 h 34 min | 15 h 05 min | 8 | 52 |
| chr5 | 189 | 8 h 55 min | 6 h 30 min | 2 h 08 min | 2 h 17 min | 19 h 52 min | 111 h 56 min | 11 | 49 |
| chr6 | 176 | 1 h 12 min | 0 h 43 min | 2 h 08 min | 2 h 32 min | 6 h 36 min | 11 h 48 min | 7 | 48 |
| chr7 | 172 | 4 h 53 min | 2 h 20 min | 2 h 37 min | 2 h 23 min | 12 h 15 min | 18 h 51 min | 9 | 48 |
| chr8 | 149 | 3 h 32 min | 2 h 11 min | 2 h 05 min | 2 h 10 min | 9 h 59 min | 22 h 18 min | 7 | 42 |
| chr9 | 142 | 1 h 01 min | 0 h 40 min | 2 h 19 min | 2 h 18 min | 6 h 20 min | 10 h 58 min | 7 | 37 |
| chr10 | 140 | 2 h 16 min | 1 h 25 min | 1 h 47 min | 4 h 00 min | 9 h 30 min | 22 h 51 min | 8 | 40 |
| chr11 | 139 | 1 h 12 min | 0 h 43 min | 2 h 16 min | 1 h 56 min | 6 h 08 min | 10 h 53 min | 6 | 38 |
| chr12 | 137 | 1 h 05 min | 0 h 39 min | 2 h 12 min | 2 h 48 min | 6 h 46 min | 12 h 35 min | 6 | 39 |
| chr13 | 117 | 0 h 54 min | 0 h 31 min | 1 h 05 min | 2 h 03 min | 4 h 35 min | 9 h 31 min | 5 | 28 |
| chr14 | 110 | 0 h 54 min | 0 h 31 min | 1 h 22 min | 1 h 11 min | 4 h 00 min | 7 h 32 min | 4 | 27 |
| chr15 | 107 | 1 h 09 min | 0 h 37 min | 1 h 23 min | 1 h 37 min | 4 h 48 min | 8 h 54 min | 6 | 25 |
| chr16 | 95 | 3 h 05 min | 3 h 49 min | 2 h 16 min | 1 h 35 min | 10 h 45 min | 30 h 40 min | 7 | 29 |
| chr17 | 87 | 0 h 51 min | 0 h 35 min | 2 h 20 min | 2 h 30 min | 6 h 18 min | 13 h 42 min | 5 | 28 |
| chr18 | 83 | 1 h 15 min | 0 h 40 min | 0 h 56 min | 1 h 05 min | 3 h 58 min | 13 h 05 min | 4 | 22 |
| chr19 | 68 | 1 h 50 min | 0 h 54 min | 2 h 32 min | 1 h 31 min | 6 h 49 min | 14 h 42 min | 5 | 24 |
| chr20 | 69 | 4 h 19 min | 1 h 37 min | 1 h 17 min | 1 h 24 min | 8 h 38 min | 19 h 16 min | 8 | 22 |
| chr21 | 50 | 39 h 39 min | 25 h 58 min | 1 h 02 min | 1 h 05 min | 67 h 47 min | 81 h 32 min | 24 | 19 |
| chr22 | 54 | 2 h 00 min | 0 h 51 min | 1 h 20 min | 0 h 39 min | 4 h 52 min | 8 h 42 min | 5 | 20 |
| chrX | 161 | 0 h 56 min | 0 h 38 min | 1 h 49 min | 1 h 46 min | 5 h 11 min | 9 h 52 min | 9 | 31 |
| chrY | 60 | 0 h 34 min | 0 h 23 min | 0 h 06 min | 0 h 27 min | 1 h 32 min | 4 h 49 min | 5 | 15 |
| all 24 | | 95 h 27 min | 64 h 00 min | 47 h 11 min | 51 h 25 min | 258 h 05 min | 567 h 33 min | | |

- **Every chromosome but one is done within a day.** chr5 took 19 h
  52 min where it had taken 111 h 56 min, chr1 22 h 15 min for 58 h
  33 min, chr16 10 h 45 min for 30 h 40 min: the construct's threads
  do there what they did on chr20 (four to ten cores busy).
- **chr21 is the run's length**: 67 h 47 min, its construct 39 h
  39 min with fewer than two cores busy and its mapping 25 h 58 min,
  as in the run of chr20 and chr21 alone. Without it the run would
  have ended with chr1, in under a day.
- The construct is 37 % of the 258 chromosome-hours (55 % of 567 with
  3.3.0), the mapping 25 %.

**Memory.** minigraph's peak is 24 GB on chr21 and 15 on chr1, 4 to 11
elsewhere. The alignment's largest command used 68 GiB on chr1 (96
with 3.3.0) and 15 to 66 elsewhere; the join's 55 GiB at most, the
mapping's 13.

**Core-hours** (16 cores asked): construct 1,527, mapping 1,024, join
823, alignment 755; 4,130 for the 24 chromosomes (5,750 with 3.3.0,
whose construct asked 4 cores).

## The graph's SVs genotyped in twenty whole genomes (0.30.0)

`cohort_graph_gt` on the cluster for the first time: the SV alleles of
the whole-genome P100 graph (Cactus 3.3.0, the section above) genotyped
with kanpig in the first twenty members of the 864, three of whom are
members of the graph. 32 minutes from submission to the cohort VCF.

**The site list.** 23.8 million records of the graph's VCF give 562,572
SV alleles of 50 bp and more; 15,863 of them are longer than 10 kb and
are listed but not genotyped, 546,709 are.

| | 50 to 999 bp | 1 to 9.9 kb | 10 kb and more |
|---|---|---|---|
| insertions | 350,839 | 100,039 | 13,660 |
| deletions | 81,462 | 14,367 | 2,205 |

Four in five lie in tandem repeats (442,580), 40,553 in the regions
sawfish excludes.

**The genotypes.** 94.5 % of the 10.9 million possible genotypes are
called; per member 0.942 to 0.950 (median 0.945), no member flagged. A
member carries about 20,700 of the alleles heterozygous and 6,000
homozygous. 136,891 sites vary among the twenty; 349,394 have no
carrier among them (the graph's hundred are a wider sample). The three
graph members look like the seventeen others (call rate 0.946 against
0.945).

**Reads against assemblies**, for the three members whose assemblies
are in the graph (1.44 million genotypes compared):

| | compared | same genotype |
|---|---|---|
| all | 1,442,744 | 95.0 % |
| outside tandem repeats and excluded regions | 236,610 | 97.2 % |
| in tandem repeats | 1,164,181 | 94.6 % |
| in excluded regions | 41,953 | 93.6 % |
| insertions; deletions | 1,192,485; 250,259 | 95.6 %; 92.2 % |
| 50 to 999 bp; 1 to 9.9 kb | 1,172,187; 270,555 | 94.5 %; 97.3 % |

Where they differ, the reads miss a carrier the assembly has more often
(40,968) than they add one (27,702). The chr20 smoke with a two-genome
graph had said 92.5 %, 79 % and 48 % for the three contexts: a graph of
a hundred describes the repeats well enough for the reads to be placed.

**Resources per member:** the pileup index 1 min 19 s (8 threads), the
genotyping 4 min 08 s (4 threads, 3.4 GB of 8); half a core-hour a
member, so about 400 core-hours for the 864. The cohort VCF of twenty
is 132 MB, the sites-only copy 122 MB.

## The graph's SVs genotyped in the 864 (0.30.0)

The same graph and site list as the twenty above, every member of the
cohort: 864 members, all with reads, 100 of them members of the graph.
2 hours 5 minutes from submission to the cohort VCF, no failed task.

**The genotypes.** 94.35 % of the 472 million possible genotypes are
called. Of the 546,709 alleles genotyped:

| | alleles | share |
|---|---|---|
| carried by a member of the cohort | 367,029 | 67 % |
| in the graph's assemblies, in nobody's reads | 142,716 | 26 % |
| called, no carrier here or in the graph's genotypes | 26,136 | 5 % |
| called in nobody | 10,828 | 2 % |

A quarter of the graph's SV alleles are found by the reads in no one,
the hundred whose assemblies carry them included. A member carries
about 20,400 alleles heterozygous and 6,100 homozygous (17,200
insertions, 9,300 deletions); heterozygous 19,800 to 21,100 from the
5th to the 95th percentile.

**The call rate over the cohort:**

| | members | lowest | 5th percentile | median | 95th | highest |
|---|---|---|---|---|---|---|
| all | 864 | 0.907 | 0.932 | 0.944 | 0.953 | 0.958 |
| in the graph | 100 | 0.930 | 0.936 | 0.947 | 0.955 | 0.956 |
| not in the graph | 764 | 0.907 | 0.932 | 0.944 | 0.953 | 0.958 |

- It follows the depth at the sites (correlation 0.60): median 0.940
  below 15x, 0.947 from 15x to 20x, 0.952 above. The graph's members
  have a little more depth (15.9x against 15.1x), which accounts for
  about half of their 0.003.
- No member is flagged: the lowest is 0.037 under the cohort's rate
  and `graph_gt_missing_excess_max` is 0.05. Eight members are more
  than 0.02 under it, 68 more than 0.01. Seven of the eight lowest come
  from one early stretch of the sample list and are lower than their
  depth explains.
- A member of the graph carries about 400 more heterozygous alleles
  than one who is not (20,760 against 20,350): its own rare alleles are
  in the site list, those of the others are not.

**Reads against assemblies**, for the hundred members of the graph
(48.1 million genotypes compared):

| | compared | same genotype |
|---|---|---|
| all | 48,130,252 | 95.05 % |
| outside tandem repeats and excluded regions | 7,917,729 | 97.3 % |
| in tandem repeats | 38,729,179 | 94.6 % |
| in excluded regions | 1,483,344 | 93.8 % |
| insertions; deletions | 39,767,654; 8,362,598 | 95.7 %; 92.1 % |
| 50 to 999 bp; 1 to 9.9 kb | 39,059,511; 9,070,671 | 94.5 %; 97.3 % |

The figures of the three in the twenty hold for the hundred, and they
hold member by member: 0.948 to 0.952, every one. The reads miss a
carrier the assembly has (1.36 million genotypes) more often than they
add one (0.91 million).

**Resources:**

| task | jobs | mean time | core-hours |
|---|---|---|---|
| `ugc_wgw_kanpig_plup` | 844 | 2 min 27 s | 276.5 |
| `ugc_wgw_kanpig_gt` | 864 | 3 min 36 s | 207.7 |
| `ugc_wgw_graph_gt_join` | 26 | 58 min 16 s | 25.2 |
| `ugc_wgw_graph_gt_sites` | 1 | 5 min 44 s | 0.2 |
| `ugc_wgw_graph_gt_gather` | 1 | 1 min 36 s | 0.03 |

510 core-hours, 0.6 a member (the twenty had said 0.5: the pileup
index took twice as long with the cluster busy, and uses a third of
the eight cores it asks). The join is what the run waits for: an hour
a region shard at 864 columns, on one core, within its 8 GB. The
cohort VCF is 563 MB (132 MB for twenty).

### The same on the Cactus 4.0.0 graph

The 864 genotyped again on the whole-genome graph that Cactus 4.0.0
built of the same hundred members (1 hour 25 minutes, no failed task):

| | 3.3.0 graph | 4.0.0 graph |
|---|---|---|
| SV alleles listed; genotyped | 562,572; 546,709 | 540,604; 524,138 |
| carried by a member of the cohort | 367,029 (67 %) | 362,971 (69 %) |
| in the graph's assemblies, in nobody's reads | 142,716 | 131,149 |
| called in nobody | 10,828 | 7,436 |
| call rate | 0.9435 | 0.9490 |
| a member's call rate, lowest; median; highest | 0.907; 0.944; 0.958 | 0.911; 0.950; 0.962 |
| heterozygous; homozygous alleles a member, median | 20,387; 6,130 | 20,505; 6,148 |
| reads against assemblies, the hundred graph members | 95.05 % | 94.91 % |
| the cohort VCF | 563 MB | 544 MB |

Four in a hundred fewer alleles to genotype and one in a hundred fewer
that anyone carries; a member carries a few more of them, and half a
point more of the genotypes are called. The members with the lowest
call rates are the same ones.

## Cactus 4.0.0 beside 3.3.0

The graph stage moved to Cactus 4.0.0 in 0.30.0. Both versions built
the same chr20 graph of the smoke's four genomes on the dev machine
(12 to 16 cores; the whole stage through the pipeline):

| task | 3.3.0 | 4.0.0 |
|---|---|---|
| a member's mapping to the reference | 40 min | 29 min |
| split | 17 min 40 s | 16 min 27 s |
| construct | 11 min 59 s | 8 min 57 s |
| map | 7 min 56 s | 4 min 46 s |
| align | 3 min 59 s | 2 min 51 s |
| join | 34 min 50 s | 10 min 48 s |
| the chromosome's four tasks | 58 min 44 s | 27 min 22 s |

By hand on one input: minigraph's construction 541 s to 348 s at the
same CPU time (it uses several threads now), the main alignment job
103 s and 12.2 GiB to 42 s and 9.2 GiB, the join's longest vcfwave chunk
1,807 s to 193 s. Eight haplotypes say little about hundreds: the
construct's gain and the align step's memory at cohort size are for the
cluster to measure.

| the graph | 3.3.0 | 4.0.0 |
|---|---|---|
| nodes; length | 564,741; 65.46 Mb | 532,180; 65.34 Mb |
| records in the vcfwave VCF | 165,939 | 164,561 |
| haplotype sequence in the graph, mean | 61.59 Mb | 61.68 Mb |
| missing haplotype genotypes | 3.9 % | 3.3 % |
| member call rate, median | 0.938 | 0.946 |
| the full graph | 85.04 Mb | 82.64 Mb |

Away from the centromere's flank and the chromosome's end the two
describe the same variation: net length per member and 100 kb window is
equal in every window. Inside those stretches 84 % of the windows agree
and 4.0.0 describes 11 % fewer SV bases while leaving fewer genotypes
missing; no benchmark covers them, so which is nearer the truth is not
known. Where there is a benchmark, HG002's genotypes in each graph
against GIAB v5.0q on chr20:

| | SV F1, bench | SV F1, after refine | SNV F1 | indel F1 |
|---|---|---|---|---|
| 3.3.0 | 0.8669 | 0.9673 | 0.9978 | 0.9483 |
| 4.0.0 | 0.8786 | 0.9668 | 0.9980 | 0.9486 |

And the reason that counts most for a cohort's reference graph: two
4.0.0 runs of one input gave the same bytes, in the SV graph, the VCFs
and the final graph. Two 3.3.0 runs differed in up to 0.4 % of a
member's SV alleles.

### A hundred members on the cluster: chr20 and chr21

The first run of 0.30.0 on the cluster built the graph of P100 (200
haplotypes, every member in the construct) for chr20, the chromosome
whose 3.3.0 graphs are known best, and chr21, a small chromosome that
had taken 3.3.0 longer than any but chr5. 16 cores a task; the 3.3.0
times are those of the whole-genome run above (its construct had 4
threads, this one 16).

| task | chr20, 3.3.0 | chr20, 4.0.0 | chr21, 3.3.0 | chr21, 4.0.0 |
|---|---|---|---|---|
| construct | 10 h 56 | 4 h 21 | 50 h 16 | 40 h 42 |
| map | 4 h 12 | 1 h 44 | 26 h 35 | 29 h 45 |
| align | 1 h 54 | 1 h 26 | 2 h 50 | 1 h 05 |
| join | 2 h 12 | 1 h 17 | 1 h 50 | 1 h 07 |
| the four | 19 h 16 | 8 h 50 | 81 h 32 | 72 h 41 |

- **chr20 is twice as fast, chr21 hardly.** The construct is four
  minigraph commands of 50 haplotypes each. On chr20 they keep 3.4 to
  4.7 cores busy and take 30 to 90 minutes (two to four hours with
  3.3.0). On chr21 they keep 1.6 to 1.9 cores busy, as with 3.3.0, and
  take ten hours each (twelve): what is slow there is still done on one
  core, with a fifth less work. chr21's mapping is no faster either:
  200 mappings of half an hour on four cores, four at a time.
- **The construct needs twice the memory:** minigraph's peak is 23.5 GB
  on chr21 (11.6 with 3.3.0) and 8 on chr20 (3), against a request of
  32 GB that does not grow with the chromosome. Ask 64
  (`construct_mem_gb`) for a whole genome.
- The other tasks need less: the largest command of the alignment used
  11 and 9 GiB (20 and 18 with 3.3.0), of the join 17 and 12.

| the graph | chr20, 3.3.0 | chr20, 4.0.0 | chr21, 3.3.0 | chr21, 4.0.0 |
|---|---|---|---|---|
| nodes | 1,807,427 | 1,610,286 | 1,470,222 | 1,223,537 |
| length | 69.58 Mb | 69.02 Mb | 50.63 Mb | 49.90 Mb |
| sequence the reference lacks | 5.14 Mb | 4.58 Mb | 3.92 Mb | 3.19 Mb |
| haplotype sequence in the graph, mean | 60.91 Mb | 60.82 Mb | 36.31 Mb | 36.13 Mb |

The 4.0.0 graph is the smaller one: a tenth to a sixth fewer nodes and
11 % and 19 % less sequence that the reference lacks, while a haplotype
has all but 0.1 % and 0.5 % of what it had in the graph. Much of the
difference is therefore the same sequence held once where 3.3.0 held
it in several near-identical copies, not sequence left out. The two
chr20 VCFs (489,046 records with 3.3.0, 457,828 with 4.0.0), member by
member:

| chr20 | outside the hard stretches | 25 to 32 Mb and from 61 Mb |
|---|---|---|
| call rate, median, 3.3.0 and 4.0.0 | 0.9968 and 0.9970 | 0.838 and 0.836 |
| records, 3.3.0 and 4.0.0 | 354,754 and 354,073 | 134,292 and 103,755 |
| net length per member and 100 kb window equal (both called) | 98.9 % | 97.8 % |
| SV bases described, 3.3.0 and 4.0.0 | 33.8 and 30.7 Mb | 33.4 and 26.9 Mb |

The call rate over the chromosome is 0.954 and 0.959, and the lowest
member's 0.876 and 0.915. The alleles of 50 bp to 10 kb, the ones the
graph's SV genotyping uses, are 17,004 and 16,866; what 4.0.0 has fewer
of is long alleles in the satellite-rich stretches (insertions of 10 kb
and more: 228 and 157). A member finds 86 % of its 3.3.0 SV alleles
again in the 4.0.0 graph at the same place and size (81 to 90 %): the
two describe the same haplotypes in different pieces, as on the smoke.
chr21's call rate with 4.0.0 is 0.906.

## The reads on their own assembly: minimap2 and pbweave, pbalign

The `assembly` stage aligns a sample's reads back to its own two
haplotypes with minimap2 (an hour and a half per 20x genome on 32
cores). pbweave was tried in its place before 0.21.0, on one smoke
member's chr20 reads against its 137 Mb diploid assembly:

| | minimap2 2.31 | pbweave (pblab 20261021) |
|---|---|---|
| Alignment | 5 min 48 s | 10 s (index 1 s) |
| BAM, primary and supplementary | 1.32 GB | 1.42 GB |
| Reads within 1 kb of the other's position | 95.1% | |
| Reads with mapping quality 0, on hap1 / hap2 | 8,922 / 8,704 | 17,361 / 204 |
| HMM-Flagger: Hap / Err / Dup / Col | 98.63 / 0.01 / 1.21 / 0.15% | 96.54 / 0.94 / 2.46 / 0.06% |

Where the two haplotypes are identical a read fits both equally.
minimap2 picks one at random, so each keeps half the coverage; pbweave
picks the first sequence of the reference, always. Flagger then sees one
haplotype without reads and the other with too many, and a methylation
pileup would give one haplotype every read of such a stretch. That is
why this step had no aligner setting until 0.29.0. (pbweave also writes
none of the `MD`, `cs` and `de` tags secphase needs.) Against GRCh38,
where there is one copy of everything, the same aligner agrees with
pbmm2 (the section on the pblab tools above).

pbalign, the same aligner under its new name (pblab 20261126b), was put
to the same test on 2026-11-28, with the stage's own kept alignment as
the minimap2 side, and once more with the two haplotypes swapped in the
FASTA:

| primary alignments | on hap1 | on hap2 | mapping quality 0, hap1 / hap2 |
|---|---|---|---|
| minimap2 | 93,178 | 92,252 | 8,922 / 8,704 |
| pbalign | 101,690 | 83,742 | 17,361 / 204 |
| pbalign, hap2 first in the FASTA | 84,743 | 100,689 | 446 / 17,132 |

The counts are pbweave's to the read, and the swap shows the rule: a tie
goes to whichever sequence the reference names first. Of the 8,704 reads
minimap2 places on hap2 with mapping quality 0, pbalign places 8,557 on
hap1. On GRCh38 the same reads have 23 exact ties among 185,413, so the
rule has little to act on there; the reads the two aligners place
differently (4.3 %) are low-quality placements in the centromere's
satellites under either.

**Fixed in pblab 20261130b.** The rule was reported to the developers on
2026-11-29 and changed the next day: ties are broken by a hash of the
read. With pblab 20261201b (0.29.0) the same test reads

| primary alignments | on hap1 | on hap2 | mapping quality 0, hap1 / hap2 |
|---|---|---|---|
| minimap2 | 93,178 | 92,252 | 8,922 / 8,704 |
| pbalign 20261201b | 93,248 | 92,184 | 8,954 / 8,634 |

and the `assembly` stage of the four smoke members with
`assembly_aligner` pbalign (`run.sh eval pbalign-asm`; the contigs are
the same, replayed) gives, beside the stage with minimap2:

| member | Flagger, haploid: minimap2 | pbalign | Dup: minimap2 | pbalign | 5mC sites: minimap2 | pbalign |
|---|---|---|---|---|---|---|
| HG002 (trio) | 98.74 % | 98.77 % | 1.04 % | 1.04 % | 1,642,001 | 1,642,164 |
| HG003 | 98.63 % | 98.62 % | 1.21 % | 1.20 % | 1,634,201 | 1,634,256 |
| HG004 | 98.14 % | 98.06 % | 1.53 % | 1.61 % | 1,602,544 | 1,602,532 |
| HG002ds | 98.14 % | 98.04 % | 1.10 % | 1.22 % | 1,567,521 | 1,567,268 |

Flagger cannot tell the two alignments apart beyond a tenth of a per
cent, and the pileup finds the same sites to one in ten thousand. The
alignment task took 41 s on average where the minimap2 task takes 6 min
49 s; most of the 41 s is not the alignment (10 s) but the two tags the
filter before Flagger reads and pbalign does not write, `MD` and `de`,
added in passes of their own. On GRCh38 the fix moves 0.25 % of these
reads, and the agreement with pbmm2 is what it was.

**The tags from pbalign itself (pblab 20261204).** The developers
were asked for the tags, and release 20261204 has `--MD`, `--cs` and
`--de`. On HG003's chr20 reads against its assembly:

| | 20261201b and two passes | 20261204, `--MD --de` |
|---|---|---|
| records (name, flag, contig, position, MAPQ, CIGAR) | 186,338 | the same 186,338 |
| `MD` | `samtools calmd` | equal in all 186,316 mapped records |
| `de` | from the CIGAR, four decimals | equal to the fourth decimal in all |
| records the filter before Flagger passes | 184,795 | 184,795 |
| alignment; tags | 9.8 s; 33 s + 71 s | 8.6 s; none (8.5 s without the tags) |

So the task is now the alignment and one copy of the BAM. What a whole
genome takes, the cluster has to say.

## pbhifiasm beside hifiasm

pbhifiasm (pblab 20261126b, a preview) is PacBio's reimplementation of
hifiasm and an optional assembler since 0.27.0 (chapter 05). The dev
machine's HiFi-only smoke members, chr20 reads, each assembled by both
(`run.sh eval pbhifiasm`; hifiasm 0.25.0 with 48 threads on a 24-core
machine, pbhifiasm likewise):

| member | contigs, hap1 / hap2 | hifiasm | pbhifiasm | the same sequences? |
|---|---|---|---|---|
| HG003 | 61 / 51 | 21 min 11 s | 9 min 39 s | yes: both haplotypes and the primary contigs |
| HG004 | 61 / 58 | 8 min 53 s | 5 min 48 s | yes: both haplotypes and the primary contigs |
| HG002ds (downsampled) | 76 / 55 against 77 / 54 | 7 min 04 s | 3 min 18 s | 129 of 131 contigs; one of 47 kb differs |

(The times are wall times on a machine that was doing other work in
both cases; hifiasm's own CPU time for HG003 was 256 minutes, pbhifiasm's
69.)

Where it differs: hifiasm leaves a 47 kb contig beside a 598 kb one on
the second haplotype; pbhifiasm joins the two into one of 647 kb and has
the 47 kb sequence on the first haplotype as well. Flagger's flagged
share of that assembly is 2.14 % against 1.87 %; every other figure of
the stage is equal, as the contigs are. So the output is hifiasm's nearly
everywhere, not always, and the one difference found is on the sample
with the least coverage. Outside the stage, HG003's reads with 24
threads: 6 min 22 s and 21 GB against hifiasm's 17 GB, twice the same
bytes. A trio child is refused (pbhifiasm has no trio binning).

pblab 20261201b (0.29.0) was put through the same comparison. The
contigs are the same as with the release before it in every case: HG003
and HG004 identical to hifiasm's, HG002ds with the same one difference
and the same Flagger figures. The task took 1 min 31 s per member on
average, and outside the stage HG003's reads with 24 threads took 2 min
12 s at 22.6 GB (6 min 22 s before), or 2 min 55 s at 10.0 GB with
`--memory-preset LOW_MEMORY` (`pbhifiasm_memory_preset`), the contigs
unchanged.

pblab 20261210 (1.1.0), whose notes list fixes to pbhifiasm's graph and
index edge cases, gives the same result a third time: HG003 and HG004
identical to hifiasm's, HG002ds with the one difference and Flagger at
2.14 % against 1.87 %, 1 min 29 s per member.

What a 20x genome takes, and how often a whole assembly differs, the dev
machine cannot say: PacBio's figure is minutes on 64 cores at 78 GiB,
against two hours on 48 cores for hifiasm on the cluster.

The same test fixed three other things of the stage. The reads' `MM` and
`ML` tags reach the alignment through `samtools fastq -T` and
`minimap2 -y` with every placement unchanged. minimap2's secondary
alignments, one per read on the other haplotype, doubled the file and
made a pileup count each read twice; they are not written. And the
pileup's mapping-quality floor is 0: with 1, 4.4% of the CpGs of the
assembly had no row.

The stage as 0.21.0 froze it, on five 20x genomes on the cluster
(2026-11-14; ten runs in the accounting):

| task | cores | request | peak RSS | wall time (mean) |
|---|---|---|---|---|
| `ugc_wgw_hifiasm_assemble` | 48 | a whole node | 80 GB | 1h52m |
| `ugc_wgw_flagger_align` | 32 | 64 GiB | 46 GB (72 %) | 1h00m |
| `ugc_wgw_flagger_correct_bam` | 8 | 16 GiB | 0.1 GB | 20 min |
| `ugc_wgw_flagger_hmm` | 16 | 32 GiB | 3.8 GB | 7 min |
| `methbat_pileup` on the own assembly | 8 | 16 GiB | 1.0 GB | 7 min |

About 130 core-hours per sample for the stage. What a sample keeps:

| output | size |
|---|---|
| `read_alignment_bam` (reads on the own assembly, with 5mC tags) | 20 to 23 GiB |
| `asm_cpg_pileup_bed` | 0.75 to 0.78 GiB |
| `hap_fastas` (both haplotypes) | 1.7 GiB |
| `primary_fasta` | 0.87 GiB |

The alignment is nine tenths of the sample's reference-aligned BAM, as on
the smoke (0.86). The pileup counts 61 to 62 million CpG sites per
sample, both haplotypes together: twice the 29 million the same reads
give on the reference, so the reads reach the assembly with their tags.
The five assemblies are those of the first run (0.12.1) by every figure
that was kept from it: haplotypes 2.91 to 3.04 Gb, the smaller N50 8.4
to 14.4 Mb, HMM-Flagger's non-Hap share 0.41 to 1.12 % (0.42 to 1.12 %
then), no `asm_*` flag.

## Evaluation profiles

An evaluation profile runs the production entrypoints with one tool
swapped, so that a second project over the same members can be compared
with a production one before anything changes for everyone. The first is
`eval-sawfish23`, shipped from 0.15.0 to 0.23.4: it set a `sawfish_image`
input of the sawfish tasks (our copy of upstream's task file with the
image as an input) to PacBio's published 2.3.0_build1 for `singleton`,
`upstream` and `cohort_call` while the default was upstream's
2.2.1_build2; every other task was unchanged, the call cache replayed
everything up to sawfish, and sawfish onward recomputed. From 0.17.0 the
default was 2.3.0_build1. 0.24.0 follows upstream v4.1.0, whose own task
pins 2.3.1 (2.3.0 with one fix): the copy, the input and the profile are
gone, and a site that still has `profiles/eval-sawfish23.json` deletes
it. How the evaluation ran: on the dev machine `tests/smoke/run.sh eval
sawfish23` initialised `project-sawfish23/` with the profile, ran the
standalone phase, then compares each member's phased SV VCF with the
production project's with truvari (`--sizemin 50 --pctseq 0`: recall,
precision, F1, genotype concordance) and prints the sawfish tasks' wall
time, core-hours and peak memory from `ugc-wgw usage` for both. On the
cluster, `ugc-wgw init --profile eval-sawfish23` on a project of its own
does the same at whole-genome scale over any two or three members that
already have production results (no trio is needed: the measure is each
member's agreement with its own production call set, plus sawfish's wall
time and peak memory); in joint mode run `--stage upstream` only and
compare `upstream`'s `sv_vcf` files, since the eval project needs no joint
call. The numbers go into `tests/smoke/README.md` and the decision into
the design log. sawfish 2.3.0 promises `discover` at
16.5 minutes and 4 GiB instead of 48.9 minutes and 72 GiB per sample with
"usually identical" output: the override's default moves to 2.3 when the
SV sets match within run-to-run noise and the memory drop holds on our
data; otherwise it waits for the upstream sync. On the chr20 smoke data
(2026-11-06) the SV sets were identical for all four members (truvari F1
and genotype concordance 1.0) and `discover` ran five to seven times
faster; on three production genomes (2026-11-09) the call sets were again
identical, record for record, with `discover` at 6 min 25 s and 3.6 GB
against 28 min and 68 GB for 2.2.1 over the 864, so 2.3.0 became the
default in 0.17.0. A `resources.tsv` row of 16 GB for `sawfish_discover`
is safe with it (the task's own request is 128 GB). An evaluation profile
is never applied to a production project.

The same harness command compares the routes a project can choose:
`run.sh eval pblab` (pbweave and pbdv), `eval pbdv` (the caller alone, on
the production alignments), `eval pbweave`, and the `-cpu` variants of the
first two. Each makes its own project, runs the standalone phase and
`validate`, and then prints, per member against the production project,
the SV sets (truvari) and the PASS small variants shared and not, inside
and outside the benchmark regions, TRGT's allele lengths, the digests side
by side (`tests/smoke/compare_runs.py`, which also takes two digest
directories brought back from a cluster) and the changed tasks' resources.
The first results are in chapter 12 ("The pblab tools"), in the section
on 50 production genomes above, and in the smoke README.

A comparison between two versions of a tool says whether something
changed, not whether the calls are right. For that the smoke carries a
truth-set score: `tests/smoke/run.sh validate` compares the smoke's HG002
calls on chr20 with GIAB's HG002 v5.0q benchmark, small variants with
aardvark and structural variants with truvari (bench, then refine), for
the standalone route and the joint one, and prints the rows that
`tests/smoke/VALIDATION.md` keeps per release. On the first run (0.17.0,
DeepVariant 1.10.0, sawfish 2.3.0) the SNV F1 was 0.9985 for DeepVariant's
own set and 0.9977 for the GLnexus slice, the indel F1 0.950 and 0.939, the
SV F1 0.928 after refinement. It reports and records; `--min-f1` turns a
figure into a gate once a few releases have shown its spread.
