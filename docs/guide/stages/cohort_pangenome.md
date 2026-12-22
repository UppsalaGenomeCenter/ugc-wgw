# `cohort_pangenome`

A Minigraph-Cactus pangenome graph of the members' assemblies and its
variants.

| | |
|---|---|
| Subject | cohort |
| Modes | assembly |
| All stages | [08 Stages](../08-stages.md) |

The last stage of the assembly mode builds a Minigraph-Cactus graph of the
cohort's haplotype assemblies on the decoy-free GRCh38 and turns it into
cohort VCFs with allele frequencies. The graph is built one chromosome at a
time (Cactus's `--mgSplit` route): every member's two haplotypes are mapped
to a reference-only graph in a task of their own, one step bins the contigs
by chromosome, then every requested chromosome is constructed, mapped,
aligned and joined, one task for each of the four steps. The tools are
cactus v4.0.0 (since 0.30.0; v3.3.0 before: its fork of minigraph 0.21,
a vg build past 1.78.0, vcfwave, panacus 0.5.2) from the
`comparative-genomics-toolkit/cactus` image, bcftools 1.23 from
`pb_wdl_base` and truvari 5.5.0.

```mermaid
flowchart TD
  asm[/"hap_fastas and trio of every member (assembly)"/]:::data --> names["Cactus-safe names SAMPLE.1 and SAMPLE.2 (SAMPLE#1, SAMPLE#2 in Cactus 4 files);<br/>per-chromosome BEDs and memory from the reference index"]
  kar[/"inferred_karyotype of every member (assembly_call)"/]:::data --> freq
  ref[/"asm_fasta"/]:::data --> rg["cactus-minigraph --refOnly:<br/>the reference-only graph, once per reference"]
  names --> map
  rg --> map
  subgraph mem["per member"]
    map["cactus-graphmap --mgSplit:<br/>its two haplotypes against that graph"]
  end
  map --> split["alignments gathered; cactus-graphmap-split:<br/>one tar per chromosome (genome-wide)"]
  split --> cons
  split -. "mask_rdna" .-> mask["rDNA arrays of the contigs replaced by N<br/>on the reference's rDNA chromosome"]
  mask -.-> cons
  names --> cons
  subgraph per["per requested chromosome"]
    cons["cactus-minigraph construct: the SV graph,<br/>from every member or the first construct_members"]
    cons --> cmap["cactus-graphmap: every haplotype mapped to it"]
    cmap --> align["cactus-align --pangenome"]
    align --> chrom["cactus-graphmap-join --vcf --vcfwave --gbz --gfa:<br/>the clip graph"]
    align -. "full_graph" .-> full["cactus-graphmap-join --gfa full --gbz full:<br/>the graph before the clip"]
    chrom --> grow["panacus: coverage histograms,<br/>growth in the cohort's order"]
  end
  grow --> gr[/"chrom_growth"/]:::result
  full --> fo[/"chrom_full_gbzs, chrom_full_gfas"/]:::result
  chrom --> post["concat; sample IDs restored; non-trio members unphased;<br/>header lines (the raw and the vcfwave VCF)"]
  post --> freq["ugc_wgw_bcftools_freq per chromosome on the vcfwave VCF,<br/>missing genotypes kept; concat; summary"]
  post --> ms["bcftools stats per chromosome: each member's genotypes, gathered"]
  chrom --> gs[/"path-stats, refgaps, genome-bp, degree per chromosome"/]:::result
  sv[/"cohort_merge SV VCF of pangenome_sv_cohort, else of this cohort, if any"/]:::data --> tv["truvari bench, 50 bp and longer, sequence comparison off"]
  post --> tv
  post --> out[/"pangenome_vcf, pangenome_wave_vcf, chrom_gbzs, chrom_gfas,<br/>freq_vcf, freq_summary, member_stats, truvari_summary"/]:::result
  freq --> out
  ms --> out
  tv --> out
  classDef default fill:none,stroke:#8a8f95
  classDef data fill:#5d6875,stroke:#5d6875,color:#ffffff
  classDef result fill:#2f7d4a,stroke:#2f7d4a,color:#ffffff
  classDef box fill:#1f7a70,fill-opacity:0.10,stroke:#1f7a70,stroke-opacity:0.45
  class mem,per box
```

Text version: `ugc_wgw_pangenome_names` maps each sample ID to a Cactus-safe
genome name (dots and dashes to `_`; a collision fails the run), writes the
rename table and, from the reference index, a BED and a memory size per
requested chromosome; `ugc_wgw_cactus_refgraph` runs `cactus-minigraph
--refOnly` on the reference; per member `ugc_wgw_cactus_map` runs
`cactus-graphmap --mgSplit` of its two haplotypes (`<name>.1`, `<name>.2`)
against that graph; `ugc_wgw_cactus_split` writes the seqfile (`GRCh38`,
then every haplotype in cohort order), concatenates the members'
alignments, runs `cactus-graphmap-split` over the whole genome, and tars
each chromosome's directory with its seqfile; with `mask_rdna`,
`ugc_wgw_pangenome_mask_rdna` writes the tar of the reference's rDNA
chromosome again with the members' rDNA arrays replaced by N (the
section "Ribosomal DNA" below); per requested chromosome
four tasks follow one another, each untarring what it needs and rewriting
the paths to itself: `ugc_wgw_cactus_chrom_construct` runs
`cactus-minigraph` (the SV graph, from every haplotype of the chromosome
or from those of the first `construct_members` members),
`ugc_wgw_cactus_chrom_map` runs `cactus-graphmap` (every haplotype mapped
to that graph, several at a time), `ugc_wgw_cactus_chrom_align` runs
`cactus-align --pangenome` and `ugc_wgw_cactus_chrom_join` runs
`cactus-graphmap-join` with `--vcf --vcfwave --gbz --gfa` (the clip
graph); with `full_graph`, `ugc_wgw_cactus_chrom_join_full` runs it once
more on the align task's graph with `--gfa full --gbz full` (the graph
before the clip, `chrom_full_gbzs` and `chrom_full_gfas`); then
`ugc_wgw_pangenome_growth` runs panacus on the chromosome's GFA; two
`ugc_wgw_pangenome_vcf_post` calls bring every chromosome VCF to the
cohort's sample columns (a member without sequence in a chromosome's
graph, an XX member on chrY, gets missing genotypes there), concatenate
the raw and the vcfwave VCFs, restore the sample IDs (`bcftools
reheader`), unphase the members that were not trio-binned and add the
header lines (cohort, chromosomes, the ambiguity rule, the phase policy);
the `cohort_freq` tasks run per
chromosome on the vcfwave VCF with missing genotypes kept, their shards are
concatenated and `ugc_wgw_pangenome_freq_summary` writes the summary (since
0.12.0 also records by nesting level, vcfwave type and allele length);
`ugc_wgw_pangenome_member_stats` runs `bcftools stats --samples -` per
chromosome on the same VCF and the gather task sums each member's
genotypes, singletons, missing calls and call rate (`member_stats`); the
join task keeps the join's path statistics and reference gaps and adds
the bases per genome and the node degree histogram; with a read-based SV
merge, a biallelic copy of the vcfwave VCF (`bcftools norm -m -any`; truvari
refuses multiallelic records) goes through `ugc_wgw_truvari_bench`; the
manifest.

Contigs enter a chromosome's graph only when enough of their length aligns
to one reference contig (75, 50 or 25 % below 100 kb, below 1 Mb and from 1
Mb, with a best-to-second ratio of 2 at MAPQ 5 or more, Cactus's defaults);
the rest is ambiguous and in no graph. `ambiguous_contigs` counts them per
haplotype, and the summary's cohort page shows the totals. The other
contigs (chrM and the unplaced ones, lumped together as `chrOther`) are
built only with `build_other_contigs = true`.

| Driver fills | You may override |
|---|---|
| `cohort_id`, `sample_ids`, `hap1_fastas`, `hap2_fastas` and `trios` (from every member's `assembly`), `sample_sexes` and `sample_sex_sources` (`XX`, `XY` or empty from every member's `assembly_call` karyotype; the sheet's sex is not used), `sv_vcf` and its index (the `cohort_merge` SV VCF of `pangenome_sv_cohort`, else of this cohort, any version and either read mode, when one exists) | `chromosomes` (the map's chr1–22, X, Y), `build_other_contigs` (false), `split_map_cores` (8: cores of each member's mapping task), `map_mem_gb` (60 GB plus 15 times the member's gzipped FASTAs), `split_cpu` (16), `split_mem_gb` (64), `split_disk_gb` (from the inputs), `construct_members` (unset: every member builds the SV graph), `full_graph`, `mask_rdna`, `rdna_unit` (false: the clip graph only), `construct_cpu` (4), `construct_mem_gb` (32), `chrom_cpu` (16: the map, align and join tasks), `chrom_map_cores` (4), `chrom_mem_gb_floor` (64), `chrom_mem_gb_per_100mb` (32), `chrom_mem_gb_per_gb` (8; the largest of the three rules wins), `chrom_join_mem_gb_per_gb` (2), `freq_threads` (2), `freq_mem_gb` (4) |

`chromosomes = ["chr20"]` under `stage_inputs.cohort_pangenome` is how the
ladder runs (and the smoke): every haplotype is still mapped genome-wide
and the split covers every chromosome, only the per-chromosome tasks are
limited. Every
member needs a successful `assembly` and `assembly_call` at the version
(or `--any-version`); freeze the pangenome cohort from `ugc-wgw summary
--pass-list` (chapter 06) so that no assembly with a QC failure enters the
graph. `ugc-wgw cohort rank` (chapter 06) chooses which members and how
many: it orders them by the structural variants each adds and shows where
the cohort's common variation is covered.

**The ranking is recommended, not required.** The stage builds a graph of
any frozen cohort whose members are assembled:

```bash
ugc-wgw summary --mode assembly --pass-list asm-pass.txt     # the members whose assemblies pass QC
ugc-wgw cohort freeze G1 --samples asm-pass.txt              # or any list of yours
ugc-wgw submit --mode assembly --stage cohort_pangenome --cohort G1
```

The ranking needs the read-based track (the cohort's `cohort_merge` and
`cohort_qc`), and that is the route to prefer: it is also where a
contaminated sample and a pair of relatives are found, which nothing in
the assembly track notices. Without it the choice of members is yours,
and the only thing this stage reads from the read-based results, the SV
merge it compares the graph with, is skipped with a note when the cohort
has none. Chapter 01, "How the tracks relate", has the whole picture.

A graph of a subset has genotypes for its own members only.
[`cohort_graph_gt`](cohort_graph_gt.md) takes the graph's structural
variants and genotypes them in every member of a read-based cohort.

## Cactus 4 since 0.30.0

The stage ran Cactus 3.3.0 until 0.29.1 and runs 4.0.0 from 0.30.0 on.
What that means for a user:

- **Two runs of the same input now give the same bytes.** With 3.3.0 two
  builds of one cohort differed in up to 0.4 % of a member's SV alleles.
- **It is faster**, most of all the join: on the four chr20 genomes of
  the dev machine the four chromosome tasks took 27 minutes where they
  took 59, each member's mapping to the reference half an hour for 40
  minutes.
- **The graph is not the same graph.** Away from satellite-rich
  stretches the two versions describe the same variation; inside them
  4.0.0 describes fewer SV bases and leaves fewer genotypes missing. Against GIAB's HG002 benchmark the two score alike. Do
  not compare a 3.3.0 graph with a 4.0.0 graph record by record, and do
  not expect anything of a 3.3.0 graph to replay: every task of the
  stage has a new image, the members' mappings included.
- **Haplotypes are named `SAMPLE#1` and `SAMPLE#2`** in Cactus's own
  files and in the tables made from them (`ambiguous_contigs`,
  `contig_sizes`, `chrom_construct_genomes`), where 3.3.0 wrote
  `SAMPLE.1`. The VCFs' sample columns are the sample IDs as before.

## One mapping per member, and the ladder

A haplotype's alignment to the reference-only graph depends on that
haplotype and the reference, not on the other members. So the mapping is
one task per member, with the member's files as its only inputs, and
miniwdl's call cache keeps it: a second cohort that holds the same member
does not map it again. That is what makes a ladder of nested cohorts
affordable. Freeze them as prefixes of one ranking (`ugc-wgw cohort rank
--emit`, chapter 06), set `chromosomes` to `["chr20"]`, and run them
smallest first:

```bash
for k in 20 100 200 400; do
  ugc-wgw cohort rank C1 --emit $k --pass-list asm-pass.txt
  ugc-wgw cohort freeze P$k --samples <results>/reports/rank/C1.top$k.txt
  ugc-wgw submit --mode assembly --stage cohort_pangenome --cohort P$k
done
```

P100 maps 80 members, P200 another hundred, and so on; every step runs the
split and the chr20 tasks again, which is what is being measured. After
each step `ugc-wgw usage --cohort P$k --by task` has the time and memory of
`ugc_wgw_cactus_split` and the four `ugc_wgw_cactus_chrom_*` tasks against
the number of haplotypes, and the cohort page's growth curves say what
the members added. The same cohorts built on every chromosome are then graphs of
those sizes; nothing is mapped again for them.

The split's result is the same as when one task mapped everything (checked
on the dev machine: contig assignments, per-chromosome FASTAs and
alignments). The two routes are not a choice: there is one.

## The SV graph from the first members

Of a chromosome's four steps one cannot be divided. minigraph builds the
SV graph, the skeleton of large variation that everything else is aligned
onto, by adding one haplotype after another, each mapped to the graph the
earlier ones left: about three minutes per haplotype of chr20, on one or
two cores whatever the task is given. With 200 haplotypes that is ten
hours of the chromosome's nineteen; with 1,700 it is most of a week.

`construct_members` limits that step to the cohort's first members:

```json
"stage_inputs": {"cohort_pangenome": {"chromosomes": ["chr20"], "construct_members": 100}}
```

The haplotypes of the first hundred members then build the SV graph, and
every member of the cohort is mapped to it, aligned and joined as before:
the graph, its VCFs and its growth curves hold everyone. "First" is the
cohort's own order, which is the ranking's when the cohort was frozen from
`ugc-wgw cohort rank --emit` (chapter 06): the members that carry the most
structural variation not yet covered come first, which is the order a
skeleton wants. Unset, every member builds it, as before 0.26.0. On a
chromosome where none of the first members has sequence (chrY and a
construct of XX members) every haplotype of that chromosome builds it.

What it costs, as measured on a cohort of 100 (chr20, the construct of
the first 20 against the construct of all):

- **A member left out keeps what a member in the construct keeps.** Of
  the SV genotypes a member has in the graph built from everyone, 81 %
  are found again, for the 20 in the construct and for the 80 outside
  it alike; of its small variants 99.1 %.
- **Outside satellite-rich stretches the two graphs hold the same
  variation.** They describe it in different records, which is the
  other 19 %: counted as inserted minus deleted bases per member and
  100 kb, they agree in 99.6 % of the windows.
- **Satellite-rich stretches come out poorer, for everyone.** At the
  centromere's flank and the chromosome's end the subset graph describes
  18 % fewer SV bases, and half of the alleles of 10 kb or more have no
  counterpart. A smaller SV graph gives the aligner fewer anchors where
  alignment is hard anyway.
- **It is three times faster**: six hours for the chromosome against
  nineteen, the construct an hour and a half against ten.

With a larger construct the cost shrinks. A cohort of 200 built from its
first 100 members describes 5 % fewer SV bases in the satellite-rich
stretches (18 % with 20 of 100) and under 1 % fewer elsewhere, 397 of
the 420 alleles of 10 kb or more have a counterpart, and the call rate
is that of the graph built from everyone. The construct is then half the
work, and stays the same eleven hours however many members are added
after it. Whether the loss follows the share of members in the construct
or their number, these two tests cannot say.

The dev machine's four chr20 assemblies said the same in small (two of
them in the construct: 99.1 % of a left-out member's alleles of 50 bp or
more found again away from the two stretches, 86 to 90 % inside them).
The cohort page states what was done ("SV graph from the first N of M
members"), the VCF header carries
`##ugc_wgw_cohort_pangenome_construct`, and `chrom_construct_genomes`
lists the haplotypes of every chromosome's construct. To judge it on
your own data, build one rung twice: with and without
`construct_members`, the second run reusing the mappings. For a graph
that is built once and kept, every member in the construct is the
better graph; the subset is for cohorts whose construct would take days.

## Ribosomal DNA: `mask_rdna`

GRCh38 has ribosomal DNA on chr21 only (three copies of the 45S unit
at 8.21 to 8.45 Mb, with runs of N between them). A person's rDNA
arrays lie on all five acrocentric chromosomes, and an assembly holds
them as a dozen or so contigs per haplotype that are little but
copies of the 45 kb unit. The split step assigns every one of them to
chr21, the only place where they align.

There they are costly and give nothing. Once one haplotype's rDNA
contigs are in minigraph's graph, each unit of a later contig is
chained across the reference's run of N beside its copies, and each
chain pays a base alignment of over a hundred kb on a single core, one
after another; the mapping step pays the same again. The public pair
shows it: GRCh38's chr21 with T2T-CHM13's takes the construct command
320 seconds, chr22's pair 54. In a graph of many genomes chr21, one of
the smallest chromosomes, becomes the slowest by far and sets the
length of the run. The contigs themselves add next to nothing to the
SV graph, and since they come from five chromosomes they could not be
placed on chr21 in any case.

```json
"stage_inputs": {"cohort_pangenome": {"mask_rdna": true}}
```

takes them out of what the chromosome's graph is built from. One task
(`ugc_wgw_pangenome_mask_rdna`, minutes) aligns the reference's unit
to every haplotype's contigs of that chromosome, joins the copies it
finds into arrays, replaces the arrays by N, and leaves out a contig
that is then N for nine tenths of its length. The sequence beside the
arrays stays. The construct, the mapping and the alignment of that
chromosome then read the masked contigs; the other chromosomes are
not touched, and neither are the members' assemblies.

- **What changes in the results.** On that chromosome a member's
  sequence in the graph is lower by what was masked and left out, and
  the graph has no rDNA from the members.
  `rdna_mask_table` (`<cohort_id>.pangenome.<ref>.<chr>.rdna_mask.tsv`)
  says per haplotype how many copies were found, how many contigs
  were left out and how many bases were replaced; the cohort page
  gives the totals.
- **Off by default.** A graph built without it is the graph of every
  earlier version. Turn it on for a graph of many genomes, where
  chr21 would otherwise be the run's length.
- **The call cache.** The chromosome's tasks receive the tars of all
  chromosomes, so turning it on computes every chromosome's tasks
  again; the per-member mappings and the split replay.
- **Another reference build.** `rdna_unit` names the unit as
  `<contig>:<start>-<end>`; its default is GRCh38's
  `chr21:8205988-8219301` (the gene RNA45SN2). A split without that
  chromosome leaves the option without effect.

## The clip graph, and the full graph on request

The graph this stage delivers is Cactus's **clip** graph, the default of
`cactus-graphmap-join`: haplotype sequence that stays unaligned to
minigraph's SV graph over 10 kb or more is cut out, with the stubs that
leaves. That is how Minigraph-Cactus keeps centromeric satellite and
other sequence that does not align between genomes out of a graph.
Nothing is removed for being rare: the frequency-filtered graph (Cactus's
`filter`) is not made. Since Cactus 4 (0.30.0) the clip does three
things more: it removes edges that span more than 10 Mb of the reference,
trims the tangled fringe an aligner leaves around a clipped stretch (up
to 50 kb, calibrated per chromosome; the figures are in the log tar),
and keeps chromosome ends by anchoring every contig's telomere.

Every output is of this graph: both VCFs, the frequencies, the member
statistics, the growth curves, `chrom_gbzs` and `chrom_gfas`. What it
means for reading them:

- **A haplotype has less sequence in the graph than it brought.** The
  cohort page shows both per chromosome: the bases the split assigned to
  the chromosome and the bases on the haplotype's paths in the graph. On
  chr20 the difference was 3.0 Mb per haplotype (4.7 %) for the four
  genomes of the dev machine and 3.4 Mb (5.3 %) in a cohort of 100.
- **Where a haplotype's sequence was cut, its genotype is missing.**
  With the breaks between contigs, that is why a member's call rate is
  below 1.
- **The clip is measured against the SV graph.** A stretch of 10 kb or
  more stays when it aligns to minigraph's graph, so what that graph was
  built from (`construct_members`, the section above) bears on the
  largest insertions.

Since 0.28.0, `"full_graph": true` under
`stage_inputs.cohort_pangenome` adds the graph before the clip, per
chromosome, as `chrom_full_gbzs` and
`chrom_full_gfas` (`<cohort_id>.pangenome.<ref>.<chr>.full.gbz`,
`.full.gfa.gz`) with its size (`chrom_full_graph_stats`) and the bases
per haplotype in it (`chrom_full_genome_bp`). Every haplotype's whole
sequence is in that graph; what the clip would cut hangs in it as paths
that share no node with another genome, so it grows with every member
(82.6 Mb against the clip graph's 65.3 Mb for four chr20 genomes). It is
for work that needs the complete sequence in graph coordinates. The VCFs
and the statistics are still those of the clip graph: a VCF of the full
graph is not made.

It is a task of its own (`ugc_wgw_cactus_chrom_join_full`) on the align
task's graph, so it can be added to a cohort that is built already
without building anything again:

```bash
# "full_graph": true in stage_inputs.cohort_pangenome, then
ugc-wgw submit --mode assembly --stage cohort_pangenome --cohort G1 --rerun
```

Every other task replays from the call cache, as long as the cohort's
earlier run is still in it. On the four chr20 genomes the task took
2 min 44 s and 3.4 GB; it asks what the join asks.

## Growth curves

`chrom_growth` holds, per chromosome, panacus's coverage histograms: how
many base pairs and nodes of the graph are carried by exactly one member,
by two, and so on, once for everything the members carry and once for the
sequence that is not on the reference's path. From them the cohort page
draws what k members drawn at random carry between them (the growth
curve), what all of them share (the core), and, beside the expectation,
the cumulative amount in the cohort's own order. The chromosomes add up
because each is counted against the whole cohort: an XX member carries
nothing on chrY. Read the non-reference curve for where a further member
stops bringing new sequence. It never goes quite flat: satellite arrays
and other sequence that aligns poorly look new in every genome.

## Resources

Dev-machine measurements on chr20-only assemblies with Cactus 4: one
member's mapping task about half an hour for its two haplotypes (the
reference graph's index decides its memory: 55 GB with 3.3.0, where a
whole-genome haplotype took 23 minutes and 65 to 80 GB on the cluster),
the reference-only graph 4 minutes, the split 16 minutes, a chromosome's
four tasks 27 minutes with `cactus-align` peaking at 9 GB; the growth
task, the VCF post-processing, the frequencies and truvari are minutes.
Every cluster figure on this page was measured with
3.3.0 unless it says otherwise.

Each of a chromosome's four tasks has its own request, and the call cache
is a checkpoint between them: a task that fails or runs out of time is
run again alone, with the earlier ones replayed.

| task | cores | memory | what its time follows |
|---|---|---|---|
| `ugc_wgw_cactus_chrom_construct` | `construct_cpu` (16) | `construct_mem_gb` (48) | haplotypes in the construct, in batches of 50; minigraph keeps three to five cores busy on most chromosomes |
| `ugc_wgw_cactus_chrom_map` | `chrom_cpu` (16) | 16 GB plus 10 per mapping at once | haplotypes, `chrom_cpu / chrom_map_cores` at a time |
| `ugc_wgw_cactus_chrom_align` | `chrom_cpu` | the rule below | haplotypes, faster than in proportion |
| `ugc_wgw_cactus_chrom_join` | `chrom_cpu` | 16 GB plus `chrom_join_mem_gb_per_gb` (2) per Gb of haplotype sequence, at least 32 | the graph's most complex region (vcfwave) |
| `ugc_wgw_cactus_chrom_join_full` (with `full_graph`) | `chrom_cpu` | as the join | haplotypes (not measured beyond four genomes) |

Cactus runs each of these steps under Toil, which is given a memory
limit and refuses or queues a job by Cactus's own estimate of what the
job needs, not by what it uses. Two of the estimates are far above the
use, and since 0.29.1 the tasks say so:

- **Construct.** Cactus asks for the minigraph job 60 times the largest
  FASTA plus a quarter of all of them, and three times that in the mode
  this stage uses: 21 GB for chr20 with 200 haplotypes, 82 GB for chr1,
  where minigraph used 3.4 GB on chr20. Above the limit Toil stops the
  run at once (`InsufficientSystemResources`), which up to 0.29.0 hit
  every chromosome longer than about 100 Mb in a cohort of 100. The task
  now passes `construct_mem_gb` as the job's request (`--mgMemory`).
- **Map.** Cactus asks 10 GB per mapping on chr20 and 37 GB on chr1
  (minigraph used under 3 GB on chr20), and Toil starts only as many
  mappings as fit its limit: with the task's request as the limit,
  chr1's would have run one after another. Toil's limit in this task is
  now 48 GB per mapping at once, apart from the task's request; Toil
  keeps it below the node's memory by itself.

The memory of the align task is the largest of three rules:
`chrom_mem_gb_floor` (64), `chrom_mem_gb_per_100mb` (32) times the
chromosome's length in 100 Mb, and 32 GB plus `chrom_mem_gb_per_gb` (3
since 1.0.0; 8 from 0.27.0, 4 in 0.26.0) per Gb of haplotype sequence in
the chromosome's graph (the haplotypes and the reference, times its
length). The third knows the cohort: at 100 members chr1 gets 183 GB
and chr20 71, where the step's largest command used 68 and 22 GiB
under Cactus 4.0.0; at 200 members chr1 gets 332 GB and
chr20 110. The rule of 8 was set under Cactus 3.3.0, which used 96 GiB
on chr1 at 100 members and whose request there, 433 GB, no longer fitted
a 375 GB node. Beyond 200 members nothing is measured under 4.0.0: a
killed align task is run again with twice the memory (chapter 06), and a
row for `ugc_wgw_cactus_chrom_align` in `resources.tsv` with the
large-memory partition is not cut to the standard node.

The construct's defaults are those of the hundred-member whole-genome
run: 16 cores, because the minigraph that Cactus 4.0.0 ships builds
with several threads (chr5 in 20 hours where 3.3.0 took 112; chr21 does
not gain), and 48 GB, twice minigraph's highest peak (24 GB, on chr21).
The longest chromosome task of that run took 40 hours, so the site's
default limit of three days holds without a row.
None of the four has a wall-time default: give them rows (chapter 12;
one row `ugc_wgw_cactus_chrom_*` covers all four).

Outputs: the graph's cohort VCF and its vcfwave form, the GBZ and GFA per
chromosome with their statistics (graph size, path fragments, reference
gaps, bases per genome, node degrees, growth) and logs, the name map and the
split's tables, the frequency VCF with its summary and samples tables, the
members' genotype statistics, truvari's figures (chapter 07).
