# 14 Reading the pages

`ugc-wgw summary` writes one page per sample and one per cohort (chapter
07 has the command and where the files go). This chapter is for the person
who opens them: what each section shows, how to read it, and where the
explanation of an analysis lives. The pages are self-contained HTML:
inline styles and charts, nothing fetched from the network, so they can be
copied and mailed.

## What the marks mean

The same marks are used on every page (since 1.1.0), and none of them
relies on colour alone:

| Mark | Meaning |
|---|---|
| A full red pill, `fail` | A check failed. In the list of members: a red square. |
| An outlined orange pill, `warn` | A warning. In the list of members: an orange ring. |
| A pale green pill, `pass` | Every check passed. In the list: a small green dot. |
| A red edge (wide) or an orange edge (narrow) on a table row | The row's member or flag fails or warns. |
| A red band, or a hatched orange band, in the list of sections | The section holds something that fails, or only warns. The number beside it counts the members concerned (on a sample page: the flags); the tooltip names the flags. |
| The same counts under a section's name | "2 fail", "1 warn": members flagged in this section. A grey note ("13 outliers") is information, not a status. |
| A red ring in a chart | A member beyond the cohort's spread or past a threshold; a member within it is a dot. |
| A purple ring around a point, a purple edge on a row | The member you marked (below, "Marking a member"). |
| A diamond | On a sample page: this sample among its cohort. |

The list of sections on the left is drawn as a chromosome: one band per
section, with a frame on the band of the section in view. Bands take a
colour only for a status. In a narrow window the list moves to the top of
the page. The name of a section stays in view beside its content while
you scroll; the widest sections (the members, the distributions, the
assemblies) keep it in a bar above them and use the whole width.

**Light and dark.** The pages follow the system setting; the switch at
the top of the list (Auto, Light, Dark) overrides it. The choice is kept
in the browser and handed to the next page of the report in its link.
Printed pages are always light.

**Tables.** Click a header to sort by it, click again to reverse; the
header can also be reached with the Tab key and sorted with Enter. Numbers
sort as numbers whatever their form (`3,971,501`, `2.0 Mb`, `648 kb`,
`99.93%`, `17m 27s`); an empty cell sorts last. A table that is wider
than the window scrolls sideways on its own. The small **TSV** button
under a table of three rows or more saves it as tab-separated text:
the rows shown, in the order shown, so sort and filter first.

**Words on the page.** A flag comes with what it means and what to do
(the words of chapter 13); a metric of the distributions with what it
measures and what moves it, as the tooltip of its label and in the
list "What these metrics are" under the chart.

## A reading order for a new cohort

1. **Overview of the cohort page.** The cards (members, with results, QC
   pass, warn, fail), the stages that ran, and any warning for the cohort
   as a whole.
2. **The failures.** Type `fail` in the member finder on the left; chapter
   13 says what each flag means and what to do.
3. **Identity.** Duplicates, pedigree errors and contaminated samples
   before anything else is interpreted: they change who is in the cohort.
4. **Distributions.** One strip per metric across the members; the
   outliers are the members to open.
5. **The analyses**, in any order: frequencies, tandem repeats,
   methylation and cell-type composition, the targeted callers, and for
   an assembly cohort the assemblies and the pangenome.

## The cohort page

### Finding a member

The list on the left holds the sections and, below them, every member
with a mark for its QC status (a red square for fail, an orange ring for
warn). The box above the members narrows the list as you type an id, a
status or a flag name (`fail`, `related_hub`, the start of an id, and the
name of a tool for members that were not made with the default ones);
Enter opens the first match.

### Needs attention

The second section: one row per flag that fails or warns, the failures
first, with the number of members, what the flag means, what to do,
and the members. It is the list to work from. Under it, a button saves
the ids of the members that do not fail, one a line (`summary
--pass-list` is the command for a list that also keeps one of each
undeclared related pair).

To go through the members of a row one by one: type the flag in the
member finder, open the first, and step with the keys `j` (next) and
`k` (previous). The filter travels with you: the sample pages show
"2 of 5" and skip the members it leaves out.

### Marking a member

Click a point in any chart, or type an id in the box above the
distributions: the member gets a ring in every row of every chart, its
rows in the tables an edge, its entry in the list of members a mark.
Click the point again, or empty the box, to clear. The address of the
page then ends in `?m=<id>`, so the link can be sent; a sample page
links to its cohort page this way ("See it among every member").
From 150 members a chart draws only the outliers, and the ring shows
where the marked member is among the others.

### Overview and members

The cards, the cohort runs summarised (stage, run, version, attempt), the
members without a result, and the cohort's warnings: `mixed_tools` when
the members were made with more than one aligner or small-variant caller
(nothing is refused for it; joint calls, frequencies and outlier
statistics can show the difference as a batch effect). The members table
has one row per member with its QC status and flags and the main numbers;
click a header to sort, type in its box to filter (the box appears from
100 members), each id links to the sample page.

### Distributions across members

Every metric on its own scale: the median, the interquartile box, the
members beyond the median ± 3 scaled MADs or past a threshold as red
rings, QC thresholds as dashed lines. Above 150 members the points become
a band with only the outliers drawn. The assembly metrics are part of it
when the cohort has assemblies.

The four rows that follow the sex chromosomes (chrX and chrY depth over
the autosomes, the assembly's chrX and chrY fractions) hold two
populations, so a member is compared with the members of its own sex
(since 1.1.0; before, a small cohort with more members of one sex listed
every member of the other). The table below the chart names the median a
member was compared with.

The count under the section's name and in the list of sections is the
members that fail a threshold shown here (depth, mapped reads, read
quality). The outliers are counted in a grey note: in a large cohort
there are always some, and an outlier is a member to look at, not a
failure.

### Sequencing batches

The members by when and on what they were sequenced, read from the read
groups of each member's BAM (since 1.2.0; loads, runs and cell uses
since 1.2.1). No sample sheet column is needed for it. Three words:

- A **load** is the SMRT cells an instrument started together: a Revio
  starts its four cells about half an hour apart, each a movie with
  its own time in its name; a gap of more than four hours starts
  another load. It is the unit a pool of samples shares, and the row
  of the table.
- An **instrument run** is what the instrument calls a run (the
  `RUNID` of a read group, written by SMRT Link 26 and later). It can
  hold several loads.
- A **SMRT cell** has an id of its own (`SMRTCELLID`). A cell that is
  used again keeps it and is started again a day or more later, in the
  same instrument run or in a later one: its movies in order are its
  first, second and third **use**.

What the section shows:

- **Four metrics against the date** (mean depth, read N50, read
  quality, phase block NG50), a point per member at its first load. A
  step, a drift, or one day apart from the rest is what to look for:
  read quality and length belong to the sequencing, depth and phasing
  follow them.
- **The loads**: date, the instrument run (the instrument, where the
  read groups name no run), cells with each cell's id and use
  ("EA000001 (2)": the second use of that cell), members, and the
  median of the four metrics among a load's members.
  A median in orange lies beyond the other loads' medians (median ± 3
  scaled MADs over the loads with three members or more, from four
  such loads). It is a batch to look at, not a flag: no status changes
  for it.
- **mark** on a load's row rings its members in every chart of the
  page, the distributions included: the quickest way to see whether a
  batch stands apart in something else as well.
- **The SMRT cells**, when the read groups have their ids: each cell
  with its uses, the date and the members of each.

**A sample's reads by use.** A barcoded sample is spread over the uses
of its cells, and the per-sample metrics are those of all its reads
together. What the project recorded about each read file when the
sample was registered says how the reads divide: a file is one movie,
so one use of one cell. Without any further computation the pages show

- on the cohort page, **the uses compared**: per use the cells, the
  reads and bases of the cohort's members, what one sample got from
  one use of a cell (the mean), and for every sample with reads from
  the first and from a later use of the same cell the later over the
  first (the median over those pairs, with their number): the one
  figure that does not depend on which samples of a pool are in the
  cohort. Mean read length, read N50 and read quality per use stand
  beside it;
- on the sample page, under Reads: each movie with its run, cell and
  use, its reads, bases, mean read length, N50 and read quality, its
  share of the sample, and the sample's share by use ("use 1 40 %,
  use 2 39 %, use 3 21 %");
- in the explorer: each member's share from every use, and its mean
  use weighted the same way, as metrics.

**What is exact and what is not** depends on the `.pbi` index beside
each BAM, and the pages say which of three cases a cohort is in:

| The files have | Reads | Bases, read length, N50, quality | Compared by |
|---|---|---|---|
| a `.pbi` with every read's length and quality (SMRT Link 26 writes it) | exact | exact (the quality is a file's median) | bases |
| a `.pbi` without them, or a record made by 1.3.0 | exact | estimated, no N50 | reads |
| no `.pbi` | estimated from the file's size | estimated, no N50 | bases, estimated |

An estimate is the reads times the mean length of a file's first 1,000
reads, and the median quality of those. A file's first reads are not
typical of it: on the first whole genomes they were 7 to 20 % longer
than the file's mean, differently from file to file, so an estimate is
a hint and no more. In that case a sample's page says how far off the
bases are: the files' sum beside the count over the sample's aligned
reads.

The record is made when a sample is registered. A project whose files
were registered without being read has none, and the page says so;
one made before 1.3.1 has the estimates. `ugc-wgw samples check` reads
every file's head and its index again (under a second a file beyond
the file system's own time) and the next `summary` has the exact
figures. No digest is built again for any of this.

**Which use a movie is** is counted over every read file registered
in the project (since 1.3.2), not over the members that have results:
registration reads each file's run and cell from its header, so a
cell's first, second and third use are known before any of its samples
has run, and a member's numbers do not change as the others finish.
The SMRT cells table says for each use how many of its registered
samples have results ("3 of 24 samples"). A project registered before
1.3.2 has no cells in its record: the uses are then counted among the
members with results, the page says so, and one `ugc-wgw samples
check` records them.

Three limits. A load none of whose samples is registered in the
project is not seen, and the count starts later for that cell. A
cell's bases are those of its samples in this cohort, not its output:
reads without a barcode and samples outside the cohort are not
counted. And a file that holds several movies (a merged BAM) cannot be
divided: such a sample has no shares.

A member sequenced on several loads is in each of them. A sample that
entered as calls, or whose BAM has no read groups, is listed under the
table.

### Exploring: two metrics against each other

`<cohort>.explore.html`, linked from the list on the left of the cohort
page ("Explore: two metrics"), draws any metric of the cohort's
distributions against any other, a point per member, coloured by a
grouping: QC status, sex, predicted ancestry, instrument, load,
chemistry, the aligner and caller, or a flag (carried or not).
Each axis can be logarithmic. Under the plot: how many members have
both values, and their rank correlation (Spearman's).

It is for seeing what goes with what before a difference is read as
biology: depth against almost anything, read length against phase
blocks and assembly contiguity, any metric against itself coloured by
instrument. The correlation says how strongly two metrics go together
in this cohort, not why.

Hover a point for the member's id and values; click it to open the
member's page. The choice is in the page's address
(`?x=depth_mean&y=sv_total&c=instrument`), so a view can be bookmarked
or sent. The page draws its chart with a script and holds every
member's values (about 300 kB for a thousand members); the cohort
summary itself stays as it is and needs no script to be read.

### Sex consistency

The sheet, the coverage inference, somalier's chrX call and the sex each
run used, side by side, with the disagreements listed. The assemblies'
karyotypes are counted next to them.

### Identity (`cohort_qc`)

The relatedness histogram of every pair with the thresholds drawn, the
pairs worth a look with what the sheet expects of them, the identity
flags, the ancestry projection (superpopulation counts and a PC1/PC2
scatter over the 1000 Genomes background) and the members whose extract
was made in the stage. Ancestry here is a description of structure, not
an origin. [The stage's page](stages/cohort_qc.md) explains the checks;
chapter 13 the flags.

### Cohort call sets and allele frequencies

The joint small-variant VCF, the merged SVs with the support histogram,
the tandem-repeat merge, then `cohort_freq`'s summary: allele-frequency
bins, singletons, call rate, sex strata.
[`cohort_freq`'s page](stages/cohort_freq.md) says how to read the counts
and use the files.

### Tandem repeats (`cohort_tr`)

The disease-locus screen's pathogenic and intermediate rows and any call
in doubt, each with the member's own dropout class at the locus; the
per-locus table; the expansion outliers per member; the loci with the
most listed members. Read the per-locus table first: it says where the
classes can be trusted
([`cohort_tr`'s page](stages/cohort_tr.md), "Reading the screen on a real
cohort"). A research screen, not a diagnostic result.

### Methylation and cell-type composition (`cohort_methyl`)

The stage's labels and their member counts, the events per member, the
genes with the most members carrying an event, the recurrent regions, the
imprinting screen and the comparisons; then the cell-type composition: a
ribbon with one column per member, the cohort's composition per cell
type, the members' spread, and the members far from the cohort. A member
with many events and an unusual composition is first of all a different
mixture of cells. [`cohort_methyl`'s page](stages/cohort_methyl.md) has
"Reading the scores" and "Cell-type composition".

### Variants and methylation (`cohort_mqtl`)

When the stage ran: how many members are in the model, how many islands,
variants and pairs were tested, how many islands and pairs stand at the
false-discovery rate, and two inflation factors: of the far pairs, the
null (about 1 when nothing systematic runs through the cohort), and of
the tested pairs, which real associations raise as well. A warning names
a covariate group the model lacks. Then the islands, one row each: the
island with its gene and region type, its lead variant, the distance,
how many members differ from the commonest genotype, the effect in
methylation points, the p- and q-values and how many of the island's
pairs stand. It is a screen for research; an island is a place to look,
starting with its events in the Methylation section and the carriers'
own pages. [`cohort_mqtl`'s page](stages/cohort_mqtl.md) has "Reading
the result".

### Structural variants of the graph in every member (`cohort_graph_gt`)

Only when the project names a graph cohort and the stage ran. Which
graph, how many of its SV alleles are in the list and how many were
genotyped, in how many members, and the share of genotypes called. Then
the stage's own measure of its error: for the members that are in the
graph, the genotype from the reads against the genotype from the
assembly, by where the allele starts. Read the first row (outside tandem
repeats and excluded regions) as the genotyper's error; inside a tandem
repeat the two often write the same allele differently, and in the
excluded regions neither is to be trusted. The sites by type and length
say how many are variable in this cohort and how many only the graph's
members carry. The member table lists call rate and carried alleles;
`graph_gt_missing_rate` names the members whose share of uncalled sites
stands out. [`cohort_graph_gt`'s page](stages/cohort_graph_gt.md) has
"Reading the result".

### Targeted callers

Across the cohort: Paraphase copy-number histograms of the regions with
the most variation and a table of every region, StarPhase diplotype
frequencies per gene with the called rate, HLA allele frequencies,
mitorsaw's unexplained fraction with the members above its threshold, and
the members' haplogroups and macro-haplogroups. These are the tables
`ugc-wgw export` writes.

### Assemblies and the pangenome (assembly cohorts)

One row per member with both haplotypes side by side, the trio QC,
Flagger, the reliable fraction, the concordance and both callers' counts.
For `cohort_pangenome`: the chromosomes built with their nodes, edges and
length, the contigs the split assigned to a chromosome or left ambiguous
per haplotype, the allele frequencies of the vcfwave VCF, truvari's
recall, precision, F1 and genotype concordance against the read-based SV
merge, the graph's growth (the sequence the reference lacks against the
number of members, as an expectation for members at random and in the
cohort's own order; everything the members carry with its core; a table
of what one more member adds at a few sizes), the graph's structure
(haplotype sequence and reference gaps per chromosome, the node degree
histogram, records by nesting level, vcfwave type and allele length) and
the members' genotypes in the graph VCF (call rate, singletons, het and
hom-alt counts). The graph is Cactus's clip graph: haplotype sequence
that stays unaligned over 10 kb or more is not in it (the
`cohort_pangenome` page; with `full_graph` the page adds the size of the
graph before the clip). A member's call rate is the share of sites where
both of its haplotypes have sequence in the graph; the frequency summary's call
rate counts a member with one haplotype there as called, so it is the
higher of the two. The member rate follows the contiguity of the assembly
and falls as a cohort grows (the same twenty members: 0.949 in a chr20
graph of 20, 0.914 in one of 100), so it is read against the cohort's own
median: members below it by more than three scaled MADs are listed, as a
signal for the next cohort freeze, not as a sample flag.
`pg_member_call_rate_min` adds an absolute floor where a site wants one.

## The sample page

When the page is made with `--cohort`, two things come from the
cohort:

- **Previous and next member**, at the top of the list on the left,
  with the sample's place ("5 of 12"); keys `k` and `j`. The order is
  the cohort's. Coming from the cohort page with a text in the member
  finder, only the members it keeps are stepped through. (This reads
  the file `<cohort>.summary.members.js` beside the pages; a page
  copied alone still has the plain previous and next links.)
- **Among cohort `<id>`**, the second section: the sample as a diamond
  on the cohort's spread, a row per metric of the cohort page's
  distributions, with its value and its percentile (the share of
  members with a lower value). A ring instead of the diamond: an
  outlier, or past the threshold. The rows that follow the sex
  chromosomes compare with the members of the same sex.

A fixed menu on the left and these sections:

| Section | What it shows |
|---|---|
| Overview | The QC flags, the sex from every source (sheet, coverage, somalier) beside the one the run used, the runs summarised, and the aligner and small-variant caller behind the sample (preview tools are named as such). |
| Reads | Counts, lengths, quality, mapped share; where and when the sample was sequenced (instrument, dates, movies, kits, chemistry; each movie's run, SMRT cell and use where the read groups name them), from its BAM's read groups. |
| Coverage | Mean depth per chromosome, the chrX and chrY ratios behind the sex inference, sawfish's most common copy number per chromosome. |
| The genome in one picture | Below. |
| Small variants | Counts, Ts/Tv, het/hom, substitution spectrum, indel lengths, site quality and depth histograms, runs of homozygosity. |
| Structural variants | By type and size. |
| Phasing | Blocks, phased share, block N50. |
| Tandem repeats | Coverage dropouts and the catalog's known disease loci with their genotypes; with `--cohort`, the member's rows of the cohort's screen and its strongest expansion outliers. |
| Methylation | CpG counts, MethBat's region classes, the imprinting regions; with `--cohort`, the member's cell-type composition beside the cohort's medians. |
| Targeted callers | Paraphase, mitorsaw with the collapsed chrM counts and a haplogroup per haplotype, StarPhase, kivvi. |
| Medically relevant genes | Below. |
| Assembly | When the sample has one: below. |
| Identity | With `--cohort`: closest relative, relatedness and expectation, heterozygosity ratio, somalier's chrX call, ancestry, its identity flags. When the closest sample of the table is a contaminated one (`related_hub`), which is close to everybody, the card shows the closest member that is not, or none, and a line names the hub. |
| Messages, files, software | The workflow messages, the files read, tool versions as pinned, engine versions, the reference build and its checksums, citations. |

The blocks marked "with `--cohort`" come from the cohort's runs and are
joined when the page is made, so they appear on pages written by `summary
--cohort` and say which cohort they are from.

### The genome in one picture

A row per chromosome, all on one scale (since 1.2.0). On top, the mean
depth per 1 Mb bin as an area, the sample's mean dashed across it, and
sawfish's copy number as a line (the lane's height is 0 to 4 copies; the
depth lane's top is 2.2 times the mean, a pile-up above it is cut).
Under it, thin lanes on the same axis, each drawn when the sample has
the result:

| Lane | Shows |
|---|---|
| Phase blocks | The blocks of 250 kb and more, in two tones in turn. A gap: phasing breaks there, or the blocks are short. |
| Runs of homozygosity | The runs of 250 kb and more. Not on chrX and chrY of a sample with one X: there the whole chromosome is one run, which says nothing. |
| Structural variants | The PASS calls of 10 kb and more (the 500 longest), a mark each, as long as the variant and coloured by type. |
| Assembled reliably | The share of each bin both haplotypes cover outside Flagger's flagged regions; full colour is all of it. |

The picture is for what lines up: a dip in depth under a deletion and a
step down in copy number; a run of homozygosity where the phase blocks
stop (no heterozygous sites to phase); a gap in the assembly at a
duplication or a centromere. Hover for positions. The numbers behind it
are in the sections below it and in the digest.

### Medically relevant genes

A table of how well the sample's data cover each gene of a list: a
research aid, not a clinical report. It does not say whether a gene
carries a variant of consequence.

**The list.** GIAB's 273 challenging medically relevant genes (CMRG
v1.00; autosomal; genes that short-read benchmarks covered poorly; the
ones with very large copy-number variation, LPA, CR1, the KIR genes and
SMN2, are not in it). A project names another list with `genes_bed` in
`config.json`: a BED of chromosome, start, end, name. The digests are
rebuilt for it with `summary --force`.

| Column | Meaning |
|---|---|
| mean depth | The mean of the 500 bp depth windows that overlap the gene's span (introns included), and that over the sample's mean. |
| windows at 10x or more | The share of those windows with a depth of 10 or more. **Covered** means 95% of them. |
| lowest window | The lowest of them. |
| in one phase block | The share of the gene inside the longest phase block that touches it, and how many touch it. **In one block** means 90%. "no block": no heterozygous variant was phased there, as in a homozygous stretch. |
| in a run of homozygosity | The share of the gene inside a run of 250 kb or more. |
| copy number other than expected | sawfish's copy numbers over the gene when not 2 (not 1 on chrX and chrY of a male sample; a gene in a pseudo-autosomal region of a male sample shows its 2 here). |
| structural variants (PASS) | The PASS calls that overlap the span, by type. A genome has a structural variant every few tens of kilobases, most of them small and in introns, so most long genes have some. |
| both haplotypes assembled, assembled reliably | With an assembly: the share of the gene both haplotypes cover (dipcall's `dip.bed`), and that outside Flagger's flagged regions. **Assembled** means 99% on both. |

"Genes worth a look" lists the genes that are not covered, have another
copy number than expected, a structural variant of 10 kb or more, or
are not assembled on both haplotypes; every gene is in the folded
table. Depth alone can look
fine in a gene with a close paralogue, where reads of one copy map to
the other: the list leaves the worst of those out, and the targeted
callers' section has the ones the pipeline resolves.

The cohort page has the same list across the members: per gene, the
share of members in which it is covered, in one phase block and
assembled, and how many have a structural variant or another copy
number there. A gene that is poorly covered in most members is a
property of the gene; one that is poorly covered in a few is a property
of those members, which the table names.

### The Assembly section

Every file the assembly stages write: the haplotypes' contiguity (length,
contigs, NG50, LG50 and auNG against a 3.1 Gb genome, hifiasm's
low-quality regions, the NGx curve), then one line each for the primary
contigs (HiFi-only samples: their length, number and NG50) and for the
reads on the assembly (whether the alignment is kept, and the CpG sites
of the 5mC pileup in assembly coordinates); Flagger's composition of the diploid
assembly (Err, Dup, Hap, Col, Unk as a stacked bar, with the bases and the
flagged blocks), also per haplotype, with GC, N bases, telomeric contig
ends and the contigs with the most non-Hap bases; for trio-binned samples
the switch and Hamming errors with the contigs that carry the most
switches; the chromosomes (assembled fraction per chromosome and
haplotype, a track of `reliable.bed` and `dip.bed` coverage in 1 Mb bins,
a per-chromosome table); the karyotype with its evidence; both callers'
statistics (records, SNVs, indels, Ts/Tv, het and hom-alt genotypes,
missing genotypes, the indel-length and substitution spectra, records by
FILTER class and type, PAV's PASS structural variants by size); the
reliable region in full; and the concordance with the sample's read-based
SNVs. A sample with only an assembly gets these sections, provenance and
the files table like any other.
