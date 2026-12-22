version 1.0
# ugc-pacbio-wgw — stage `cohort_pangenome`: a Minigraph-Cactus graph of the cohort's haplotype assemblies, built per chromosome, its cohort VCFs and their allele frequencies
# origin: none
# see docs/DESIGN.md §5, §13; docs/ENTRYPOINTS.md §8.2
import "../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl" as BackendConfiguration
import "ugc_wgw/cohort/concat.wdl" as Concat
import "ugc_wgw/cohort/freq.wdl" as Freq
import "ugc_wgw/pangenome/cactus_chrom.wdl" as Chrom
import "ugc_wgw/pangenome/cactus_map.wdl" as CactusMap
import "ugc_wgw/pangenome/cactus_split.wdl" as Split
import "ugc_wgw/pangenome/growth.wdl" as Growth
import "ugc_wgw/pangenome/mask_rdna.wdl" as MaskRdna
import "ugc_wgw/pangenome/member_stats.wdl" as MemberStats
import "ugc_wgw/pangenome/names.wdl" as Names
import "ugc_wgw/pangenome/truvari.wdl" as Truvari
import "ugc_wgw/pangenome/vcf_post.wdl" as Post
import "ugc_wgw/provenance.wdl" as Provenance

workflow ugc_wgw_cohort_pangenome {
  meta {
    description: "ugc-pacbio-wgw stage cohort_pangenome: the members' haplotype assemblies (the assembly stage's contract) as a Minigraph-Cactus graph on the decoy-free GRCh38. One genome-wide split step maps every haplotype to a reference-only graph and bins contigs by chromosome (Cactus's --mgSplit, with its ambiguity rule); four tasks per requested chromosome construct the SV graph (from every member, or from the first construct_members), map every haplotype to it, align and join (GBZ, GFA, VCF, vcfwave VCF); the VCFs are gathered, renamed to the sample IDs and unphased for members that are not trio-binned; allele frequencies come from the cohort_freq tasks on the vcfwave VCF with missing genotypes kept missing (no assembled sequence there) and the XX/XY strata from the members' inferred karyotypes; optionally truvari bench against the cohort's read-based SV merge. The graph's paths of non-trio members are not haplotypes (hifiasm's local phasing): no LD, imputation or PanGenie-style use without statistical phasing."
    outputs: {
      pangenome_vcf: {
        description: "<cohort_id>.pangenome.<ref_name>.vcf.gz: the cohort's graph VCF (vg deconstruct) over the requested chromosomes, sample IDs restored, non-trio members unphased"
      },
      pangenome_vcf_index: {
        description: "Tabix index"
      },
      pangenome_wave_vcf: {
        description: "The same after vcfwave: alleles realigned to the reference, complex records decomposed"
      },
      pangenome_wave_vcf_index: {
        description: "Tabix index"
      },
      chromosomes_built: {
        description: "The chromosomes built, the order of every per-chromosome array"
      },
      chrom_gbzs: {
        description: "The per-chromosome GBZ graphs"
      },
      chrom_gfas: {
        description: "The per-chromosome GFAs (gzipped)"
      },
      chrom_graph_stats: {
        description: "graph-stats.tsv per chromosome (nodes, edges, length)"
      },
      chrom_path_stats: {
        description: "cactus-graphmap-join's path-stats per chromosome: every haplotype path fragment with its length"
      },
      chrom_refgaps: {
        description: "The reference intervals the graph does not cover, per chromosome (the join's refgaps BED)"
      },
      chrom_genome_bp: {
        description: "Paths and bp per genome (sample#haplotype) in each chromosome's graph"
      },
      chrom_degree_stats: {
        description: "vg stats -D of each chromosome's GBZ: the node degree histogram"
      },
      chrom_growth: {
        description: "Per chromosome <cohort_id>.pangenome.<ref>.<chromosome>.growth.tsv (panacus): how much of the graph, in base pairs and nodes, exactly c members carry, for everything they carry and for the sequence the reference lacks, and the cumulative amount in the cohort's order; the summary turns the histograms into growth curves"
      },
      chrom_logs: {
        description: "The Cactus logs per chromosome (construct, map, align, join), tarred"
      },
      construct_members_built: {
        description: "How many of the cohort's first members built minigraph's SV graph: construct_members, or the cohort's size"
      },
      rdna_mask_table: {
        description: "With mask_rdna: <cohort_id>.pangenome.<ref>.<chromosome>.rdna_mask.tsv, per haplotype the rDNA copies found on the contigs of the reference's rDNA chromosome, the contigs left out and the bases replaced by N before that chromosome's graph was built; absent otherwise"
      },
      chrom_full_gbzs: {
        description: "With full_graph: per chromosome <cohort_id>.pangenome.<ref>.<chromosome>.full.gbz, the graph before the clip (every haplotype's whole sequence); empty otherwise"
      },
      chrom_full_gfas: {
        description: "With full_graph: the same as <...>.full.gfa.gz; empty otherwise"
      },
      chrom_full_graph_stats: {
        description: "With full_graph: <...>.full.graph-stats.tsv, nodes, edges and length of the full graph; empty otherwise"
      },
      chrom_full_genome_bp: {
        description: "With full_graph: <...>.full.genome-bp.tsv, paths and bp per genome in the full graph; empty otherwise"
      },
      chrom_full_logs: {
        description: "With full_graph: the Cactus log of each chromosome's full join; empty otherwise"
      },
      chrom_construct_genomes: {
        description: "Per chromosome <cohort_id>.pangenome.<ref>.<chromosome>.construct_genomes.txt: the genomes (haplotypes) whose sequence built minigraph's SV graph, one per line; every genome of the chromosome unless construct_members is set"
      },
      name_map: {
        description: "sample_id, Cactus-safe name, trio per member"
      },
      split_log: {
        description: "cactus-graphmap-split's minigraph.split.log"
      },
      split_cactus_logs: {
        description: "The split's three Toil step logs, tarred (the per-haplotype mapping times)"
      },
      contig_sizes: {
        description: "The split step's contig_sizes.tsv"
      },
      ambiguous_contigs: {
        description: "genome, assigned, ambiguous contig counts from the split"
      },
      member_stats_shards: {
        description: "bcftools stats --samples - of the vcfwave VCF per requested chromosome"
      },
      member_stats: {
        description: "<cohort_id>.pangenome.<ref_name>.members.tsv: per member hom-ref, hom-alt and het genotypes, singletons, missing genotypes, sites and call rate in the graph VCF"
      },
      freq_vcf: {
        description: "<cohort_id>.pangenome.<ref_name>.freq.vcf.gz: sites-only frequencies of the vcfwave VCF (AC, AN, AF, NS, per-stratum tags)"
      },
      freq_vcf_index: {
        description: "Tabix index"
      },
      freq_summary: {
        description: "The frequency summary (resource, metric, key, value)"
      },
      freq_samples: {
        description: "Members with their stratum and whether the VCF has them"
      },
      truvari_summary: {
        description: "truvari bench summary.json of the graph's SVs against the cohort_merge SV VCF (with sv_vcf)"
      },
      truvari_details: {
        description: "truvari's output directory, tarred (with sv_vcf)"
      },
      ugc_wgw_workflow_version: {
        description: "ugc_wgw_version echoed"
      },
      ugc_wgw_manifest: {
        description: "Workflow-side provenance record"
      }
    }
  }

  parameter_meta {
    ugc_wgw_version: {
      description: "ugc-pacbio-wgw version the run was submitted with"
    }
    cohort_id: {
      description: "Frozen cohort ID; output prefix"
    }
    sample_ids: {
      description: "Members in the frozen cohort's order"
    }
    hap1_fastas: {
      description: "Each member's first haplotype (the assembly stage's hap_fastas[0]), same order"
    }
    hap2_fastas: {
      description: "Each member's second haplotype, same order"
    }
    trios: {
      description: "Whether each member's assembly is trio-binned (its genotypes keep their phase)"
    }
    sample_sexes: {
      description: "XX, XY or empty per member, from assembly_call's inferred karyotype: the frequency strata"
    }
    sample_sex_sources: {
      description: "Where each member's sex came from (karyotype, or empty)"
    }
    chromosomes: {
      description: "Chromosomes to build; default: the map's asm_graph_chromosomes (chr1-22, X, Y). The split step is genome-wide regardless"
    }
    build_other_contigs: {
      description: "Also build the graph of the other contig (chrM and the unplaced contigs lumped together)"
    }
    sv_vcf: {
      description: "The cohort_merge SV VCF to compare the graph's SVs with (truvari bench), when given"
    }
    sv_vcf_index: {
      description: "Its index"
    }
    split_cpu: {
      description: "Cores of the split task (cactus-graphmap-split over the gathered alignments; the mapping has its own tasks)"
    }
    split_map_cores: {
      description: "Cores of each member's mapping task (ugc_wgw_cactus_map: the member's two haplotypes against the reference-only graph, one after the other). Default 8: minigraph uses few cores of one mapping"
    }
    map_mem_gb: {
      description: "Memory (GB) of each member's mapping task; default 60 plus 15 times the member's two gzipped FASTAs (55 GB measured for a chr20-only haplotype, 65-80 GB for a whole one)"
    }
    split_mem_gb: {
      description: "Memory (GB) of the split task"
    }
    split_disk_gb: {
      description: "Disk (GB) of the split step; default from the input sizes"
    }
    construct_members: {
      description: "The first so many members, in the cohort's order, build minigraph's SV graph of every chromosome; all members are mapped to it, aligned and joined. Unset: every member builds it. The construct adds one haplotype after another (about three minutes each on chr20) and is the part of a chromosome's graph that cannot be divided; a member left out keeps its variants through the alignment (99 % of its alleles of 50 bp or more on the dev machine's four genomes), while satellite-rich stretches resolve differently for every member"
    }
    mask_rdna: {
      description: "Replace the ribosomal DNA arrays of the members' contigs by N on the chromosome that holds the reference's rDNA unit (rdna_unit), before that chromosome's graph is built, and leave out the contigs that are then almost all N. GRCh38 has rDNA on chr21 only, so the rDNA contigs of all five acrocentric chromosomes are assigned to chr21, where each unit costs minigraph a base alignment of over a hundred kb on one core, in the construct and again in the mapping; they add next to nothing to the SV graph. Off: the contigs go into the graph as the assembly has them. The members' assemblies themselves are never changed"
    }
    rdna_unit: {
      description: "With mask_rdna: the reference's rDNA unit as <contig>:<start>-<end> (1-based, inclusive). The default is GRCh38's RNA45SN2 on chr21; another reference build needs its own"
    }
    full_graph: {
      description: "Also write every chromosome's full graph (GBZ and GFA): the graph before Cactus's clip, which removes haplotype sequence that stays unaligned to the SV graph over 10 kb or more. Every other output (the VCFs, the frequencies, the growth curves, chrom_gbzs and chrom_gfas) is of the clip graph whatever this says. One more task per chromosome, on the align task's cached graph"
    }
    cons_retain_pages: {
      description: "cactus-align --consRetainPages for each chromosome's align task: auto (Cactus 4's default: the alignment job keeps freed memory pages when its request has room, which is faster and grows into the request), 0 (never) or 1"
    }
    construct_cpu: {
      description: "Cores of each chromosome's construct task (the minigraph of Cactus 4.0.0 keeps three to five busy on most chromosomes, under two on chr21)"
    }
    construct_mem_gb: {
      description: "Memory (GB) of each chromosome's construct task and of its minigraph job (24 GB the highest of 24 chromosomes at 100 members, on chr21)"
    }
    chrom_cpu: {
      description: "Cores of each chromosome's map, align and join tasks"
    }
    chrom_map_cores: {
      description: "Cores per minigraph mapping in a chromosome's graph (default 4: chrom_cpu / 4 haplotypes map at once)"
    }
    chrom_mem_gb_floor: {
      description: "Memory (GB) of a chromosome's align task at least"
    }
    chrom_mem_gb_per_100mb: {
      description: "Memory (GB) per 100 Mb of chromosome; the largest of the three rules applies"
    }
    chrom_mem_gb_per_gb: {
      description: "Memory (GB) of the align task per Gb of haplotype sequence in the chromosome's graph (haplotypes and the reference times the chromosome's length), on top of 32 GB: the rule that knows the cohort's size (at 100 members chr1 gets 183 GB and chr20 71; their largest command used 68 and 22 GiB under Cactus 4.0.0. 8 until 1.0.0, set under Cactus 3.3.0)"
    }
    chrom_join_mem_gb_per_gb: {
      description: "Memory (GB) of the join task per Gb of haplotype sequence in the chromosome's graph, on top of 16 GB and at least 32 (chr20: 32 GB at 20 members, 42 at 100, 68 at 200; measured peaks 4, 17 and 36 GiB)"
    }
    freq_threads: {
      description: "Threads of each frequency shard"
    }
    freq_mem_gb: {
      description: "Memory (GB) of each frequency shard"
    }
    ref_map_file: {
      description: "ugc-wgw reference map (docs/DESIGN.md §10.4); keys used here: name, asm_fasta, asm_fasta_index, asm_graph_chromosomes"
    }
    backend: {
      description: "Backend where the workflow will be executed",
      choices: [
        "GCP",
        "Azure",
        "AWS-HealthOmics",
        "HPC"
      ]
    }
    zones: {
      description: "Zones where compute will take place; required if backend is set to 'GCP'"
    }
    cpuPlatform: {
      description: "Optional minimum CPU platform to use for tasks on GCP"
    }
    gpuType: {
      description: "Optional type of GPU/Accelerator to use (no GPU task in this stage)"
    }
    container_registry: {
      description: "Container registry for upstream images; default quay.io/pacbio"
    }
    preemptible: {
      description: "Where possible, run tasks preemptibly (no effect on HPC)"
    }
  }

  input {
    String ugc_wgw_version
    String cohort_id
    Array[String] sample_ids
    Array[File] hap1_fastas
    Array[File] hap2_fastas
    Array[Boolean] trios
    Array[String] sample_sexes
    Array[String] sample_sex_sources = []
    Array[String]? chromosomes
    Boolean build_other_contigs = false
    File? sv_vcf
    File? sv_vcf_index
    Int split_cpu = 16
    Int split_map_cores = 8
    Int? map_mem_gb
    Int split_mem_gb = 64
    Int? split_disk_gb
    Int? construct_members
    Boolean mask_rdna = false
    String rdna_unit = "chr21:8205988-8219301"
    Boolean full_graph = false
    String cons_retain_pages = "auto"
    Int construct_cpu = 16
    Int construct_mem_gb = 48
    Int chrom_cpu = 16
    Int chrom_map_cores = 4
    Int chrom_mem_gb_floor = 64
    Int chrom_mem_gb_per_100mb = 32
    Int chrom_mem_gb_per_gb = 3
    Int chrom_join_mem_gb_per_gb = 2
    Int freq_threads = 2
    Int freq_mem_gb = 4
    File ref_map_file

    # Backend configuration
    String backend = "HPC"
    String? zones
    String? cpuPlatform
    String? gpuType
    String? container_registry
    Boolean preemptible = true
  }

  call BackendConfiguration.backend_configuration { input:
    backend = backend,
    zones = zones,
    cpuPlatform = cpuPlatform,
    gpuType = gpuType,
    container_registry = container_registry
  }

  RuntimeAttributes default_runtime_attributes = if preemptible
    then backend_configuration.spot_runtime_attributes
    else backend_configuration.on_demand_runtime_attributes

  #@ except: DeclarationName
  Map[String, String] ref_map = read_map(ref_map_file)
  String ref_name = ref_map["name"]
  String out_prefix = "~{cohort_id}.pangenome.~{ref_name}"
  Array[String] graph_chromosomes = read_lines(ref_map["asm_graph_chromosomes"])  # !FileCoercion
  Array[String] requested = select_first([chromosomes, graph_chromosomes])
  Array[String] other = if build_other_contigs then ["chrOther"] else []
  Array[String] to_build = flatten([requested, other])

  call Names.ugc_wgw_pangenome_names { input:
    cohort_id = cohort_id,
    sample_ids = sample_ids,
    trios = trios,
    ref_index = ref_map["asm_fasta_index"],  # !FileCoercion
    chromosomes = requested,
    chrom_mem_gb_floor = chrom_mem_gb_floor,
    chrom_mem_gb_per_100mb = chrom_mem_gb_per_100mb,
    chrom_mem_gb_per_gb = chrom_mem_gb_per_gb,
    chrom_join_mem_gb_per_gb = chrom_join_mem_gb_per_gb,
    construct_members = construct_members,
    runtime_attributes = default_runtime_attributes
  }

  # hap1, hap2 of each member in cohort order, matching the genome names <safe>.1, <safe>.2
  Array[File] hap_fastas = flatten(transpose([hap1_fastas, hap2_fastas]))

  # steps 1 and 2 in shards: the reference-only graph once per reference, then one task per member, so that the call
  # cache maps a member once for every cohort it is in (the nested cohorts of a ladder)
  call CactusMap.ugc_wgw_cactus_refgraph { input:
    ref_fasta = ref_map["asm_fasta"],  # !FileCoercion
    runtime_attributes = default_runtime_attributes
  }
  scatter (i in range(length(sample_ids))) {
    call CactusMap.ugc_wgw_cactus_map { input:
      member = sub(ugc_wgw_pangenome_names.genome_names[2 * i], "\\.1$", ""),
      genome_names = [ugc_wgw_pangenome_names.genome_names[2 * i], ugc_wgw_pangenome_names.genome_names[2 * i + 1]],
      hap_fastas = [hap1_fastas[i], hap2_fastas[i]],
      ref_fasta = ref_map["asm_fasta"],  # !FileCoercion
      ref_graph = ugc_wgw_cactus_refgraph.graph,
      cpu = split_map_cores,
      mem_gb = map_mem_gb,
      runtime_attributes = default_runtime_attributes
    }
  }

  call Split.ugc_wgw_cactus_split { input:
    cohort_id = cohort_id,
    ref_name = ref_name,
    ref_fasta = ref_map["asm_fasta"],  # !FileCoercion
    genome_names = ugc_wgw_pangenome_names.genome_names,
    hap_fastas = hap_fastas,
    ref_contigs = ref_map["asm_graph_chromosomes"],  # !FileCoercion
    ref_graph = ugc_wgw_cactus_refgraph.graph,
    graph_fasta = ugc_wgw_cactus_map.graph_fasta[0],
    pafs = ugc_wgw_cactus_map.paf,
    step_logs = flatten([[ugc_wgw_cactus_refgraph.log], ugc_wgw_cactus_map.log]),
    cpu = split_cpu,
    mem_gb = split_mem_gb,
    disk_gb = split_disk_gb,
    runtime_attributes = default_runtime_attributes
  }

  # mask_rdna: the tar of the chromosome that holds the reference's rDNA unit is written again with the members' rDNA
  # arrays replaced by N; the chromosome's tasks find their tar by its name, so the masked one takes the place of the
  # split step's. A split without that chromosome (a test on one chromosome's reads) leaves the option without effect
  String rdna_chromosome = sub(rdna_unit, ":.*$", "")
  scatter (chrom_tar in ugc_wgw_cactus_split.chrom_tars) {
    if (basename(chrom_tar) == "~{rdna_chromosome}.tar") {
      File rdna_tar = chrom_tar
    }
    if (basename(chrom_tar) != "~{rdna_chromosome}.tar") {
      File other_tar = chrom_tar
    }
  }
  Array[File] rdna_tars = select_all(rdna_tar)
  if (mask_rdna && length(rdna_tars) > 0) {
    call MaskRdna.ugc_wgw_pangenome_mask_rdna { input:
      cohort_id = cohort_id,
      ref_name = ref_name,
      chromosome = rdna_chromosome,
      chrom_tar = rdna_tars[0],
      rdna_unit = rdna_unit,
      runtime_attributes = default_runtime_attributes
    }
  }
  Array[File] chrom_tars = if defined(ugc_wgw_pangenome_mask_rdna.masked_tar)
    then flatten([select_all(other_tar), select_all([ugc_wgw_pangenome_mask_rdna.masked_tar])])
    else ugc_wgw_cactus_split.chrom_tars

  scatter (chrom in to_build) {
    Int chrom_mem = if chrom == "chrOther" then chrom_mem_gb_floor else ugc_wgw_pangenome_names.chrom_mem_gb[chrom]
    Int chrom_join_mem = if chrom == "chrOther" then chrom_mem_gb_floor else ugc_wgw_pangenome_names.chrom_join_mem_gb[chrom]
    # steps 4 to 7, one task each: its own request, and the call cache as the checkpoint between them
    call Chrom.ugc_wgw_cactus_chrom_construct { input:
      cohort_id = cohort_id,
      ref_name = ref_name,
      chromosome = chrom,
      chrom_tars = chrom_tars,
      chromfile = ugc_wgw_cactus_split.chromfile,
      split_root = ugc_wgw_cactus_split.split_root,
      construct_genomes = ugc_wgw_pangenome_names.construct_genomes,
      cpu = construct_cpu,
      mem_gb = construct_mem_gb,
      runtime_attributes = default_runtime_attributes
    }
    call Chrom.ugc_wgw_cactus_chrom_map { input:
      cohort_id = cohort_id,
      ref_name = ref_name,
      chromosome = chrom,
      chrom_tars = chrom_tars,
      split_root = ugc_wgw_cactus_split.split_root,
      sv_gfa = ugc_wgw_cactus_chrom_construct.sv_gfa,
      chromfile_mg = ugc_wgw_cactus_chrom_construct.chromfile_mg,
      sv_train = ugc_wgw_cactus_chrom_construct.sv_train,
      cpu = chrom_cpu,
      map_cores = chrom_map_cores,
      runtime_attributes = default_runtime_attributes
    }
    call Chrom.ugc_wgw_cactus_chrom_align { input:
      cohort_id = cohort_id,
      ref_name = ref_name,
      chromosome = chrom,
      chrom_tars = chrom_tars,
      split_root = ugc_wgw_cactus_split.split_root,
      map_tar = ugc_wgw_cactus_chrom_map.map_tar,
      cons_retain_pages = cons_retain_pages,
      cpu = chrom_cpu,
      mem_gb = chrom_mem,
      runtime_attributes = default_runtime_attributes
    }
    call Chrom.ugc_wgw_cactus_chrom_join { input:
      cohort_id = cohort_id,
      ref_name = ref_name,
      chromosome = chrom,
      vg = ugc_wgw_cactus_chrom_align.vg,
      hal = ugc_wgw_cactus_chrom_align.hal,
      sv_gfa = ugc_wgw_cactus_chrom_construct.sv_gfa,
      step_logs = [ugc_wgw_cactus_chrom_construct.log, ugc_wgw_cactus_chrom_map.log, ugc_wgw_cactus_chrom_align.log],
      cpu = chrom_cpu,
      mem_gb = chrom_join_mem,
      runtime_attributes = default_runtime_attributes
    }
    if (full_graph) {
      call Chrom.ugc_wgw_cactus_chrom_join_full { input:
        cohort_id = cohort_id,
        ref_name = ref_name,
        chromosome = chrom,
        vg = ugc_wgw_cactus_chrom_align.vg,
        cpu = chrom_cpu,
        mem_gb = chrom_join_mem,
        runtime_attributes = default_runtime_attributes
      }
    }
    call Growth.ugc_wgw_pangenome_growth { input:
      cohort_id = cohort_id,
      ref_name = ref_name,
      chromosome = chrom,
      gfa = ugc_wgw_cactus_chrom_join.gfa,
      name_map = ugc_wgw_pangenome_names.name_map,
      runtime_attributes = default_runtime_attributes
    }
  }

  Int construct_n = select_first([construct_members, length(sample_ids)])
  Array[String] header_common = [
    "##ugc_wgw_cohort_pangenome_version=~{ugc_wgw_version}",
    "##ugc_wgw_cohort_pangenome_cohort=~{cohort_id}",
    "##ugc_wgw_cohort_pangenome_construct=minigraph's SV graph built from the first ~{construct_n} of ~{length(sample_ids)} members in cohort order; every member is mapped to it, aligned and joined",
    "##ugc_wgw_cohort_pangenome_graph=Minigraph-Cactus v4.0.0, per-chromosome construction (--mgSplit) on the decoy-free GRCh38",
    "##ugc_wgw_cohort_pangenome_ambiguity=contigs enter a chromosome's graph only when at least 75/50/25 % of their length (below 100 kb, below 1 Mb, from 1 Mb) aligns to one reference contig with a best/second ratio of 2 or more at MAPQ 5 or more (cactus-graphmap-split); other contigs are in no graph",
    "##ugc_wgw_cohort_pangenome_phase=genotypes of trio-binned members are phased (paternal|maternal); the others are unphased: hifiasm's hap1/hap2 are local phase blocks, so the graph's paths of those members are not haplotypes (no LD, imputation or PanGenie-style use without statistical phasing)"
  ]

  call Post.ugc_wgw_pangenome_vcf_post as post_raw { input:
    chromosomes = to_build,
    vcfs = ugc_wgw_cactus_chrom_join.vcf,
    vcf_indices = ugc_wgw_cactus_chrom_join.vcf_index,
    rename_samples = ugc_wgw_pangenome_names.rename_samples,
    unphase_samples = ugc_wgw_pangenome_names.unphase_samples,
    header_lines = header_common,
    out_prefix = out_prefix,
    runtime_attributes = default_runtime_attributes
  }

  call Post.ugc_wgw_pangenome_vcf_post as post_wave { input:
    chromosomes = to_build,
    vcfs = ugc_wgw_cactus_chrom_join.wave_vcf,
    vcf_indices = ugc_wgw_cactus_chrom_join.wave_vcf_index,
    rename_samples = ugc_wgw_pangenome_names.rename_samples,
    unphase_samples = ugc_wgw_pangenome_names.unphase_samples,
    header_lines = flatten([header_common, ["##ugc_wgw_cohort_pangenome_vcfwave=alleles realigned to the reference and complex records decomposed by vcfwave"]]),
    out_prefix = "~{out_prefix}.wave",
    runtime_attributes = default_runtime_attributes
  }

  # frequencies of the vcfwave VCF, one shard per requested chromosome; a missing genotype stays missing (no assembled sequence)
  Array[String] header_freq = flatten([header_common, [
    "##ugc_wgw_cohort_freq_strata=XX,XY (the karyotype assembly_call inferred; members of unknown karyotype are counted in the unstratified tags only)",
    "##ugc_wgw_cohort_freq_missing_gt=./. is kept: the haplotype has no assembled sequence there, so the call rate (NS over members) reports assembly coverage"
  ]])
  scatter (i in range(length(requested))) {
    call Freq.ugc_wgw_bcftools_freq as freq_shard { input:
      vcf = post_wave.vcf,
      vcf_index = post_wave.vcf_index,
      regions_bed = ugc_wgw_pangenome_names.chrom_beds[i],
      sample_ids = sample_ids,
      sample_sexes = sample_sexes,
      header_lines = header_freq,
      missing_to_homref = false,
      out_prefix = "~{out_prefix}.freq.~{requested[i]}",
      threads = freq_threads,
      mem_gb = freq_mem_gb,
      runtime_attributes = default_runtime_attributes
    }
  }
  # per-member genotype statistics of the vcfwave VCF, one shard per requested chromosome
  scatter (i in range(length(requested))) {
    call MemberStats.ugc_wgw_pangenome_member_stats as member_stats_shard { input:
      vcf = post_wave.vcf,
      vcf_index = post_wave.vcf_index,
      regions_bed = ugc_wgw_pangenome_names.chrom_beds[i],
      out_prefix = "~{out_prefix}.wave.~{requested[i]}",
      runtime_attributes = default_runtime_attributes
    }
  }
  call MemberStats.ugc_wgw_pangenome_member_stats_gather { input:
    stats = member_stats_shard.stats,
    out_prefix = out_prefix,
    runtime_attributes = default_runtime_attributes
  }
  call Concat.ugc_wgw_bcftools_concat as concat_freq { input:
    naive = true,
    vcfs = freq_shard.shard_vcf,
    vcf_indices = freq_shard.shard_vcf_index,
    out_prefix = "~{out_prefix}.freq",
    runtime_attributes = default_runtime_attributes
  }
  call Post.ugc_wgw_pangenome_freq_summary { input:
    freq_vcf = concat_freq.vcf,
    freq_vcf_index = concat_freq.vcf_index,
    vcf_samples = freq_shard.vcf_samples[0],
    sample_ids = sample_ids,
    sample_sexes = sample_sexes,
    sample_sex_sources = sample_sex_sources,
    out_prefix = "~{out_prefix}.freq",
    runtime_attributes = default_runtime_attributes
  }

  if (defined(sv_vcf)) {
    # truvari refuses multiallelic records: the comparison copy is split, the primary VCFs are not
    call Truvari.ugc_wgw_vcf_split_multiallelic { input:
      vcf = post_wave.vcf,
      vcf_index = post_wave.vcf_index,
      out_prefix = "~{out_prefix}.wave",
      runtime_attributes = default_runtime_attributes
    }
    call Truvari.ugc_wgw_truvari_bench { input:
      base_vcf = select_first([sv_vcf]),
      base_vcf_index = select_first([sv_vcf_index]),
      comp_vcf = ugc_wgw_vcf_split_multiallelic.biallelic_vcf,
      comp_vcf_index = ugc_wgw_vcf_split_multiallelic.biallelic_vcf_index,
      out_prefix = out_prefix,
      runtime_attributes = default_runtime_attributes
    }
  }

  call Provenance.ugc_wgw_manifest_write { input:
    ugc_wgw_version = ugc_wgw_version,
    stage = "cohort_pangenome",
    subject_type = "cohort",
    subject_id = cohort_id,
    member_ids = sample_ids,
    upstream_workflow_name = "Minigraph-Cactus v4.0.0 (cactus-minigraph, cactus-graphmap, cactus-graphmap-split, cactus-align, cactus-graphmap-join)",
    runtime_attributes = default_runtime_attributes
  }

  output {
    File pangenome_vcf = post_raw.vcf
    File pangenome_vcf_index = post_raw.vcf_index
    File pangenome_wave_vcf = post_wave.vcf
    File pangenome_wave_vcf_index = post_wave.vcf_index
    Array[String] chromosomes_built = to_build
    Array[File] chrom_gbzs = ugc_wgw_cactus_chrom_join.gbz
    Array[File] chrom_gfas = ugc_wgw_cactus_chrom_join.gfa
    Array[File] chrom_graph_stats = ugc_wgw_cactus_chrom_join.graph_stats
    Array[File] chrom_path_stats = ugc_wgw_cactus_chrom_join.path_stats
    Array[File] chrom_refgaps = ugc_wgw_cactus_chrom_join.refgaps
    Array[File] chrom_genome_bp = ugc_wgw_cactus_chrom_join.genome_bp
    Array[File] chrom_degree_stats = ugc_wgw_cactus_chrom_join.degree_stats
    Array[File] chrom_growth = ugc_wgw_pangenome_growth.growth
    Array[File] chrom_logs = ugc_wgw_cactus_chrom_join.logs
    Array[File] chrom_construct_genomes = ugc_wgw_cactus_chrom_construct.construct_list
    Int construct_members_built = construct_n
    File? rdna_mask_table = ugc_wgw_pangenome_mask_rdna.table
    Array[File] chrom_full_gbzs = select_all(ugc_wgw_cactus_chrom_join_full.full_gbz)
    Array[File] chrom_full_gfas = select_all(ugc_wgw_cactus_chrom_join_full.full_gfa)
    Array[File] chrom_full_graph_stats = select_all(ugc_wgw_cactus_chrom_join_full.full_graph_stats)
    Array[File] chrom_full_genome_bp = select_all(ugc_wgw_cactus_chrom_join_full.full_genome_bp)
    Array[File] chrom_full_logs = select_all(ugc_wgw_cactus_chrom_join_full.log)
    Array[File] member_stats_shards = member_stats_shard.stats
    File member_stats = ugc_wgw_pangenome_member_stats_gather.members
    File name_map = ugc_wgw_pangenome_names.name_map
    File split_log = ugc_wgw_cactus_split.split_log
    File split_cactus_logs = ugc_wgw_cactus_split.cactus_logs
    File contig_sizes = ugc_wgw_cactus_split.contig_sizes
    File ambiguous_contigs = ugc_wgw_cactus_split.ambiguous_contigs
    File freq_vcf = concat_freq.vcf
    File freq_vcf_index = concat_freq.vcf_index
    File freq_summary = ugc_wgw_pangenome_freq_summary.summary
    File freq_samples = ugc_wgw_pangenome_freq_summary.samples
    File? truvari_summary = ugc_wgw_truvari_bench.summary
    File? truvari_details = ugc_wgw_truvari_bench.details
    String ugc_wgw_workflow_version = ugc_wgw_version
    File ugc_wgw_manifest = ugc_wgw_manifest_write.ugc_wgw_manifest
  }
}
