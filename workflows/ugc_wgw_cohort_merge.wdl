version 1.0

# ugc-pacbio-wgw — stage `cohort_merge`: SV merge (svx or bcftools), trgt merge + trgt-lps, optional phased small-variant merge, optional GLnexus
# origin: none
# see docs/DESIGN.md §5, §7; docs/ENTRYPOINTS.md §7

import "../vendor/hifi-human-wgs-wdl/workflows/process_trgt_catalog/process_trgt_catalog.wdl" as ProcessTrgtCatalog
import "../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl" as BackendConfiguration
import "ugc_wgw/cohort/concat.wdl" as Concat
import "ugc_wgw/cohort/glnexus_scatter.wdl" as GlnexusScatter
import "ugc_wgw/cohort/regions.wdl" as Regions
import "ugc_wgw/mito/collapse.wdl" as Mito
import "ugc_wgw/mito/merge.wdl" as MitoMerge
import "ugc_wgw/cohort/sv_merge_bcftools.wdl" as BcftoolsMerge
import "ugc_wgw/cohort/svx.wdl" as Svx
import "ugc_wgw/cohort/trgt_merge_lps.wdl" as Trgt
import "ugc_wgw/provenance.wdl" as Provenance

workflow ugc_wgw_cohort_merge {
  meta {
    description: "ugc-pacbio-wgw stage cohort_merge: merge per-sample structural variants (svx or bcftools), tandem repeats (trgt merge, then trgt-lps) and optionally phased small variants across a cohort, and optionally joint-call small variants with GLnexus. Every cohort-wide step is scattered over scatter_regions."
    outputs: {
      cohort_sv_vcf: {
        description: "Cohort structural variant VCF"
      },
      cohort_sv_vcf_index: {
        description: "Index for cohort structural variant VCF"
      },
      cohort_trgt_vcf: {
        description: "Cohort TRGT VCF (trgt merge)"
      },
      cohort_trgt_vcf_index: {
        description: "Index for cohort TRGT VCF"
      },
      cohort_trgt_lps: {
        description: "Longest pure segment table (trgt-lps)"
      },
      cohort_phased_small_variant_vcf: {
        description: "bcftools merge of the per-sample phased small-variant VCFs (if merge_phased_small_variants)"
      },
      cohort_phased_small_variant_vcf_index: {
        description: "Index for merged phased small-variant VCF"
      },
      cohort_small_variant_vcf: {
        description: "GLnexus joint-called small-variant VCF, unphased (if run_glnexus)"
      },
      cohort_small_variant_vcf_index: {
        description: "Index for GLnexus VCF"
      },
      cohort_mt_small_variant_vcf: {
        description: "The members' collapsed mitochondrial small variants merged (mitorsaw; 0/1 heteroplasmic, 1/1 homoplasmic, 0/0 not reported by mitorsaw); absent when merge_mitochondria is false"
      },
      cohort_mt_small_variant_vcf_index: {
        description: "Index"
      },
      cohort_mt_sv_vcf: {
        description: "The members' collapsed mitochondrial SVs merged; absent when merge_mitochondria is false"
      },
      cohort_mt_sv_vcf_index: {
        description: "Index"
      },
      cohort_mt_haplogroups: {
        description: "Every member's mitochondrial haplogroups, one row per mitorsaw haplotype, with made_in_stage for members whose run predates the per-sample classification; absent when merge_mitochondria is false"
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
      description: "Cohort ID; output prefix is <cohort_id>.merged.<ref_name>"
    }
    sample_ids: {
      description: "Sample IDs, in the order of every per-sample array"
    }
    sv_vcfs: {
      description: "Per-sample sawfish VCFs (phased_sv_vcf from downstream/singleton, or the unphased sv_vcf)"
    }
    sv_vcf_indices: {
      description: "Per-sample sawfish VCF indices"
    }
    sv_merge_method: {
      description: "SV merge method",
      choices: [
        "svx",
        "bcftools"
      ]
    }
    svx_threads: {
      description: "svx --threads per shard"
    }
    svx_min_supp: {
      description: "svx --min-supp"
    }
    svx_mem_gb: {
      description: "Memory (GB) per svx shard; default 8 + 0.05 per sample"
    }
    trgt_vcfs: {
      description: "Per-sample TRGT VCFs (trgt_vcf from downstream, phased_trgt_vcf from singleton)"
    }
    trgt_vcf_indices: {
      description: "Per-sample TRGT VCF indices"
    }
    trgt_merge_threads: {
      description: "trgt merge --threads per shard"
    }
    trgt_merge_mem_gb: {
      description: "Memory (GB) per trgt merge shard; default 8 + 0.02 per sample"
    }
    trgt_lps_threads: {
      description: "Threads per trgt-lps shard (one shard per scatter region; default 4)"
    }
    run_glnexus: {
      description: "Joint-call small variants with GLnexus (standalone mode); needs gvcfs and gvcf_indices"
    }
    gvcfs: {
      description: "Per-sample DeepVariant gVCFs (small_variant_gvcf)"
    }
    gvcf_indices: {
      description: "Per-sample gVCF indices"
    }
    glnexus_mem_gb: {
      description: "Memory (GB) per GLnexus shard; default 32 + 0.1 per sample"
    }
    glnexus_threads: {
      description: "Threads per GLnexus shard"
    }
    merge_phased_small_variants: {
      description: "bcftools merge of the per-sample phased small-variant VCFs, as upstream family.wdl does"
    }
    phased_small_variant_vcfs: {
      description: "Per-sample phased small-variant VCFs (phased_small_variant_vcf)"
    }
    phased_small_variant_vcf_indices: {
      description: "Per-sample phased small-variant VCF indices"
    }
    bcftools_merge_mem_gb: {
      description: "Memory (GB) per bcftools merge shard; default 8 + 0.02 per sample"
    }
    merge_mitochondria: {
      description: "Merge the members' collapsed mitochondrial call sets (the driver sets it when the members have mt outputs or mitorsaw outputs to collapse here)"
    }
    mt_small_variant_vcfs: {
      description: "Per member, the collapsed chrM small-variant VCF (mt_small_variant_vcf of upstream/singleton), null for a member whose run predates it (then its mitorsaw VCF is collapsed here); aligned with sample_ids"
    }
    mt_small_variant_vcf_indices: {
      description: "Index per entry of mt_small_variant_vcfs"
    }
    mt_sv_vcfs: {
      description: "Per member, the collapsed chrM SV VCF (mt_sv_vcf), null where mt_small_variant_vcfs is null"
    }
    mt_sv_vcf_indices: {
      description: "Index per entry of mt_sv_vcfs"
    }
    mt_haplogroups: {
      description: "Per member, the haplogroup table (mt_haplogroups), null where the run has none"
    }
    mitorsaw_vcfs: {
      description: "Per member without a collapsed set, mitorsaw's VCF (mitorsaw_vcf), null otherwise; empty when every member has one"
    }
    mitorsaw_vcf_indices: {
      description: "Index per entry of mitorsaw_vcfs"
    }
    mitorsaw_hap_stats: {
      description: "Per entry of mitorsaw_vcfs, mitorsaw's JSON (mitorsaw_hap_stats)"
    }
    mito_sv_min_size: {
      description: "Allele-length difference (bp) from which a mitorsaw record is an SV, for the collapses made here (nallo's 50)"
    }
    haplogrep_tree: {
      description: "haplogrep3 tree for the haplogroups made here (phylotree-fu-rcrs@1.3 or phylotree-rcrs@17.3)"
    }
    run_haplogrep: {
      description: "Classify the haplotypes of the members collapsed here"
    }
    skip_contigs: {
      description: "Contigs left out of the GLnexus scatter (default chrM: the cohort's mitochondrial genotypes are the mt merges here)"
    }
    ref_map_file: {
      description: "ugc-wgw reference map (docs/DESIGN.md §10.4); keys used here: name, fasta, fasta_index, trgt_tandem_repeat_bed, scatter_regions"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images (svx, trgt-lps)"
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
      description: "Optional type of GPU/Accelerator to use"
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

    Array[File] sv_vcfs
    Array[File] sv_vcf_indices
    String sv_merge_method = "svx"
    Int svx_threads = 8
    Int svx_min_supp = 1
    Int? svx_mem_gb

    Array[File] trgt_vcfs
    Array[File] trgt_vcf_indices
    Int trgt_merge_threads = 2
    Int? trgt_merge_mem_gb
    Int trgt_lps_threads = 4

    Boolean run_glnexus = true
    Array[File]? gvcfs
    Array[File]? gvcf_indices
    Int? glnexus_mem_gb
    Int glnexus_threads = 32

    Boolean merge_phased_small_variants = false
    Array[File]? phased_small_variant_vcfs
    Array[File]? phased_small_variant_vcf_indices
    Int? bcftools_merge_mem_gb

    Boolean merge_mitochondria = false
    Array[File?] mt_small_variant_vcfs = []
    Array[File?] mt_small_variant_vcf_indices = []
    Array[File?] mt_sv_vcfs = []
    Array[File?] mt_sv_vcf_indices = []
    Array[File?] mt_haplogroups = []
    Array[File?] mitorsaw_vcfs = []
    Array[File?] mitorsaw_vcf_indices = []
    Array[File?] mitorsaw_hap_stats = []
    Int mito_sv_min_size = 50
    String haplogrep_tree = "phylotree-fu-rcrs@1.3"
    Boolean run_haplogrep = true
    Array[String] skip_contigs = ["chrM"]

    File ref_map_file
    String ugc_wgw_container_registry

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

  Int n_samples = length(sample_ids)
  String out_prefix = "~{cohort_id}.merged.~{ref_map["name"]}"

  # Memory defaults scale with cohort size; every one is overridable. Formulas are
  # first estimates to be replaced after the cohort smoke test (DESIGN §7).
  Int svx_mem = select_first([svx_mem_gb, 8 + ceil(n_samples * 0.05)])
  Int trgt_merge_mem = select_first([trgt_merge_mem_gb, 8 + ceil(n_samples * 0.02)])
  Int glnexus_mem = select_first([glnexus_mem_gb, 32 + ceil(n_samples * 0.1)])
  Int bcftools_merge_mem = select_first([bcftools_merge_mem_gb, 8 + ceil(n_samples * 0.02)])

  # Shards: whole contigs required, because trgt merge scopes by --contig only
  call Regions.ugc_wgw_regions_prepare { input:
    scatter_regions = ref_map["scatter_regions"],  # !FileCoercion
    require_whole_contigs = true,
    runtime_attributes = default_runtime_attributes
  }

  Int n_shards = length(ugc_wgw_regions_prepare.shard_names)

  # ---- structural variants -------------------------------------------------

  if (sv_merge_method == "svx") {
    # svx --trs wants the catalog without upstream's INCLUDE_FAIL_READS flags; reuse upstream's task
    call ProcessTrgtCatalog.filter_trgt_catalog { input:
      trgt_catalog = ref_map["trgt_tandem_repeat_bed"],  # !FileCoercion
      ref_fasta = ref_map["fasta"],  # !FileCoercion
      ref_index = ref_map["fasta_index"],  # !FileCoercion
      out_prefix = "fail_reads_subset",
      runtime_attributes = default_runtime_attributes
    }

    # non-BND types per shard; svx drops orphaned breakends under scoping (DESIGN §7.3)
    scatter (shard_index in range(n_shards)) {
      call Svx.ugc_wgw_svx_merge as svx_shard { input:
        vcfs = sv_vcfs,
        vcf_indices = sv_vcf_indices,
        out_prefix = "~{out_prefix}.structural_variants.~{ugc_wgw_regions_prepare.shard_names[shard_index]}",
        target_positions = ugc_wgw_regions_prepare.shard_targets[shard_index],
        svtypes = "INS,DEL,INV,DUP,CNV",
        trs_bed = filter_trgt_catalog.full_catalog,
        min_supp = svx_min_supp,
        threads = svx_threads,
        mem_gb = svx_mem,
        ugc_wgw_container_registry = ugc_wgw_container_registry,
        runtime_attributes = default_runtime_attributes
      }
    }

    # BND genome-wide, once, so that both mates of every breakend are in scope
    call Svx.ugc_wgw_svx_merge as svx_bnd { input:
      vcfs = sv_vcfs,
      vcf_indices = sv_vcf_indices,
      out_prefix = "~{out_prefix}.structural_variants.BND",
      svtypes = "BND",
      min_supp = svx_min_supp,
      threads = svx_threads,
      mem_gb = svx_mem,
      ugc_wgw_container_registry = ugc_wgw_container_registry,
      runtime_attributes = default_runtime_attributes
    }

    call Concat.ugc_wgw_bcftools_concat as concat_svx { input:
      vcfs = flatten([svx_shard.vcf, [svx_bnd.vcf]]),
      vcf_indices = flatten([svx_shard.vcf_index, [svx_bnd.vcf_index]]),
      out_prefix = "~{out_prefix}.structural_variants",
      allow_overlaps = true,
      runtime_attributes = default_runtime_attributes
    }
  }

  if (sv_merge_method == "bcftools") {
    scatter (shard_index in range(n_shards)) {
      call BcftoolsMerge.ugc_wgw_bcftools_merge as bcftools_sv_shard { input:
        vcfs = sv_vcfs,
        vcf_indices = sv_vcf_indices,
        regions_bed = ugc_wgw_regions_prepare.shard_beds[shard_index],
        out_prefix = "~{out_prefix}.structural_variants.~{ugc_wgw_regions_prepare.shard_names[shard_index]}",
        mem_gb = bcftools_merge_mem,
        runtime_attributes = default_runtime_attributes
      }
    }

    call Concat.ugc_wgw_bcftools_concat as concat_bcftools_sv { input:
      vcfs = bcftools_sv_shard.vcf,
      vcf_indices = bcftools_sv_shard.vcf_index,
      out_prefix = "~{out_prefix}.structural_variants",
      runtime_attributes = default_runtime_attributes
    }
  }

  # ---- tandem repeats ------------------------------------------------------

  scatter (shard_index in range(n_shards)) {
    call Trgt.ugc_wgw_trgt_merge { input:
      vcfs = trgt_vcfs,
      vcf_indices = trgt_vcf_indices,
      ref_fasta = ref_map["fasta"],  # !FileCoercion
      ref_index = ref_map["fasta_index"],  # !FileCoercion
      contigs = ugc_wgw_regions_prepare.shard_contigs[shard_index],
      out_prefix = "~{out_prefix}.trgt.~{ugc_wgw_regions_prepare.shard_names[shard_index]}",
      threads = trgt_merge_threads,
      mem_gb = trgt_merge_mem,
      runtime_attributes = default_runtime_attributes
    }
  }

  call Concat.ugc_wgw_bcftools_concat as concat_trgt { input:
    vcfs = ugc_wgw_trgt_merge.vcf,
    vcf_indices = ugc_wgw_trgt_merge.vcf_index,
    out_prefix = "~{out_prefix}.trgt",
    runtime_attributes = default_runtime_attributes
  }

  # trgt-lps per merge shard (one trgt-lps over the whole cohort VCF took 13h52m for several hundred samples), gathered in
  # shard order, which is the cohort VCF's contig order
  scatter (shard_index in range(n_shards)) {
    call Trgt.ugc_wgw_trgt_lps { input:
      vcf = ugc_wgw_trgt_merge.vcf[shard_index],
      vcf_index = ugc_wgw_trgt_merge.vcf_index[shard_index],
      out_prefix = "~{out_prefix}.trgt.~{ugc_wgw_regions_prepare.shard_names[shard_index]}",
      threads = trgt_lps_threads,
      ugc_wgw_container_registry = ugc_wgw_container_registry,
      runtime_attributes = default_runtime_attributes
    }
  }

  call Trgt.ugc_wgw_trgt_lps_gather { input:
    shards = ugc_wgw_trgt_lps.lps,
    out_prefix = "~{out_prefix}.trgt",
    runtime_attributes = default_runtime_attributes
  }

  # ---- optional: phased small variants (bcftools merge, as family.wdl) ----

  if (merge_phased_small_variants) {
    scatter (shard_index in range(n_shards)) {
      call BcftoolsMerge.ugc_wgw_bcftools_merge as bcftools_small_variant_shard { input:
        vcfs = select_first([phased_small_variant_vcfs]),
        vcf_indices = select_first([phased_small_variant_vcf_indices]),
        regions_bed = ugc_wgw_regions_prepare.shard_beds[shard_index],
        out_prefix = "~{out_prefix}.small_variants.phased.~{ugc_wgw_regions_prepare.shard_names[shard_index]}",
        mem_gb = bcftools_merge_mem,
        runtime_attributes = default_runtime_attributes
      }
    }

    call Concat.ugc_wgw_bcftools_concat as concat_phased_small_variants { input:
      naive = true,
      vcfs = bcftools_small_variant_shard.vcf,
      vcf_indices = bcftools_small_variant_shard.vcf_index,
      out_prefix = "~{out_prefix}.small_variants.phased",
      runtime_attributes = default_runtime_attributes
    }
  }

  # ---- optional: GLnexus (standalone mode) ---------------------------------
  # its own shard list: chrM left out, the cohort's mitochondrial genotypes being mitorsaw's (below)

  if (run_glnexus) {
    call Regions.ugc_wgw_regions_prepare as regions_glnexus { input:
      scatter_regions = ref_map["scatter_regions"],  # !FileCoercion
      skip_contigs = skip_contigs,
      runtime_attributes = default_runtime_attributes
    }

    call GlnexusScatter.ugc_wgw_glnexus_scatter { input:
      cohort_id = cohort_id,
      sample_ids = sample_ids,
      gvcfs = select_first([gvcfs]),
      gvcf_indices = select_first([gvcf_indices]),
      ref_name = ref_map["name"],
      shard_names = regions_glnexus.shard_names,
      shard_beds = regions_glnexus.shard_beds,
      out_prefix = "~{out_prefix}.small_variants",
      glnexus_mem_gb = glnexus_mem,
      glnexus_threads = glnexus_threads,
      default_runtime_attributes = default_runtime_attributes
    }
  }

  # ---- mitochondria: the members' collapsed chrM sets merged (one contig, no scatter) -------------
  # a member whose run predates the collapse is collapsed (and haplogrouped) here from its mitorsaw outputs

  if (merge_mitochondria) {
    scatter (i in range(n_samples)) {
      if (!defined(mt_small_variant_vcfs[i])) {
        call Mito.ugc_wgw_mito_collapse as mito_collapse_here { input:
          sample_id = sample_ids[i],
          mitorsaw_vcf = select_first([mitorsaw_vcfs[i]]),
          mitorsaw_vcf_index = select_first([mitorsaw_vcf_indices[i]]),
          mitorsaw_hap_stats = select_first([mitorsaw_hap_stats[i]]),
          mito_sv_min_size = mito_sv_min_size,
          out_prefix = "~{sample_ids[i]}.~{ref_map["name"]}",
          runtime_attributes = default_runtime_attributes
        }
        if (run_haplogrep) {
          call Mito.ugc_wgw_haplogrep as haplogrep_here { input:
            sample_id = sample_ids[i],
            mt_haplotypes_vcf = mito_collapse_here.mt_haplotypes_vcf,
            mt_haplotypes_tsv = mito_collapse_here.mt_haplotypes_tsv,
            tree = haplogrep_tree,
            out_prefix = "~{sample_ids[i]}.~{ref_map["name"]}",
            ugc_wgw_container_registry = ugc_wgw_container_registry,
            runtime_attributes = default_runtime_attributes
          }
        }
      }
      File member_mt_small = select_first([mt_small_variant_vcfs[i], mito_collapse_here.mt_small_variant_vcf])
      File member_mt_small_index = select_first([mt_small_variant_vcf_indices[i], mito_collapse_here.mt_small_variant_vcf_index])
      File member_mt_sv = select_first([mt_sv_vcfs[i], mito_collapse_here.mt_sv_vcf])
      File member_mt_sv_index = select_first([mt_sv_vcf_indices[i], mito_collapse_here.mt_sv_vcf_index])
      File? member_haplogroups = if defined(mt_haplogroups[i]) then mt_haplogroups[i] else haplogrep_here.mt_haplogroups
      if (defined(member_haplogroups)) {
        String member_with_haplogroups = sample_ids[i]
        String member_made_in_stage = if defined(mt_haplogroups[i]) then "no" else "yes"
      }
    }

    Array[String] header_mt = [
      "##ugc_wgw_cohort_merge_version=~{ugc_wgw_version}",
      "##ugc_wgw_cohort_merge_cohort=~{cohort_id}",
      "##ugc_wgw_cohort_merge_mt=the members' mitorsaw calls collapsed to diploid (ugc_wgw_mito_collapse: 0/1 heteroplasmic, 1/1 homoplasmic; FORMAT/VAF the read fraction) and merged; 0/0 = no alternate allele reported by mitorsaw for that member"
    ]

    call MitoMerge.ugc_wgw_mito_merge as mt_small_merge { input:
      vcfs = member_mt_small,
      vcf_indices = member_mt_small_index,
      header_lines = header_mt,
      out_prefix = "~{out_prefix}.mt_small_variants",
      runtime_attributes = default_runtime_attributes
    }

    call MitoMerge.ugc_wgw_mito_merge as mt_sv_merge { input:
      vcfs = member_mt_sv,
      vcf_indices = member_mt_sv_index,
      header_lines = header_mt,
      out_prefix = "~{out_prefix}.mt_svs",
      runtime_attributes = default_runtime_attributes
    }

    call MitoMerge.ugc_wgw_mito_haplogroups_gather { input:
      sample_ids = select_all(member_with_haplogroups),
      haplogroup_tsvs = select_all(member_haplogroups),
      made_in_stage = select_all(member_made_in_stage),
      out_prefix = out_prefix,
      runtime_attributes = default_runtime_attributes
    }
  }

  # ---- provenance ----------------------------------------------------------

  call Provenance.ugc_wgw_manifest_write { input:
    ugc_wgw_version = ugc_wgw_version,
    stage = "cohort_merge",
    subject_type = "cohort",
    subject_id = cohort_id,
    member_ids = sample_ids,
    runtime_attributes = default_runtime_attributes
  }

  output {
    File cohort_sv_vcf = select_first([
      concat_svx.vcf,
      concat_bcftools_sv.vcf
    ])
    File cohort_sv_vcf_index = select_first([
      concat_svx.vcf_index,
      concat_bcftools_sv.vcf_index
    ])

    File cohort_trgt_vcf = concat_trgt.vcf
    File cohort_trgt_vcf_index = concat_trgt.vcf_index
    File cohort_trgt_lps = ugc_wgw_trgt_lps_gather.lps

    File? cohort_phased_small_variant_vcf = concat_phased_small_variants.vcf
    File? cohort_phased_small_variant_vcf_index = concat_phased_small_variants.vcf_index

    File? cohort_small_variant_vcf = ugc_wgw_glnexus_scatter.vcf
    File? cohort_small_variant_vcf_index = ugc_wgw_glnexus_scatter.vcf_index

    File? cohort_mt_small_variant_vcf = mt_small_merge.vcf
    File? cohort_mt_small_variant_vcf_index = mt_small_merge.vcf_index
    File? cohort_mt_sv_vcf = mt_sv_merge.vcf
    File? cohort_mt_sv_vcf_index = mt_sv_merge.vcf_index
    File? cohort_mt_haplogroups = ugc_wgw_mito_haplogroups_gather.table

    String ugc_wgw_workflow_version = ugc_wgw_version
    File ugc_wgw_manifest = ugc_wgw_manifest_write.ugc_wgw_manifest
  }
}
