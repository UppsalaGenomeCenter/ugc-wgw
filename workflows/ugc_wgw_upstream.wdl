version 1.0

# ugc-pacbio-wgw — stage `upstream`: per-sample work before phasing (process_trgt_catalog and the upstream subworkflow as singleton.wdl calls them; per-sample sawfish call by default)
# origin: none
# see docs/DESIGN.md §5, docs/ENTRYPOINTS.md §4

import "../vendor/hifi-human-wgs-wdl/workflows/process_trgt_catalog/process_trgt_catalog.wdl" as ProcessTrgtCatalog
import "overrides/upstream.wdl" as Upstream
import "../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl" as BackendConfiguration
import "../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/filter_messages/filter_messages.wdl" as FilterMessages
import "ugc_wgw/provenance.wdl" as Provenance

workflow ugc_wgw_upstream {
  meta {
    description: "ugc-pacbio-wgw stage upstream: alignment, DeepVariant, sawfish discover (and per-sample sawfish call unless run_sawfish_call is false), Paraphase, mitorsaw, kivvi, coverage and QC for one sample, exactly as humanwgs_singleton runs them before phasing; reference data from the installed map"
  }

  parameter_meta {
    ugc_wgw_version: {
      description: "ugc-pacbio-wgw version the run was submitted with; echoed as ugc_wgw_workflow_version"
    }
    sample_id: {
      description: "Sample ID"
    }
    hifi_reads: {
      description: "Unaligned or aligned hifi_reads BAMs (aligned input is realigned as a single chunk, with a message)"
    }
    fail_reads: {
      description: "Unaligned fail_reads BAMs (used only for TRGT at INCLUDE_FAIL_READS loci, in the downstream stage)"
    }
    aligned_bam_in: {
      description: "An aligned BAM given instead of hifi_reads (the bam entry kind: the driver sets it from the sheet's aligned_bam): alignment is skipped, the BAM is checked against the reference and feeds every caller; hifi_reads is empty then"
    }
    aligned_bam_in_index: {
      description: "Its index"
    }
    require_methylation_tags: {
      description: "With aligned_bam_in: fail when its first reads carry no MM/ML tags (true); false notes it instead"
    }
    ref_map_file: {
      description: "ugc-wgw reference map (docs/DESIGN.md §10.4): the files and scalars of upstream's workflow data container for one reference build, plus scatter_regions and pbmm2_index (ugc-wgw-extras)"
    }
    use_alignment_chunking: {
      description: "Whether to chunk BAM files for alignment. If false, all reads will be aligned in a single chunk."
    }
    pbsamoa_merge_mem_gb: {
      description: "Override the pbsamoa merge memory request (GB); upstream's input since v4.1.0. A site policy row for pbsamoa_merge still decides on the HPC"
    }
    run_fibertools: {
      description: "Run fibertools to add nucleosome and MSP annotations to the aligned BAM (upstream v4.1.0; the reads must carry m6A calls). HiPhase and what follows it read the tagged BAM; sawfish, the small-variant callers, mosdepth, Paraphase, mitorsaw and kivvi keep the untagged one"
    }
    run_sawfish_call: {
      description: "Run the single-sample sawfish call here (upstream single_sample). false: emit only the discover tarball, for cohorts that run the multi-sample call in ugc_wgw_cohort_call"
    }
    use_gpu: {
      description: "Use GPU when possible"
    }
    aligner: {
      description: "The aligner of the HiFi reads: pbmm2 (default) or pbalign (pblab, preview; pbweave is read as pbalign). Set by the driver from the project's aligner key; the fail-reads path keeps pbmm2"
    }
    use_pbdv: {
      description: "Call small variants with pbdv (pblab, preview) instead of DeepVariant or Parabricks: on one GPU with use_gpu, else on CPUs. Set by the driver from the project's deepvariant key (pbdv, pbdv-cpu)"
    }
    declared_sex: {
      description: "The sample sheet's sex (MALE or FEMALE), when it has one: the first source of the sex the sex-dependent callers use (declared, else mosdepth's coverage inference, else somalier's chrX heterozygosity)"
    }
    somalier_sex_min_x_sites: {
      description: "chrX sites somalier must have genotyped before its sex call is used"
    }
    somalier_sex_min_x_depth: {
      description: "Mean chrX depth somalier must have seen before its sex call is used"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images (somalier, haplogrep3)"
    }
    mito_sv_min_size: {
      description: "Allele-length difference (bp) from which a mitorsaw record is an SV in the collapsed chrM call sets (nallo's 50)"
    }
    haplogrep_tree: {
      description: "haplogrep3 tree for the mitochondrial haplogroups: phylotree-fu-rcrs@1.3 (PhyloTree 17 forensic update) or phylotree-rcrs@17.3"
    }
    run_haplogrep: {
      description: "Classify each mitorsaw haplotype with haplogrep3"
    }
    use_parabricks_deepvariant: {
      description: "Use Parabricks DeepVariant"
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
      description: "GPU type of the GPU tasks (sbatch --gres gpu:<type>:N under miniwdl-slurm). Leave unset: the ugc_wgw_resources plugin applies config.json gpu_type at submit, so the type stays out of the call cache; a value given here wins over it"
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
    String sample_id
    Array[File] hifi_reads
    Array[File]? fail_reads
    File? aligned_bam_in
    File? aligned_bam_in_index
    Boolean require_methylation_tags = true
    File ref_map_file
    Boolean use_alignment_chunking = true
    Int pbsamoa_merge_mem_gb = 32
    Boolean run_fibertools = false
    Boolean run_sawfish_call = true
    Boolean use_gpu = false
    Boolean use_parabricks_deepvariant = false
    String aligner = "pbmm2"
    Boolean use_pbdv = false
    String? declared_sex
    Int somalier_sex_min_x_sites = 50
    Float somalier_sex_min_x_depth = 5.0
    String ugc_wgw_container_registry
    Int mito_sv_min_size = 50
    String haplogrep_tree = "phylotree-fu-rcrs@1.3"
    Boolean run_haplogrep = true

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

  # Reference data as singleton.wdl takes it from the workflow data container (ugc_wgw_singleton.wdl)
  #@ except: DeclarationName
  Map[String, String] ref_map = read_map(ref_map_file)

  String ref_name = ref_map["name"]
  File ref_fasta = ref_map["fasta"]  # !FileCoercion
  File somalier_sites_vcf = ref_map["somalier_sites_vcf"]  # !FileCoercion
  File ref_index = ref_map["fasta_index"]  # !FileCoercion
  File pbmm2_index = ref_map["pbmm2_index"]  # !FileCoercion
  Float max_norm_female_chrY_depth = ref_map["max_norm_female_chrY_depth"]  # !StringCoercion
  File trgt_tandem_repeat_bed = ref_map["trgt_tandem_repeat_bed"]  # !FileCoercion
  File sawfish_exclude_bed = ref_map["sawfish_exclude_bed"]  # !FileCoercion
  File sawfish_exclude_bed_index = ref_map["sawfish_exclude_bed_index"]  # !FileCoercion
  File sawfish_expected_bed_male = ref_map["sawfish_expected_bed_male"]  # !FileCoercion
  File sawfish_expected_bed_female = ref_map["sawfish_expected_bed_female"]  # !FileCoercion
  String paraphase_genome_build = ref_map["paraphase_genome_build"]

  # as singleton.wdl: strip INCLUDE_FAIL_READS flags and build the fail-reads bait index
  call ProcessTrgtCatalog.process_trgt_catalog { input:
    trgt_catalog = trgt_tandem_repeat_bed,
    ref_fasta = ref_fasta,
    ref_index = ref_index,
    default_runtime_attributes = default_runtime_attributes
  }

  call Upstream.upstream { input:
    sample_id = sample_id,
    hifi_reads = hifi_reads,
    fail_reads = fail_reads,
    aligned_bam_in = aligned_bam_in,
    aligned_bam_in_index = aligned_bam_in_index,
    require_methylation_tags = require_methylation_tags,
    fail_reads_bed = process_trgt_catalog.include_fail_reads_bed,
    fail_reads_bait_index = process_trgt_catalog.fail_reads_bait_index,
    ref_name = ref_name,
    ref_fasta = ref_fasta,
    pbmm2_index = pbmm2_index,
    ref_index = ref_index,
    max_norm_female_chrY_depth = max_norm_female_chrY_depth,
    paraphase_genome_build = paraphase_genome_build,
    sawfish_exclude_bed = sawfish_exclude_bed,
    sawfish_exclude_bed_index = sawfish_exclude_bed_index,
    sawfish_expected_bed_male = sawfish_expected_bed_male,
    sawfish_expected_bed_female = sawfish_expected_bed_female,
    use_alignment_chunking = use_alignment_chunking,
    pbsamoa_merge_mem_gb = pbsamoa_merge_mem_gb,
    run_fibertools = run_fibertools,
    single_sample = run_sawfish_call,
    use_gpu = use_gpu,
    use_parabricks_deepvariant = use_parabricks_deepvariant,
    aligner = aligner,
    use_pbdv = use_pbdv,
    declared_sex = declared_sex,
    somalier_sites_vcf = somalier_sites_vcf,
    somalier_sex_min_x_sites = somalier_sex_min_x_sites,
    somalier_sex_min_x_depth = somalier_sex_min_x_depth,
    ugc_wgw_container_registry = ugc_wgw_container_registry,
    mito_sv_min_size = mito_sv_min_size,
    haplogrep_tree = haplogrep_tree,
    run_haplogrep = run_haplogrep,
    default_runtime_attributes = default_runtime_attributes
  }

  # singleton.wdl filters the three message arrays together; the downstream stage filters
  # this stage's messages with its own, so the concatenation is the same
  call FilterMessages.filter_messages { input:
    message_arrays = [
      process_trgt_catalog.msg,
      upstream.msg
    ]
  }

  call Provenance.ugc_wgw_manifest_write { input:
    ugc_wgw_version = ugc_wgw_version,
    stage = "upstream",
    subject_type = "sample",
    subject_id = sample_id,
    upstream_workflow_name = "upstream",
    runtime_attributes = default_runtime_attributes
  }

  # the untagged BAM as an output of its own only when fibertools made a tagged one: without it aligned_hifi_reads is
  # that BAM, and a default run's outputs are what they were before v4.1.0
  if (run_fibertools) {
    File untagged_bam = upstream.discover_aligned_bam
    File untagged_bam_index = upstream.discover_aligned_bam_index
  }

  output {
    # alignments (with run_fibertools, aligned_hifi_reads carries the nucleosome tags and discover_aligned_bam is
    # the BAM sawfish discover read, which a joint sawfish call must be given)
    File aligned_hifi_reads = upstream.aligned_hifi_reads
    File aligned_hifi_reads_index = upstream.aligned_hifi_reads_index
    File? discover_aligned_bam = untagged_bam
    File? discover_aligned_bam_index = untagged_bam_index
    File? aligned_fail_reads = upstream.aligned_fail_reads
    File? aligned_fail_reads_index = upstream.aligned_fail_reads_index
    File? input_checks = upstream.input_checks  # with aligned_bam_in: the checks table of the given BAM
    File? input_provenance = upstream.input_provenance  # ... and its @PG/@RG fields

    # mosdepth outputs
    File mosdepth_summary = upstream.mosdepth_summary
    File mosdepth_region_bed = upstream.mosdepth_region_bed
    File mosdepth_region_bed_index = upstream.mosdepth_region_bed_index
    File mosdepth_depth_distribution_plot = upstream.mosdepth_depth_distribution_plot
    String inferred_sex = upstream.inferred_sex
    String resolved_sex = upstream.resolved_sex
    String resolved_sex_source = upstream.resolved_sex_source
    String somalier_sex = upstream.somalier_sex
    File somalier_extract = upstream.somalier_extract
    File somalier_sex_tsv = upstream.somalier_sex_tsv

    # mitorsaw's chrM calls collapsed to diploid, and the haplogroups
    File mt_small_variant_vcf = upstream.mt_small_variant_vcf
    File mt_small_variant_vcf_index = upstream.mt_small_variant_vcf_index
    File mt_sv_vcf = upstream.mt_sv_vcf
    File mt_sv_vcf_index = upstream.mt_sv_vcf_index
    File mt_haplotypes_vcf = upstream.mt_haplotypes_vcf
    File mt_haplotypes_vcf_index = upstream.mt_haplotypes_vcf_index
    File mt_haplotypes_tsv = upstream.mt_haplotypes_tsv
    File mt_summary = upstream.mt_summary
    File? mt_haplogroups = upstream.mt_haplogroups
    String? mt_haplogroup = upstream.mt_haplogroup
    String stat_depth_mean = upstream.stat_depth_mean

    # per sample sv signatures
    File discover_tar = upstream.discover_tar

    # sawfish outputs for single sample
    File? sv_vcf = upstream.sv_vcf
    File? sv_vcf_index = upstream.sv_vcf_index
    File? sv_supporting_reads = upstream.sv_supporting_reads
    File? sv_copynum_bedgraph = upstream.sv_copynum_bedgraph
    File? sv_depth_bw = upstream.sv_depth_bw
    File? sv_gc_bias_corrected_depth_bw = upstream.sv_gc_bias_corrected_depth_bw
    File? sv_copynum_summary = upstream.sv_copynum_summary

    # small variant outputs
    File small_variant_vcf = upstream.small_variant_vcf
    File small_variant_vcf_index = upstream.small_variant_vcf_index
    File? small_variant_gvcf = upstream.small_variant_gvcf
    File? small_variant_gvcf_index = upstream.small_variant_gvcf_index

    # paraphase outputs
    File? paraphase_output_json = upstream.paraphase_output_json
    File? paraphase_realigned_bam = upstream.paraphase_realigned_bam
    File? paraphase_realigned_bam_index = upstream.paraphase_realigned_bam_index
    File? paraphase_vcfs = upstream.paraphase_vcfs

    # per sample mitorsaw outputs
    File mitorsaw_vcf = upstream.mitorsaw_vcf
    File mitorsaw_vcf_index = upstream.mitorsaw_vcf_index
    File mitorsaw_hap_stats = upstream.mitorsaw_hap_stats

    # per sample kivvi kiv2 outputs
    File? kivvi_kiv2_vcf = upstream.kivvi_kiv2_vcf
    File? kivvi_kiv2_vcf_index = upstream.kivvi_kiv2_vcf_index
    File? kivvi_kiv2_json = upstream.kivvi_kiv2_json
    File? kivvi_kiv2_realigned_bam = upstream.kivvi_kiv2_realigned_bam
    File? kivvi_kiv2_realigned_bam_index = upstream.kivvi_kiv2_realigned_bam_index
    File? kivvi_kiv2_allele_plot = upstream.kivvi_kiv2_allele_plot

    # per sample kivvi d4z4 outputs
    File? kivvi_d4z4_vcf = upstream.kivvi_d4z4_vcf
    File? kivvi_d4z4_vcf_index = upstream.kivvi_d4z4_vcf_index
    File? kivvi_d4z4_json = upstream.kivvi_d4z4_json
    File? kivvi_d4z4_realigned_bam = upstream.kivvi_d4z4_realigned_bam
    File? kivvi_d4z4_realigned_bam_index = upstream.kivvi_d4z4_realigned_bam_index
    File? kivvi_d4z4_allele_plot = upstream.kivvi_d4z4_allele_plot

    # qc messages
    Array[String] msg = filter_messages.messages

    # ugc-wgw provenance
    String ugc_wgw_workflow_version = ugc_wgw_version
    File ugc_wgw_manifest = ugc_wgw_manifest_write.ugc_wgw_manifest
  }
}
