version 1.0

# ugc-pacbio-wgw — upstream subworkflow with a prebuilt pbmm2 reference index and the sex resolved before sawfish (override of upstream subworkflow: imports overrides/pbmm2.wdl, pbmm2_index input passed to the HiFi and fail-reads alignments; somalier extract, one-sample relate and ugc_wgw_resolve_sex after mosdepth, sawfish_discover gets the resolved sex; mitorsaw's chrM genotypes collapsed to diploid and haplogrouped after mitorsaw; since 0.19.0 pblab's aligner (pbweave, pbalign from 0.27.0) and pbdv as project choices: aligner, use_pbdv)
# origin: vendor/hifi-human-wgs-wdl/workflows/upstream/upstream.wdl @ v4.1.0
# see docs/DESIGN.md §18 (2026-10-15, 2026-11-05 ×3, 2026-11-11 pblab, 2026-11-18 v4.1.0), DERIVED_FILES.md

import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/structs.wdl"
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/fibertools.wdl" as Fibertools
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/kivvi.wdl" as Kivvi
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/mitorsaw.wdl" as Mitorsaw
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/mosdepth.wdl" as Mosdepth
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/paraphase.wdl" as Paraphase
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/pbsamoa.wdl" as Pbsamoa
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/samtools.wdl" as Samtools
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/tasks/sawfish.wdl" as Sawfish
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/deepvariant/deepvariant.wdl" as DeepVariant
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/parabricks/parabricks_deepvariant.wdl" as ParabricksDeepVariant
import "pbmm2.wdl" as Pbmm2  # ugc-wgw override of the alignment subworkflow: prebuilt reference index
import "../ugc_wgw/qc/somalier.wdl" as Somalier  # ugc-wgw: somalier extract and the sex resolution
import "../ugc_wgw/mito/collapse.wdl" as Mito  # ugc-wgw: mitorsaw's chrM genotypes collapsed, haplogroups
import "../ugc_wgw/pblab/pblab.wdl" as PbLab  # ugc-wgw: pblab's preview tools (pbalign, pbdv) as a project choice
import "../ugc_wgw/intake/checks.wdl" as Checks  # ugc-wgw: the checks of an aligned BAM given instead of reads (the bam entry kind)
import "../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/workflows/pbmm2/pbmm2.wdl" as Pbmm2Tasks  # upstream's tasks for the fail-reads path

workflow upstream {
  meta {
    description: "Align reads and call variants. (ugc-wgw override: a prebuilt pbmm2 reference index replaces the per-BAM create_pbmm2_index calls; the sex sawfish uses is resolved from the sheet, the coverage inference and somalier's chrX heterozygosity, in that order)"
    help: "Called by singleton and family entrypoints.  Not intended to be called directly."
    category: "Subworkflow"
    outputs: {
      aligned_hifi_reads: {
        description: "Aligned HiFi reads"
      },
      aligned_hifi_reads_index: {
        description: "Index for aligned HiFi reads"
      },
      discover_aligned_bam: {
        description: "Aligned BAM sawfish_discover was run against, prior to any fibertools nucleosome tagging"
      },
      discover_aligned_bam_index: {
        description: "Index for the aligned BAM sawfish_discover was run against"
      },
      aligned_fail_reads: {
        description: "Aligned fail reads"
      },
      aligned_fail_reads_index: {
        description: "Index for aligned fail reads"
      },
      mosdepth_summary: {
        description: "Summary of aligned read depth"
      },
      mosdepth_region_bed: {
        description: "Median aligned read depth by 500bp windows"
      },
      mosdepth_region_bed_index: {
        description: "Index for median aligned read depth by 500bp windows"
      },
      mosdepth_depth_distribution_plot: {
        description: "Distribution of aligned read depth"
      },
      inferred_sex: {
        description: "Inferred sex (mosdepth's chrY inference; ugc-wgw: unchanged in meaning, resolved_sex is what the callers use)"
      },
      resolved_sex: {
        description: "ugc-wgw: the sex sawfish and TRGT use: declared (sheet), else coverage, else somalier; empty when no source could sex the sample"
      },
      resolved_sex_source: {
        description: "ugc-wgw: declared, coverage, somalier or none"
      },
      somalier_sex: {
        description: "ugc-wgw: somalier's call from chrX heterozygosity (MALE, FEMALE or empty)"
      },
      mt_small_variant_vcf: {
        description: "ugc-wgw: mitorsaw's chrM calls collapsed to diploid GT, small variants (ugc_wgw_mito_collapse)"
      },
      mt_small_variant_vcf_index: {
        description: "ugc-wgw: index"
      },
      mt_sv_vcf: {
        description: "ugc-wgw: the collapsed chrM SVs (allele-length difference at or above mito_sv_min_size)"
      },
      mt_sv_vcf_index: {
        description: "ugc-wgw: index"
      },
      mt_haplotypes_vcf: {
        description: "ugc-wgw: one haploid column per mitorsaw haplotype"
      },
      mt_haplotypes_vcf_index: {
        description: "ugc-wgw: index"
      },
      mt_haplotypes_tsv: {
        description: "ugc-wgw: haplotype, abundance, variants carried"
      },
      mt_summary: {
        description: "ugc-wgw: one row: haplotypes, records, homoplasmic, heteroplasmic, SVs, heteroplasmic VAF mean and max, the major haplotype"
      },
      mt_haplogroups: {
        description: "ugc-wgw: a haplogroup per mitorsaw haplotype (haplogrep3), absent when run_haplogrep is false"
      },
      mt_haplogroup: {
        description: "ugc-wgw: the most abundant haplotype's haplogroup, absent when run_haplogrep is false"
      },
      somalier_extract: {
        description: "ugc-wgw: the sample's somalier extract (.somalier), read by cohort_qc"
      },
      somalier_sex_tsv: {
        description: "ugc-wgw: the sex resolution's table (every source, the resolved value, the X/Y statistics)"
      },
      stat_depth_mean: {
        description: "Mean depth"
      },
      discover_tar: {
        description: "Sawfish discover outputs"
      },
      sv_vcf: {
        description: "Structural variant VCF"
      },
      sv_vcf_index: {
        description: "Index for structural variant VCF"
      },
      sv_supporting_reads: {
        description: "Supporting reads for structural variants"
      },
      sv_copynum_bedgraph: {
        description: "CNV copy number BEDGraph"
      },
      sv_depth_bw: {
        description: "CNV depth BigWig"
      },
      sv_gc_bias_corrected_depth_bw: {
        description: "CNV GC-bias corrected depth BigWig"
      },
      sv_copynum_summary: {
        description: "CNV copy number summary JSON"
      },
      small_variant_vcf: {
        description: "Small variant VCF"
      },
      small_variant_vcf_index: {
        description: "Index for small variant VCF"
      },
      small_variant_gvcf: {
        description: "Small variant GVCF"
      },
      small_variant_gvcf_index: {
        description: "Index for small variant GVCF"
      },
      paraphase_output_json: {
        description: "Paraphase summary"
      },
      paraphase_realigned_bam: {
        description: "BAM file of reads realigned by Paraphase"
      },
      paraphase_realigned_bam_index: {
        description: "Index for BAM file of reads realigned by Paraphase"
      },
      paraphase_vcfs: {
        description: "Paraphase VCFs"
      },
      mitorsaw_vcf: {
        description: "Mitochondrial variant VCF"
      },
      mitorsaw_vcf_index: {
        description: "Index for mitochondrial variant VCF"
      },
      mitorsaw_hap_stats: {
        description: "Mitochondrial haplotype statistics"
      },
      kivvi_kiv2_vcf: {
        description: "KIV2 repeat variant VCF"
      },
      kivvi_kiv2_vcf_index: {
        description: "Index for KIV2 repeat variant VCF"
      },
      kivvi_kiv2_json: {
        description: "KIV2 repeat genotype JSON"
      },
      kivvi_kiv2_realigned_bam: {
        description: "KIV2-realigned BAM"
      },
      kivvi_kiv2_realigned_bam_index: {
        description: "Index for KIV2-realigned BAM"
      },
      kivvi_kiv2_allele_plot: {
        description: "KIV2 assembled allele plot"
      },
      kivvi_d4z4_vcf: {
        description: "D4Z4 repeat variant VCF"
      },
      kivvi_d4z4_vcf_index: {
        description: "Index for D4Z4 repeat variant VCF"
      },
      kivvi_d4z4_json: {
        description: "D4Z4 repeat genotype JSON"
      },
      kivvi_d4z4_realigned_bam: {
        description: "D4Z4-realigned BAM"
      },
      kivvi_d4z4_realigned_bam_index: {
        description: "Index for D4Z4-realigned BAM"
      },
      kivvi_d4z4_allele_plot: {
        description: "D4Z4 assembled allele plot"
      },
      msg: {
        description: "Messages from the workflow"
      },
      input_checks: {
        description: "ugc-wgw: with aligned_bam_in, the checks table of the given BAM (check, target, status, detail)"
      },
      input_provenance: {
        description: "ugc-wgw: with aligned_bam_in, the given BAM's @PG and @RG fields"
      }
    }
  }

  parameter_meta {
    sample_id: {
      description: "Sample ID"
    }
    hifi_reads: {
      description: "Unaligned hifi_reads BAMs"
    }
    fail_reads: {
      description: "Unaligned fail_reads BAMs",
      group: "Common"
    }
    fail_reads_bed: {
      description: "Subset of genome for which to include fail reads",
      group: "Common"
    }
    fail_reads_bait_index: {
      description: "Index of reference sequences for baiting fail reads",
      group: "Common"
    }
    ref_name: {
      description: "Reference genome short name"
    }
    ref_fasta: {
      description: "Reference FASTA"
    }
    pbmm2_index: {
      description: "Prebuilt pbmm2 index (.mmi) of ref_fasta for the HiFi and fail-reads alignments; when absent the index is built per BAM as upstream does (ugc-wgw)"
    }
    ref_index: {
      description: "Reference FASTA index"
    }
    max_norm_female_chrY_depth: {
      description: "Maximum expected normalized chrY depth for samples without chrY"
    }
    paraphase_genome_build: {
      description: "Genome reference build parameter for Paraphase"
    }
    sawfish_exclude_bed: {
      description: "Regions to be excluded for Sawfish CNV calls in gzipped BED format"
    }
    sawfish_exclude_bed_index: {
      description: "Regions to be excluded for Sawfish CNV calls in gzipped BED format index file"
    }
    sawfish_expected_bed_male: {
      description: "Expected allosome copy number BED for XY samples"
    }
    sawfish_expected_bed_female: {
      description: "Expected allosome copy number BED for XX samples"
    }
    use_alignment_chunking: {
      description: "Whether to chunk BAM files for alignment. If false, all reads will be aligned in a single chunk."
    }
    aligned_bam_in: {
      description: "ugc-wgw: an aligned BAM given instead of hifi_reads (the bam entry kind): alignment and merging are skipped and this BAM, checked against the reference first, feeds every caller; hifi_reads is then empty"
    }
    aligned_bam_in_index: {
      description: "Its index"
    }
    require_methylation_tags: {
      description: "ugc-wgw: with aligned_bam_in, fail when its first reads carry no MM/ML tags (true); false notes it"
    }
    pbsamoa_merge_mem_gb: {
      description: "pbsamoa merge memory (GB)"
    }
    single_sample: {
      description: "Single sample workflow",
      group: "Common"
    }
    use_gpu: {
      description: "Use GPU when possible"
    }
    aligner: {
      description: "ugc-wgw: the aligner of the HiFi reads: pbmm2 (default) or pbalign (pblab, preview: one task for all of the sample's read files, no chunking; pbweave, its name until pblab 20261021, is read as pbalign). The fail-reads path keeps pbmm2; an aligned_bam_in skips both"
    }
    use_pbdv: {
      description: "ugc-wgw: call small variants with pbdv (pblab, preview: DeepVariant 1.10.0's PACBIO model reimplemented) instead of DeepVariant or Parabricks: on one GPU with use_gpu, else on CPUs"
    }
    declared_sex: {
      description: "ugc-wgw: the sample sheet's sex (MALE or FEMALE), when it has one; the first source of the resolved sex"
    }
    somalier_sites_vcf: {
      description: "ugc-wgw: somalier's sites VCF (reference map somalier_sites_vcf)"
    }
    somalier_sex_min_x_sites: {
      description: "ugc-wgw: chrX sites somalier must have genotyped before its sex call is used"
    }
    somalier_sex_min_x_depth: {
      description: "ugc-wgw: mean chrX depth somalier must have seen before its sex call is used"
    }
    ugc_wgw_container_registry: {
      description: "ugc-wgw: registry holding the ugc-built images (somalier, haplogrep3)"
    }
    mito_sv_min_size: {
      description: "ugc-wgw: allele-length difference (bp) from which a mitorsaw record is an SV in the collapsed chrM sets (nallo's 50)"
    }
    haplogrep_tree: {
      description: "ugc-wgw: haplogrep3 tree for the haplogroups (the image has phylotree-fu-rcrs@1.3 and phylotree-rcrs@17.3)"
    }
    run_haplogrep: {
      description: "ugc-wgw: classify the haplotypes with haplogrep3"
    }
    use_parabricks_deepvariant: {
      description: "Use Parabricks DeepVariant"
    }
    run_fibertools: {
      description: "Run fibertools to add nucleosome and MSP annotations to the aligned BAM (ugc-wgw: also to a BAM given as aligned_bam_in or aligned with pbalign; the reads need m6A calls, which the input checks do not look for)"
    }
    default_runtime_attributes: {
      description: "Default runtime attribute structure"
    }
  }

  input {
    String sample_id
    Array[File] hifi_reads
    Array[File]? fail_reads
    File? fail_reads_bed
    File? fail_reads_bait_index
    String ref_name
    File ref_fasta
    File? pbmm2_index
    File? aligned_bam_in
    File? aligned_bam_in_index
    Boolean require_methylation_tags = true
    File ref_index
    Float max_norm_female_chrY_depth
    String paraphase_genome_build
    File sawfish_exclude_bed
    File sawfish_exclude_bed_index
    File sawfish_expected_bed_male
    File sawfish_expected_bed_female
    Boolean use_alignment_chunking
    Int pbsamoa_merge_mem_gb
    Boolean single_sample = false
    Boolean use_gpu
    Boolean use_parabricks_deepvariant
    Boolean run_fibertools
    String aligner = "pbmm2"
    Boolean use_pbdv = false
    String? declared_sex
    File somalier_sites_vcf
    Int somalier_sex_min_x_sites = 50
    Float somalier_sex_min_x_depth = 5.0
    String ugc_wgw_container_registry
    Int mito_sv_min_size = 50
    String haplogrep_tree = "phylotree-fu-rcrs@1.3"
    Boolean run_haplogrep = true
    RuntimeAttributes default_runtime_attributes
  }

  # ugc-wgw: an aligned BAM given instead of reads (the bam entry kind) is checked against the reference and used as is
  if (defined(aligned_bam_in)) {
    call Checks.ugc_wgw_input_checks as bam_in_checks { input:
      sample_id = sample_id,
      aligned_bam = select_first([aligned_bam_in]),
      aligned_bam_index = select_first([aligned_bam_in_index]),
      ref_index = ref_index,
      require_methylation_tags = require_methylation_tags,
      runtime_attributes = default_runtime_attributes
    }
  }

  # ugc-wgw: pbalign (pblab, preview; pbweave until pblab 20261021) aligns all read files of the sample in one task,
  # when the project chose it
  Boolean use_pbalign = aligner == "pbalign" || aligner == "pbweave"
  if (!defined(aligned_bam_in) && use_pbalign) {
    call PbLab.ugc_wgw_pbalign_align { input:
      sample_id = sample_id,
      bams = hifi_reads,
      ref_fasta = ref_fasta,
      ref_index = ref_index,
      ref_name = ref_name,
      ugc_wgw_container_registry = ugc_wgw_container_registry,
      runtime_attributes = default_runtime_attributes
    }
  }

  if (!defined(aligned_bam_in) && !use_pbalign) {
    scatter (hifi_read_bam in hifi_reads) {
      call Pbmm2.pbmm2 as pbmm2 { input:
        sample_id = sample_id,
        bam = hifi_read_bam,
        use_alignment_chunking = use_alignment_chunking,
        ref_fasta = ref_fasta,
        pbmm2_index = pbmm2_index,
        ref_name = ref_name,
        default_runtime_attributes = default_runtime_attributes
      }
    }

    # merge aligned bams if there are multiple
    if (length(flatten(pbmm2.aligned_bams)) > 1) {
      call Pbsamoa.pbsamoa_merge as merge_hifi_reads { input:
        bams = flatten(pbmm2.aligned_bams),
        out_prefix = "~{sample_id}.~{ref_name}.hifi_reads",
        mem_gb = pbsamoa_merge_mem_gb,
        runtime_attributes = default_runtime_attributes
      }
    }

    # select the merged bam if it exists, otherwise select the first (only) aligned bam
    File aligned_from_reads = select_first([merge_hifi_reads.merged_bam, flatten(pbmm2.aligned_bams)[0]])
    File aligned_from_reads_index = select_first([merge_hifi_reads.merged_bam_index, flatten(pbmm2.aligned_bam_indices)[0]])
  }

  File aligned_bam_data = select_first([aligned_bam_in, ugc_wgw_pbalign_align.aligned_bam, aligned_from_reads])
  File aligned_bam_index = select_first([aligned_bam_in_index, ugc_wgw_pbalign_align.aligned_bam_index, aligned_from_reads_index])

  # upstream's optional step (v4.1.0), after our choice of the aligned BAM so that it covers pbmm2, pbalign and a
  # given BAM alike. Everything before HiPhase keeps reading the untagged BAM (aligned_bam_data): sawfish joint-call
  # finds a sample's BAM by the name its discover step stored.
  if (run_fibertools) {
    call Fibertools.fibertools_add_nucleosomes { input:
      m6a_bam = aligned_bam_data,
      out_prefix = "~{sample_id}.~{ref_name}.ft",
      runtime_attributes = default_runtime_attributes
    }
  }

  call Mosdepth.mosdepth { input:
    sample_id = sample_id,
    ref_name = ref_name,
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    infer_sex = true,
    max_norm_female_chrY_depth = max_norm_female_chrY_depth,
    runtime_attributes = default_runtime_attributes
  }

  # ugc-wgw: the sex the sex-dependent callers use, resolved before sawfish (declared > coverage > somalier)
  call Somalier.ugc_wgw_somalier_extract { input:
    sample_id = sample_id,
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    sites_vcf = somalier_sites_vcf,
    ref_fasta = ref_fasta,
    ref_index = ref_index,
    ugc_wgw_container_registry = ugc_wgw_container_registry,
    runtime_attributes = default_runtime_attributes
  }

  call Somalier.ugc_wgw_somalier_relate_one { input:
    sample_id = sample_id,
    somalier = ugc_wgw_somalier_extract.somalier,
    sites_vcf = somalier_sites_vcf,
    ugc_wgw_container_registry = ugc_wgw_container_registry,
    runtime_attributes = default_runtime_attributes
  }

  call Somalier.ugc_wgw_resolve_sex { input:
    sample_id = sample_id,
    declared_sex = declared_sex,
    coverage_sex = mosdepth.inferred_sex,
    somalier_samples_tsv = ugc_wgw_somalier_relate_one.samples_tsv,
    min_x_sites = somalier_sex_min_x_sites,
    min_x_depth = somalier_sex_min_x_depth,
    runtime_attributes = default_runtime_attributes
  }

  # an empty resolved sex stays undefined for sawfish, so its own "Sex is not defined" message fires
  if (ugc_wgw_resolve_sex.resolved_sex != "") {
    String resolved_sex_defined = ugc_wgw_resolve_sex.resolved_sex
  }

  # ugc-wgw: pbdv (pblab, preview) in the place of DeepVariant and Parabricks, on a GPU or on CPUs (two tasks: a
  # task that declares gpuCount is given a GPU by the SLURM backend whatever the count)
  if (use_pbdv && use_gpu) {
    call PbLab.ugc_wgw_pbdv_call_gpu { input:
      sample_id = sample_id,
      aligned_bam = aligned_bam_data,
      aligned_bam_index = aligned_bam_index,
      ref_fasta = ref_fasta,
      ref_index = ref_index,
      ref_name = ref_name,
      ugc_wgw_container_registry = ugc_wgw_container_registry,
      runtime_attributes = default_runtime_attributes
    }
  }
  if (use_pbdv && !use_gpu) {
    call PbLab.ugc_wgw_pbdv_call_cpu { input:
      sample_id = sample_id,
      aligned_bam = aligned_bam_data,
      aligned_bam_index = aligned_bam_index,
      ref_fasta = ref_fasta,
      ref_index = ref_index,
      ref_name = ref_name,
      ugc_wgw_container_registry = ugc_wgw_container_registry,
      runtime_attributes = default_runtime_attributes
    }
  }

  if (!use_pbdv && use_gpu && use_parabricks_deepvariant) {
    call ParabricksDeepVariant.parabricks_deepvariant { input:
      sample_id = sample_id,
      aligned_bam = aligned_bam_data,
      aligned_bam_index = aligned_bam_index,
      ref_fasta = ref_fasta,
      ref_index = ref_index,
      ref_name = ref_name,
      default_runtime_attributes = default_runtime_attributes
    }
  }

  if (!use_pbdv && (!use_parabricks_deepvariant || (!use_gpu && use_parabricks_deepvariant))) {
    call DeepVariant.deepvariant { input:
      sample_id = sample_id,
      aligned_bams = [aligned_bam_data],
      aligned_bam_indices = [aligned_bam_index],
      ref_fasta = ref_fasta,
      ref_index = ref_index,
      ref_name = ref_name,
      gpu = use_gpu,
      default_runtime_attributes = default_runtime_attributes
    }
  }

  File deepvariant_vcf = select_first([ugc_wgw_pbdv_call_gpu.vcf, ugc_wgw_pbdv_call_cpu.vcf, parabricks_deepvariant.vcf, deepvariant.vcf])
  File deepvariant_vcf_index = select_first([ugc_wgw_pbdv_call_gpu.vcf_index, ugc_wgw_pbdv_call_cpu.vcf_index, parabricks_deepvariant.vcf_index, deepvariant.vcf_index])
  File deepvariant_gvcf = select_first([ugc_wgw_pbdv_call_gpu.gvcf, ugc_wgw_pbdv_call_cpu.gvcf, parabricks_deepvariant.gvcf, deepvariant.gvcf])
  File deepvariant_gvcf_index = select_first([ugc_wgw_pbdv_call_gpu.gvcf_index, ugc_wgw_pbdv_call_cpu.gvcf_index, parabricks_deepvariant.gvcf_index, deepvariant.gvcf_index])

  call Sawfish.sawfish_discover { input:
    sample_id = sample_id,
    sex = resolved_sex_defined,  # ugc-wgw: the resolved sex (upstream: mosdepth.inferred_sex)
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    ref_fasta = ref_fasta,
    ref_index = ref_index,
    exclude_bed = sawfish_exclude_bed,
    exclude_bed_index = sawfish_exclude_bed_index,
    expected_male_bed = sawfish_expected_bed_male,
    expected_female_bed = sawfish_expected_bed_female,
    out_prefix = sample_id,
    runtime_attributes = default_runtime_attributes
  }

  if (defined(fail_reads) && length(select_first([fail_reads])) > 0 && defined(fail_reads_bed) && defined(fail_reads_bait_index)) {
    scatter (fail_read_bam in select_first([fail_reads])) {
      call Pbmm2Tasks.pbmm2_align_wgs as bait_fail_reads { input:
        sample_id = sample_id,
        bam = fail_read_bam,
        pbmm2_index = select_first([fail_reads_bait_index]),
        ref_name = "bait_ref",
        keep_unmapped = false,
        min_length = 1000,
        runtime_attributes = default_runtime_attributes
      }

      # ugc-wgw: the reference index comes prebuilt from the reference map; built here only when it is absent
      if (!defined(pbmm2_index)) {
        call Pbmm2Tasks.create_pbmm2_index { input:
          ref_fasta = ref_fasta,
          runtime_attributes = default_runtime_attributes
        }
      }

      call Pbmm2Tasks.pbmm2_align_wgs as align_captured_fail_reads { input:
        sample_id = sample_id,
        bam = bait_fail_reads.aligned_bam,
        pbmm2_index = select_first([
          pbmm2_index,
          create_pbmm2_index.index
        ]),
        ref_name = ref_name,
        keep_unmapped = false,
        runtime_attributes = default_runtime_attributes
      }

      call Samtools.subset_bam { input:
        bed = select_first([fail_reads_bed]),
        aligned_bam = align_captured_fail_reads.aligned_bam,
        aligned_bam_index = align_captured_fail_reads.aligned_bam_index,
        ref_index = ref_index,
        out_prefix = "~{sample_id}.~{ref_name}.baited_fail_reads",
        runtime_attributes = default_runtime_attributes
      }
    }

    # merge aligned bams if there are multiple
    if (length(subset_bam.bam) > 1) {
      call Pbsamoa.pbsamoa_merge as merge_fail_reads { input:
        bams = subset_bam.bam,
        out_prefix = "~{sample_id}.~{ref_name}.fail_reads",
        mem_gb = pbsamoa_merge_mem_gb,
        runtime_attributes = default_runtime_attributes
      }
    }

    # select the merged bam if it exists, otherwise select the first (only) aligned bam
    File aligned_fail_bam_data = select_first([merge_fail_reads.merged_bam, subset_bam.bam[0]])
    File aligned_fail_bam_index = select_first([merge_fail_reads.merged_bam_index, subset_bam.bam_index[0]])
  }

  String include_fail_reads = if (defined(aligned_fail_bam_data)) then "Including fail_reads for TRGT genotyping for regions specified in the TRGT catalog." else ""

  call Paraphase.paraphase { input:
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    ref_fasta = ref_fasta,
    ref_index = ref_index,
    genome = paraphase_genome_build,
    sample_id = sample_id,
    runtime_attributes = default_runtime_attributes
  }

  call Mitorsaw.mitorsaw { input:
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    ref_fasta = ref_fasta,
    ref_index = ref_index,
    out_prefix = "~{sample_id}.~{ref_name}",
    runtime_attributes = default_runtime_attributes
  }

  # ugc-wgw: mitorsaw's per-haplotype genotypes as a diploid call set, and a haplogroup per haplotype (docs/DESIGN.md §18 2026-11-05)
  call Mito.ugc_wgw_mito_collapse { input:
    sample_id = sample_id,
    mitorsaw_vcf = mitorsaw.vcf,
    mitorsaw_vcf_index = mitorsaw.vcf_index,
    mitorsaw_hap_stats = mitorsaw.hap_stats,
    mito_sv_min_size = mito_sv_min_size,
    out_prefix = "~{sample_id}.~{ref_name}",
    runtime_attributes = default_runtime_attributes
  }

  if (run_haplogrep) {
    call Mito.ugc_wgw_haplogrep { input:
      sample_id = sample_id,
      mt_haplotypes_vcf = ugc_wgw_mito_collapse.mt_haplotypes_vcf,
      mt_haplotypes_tsv = ugc_wgw_mito_collapse.mt_haplotypes_tsv,
      tree = haplogrep_tree,
      out_prefix = "~{sample_id}.~{ref_name}",
      ugc_wgw_container_registry = ugc_wgw_container_registry,
      runtime_attributes = default_runtime_attributes
    }
  }

  call Kivvi.kivvi_kiv2 { input:
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    out_prefix = "~{sample_id}.~{ref_name}",
    runtime_attributes = default_runtime_attributes
  }

  call Kivvi.kivvi_d4z4 { input:
    aligned_bam = aligned_bam_data,
    aligned_bam_index = aligned_bam_index,
    out_prefix = "~{sample_id}.~{ref_name}",
    runtime_attributes = default_runtime_attributes
  }

  if (single_sample) {
    String copynum_bedgraph_name = "~{sample_id}.~{ref_name}.structural_variants.copynum.bedgraph"
    String depth_bw_name = "~{sample_id}.~{ref_name}.structural_variants.depth.bw"
    String gc_bias_corrected_depth_bw_name = "~{sample_id}.~{ref_name}.structural_variants.gc_bias_corrected_depth.bw"
    String copynum_summary_name = "~{sample_id}.~{ref_name}.structural_variants.copynum.summary.json"

    call Sawfish.sawfish_call { input:
      sample_ids = [sample_id],
      discover_tars = [sawfish_discover.discover_tar],
      aligned_bams = [aligned_bam_data],
      aligned_bam_indices = [aligned_bam_index],
      ref_fasta = ref_fasta,
      ref_index = ref_index,
      out_prefix = "~{sample_id}.~{ref_name}.structural_variants",
      copynum_bedgraph_names = [copynum_bedgraph_name],
      depth_bw_names = [depth_bw_name],
      gc_bias_corrected_depth_bw_names = [gc_bias_corrected_depth_bw_name],
      copynum_summary_names = [copynum_summary_name],
      runtime_attributes = default_runtime_attributes
    }

    File copynum_bedgraph_output = sawfish_call.copynum_bedgraph[0]
    File depth_bw_output = sawfish_call.depth_bw[0]
    File gc_bias_corrected_depth_bw_output = sawfish_call.gc_bias_corrected_depth_bw[0]
    File copynum_summary_output = sawfish_call.copynum_summary[0]
  }

  output {
    # alignments
    File aligned_hifi_reads = select_first([fibertools_add_nucleosomes.nucleosome_bam, aligned_bam_data])
    File aligned_hifi_reads_index = select_first([fibertools_add_nucleosomes.nucleosome_bam_index, aligned_bam_index])
    File discover_aligned_bam = aligned_bam_data
    File discover_aligned_bam_index = aligned_bam_index
    File? aligned_fail_reads = aligned_fail_bam_data
    File? aligned_fail_reads_index = aligned_fail_bam_index

    # mosdepth outputs
    File mosdepth_summary = mosdepth.summary
    File mosdepth_region_bed = mosdepth.region_bed
    File mosdepth_region_bed_index = mosdepth.region_bed_index
    File mosdepth_depth_distribution_plot = mosdepth.depth_distribution_plot
    String inferred_sex = mosdepth.inferred_sex
    String stat_depth_mean = mosdepth.stat_depth_mean

    # ugc-wgw: the resolved sex and somalier's extract
    String resolved_sex = ugc_wgw_resolve_sex.resolved_sex
    String resolved_sex_source = ugc_wgw_resolve_sex.resolved_sex_source
    String somalier_sex = ugc_wgw_resolve_sex.somalier_sex
    File somalier_extract = ugc_wgw_somalier_extract.somalier
    File somalier_sex_tsv = ugc_wgw_resolve_sex.sex_tsv
    File? input_checks = bam_in_checks.checks  # ugc-wgw: with aligned_bam_in
    File? input_provenance = bam_in_checks.provenance

    # per sample sv signatures
    File discover_tar = sawfish_discover.discover_tar

    # sawfish outputs for single sample
    File? sv_vcf = sawfish_call.vcf
    File? sv_vcf_index = sawfish_call.vcf_index
    File? sv_supporting_reads = sawfish_call.supporting_reads
    File? sv_copynum_bedgraph = copynum_bedgraph_output
    File? sv_depth_bw = depth_bw_output
    File? sv_gc_bias_corrected_depth_bw = gc_bias_corrected_depth_bw_output
    File? sv_copynum_summary = copynum_summary_output

    # small variant outputs
    File small_variant_vcf = deepvariant_vcf
    File small_variant_vcf_index = deepvariant_vcf_index
    File? small_variant_gvcf = deepvariant_gvcf  # !UnnecessaryQuantifier
    File? small_variant_gvcf_index = deepvariant_gvcf_index  # !UnnecessaryQuantifier

    # paraphase outputs
    File? paraphase_output_json = paraphase.summary_json
    File? paraphase_realigned_bam = paraphase.bam
    File? paraphase_realigned_bam_index = paraphase.bam_index
    File? paraphase_vcfs = paraphase.vcfs_tar

    # per sample mitorsaw outputs
    File mitorsaw_vcf = mitorsaw.vcf
    File mitorsaw_vcf_index = mitorsaw.vcf_index
    File mitorsaw_hap_stats = mitorsaw.hap_stats

    # ugc-wgw: the collapsed chrM call sets and the haplogroups
    File mt_small_variant_vcf = ugc_wgw_mito_collapse.mt_small_variant_vcf
    File mt_small_variant_vcf_index = ugc_wgw_mito_collapse.mt_small_variant_vcf_index
    File mt_sv_vcf = ugc_wgw_mito_collapse.mt_sv_vcf
    File mt_sv_vcf_index = ugc_wgw_mito_collapse.mt_sv_vcf_index
    File mt_haplotypes_vcf = ugc_wgw_mito_collapse.mt_haplotypes_vcf
    File mt_haplotypes_vcf_index = ugc_wgw_mito_collapse.mt_haplotypes_vcf_index
    File mt_haplotypes_tsv = ugc_wgw_mito_collapse.mt_haplotypes_tsv
    File mt_summary = ugc_wgw_mito_collapse.mt_summary
    File? mt_haplogroups = ugc_wgw_haplogrep.mt_haplogroups
    String? mt_haplogroup = ugc_wgw_haplogrep.mt_haplogroup

    # per sample kivvi kiv2 outputs
    File? kivvi_kiv2_vcf = kivvi_kiv2.vcf
    File? kivvi_kiv2_vcf_index = kivvi_kiv2.vcf_index
    File? kivvi_kiv2_json = kivvi_kiv2.json
    File? kivvi_kiv2_realigned_bam = kivvi_kiv2.realigned_bam
    File? kivvi_kiv2_realigned_bam_index = kivvi_kiv2.realigned_bam_index
    File? kivvi_kiv2_allele_plot = kivvi_kiv2.allele_plot

    # per sample kivvi d4z4 outputs
    File? kivvi_d4z4_vcf = kivvi_d4z4.vcf
    File? kivvi_d4z4_vcf_index = kivvi_d4z4.vcf_index
    File? kivvi_d4z4_json = kivvi_d4z4.json
    File? kivvi_d4z4_realigned_bam = kivvi_d4z4.realigned_bam
    File? kivvi_d4z4_realigned_bam_index = kivvi_d4z4.realigned_bam_index
    File? kivvi_d4z4_allele_plot = kivvi_d4z4.allele_plot

    # qc messages
    Array[String] msg = flatten([
      flatten(select_first([pbmm2.msg, []])),
      select_first([ugc_wgw_pbalign_align.msg, []]),
      select_first([bam_in_checks.msg, []]),
      [include_fail_reads],
      kivvi_kiv2.msg,
      kivvi_d4z4.msg,
      sawfish_discover.msg,
      ugc_wgw_resolve_sex.msg,
      ugc_wgw_mito_collapse.msg
    ])
  }
}

