version 1.0

# ugc-pacbio-wgw — pblab's preview tools as tasks: pbalign alignment to the reference (pbweave until pblab 20261021) and to the sample's own assembly, pbdv small-variant calling (GPU and CPU) and pbhifiasm assembly, with the shims that make their outputs what pbmm2's, upstream's DeepVariant and our hifiasm tasks deliver
# origin: none
# see docs/DESIGN.md §17 (pblab 20261021; 20261126b, 2026-11-28; 20261201b, 2026-12-02), §18 (2026-11-11, 2026-11-28, 2026-12-02); docs/ENTRYPOINTS.md §3, §4, §8

import "../../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/structs.wdl"

task ugc_wgw_pbalign_align {
  meta {
    description: "Align all of a sample's HiFi read files with pbalign (pblab, preview; pbweave until release 20261021) into one coordinate-sorted BAM, as pbmm2 would with --preset HIFI --sample --sort --unmapped --strip: the read group's SM is the sample id, unmapped reads are kept, MM/ML and the other read tags are kept. pbalign has neither --strip nor --strip-tags: it keeps the kinetics tags and, of a haplotagged alignment given as input, HP, PS and PC, so both are removed in a second pass (kinetics when strip_kinetics); it reads the primary records of an aligned input and writes every read once. The reference index is built in the task (seconds). A read that fits two sequences of the reference equally well goes to the one that comes first in the FASTA (DESIGN §17, 2026-11-28): harmless on a haploid reference, where exact ties are rare, and the reason this task is not used against a diploid assembly."
    outputs: {
      aligned_bam: {
        description: "<sample_id>.<ref_name>.hifi_reads.bam"
      },
      aligned_bam_index: {
        description: "Its BAI"
      },
      msg: {
        description: "What the input files hold, in the words of upstream's index_input_bam: already aligned, no base modification tags, kinetics"
      }
    }
  }

  parameter_meta {
    sample_id: {
      description: "Sample ID (the SM of every read group)"
    }
    bams: {
      description: "HiFi reads, unaligned or aligned BAMs"
    }
    ref_fasta: {
      description: "Reference genome FASTA"
    }
    ref_index: {
      description: "Reference genome FASTA index"
    }
    ref_name: {
      description: "Reference name (part of the output name)"
    }
    strip_kinetics: {
      description: "Strip kinetics tags (fi, fn, fp, ri, rn, rp, ip, pw), as pbmm2 --strip does"
    }
    threads: {
      description: "Threads for the index, the alignment and the sort"
    }
    mem_gb: {
      description: "Memory (GB); pbalign sorts in memory up to this less a margin, then spills to TMPDIR"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images"
    }
    runtime_attributes: {
      description: "Runtime attribute structure"
    }
  }

  input {
    String sample_id
    Array[File] bams
    File ref_fasta
    File ref_index
    String ref_name
    Boolean strip_kinetics = true
    Int threads = 24
    Int mem_gb = 96
    String ugc_wgw_container_registry
    RuntimeAttributes runtime_attributes
  }

  String out_prefix = "~{sample_id}.~{ref_name}.hifi_reads"
  Int disk_size = ceil(size(bams, "GB") * 3 + size(ref_fasta, "GB") * 3 + 20)

  command <<<
    set -euo pipefail

    pbalign --version | head -1
    samtools --version | head -1

    # what each input holds, from its first reads (upstream's index_input_bam, without pysam)
    : > messages.txt
    hap_tags=false
    kin_tags=false
    while read -r bam; do
      read -r aligned basemods kinetics haplotags <<< "$(samtools head --headers 0 --records 2000 "${bam}" | awk -F'\t' '
        { if ($3 != "*") a = 1
          for (i = 12; i <= NF; i++) { t = substr($i, 1, 2)
            if (t == "MM" || t == "ML") m = 1
            if (t == "fi" || t == "ri" || t == "fp" || t == "rp" || t == "ip" || t == "pw") k = 1
            if (t == "HP" || t == "PS" || t == "PC") h = 1 } }
        END { print a + 0, m + 0, k + 0, h + 0 }')"
      name=$(basename "${bam}")
      if [ "${aligned}" = 1 ]; then
        echo "Input ${name} is already aligned.  Alignments and haplotype tags will be stripped." >> messages.txt
      fi
      if [ "${basemods}" = 0 ]; then
        echo "Input ${name} does not contain base modification tags.  5mCpG pileups will not be generated." >> messages.txt
      fi
      if [ "${kinetics}" = 1 ] && [ "~{strip_kinetics}" = true ]; then
        echo "Input ${name} contains consensus kinetics tags. Kinetics will be stripped from the output." >> messages.txt
      fi
      if [ "${haplotags}" = 1 ]; then hap_tags=true; fi
      if [ "${kinetics}" = 1 ] && [ "~{strip_kinetics}" = true ]; then kin_tags=true; fi
    done < "~{write_lines(bams)}"
    cat messages.txt >&2

    # the fofn is recognised by its extension
    cp "~{write_lines(bams)}" reads.fofn

    pbalign index --num-threads ~{threads} --log-level INFO "~{ref_fasta}" reference.pai

    pbalign align \
      --num-threads ~{threads} \
      --max-memory ~{if mem_gb > 12 then mem_gb - 4 else mem_gb}G \
      --preset HIFI \
      --sample "~{sample_id}" \
      --sort \
      --unmapped \
      --log-level INFO \
      reference.pai reads.fofn aligned.bam
    rm reference.pai

    # what pbmm2 does in the alignment itself: --strip-tags HP,PS,PC (a haplotagged input must not hand its old phase to
    # HiPhase's consumers) and --strip (kinetics)
    drop=""
    if [ "${hap_tags}" = true ]; then drop="HP,PS,PC"; fi
    if [ "${kin_tags}" = true ]; then drop="${drop:+${drop},}fi,fn,fp,ri,rn,rp,ip,pw"; fi
    if [ -n "${drop}" ]; then
      samtools view --threads ~{threads} --remove-tag "${drop}" --bam --write-index \
        --output "~{out_prefix}.bam##idx##~{out_prefix}.bam.bai" aligned.bam
      rm aligned.bam aligned.bam.bai
    else
      mv aligned.bam "~{out_prefix}.bam"
      mv aligned.bam.bai "~{out_prefix}.bam.bai"
    fi
    samtools quickcheck "~{out_prefix}.bam"
  >>>

  output {
    File aligned_bam = "~{out_prefix}.bam"
    File aligned_bam_index = "~{out_prefix}.bam.bai"
    Array[String] msg = read_lines("messages.txt")
  }

  runtime {
    docker: "~{ugc_wgw_container_registry}/pblab@sha256:9308fbcad3f6ea035e38b543f77e3f3ba8ef50d81bf1bada9f537ba7812b90ba"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: "~{disk_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}

task ugc_wgw_pbdv_call_gpu {
  meta {
    description: "Small variants with pbdv (pblab, preview; DeepVariant 1.10.0's PACBIO model in C++ and CUDA) on one NVIDIA GPU, delivered as upstream's DeepVariant tasks deliver theirs: genotypes unphased without PS (pbdv writes its read phasing into GT), the VCF without uncalled records, both files bgzipped and tabix-indexed under upstream's names. The headers are DeepVariant's own: no line names pbdv, the run manifest does."
    outputs: {
      vcf: {
        description: "<sample_id>.<ref_name>.small_variants.vcf.gz"
      },
      vcf_index: {
        description: "Its tabix index"
      },
      gvcf: {
        description: "<sample_id>.<ref_name>.small_variants.g.vcf.gz"
      },
      gvcf_index: {
        description: "Its tabix index"
      }
    }
  }

  parameter_meta {
    sample_id: {
      description: "Sample ID (the VCF's sample column)"
    }
    aligned_bam: {
      description: "Aligned, coordinate-sorted BAM"
    }
    aligned_bam_index: {
      description: "Its BAI"
    }
    ref_fasta: {
      description: "Reference genome FASTA"
    }
    ref_index: {
      description: "Reference genome FASTA index"
    }
    ref_name: {
      description: "Reference name (part of the output names)"
    }
    threads: {
      description: "Threads (make_examples is the CPU-bound part on a GPU too)"
    }
    mem_gb: {
      description: "Memory (GB)"
    }
    gpuCount: {
      description: "GPUs (pbdv uses the first)"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images"
    }
    runtime_attributes: {
      description: "Runtime attribute structure"
    }
  }

  input {
    String sample_id
    File aligned_bam
    File aligned_bam_index
    File ref_fasta
    File ref_index
    String ref_name
    Int threads = 16
    Int mem_gb = 64
    Int gpuCount = 1
    String ugc_wgw_container_registry
    RuntimeAttributes runtime_attributes
  }

  String out_prefix = "~{sample_id}.~{ref_name}.small_variants"
  Int disk_size = ceil(size(aligned_bam, "GB") + size(ref_fasta, "GB") + 20)

  command <<<
    set -euo pipefail

    pbdv --version
    bcftools --version | head -1
    nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader >&2 || true

    # pbdv opens the index next to the BAM and the .fai next to the FASTA
    ln --symbolic "~{aligned_bam}" reads.bam
    ln --symbolic "~{aligned_bam_index}" reads.bam.bai
    ln --symbolic "~{ref_fasta}" reference.fasta
    ln --symbolic "~{ref_index}" reference.fasta.fai

    pbdv run \
      --device gpu \
      --num-threads ~{threads} \
      --ref reference.fasta \
      --sample-name "~{sample_id}" \
      --output-vcf raw.vcf.gz \
      --output-gvcf raw.g.vcf.gz \
      --log-level INFO \
      reads.bam

    # as upstream's DeepVariant tasks deliver them: unphased, no PS; the VCF without uncalled records
    bcftools annotate --no-version --remove FORMAT/PS --output-type u raw.vcf.gz \
      | bcftools +setGT --no-version --output-type u -- --target-gt a --new-gt u \
      | bcftools view --threads ~{threads} --exclude-uncalled --output-type z --output "~{out_prefix}.vcf.gz"
    bcftools annotate --no-version --remove FORMAT/PS --output-type u raw.g.vcf.gz \
      | bcftools +setGT --no-version --threads ~{threads} --output-type z --output "~{out_prefix}.g.vcf.gz" -- --target-gt a --new-gt u
    bcftools index --threads ~{threads} --tbi "~{out_prefix}.vcf.gz"
    bcftools index --threads ~{threads} --tbi "~{out_prefix}.g.vcf.gz"
    rm raw.vcf.gz raw.vcf.gz.tbi raw.g.vcf.gz raw.g.vcf.gz.tbi
  >>>

  output {
    File vcf = "~{out_prefix}.vcf.gz"
    File vcf_index = "~{out_prefix}.vcf.gz.tbi"
    File gvcf = "~{out_prefix}.g.vcf.gz"
    File gvcf_index = "~{out_prefix}.g.vcf.gz.tbi"
  }

  runtime {
    docker: "~{ugc_wgw_container_registry}/pblab@sha256:9308fbcad3f6ea035e38b543f77e3f3ba8ef50d81bf1bada9f537ba7812b90ba"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: "~{disk_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    gpuCount: gpuCount
    gpuType: runtime_attributes.gpuType
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}

task ugc_wgw_pbdv_call_cpu {
  meta {
    description: "Small variants with pbdv (pblab, preview; DeepVariant 1.10.0's PACBIO model in C++ and CUDA) on CPUs alone (the same networks on the CPU workers; several times slower than the GPU task and not bit-identical to it), delivered as upstream's DeepVariant tasks deliver theirs: genotypes unphased without PS (pbdv writes its read phasing into GT), the VCF without uncalled records, both files bgzipped and tabix-indexed under upstream's names. The headers are DeepVariant's own: no line names pbdv, the run manifest does."
    outputs: {
      vcf: {
        description: "<sample_id>.<ref_name>.small_variants.vcf.gz"
      },
      vcf_index: {
        description: "Its tabix index"
      },
      gvcf: {
        description: "<sample_id>.<ref_name>.small_variants.g.vcf.gz"
      },
      gvcf_index: {
        description: "Its tabix index"
      }
    }
  }

  parameter_meta {
    sample_id: {
      description: "Sample ID (the VCF's sample column)"
    }
    aligned_bam: {
      description: "Aligned, coordinate-sorted BAM"
    }
    aligned_bam_index: {
      description: "Its BAI"
    }
    ref_fasta: {
      description: "Reference genome FASTA"
    }
    ref_index: {
      description: "Reference genome FASTA index"
    }
    ref_name: {
      description: "Reference name (part of the output names)"
    }
    threads: {
      description: "Threads"
    }
    mem_gb: {
      description: "Memory (GB)"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images"
    }
    runtime_attributes: {
      description: "Runtime attribute structure"
    }
  }

  input {
    String sample_id
    File aligned_bam
    File aligned_bam_index
    File ref_fasta
    File ref_index
    String ref_name
    Int threads = 32
    Int mem_gb = 64
    String ugc_wgw_container_registry
    RuntimeAttributes runtime_attributes
  }

  String out_prefix = "~{sample_id}.~{ref_name}.small_variants"
  Int disk_size = ceil(size(aligned_bam, "GB") + size(ref_fasta, "GB") + 20)

  command <<<
    set -euo pipefail

    pbdv --version
    bcftools --version | head -1

    # pbdv opens the index next to the BAM and the .fai next to the FASTA
    ln --symbolic "~{aligned_bam}" reads.bam
    ln --symbolic "~{aligned_bam_index}" reads.bam.bai
    ln --symbolic "~{ref_fasta}" reference.fasta
    ln --symbolic "~{ref_index}" reference.fasta.fai

    pbdv run \
      --device cpu \
      --num-threads ~{threads} \
      --ref reference.fasta \
      --sample-name "~{sample_id}" \
      --output-vcf raw.vcf.gz \
      --output-gvcf raw.g.vcf.gz \
      --log-level INFO \
      reads.bam

    # as upstream's DeepVariant tasks deliver them: unphased, no PS; the VCF without uncalled records
    bcftools annotate --no-version --remove FORMAT/PS --output-type u raw.vcf.gz \
      | bcftools +setGT --no-version --output-type u -- --target-gt a --new-gt u \
      | bcftools view --threads ~{threads} --exclude-uncalled --output-type z --output "~{out_prefix}.vcf.gz"
    bcftools annotate --no-version --remove FORMAT/PS --output-type u raw.g.vcf.gz \
      | bcftools +setGT --no-version --threads ~{threads} --output-type z --output "~{out_prefix}.g.vcf.gz" -- --target-gt a --new-gt u
    bcftools index --threads ~{threads} --tbi "~{out_prefix}.vcf.gz"
    bcftools index --threads ~{threads} --tbi "~{out_prefix}.g.vcf.gz"
    rm raw.vcf.gz raw.vcf.gz.tbi raw.g.vcf.gz raw.g.vcf.gz.tbi
  >>>

  output {
    File vcf = "~{out_prefix}.vcf.gz"
    File vcf_index = "~{out_prefix}.vcf.gz.tbi"
    File gvcf = "~{out_prefix}.g.vcf.gz"
    File gvcf_index = "~{out_prefix}.g.vcf.gz.tbi"
  }

  runtime {
    docker: "~{ugc_wgw_container_registry}/pblab@sha256:9308fbcad3f6ea035e38b543f77e3f3ba8ef50d81bf1bada9f537ba7812b90ba"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: "~{disk_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}

task ugc_wgw_pbhifiasm_assemble {
  meta {
    description: "pbhifiasm (pblab, preview: a reimplementation of hifiasm on the CPU) assembly of HiFi reads into two haplotypes, with hifiasm's file names (<prefix>.bp.hap1.p_ctg.gfa, .hap2., the primary contigs <prefix>.bp.p_ctg.gfa, the unitig graphs, each with noseq and lowQ files): the output shape of ugc_wgw_hifiasm_assemble, so the rest of the assembly stage does not know which ran. On the dev machine's chr20 reads its contigs are sequence-identical to hifiasm 0.25.0's, in a third of the time (DESIGN §17, 2026-11-28). It has no trio binning and no telomere motif: a sample with both parents' reads keeps hifiasm."
    outputs: {
      assembly_hap_gfas: {
        description: "<prefix>.bp.hap1.p_ctg.gfa and <prefix>.bp.hap2.p_ctg.gfa, in that order"
      },
      assembly_primary_gfas: {
        description: "The primary contig graph <prefix>.bp.p_ctg.gfa, as an array of one"
      },
      assembly_noseq_gfas: {
        description: "The graphs without sequence (haplotypes, primary, unitigs)"
      },
      assembly_lowQ_beds: {
        description: "The low-quality regions of the same graphs"
      },
      version: {
        description: "pbhifiasm --version, one line (the assembler_version of the stage's output contract)"
      }
    }
  }

  parameter_meta {
    sample_id: {
      description: "Sample ID; the output prefix is <sample_id>.asm"
    }
    reads_fastas: {
      description: "The sample's HiFi reads as FASTA (what hifiasm is given)"
    }
    purge_level: {
      description: "Purge level of the duplicate haplotigs (pbhifiasm -l, as hifiasm -l); unset: the tool's default, 3"
    }
    memory_preset: {
      description: "pbhifiasm --memory-preset (pblab 20261201b): FAST_MODE (the tool's default), LOW_MEMORY (about half the memory at up to twice the time) or ULTRA_LOW_MEMORY; the contigs are the same in every mode (dev machine, chr20: 22.6 GB and 2 min 12 s, 10.0 GB and 2 min 55 s)"
    }
    threads: {
      description: "Threads (pbhifiasm -j); about half were busy on the dev machine"
    }
    mem_gb: {
      description: "Memory (GB); PacBio's figures for 20261201b are 79 to 89 GiB for 60 Gb of reads and 113 to 123 GiB for 90 Gb in FAST_MODE"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images"
    }
    runtime_attributes: {
      description: "Runtime attribute structure"
    }
  }

  input {
    String sample_id
    Array[File] reads_fastas
    Int? purge_level
    String memory_preset = "FAST_MODE"
    Int threads = 48
    Int mem_gb = 192
    String ugc_wgw_container_registry
    RuntimeAttributes runtime_attributes
  }

  String prefix = "~{sample_id}.asm"
  Int disk_size = ceil(size(reads_fastas, "GB") * 4 + 20)

  command <<<
    set -euo pipefail

    # the version without the tool's name, as hifiasm prints it: 26.3.99 (commit ...)
    pbhifiasm --version | head -1 | sed 's/^pbhifiasm //' | tee "~{prefix}.pbhifiasm.version.txt" >&2

    # several read files go in as a file of file names, recognised by its extension
    cp "~{write_lines(reads_fastas)}" reads.fofn

    pbhifiasm \
      --num-threads ~{threads} \
      --prefix "~{prefix}" \
      ~{"--purge-level " + purge_level} \
      --memory-preset ~{memory_preset} \
      --log-level INFO \
      reads.fofn

    for hap in hap1 hap2; do
      [ -s "~{prefix}.bp.${hap}.p_ctg.gfa" ] || { echo "no ${hap} p_ctg.gfa for ~{prefix}" >&2; exit 1; }
    done
    # the contigs also come as FASTA; the stage makes its own from the graphs, as for hifiasm
    rm -f "~{prefix}".*.fa
  >>>

  output {
    Array[File] assembly_hap_gfas = glob("~{prefix}.bp.hap[12].p_ctg.gfa")
    Array[File] assembly_primary_gfas = glob("~{prefix}.bp.p_ctg.gfa")
    Array[File] assembly_noseq_gfas = flatten([
      glob("~{prefix}.bp.hap[12].p_ctg.noseq.gfa"),
      glob("~{prefix}.bp.p_ctg.noseq.gfa"),
      glob("~{prefix}.bp.[pr]_utg.noseq.gfa")
    ])
    Array[File] assembly_lowQ_beds = flatten([
      glob("~{prefix}.bp.hap[12].p_ctg.lowQ.bed"),
      glob("~{prefix}.bp.p_ctg.lowQ.bed"),
      glob("~{prefix}.bp.[pr]_utg.lowQ.bed")
    ])
    File version = "~{prefix}.pbhifiasm.version.txt"
  }

  runtime {
    docker: "~{ugc_wgw_container_registry}/pblab@sha256:9308fbcad3f6ea035e38b543f77e3f3ba8ef50d81bf1bada9f537ba7812b90ba"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: "~{disk_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}

task ugc_wgw_pbalign_align_asm {
  meta {
    description: "The sample's HiFi reads aligned to its own diploid assembly (hap1 and hap2 concatenated) with pbalign (pblab, preview), in the shape of ugc_wgw_flagger_align's minimap2 alignment, which it replaces when the stage's read aligner is pbalign: primary and supplementary records and the unmapped reads, base qualities, the reads' MM/ML, sorted and indexed. pbalign reads the BAMs as they are (no FASTQ pass) and breaks ties between equal placements by a per-read hash since pblab 20261130b, so the reads of stretches where the two haplotypes are identical spread over both as minimap2's do (HG003, chr20: 8,954 and 8,634 MAPQ-0 primary records, minimap2 8,922 and 8,704; before that release 17,361 and 204). It writes no MD, cs or de tag, and secphase's correct_bam, the next task, stops without MD or cs and dies without de: so MD is added with samtools calmd and de (minimap2's gap-compressed per-base divergence: mismatches plus gap openings over matches plus mismatches plus gap openings) is computed from the =/X CIGAR, which reproduces minimap2's own values. HMM-Flagger on the result gives minimap2's picture (98.62% of the assembly haploid against 98.63%). The two passes take longer than the alignment (chr20: pbalign 10 s, calmd 33 s, de 71 s)."
    outputs: {
      bam: {
        description: "<sample_id>.asm.reads.bam: reads aligned to hap1+hap2 with pbalign, primary and supplementary alignments, with base qualities, MM/ML, and MD and de added"
      },
      bam_index: {
        description: "BAM index"
      },
      dip_fasta: {
        description: "<sample_id>.asm.dip.fasta.gz: hap1 and hap2 concatenated (the gzip concatenation of the two bgzipped FASTAs)"
      }
    }
  }

  parameter_meta {
    sample_id: {
      description: "Sample ID; output prefix and the read group's sample"
    }
    reads_bams: {
      description: "The sample's HiFi read BAMs (unaligned, or aligned: pbalign takes each read once from its primary record)"
    }
    hap_fastas: {
      description: "The two haplotype FASTAs (bgzipped)"
    }
    threads: {
      description: "Threads (pbalign, samtools calmd)"
    }
    mem_gb: {
      description: "Memory (GB); pbalign gets 4 GB less as its budget. PacBio's figures for a human diploid assembly: 27 GiB for the index, 60 to 94 GiB for the sorted alignment at 256 threads"
    }
    ugc_wgw_container_registry: {
      description: "Registry holding the ugc-built images (pblab)"
    }
    runtime_attributes: {
      description: "Runtime attribute structure"
    }
  }

  input {
    String sample_id
    Array[File] reads_bams
    Array[File] hap_fastas
    Int threads = 32
    Int mem_gb = 64
    String ugc_wgw_container_registry
    RuntimeAttributes runtime_attributes
  }

  String out_prefix = "~{sample_id}.asm.reads"
  # the aligned BAM twice (pbalign's, then ours), the uncompressed diploid FASTA and its index
  Int disk_size = ceil(size(reads_bams, "GB") * 3 + size(hap_fastas, "GB") * 12 + 50)

  command <<<
    set -euo pipefail
    pbalign --version | head -1 >&2
    samtools --version | head -1 >&2

    cat ~{sep=" " hap_fastas} > "~{sample_id}.asm.dip.fasta.gz"
    gzip -dc "~{sample_id}.asm.dip.fasta.gz" > dip.fa
    samtools faidx dip.fa

    # the fofn is recognised by its extension
    cp "~{write_lines(reads_bams)}" reads.fofn
    pbalign index --num-threads ~{threads} --log-level INFO dip.fa dip.pai
    pbalign align \
      --num-threads ~{threads} \
      --max-memory ~{if mem_gb > 12 then mem_gb - 4 else mem_gb}G \
      --preset HIFI \
      --sample "~{sample_id}" \
      --sort \
      --unmapped \
      --log-level INFO \
      dip.pai reads.fofn pbalign.bam
    rm dip.pai

    # minimap2's de from the =/X CIGAR; a record without a CIGAR (an unmapped read) passes as it is
    cat > add_de.awk <<'AWK'
    BEGIN { FS = OFS = "\t" }
    /^@/ { print; next }
    $6 == "*" { print; next }
    {
      c = $6; m = 0; x = 0; g = 0
      while (match(c, /^[0-9]+[MIDNSHP=X]/)) {
        n = substr(c, 1, RLENGTH - 1) + 0; op = substr(c, RLENGTH, 1)
        if (op == "=" || op == "M") m += n; else if (op == "X") x += n; else if (op == "I" || op == "D") g++
        c = substr(c, RLENGTH + 1)
      }
      printf "%s\tde:f:%.4f\n", $0, (m + x + g) ? (x + g) / (m + x + g) : 0
    }
    AWK
    # no secondary records (as the minimap2 task); only the tags the minimap2 alignment carries from the reads, with
    # pbalign's own NM, AS, SA and RG: an aligned input's HP, PS and kinetics do not travel. Then MD, then de.
    samtools view --threads 4 -u -F 0x100 --keep-tag MM,ML,rq,np,NM,AS,SA,RG pbalign.bam \
    | samtools calmd --threads ~{threads} -u - dip.fa 2> calmd.log \
    | samtools view -h - \
    | awk -f add_de.awk \
    | samtools view --threads 4 --bam --write-index --output "~{out_prefix}.bam##idx##~{out_prefix}.bam.bai" -
    tail -n 3 calmd.log >&2 || true
    rm pbalign.bam pbalign.bam.bai dip.fa dip.fa.fai
    samtools quickcheck "~{out_prefix}.bam"
    # every mapped record carries both tags the next task reads
    samtools head --headers 0 --records 2000 "~{out_prefix}.bam" | awk -F'\t' '$6 != "*" { n++; md = 0; de = 0; for (i = 12; i <= NF; i++) { if ($i ~ /^MD:Z:/) md = 1; if ($i ~ /^de:f:/) de = 1 } if (!md || !de) bad++ }
      END { if (n == 0 || bad) { print "MD or de missing in " bad + 0 " of the first " n + 0 " mapped records" > "/dev/stderr"; exit 1 } }'
  >>>

  output {
    File bam = "~{out_prefix}.bam"
    File bam_index = "~{out_prefix}.bam.bai"
    File dip_fasta = "~{sample_id}.asm.dip.fasta.gz"
  }

  runtime {
    docker: "~{ugc_wgw_container_registry}/pblab@sha256:9308fbcad3f6ea035e38b543f77e3f3ba8ef50d81bf1bada9f537ba7812b90ba"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: "~{disk_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}
