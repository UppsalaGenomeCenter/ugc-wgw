version 1.0
# ugc-pacbio-wgw — the ribosomal DNA arrays of the members' contigs on the reference's rDNA chromosome, replaced by N before the graph is built
# origin: none (minimap2 and python of the Cactus image; rule and figures measured on the dev machine 2026-12-22, docs/DESIGN.md §18)
# see docs/DESIGN.md §5, §13; docs/ENTRYPOINTS.md §8.2
import "../../../vendor/hifi-human-wgs-wdl/workflows/wdl-common/wdl/structs.wdl"

# GRCh38 has ribosomal DNA on chr21 only, so the split step sends the rDNA contigs of all five acrocentric chromosomes
# there. Once one haplotype's rDNA contigs are in minigraph's graph, every rDNA unit of a later contig is chained across
# the reference's run of N between its own copies and pays one base alignment of over a hundred kb on one core; the
# mapping step pays the same again. The arrays cannot be placed on one chromosome and give the SV graph next to nothing,
# so they are taken out of what the chromosome's graph is built from: the task rewrites that one chromosome's tar.

task ugc_wgw_pangenome_mask_rdna {
  meta {
    description: "For one chromosome's tar of the split step: the reference's rDNA unit (rdna_unit, cut from the reference FASTA in the tar) is aligned to every haplotype's contigs with minimap2 (asm20, every copy reported); the copies of min_block bp and more are joined when they lie within join_distance of each other, widened by flank at each end (the spacer of a unit), and replaced by N; a contig that is then N for drop_fraction of its length or more is left out. The reference and the graph's own sequences are not touched, and a haplotype all of whose contigs would be left out keeps its file as it was. The tar is written again under the same name with the same layout, so the chromosome's construct, mapping and alignment read the masked contigs."
    outputs: {
      masked_tar: {
        description: "<chromosome>.tar: split/<chromosome>/ and split/seqfiles/<chromosome>.seqfile as the split step wrote them, the haplotypes' FASTAs masked"
      }
      table: {
        description: "<cohort_id>.pangenome.<ref_name>.<chromosome>.rdna_mask.tsv: per genome (haplotype) contigs, bp, rdna_copies, contigs_masked, bp_masked, contigs_left_out, bp_left_out, note"
      }
    }
  }

  parameter_meta {
    cohort_id: {
      description: "Cohort ID; output prefix"
    }
    ref_name: {
      description: "Reference name; part of the output name"
    }
    chromosome: {
      description: "The chromosome of the tar: the one that holds the reference's rDNA unit"
    }
    chrom_tar: {
      description: "That chromosome's tar from ugc_wgw_cactus_split"
    }
    rdna_unit: {
      description: "The reference's rDNA unit as <contig>:<start>-<end> (1-based, inclusive), on the chromosome of the tar: the transcribed 45S unit, about 13 kb"
    }
    reference: {
      description: "The reference's genome name in the seqfile"
    }
    min_block: {
      description: "An alignment block of the unit counts as a copy from this many bp"
    }
    join_distance: {
      description: "Copies no further apart than this are one array (a unit with its spacer is about 45 kb)"
    }
    flank: {
      description: "An array is widened by this many bp at each end before it is masked (the spacer beside the outermost copies)"
    }
    drop_fraction: {
      description: "A contig that is N for this fraction of its length or more after masking is left out"
    }
    cpu: {
      description: "Cores: haplotypes are aligned and written side by side, two cores each"
    }
    mem_gb: {
      description: "Memory (GB)"
    }
    runtime_attributes: {
      description: "Runtime attribute structure"
    }
  }

  input {
    String cohort_id
    String ref_name
    String chromosome
    File chrom_tar
    String rdna_unit
    String reference = "GRCh38"
    Int min_block = 8000
    Int join_distance = 60000
    Int flank = 32000
    Float drop_fraction = 0.9
    Int cpu = 8
    Int mem_gb = 16
    RuntimeAttributes runtime_attributes
  }

  String out_prefix = "~{cohort_id}.pangenome.~{ref_name}.~{chromosome}"
  Int disk_size = ceil(size(chrom_tar, "GB") * 4 + 20)

  command <<<
    set -euo pipefail
    minimap2 --version >&2
    python3 --version >&2
    mkdir -p split out
    tar -C split -xf "~{chrom_tar}"
    [ -s "split/seqfiles/~{chromosome}.seqfile" ] || { echo "the tar holds no seqfile of ~{chromosome}" >&2; exit 1; }

    cat > mask_rdna.py <<'PY'
import concurrent.futures
import gzip
import os
import subprocess
import sys

chromosome, unit, reference, prefix = sys.argv[1:5]
min_block, join_distance, flank = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
drop_fraction, cpu = float(sys.argv[8]), int(sys.argv[9])


def opened(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def read_fasta(path):
    seqs, name = [], None
    with opened(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs.append([line, name, []])
            elif name is not None:
                seqs[-1][2].append(line.strip())
    return [(head, name, "".join(parts)) for head, name, parts in seqs]


files = {}
with open(os.path.join("split", "seqfiles", chromosome + ".seqfile")) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and not line.startswith("("):
            files[f[0]] = os.path.join("split", chromosome, "fasta", os.path.basename(f[1]))
if reference not in files:
    sys.exit("the seqfile of %s has no line for the reference %s" % (chromosome, reference))

# the unit, from the reference FASTA of the tar (its contig may be spelled id=<reference>|<contig>)
try:
    contig, span = unit.rsplit(":", 1)
    start, end = (int(x.replace(",", "")) for x in span.split("-"))
except ValueError:
    sys.exit("rdna_unit is %r; it is <contig>:<start>-<end>" % unit)
ref_seq = [s for _, n, s in read_fasta(files[reference]) if n == contig or n.endswith("|" + contig)]
if not ref_seq or not 1 <= start < end <= len(ref_seq[0]):
    sys.exit("rdna_unit %s is not on the reference sequence of the %s tar" % (unit, chromosome))
probe = ref_seq[0][start - 1:end].upper()
if probe.count("N") > 0.01 * len(probe):   # GRCh38's unit holds a single N; a run of them is another matter
    sys.exit("rdna_unit %s is N for more than 1 %% of its length in the reference" % unit)
with open("probe.fa", "w") as out:
    out.write(">rdna_unit\n%s\n" % probe)


def mask(genome):
    path = files[genome]
    paf = subprocess.run(["minimap2", "-t", "2", "-cx", "asm20", "--secondary=yes", "-N", "1000", "-p", "0.3", path, "probe.fa"],
                         check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True).stdout
    hits = {}
    for line in paf.splitlines():
        f = line.split("\t")
        if len(f) >= 11 and int(f[10]) >= min_block:
            hits.setdefault(f[5], []).append((int(f[7]), int(f[8])))
    seqs = read_fasta(path)
    kept, row = [], {"contigs": len(seqs), "bp": sum(len(s) for _, _, s in seqs), "copies": sum(len(v) for v in hits.values()),
                     "masked_contigs": 0, "masked_bp": 0, "out_contigs": 0, "out_bp": 0, "note": ""}
    for head, name, seq in seqs:
        arrays = []
        for a, b in sorted(hits.get(name, [])):
            a, b = max(0, a - flank), min(len(seq), b + flank)
            if arrays and a <= arrays[-1][1] + join_distance:
                arrays[-1][1] = max(arrays[-1][1], b)
            else:
                arrays.append([a, b])
        n = sum(b - a for a, b in arrays)
        if arrays and n >= drop_fraction * len(seq):
            row["out_contigs"] += 1
            row["out_bp"] += len(seq)
            continue
        if arrays:
            row["masked_contigs"] += 1
            row["masked_bp"] += n
            for a, b in arrays:
                seq = seq[:a] + "N" * (b - a) + seq[b:]
        kept.append((head, seq))
    if not kept:
        row.update(masked_contigs=0, masked_bp=0, out_contigs=0, out_bp=0, note="every contig would be left out: file kept as it was")
        return genome, row
    if row["masked_contigs"] or row["out_contigs"]:
        tmp = path + ".tmp"
        with (gzip.open(tmp, "wt", compresslevel=4) if path.endswith(".gz") else open(tmp, "w")) as out:
            for head, seq in kept:
                out.write(head)
                for i in range(0, len(seq), 80):
                    out.write(seq[i:i + 80] + "\n")
        os.replace(tmp, path)
    return genome, row


genomes = [g for g in files if g not in (reference, "_MINIGRAPH_")]
with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, cpu // 2)) as pool:
    rows = dict(pool.map(mask, genomes))
cols = ["contigs", "bp", "copies", "masked_contigs", "masked_bp", "out_contigs", "out_bp", "note"]
with open(prefix + ".rdna_mask.tsv", "w") as out:
    out.write("genome\tcontigs\tbp\trdna_copies\tcontigs_masked\tbp_masked\tcontigs_left_out\tbp_left_out\tnote\n")
    for g in genomes:
        out.write("\t".join([g] + [str(rows[g][c]) for c in cols]) + "\n")
total = {c: sum(rows[g][c] for g in genomes) for c in cols[:-1]}
sys.stderr.write("%d genomes on %s: %d copies of the unit; %d contigs left out (%d bp), %d bp masked in %d others\n"
                 % (len(genomes), chromosome, total["copies"], total["out_contigs"], total["out_bp"], total["masked_bp"], total["masked_contigs"]))
PY
    python3 mask_rdna.py "~{chromosome}" "~{rdna_unit}" "~{reference}" "~{out_prefix}" ~{min_block} ~{join_distance} ~{flank} ~{drop_fraction} ~{cpu}

    tar -C split -cf "out/~{chromosome}.tar" "~{chromosome}" "seqfiles/~{chromosome}.seqfile"
    rm -rf split
  >>>

  output {
    File masked_tar = "out/~{chromosome}.tar"
    File table = "~{out_prefix}.rdna_mask.tsv"
  }

  runtime {
    docker: "quay.io/comparative-genomics-toolkit/cactus@sha256:fb66c681fa7809c201c98c2fa1379c95620e9badf0423c8738c4fc90cc43696e"  # v4.0.0 (minimap2 2.30, python 3.10)
    cpu: cpu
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
