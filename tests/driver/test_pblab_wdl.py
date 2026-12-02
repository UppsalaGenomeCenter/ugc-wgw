"""The pblab task file: the CPU and GPU variants of the pbdv task are one command, the aligner and the assembler
deliver what pbmm2 and hifiasm do, and the image is pinned."""
import re
import unittest

from .helpers import REPO

WDL = (REPO / "workflows" / "ugc_wgw" / "pblab" / "pblab.wdl").read_text()


def task(name: str) -> str:
    start = WDL.index(f"task {name} {{")
    nxt = WDL.find("\ntask ", start + 1)
    return WDL[start:nxt if nxt != -1 else len(WDL)]


def command(name: str) -> str:
    return re.search(r"command <<<\n(.*?)\n  >>>", task(name), re.S).group(1)


class PblabWdlTest(unittest.TestCase):
    def test_pbdv_cpu_and_gpu_are_one_command(self):
        """Two tasks only because the SLURM backend gives any task with gpuCount a GPU: the commands must not drift."""
        gpu, cpu = command("ugc_wgw_pbdv_call_gpu"), command("ugc_wgw_pbdv_call_cpu")
        self.assertIn("--device gpu", gpu)
        self.assertIn("--device cpu", cpu)
        strip = lambda text: [l for l in text.replace("--device gpu", "--device X").replace("--device cpu", "--device X").splitlines()
                              if "nvidia-smi" not in l]
        self.assertEqual(strip(gpu), strip(cpu))
        self.assertIn("gpuCount: gpuCount", task("ugc_wgw_pbdv_call_gpu"))
        self.assertNotIn("gpuCount", task("ugc_wgw_pbdv_call_cpu"))

    def test_outputs_are_upstreams_and_the_shims_are_there(self):
        for name in ("ugc_wgw_pbdv_call_gpu", "ugc_wgw_pbdv_call_cpu"):
            body = task(name)
            self.assertIn('String out_prefix = "~{sample_id}.~{ref_name}.small_variants"', body)
            cmd = command(name)
            self.assertIn("--exclude-uncalled", cmd)                 # as upstream's DeepVariant tasks end
            self.assertEqual(cmd.count("--remove FORMAT/PS"), 2)     # VCF and gVCF: unphased, no phase set
            self.assertEqual(cmd.count("--new-gt u"), 2)
            self.assertIn('--sample-name "~{sample_id}"', cmd)
        align = command("ugc_wgw_pbalign_align")
        for flag in ("pbalign index", "reference.pai", "--preset HIFI", '--sample "~{sample_id}"', "--sort", "--unmapped", "--max-memory"):
            self.assertIn(flag, align)
        for gone in ("pbweave", 'true="--strip"', "--min-length", ".wvi"):   # pblab 20261126b: the tool's new name, two options less
            self.assertNotIn(gone, align)
        # pbalign has neither --strip-tags nor --strip: the old phase and the kinetics go in a second pass
        self.assertIn('drop="HP,PS,PC"', align)
        self.assertIn("fi,fn,fp,ri,rn,rp,ip,pw", align)
        self.assertIn('--remove-tag "${drop}"', align)

    def test_pbhifiasm_delivers_what_the_hifiasm_task_does(self):
        hifiasm = (REPO / "workflows" / "ugc_wgw" / "assembly" / "hifiasm.wdl").read_text()
        body = task("ugc_wgw_pbhifiasm_assemble")
        for out in ("assembly_hap_gfas", "assembly_primary_gfas", "assembly_noseq_gfas", "assembly_lowQ_beds", "File version"):
            self.assertIn(out, hifiasm, out)
            self.assertIn(out, body, out)
        self.assertIn('String prefix = "~{sample_id}.asm"', body)     # the same prefix: the stage's file names do not change
        cmd = command("ugc_wgw_pbhifiasm_assemble")
        for flag in ("--num-threads ~{threads}", '--prefix "~{prefix}"', "--memory-preset ~{memory_preset}", "reads.fofn"):
            self.assertIn(flag, cmd)
        self.assertIn('String memory_preset = "FAST_MODE"', body)     # the tool's own default: the contigs do not depend on it
        self.assertNotIn("yak", body)                                 # no trio binning: the entrypoint refuses the combination
        entry = (REPO / "workflows" / "ugc_wgw_assembly.wdl").read_text()
        self.assertIn('assembler == "pbhifiasm" && is_trio', entry)
        self.assertIn('assembler == "pbhifiasm" && !is_trio', entry)

    def test_pbalign_on_the_assembly_delivers_what_the_minimap2_task_does(self):
        """The read-aligner seam of the assembly stage: the same three outputs, and the two tags secphase's correct_bam
        reads (it stops without MD or cs and dies without de)."""
        flagger = (REPO / "workflows" / "ugc_wgw" / "assembly" / "flagger.wdl").read_text()
        body = task("ugc_wgw_pbalign_align_asm")
        for out in ('File bam = "~{out_prefix}.bam"', 'File bam_index = "~{out_prefix}.bam.bai"', 'File dip_fasta = "~{sample_id}.asm.dip.fasta.gz"',
                    'String out_prefix = "~{sample_id}.asm.reads"'):
            self.assertIn(out, flagger, out)
            self.assertIn(out, body, out)
        cmd = command("ugc_wgw_pbalign_align_asm")
        for piece in ("pbalign index", "pbalign align", "--sort", "--unmapped", "-F 0x100", "--keep-tag MM,ML,rq,np,NM,AS,SA,RG",
                      "samtools calmd", "awk -f add_de.awk", "de:f:%.4f", "samtools quickcheck"):
            self.assertIn(piece, cmd, piece)
        self.assertNotIn("samtools fastq", cmd)                       # pbalign reads the BAMs as they are
        entry = (REPO / "workflows" / "ugc_wgw_assembly.wdl").read_text()
        self.assertIn('read_aligner == "minimap2"', entry)
        self.assertIn('read_aligner == "pbalign"', entry)
        self.assertIn('String read_aligner = "minimap2"', entry)
        self.assertNotIn("ugc_wgw_flagger_align.bam,\n    bam_index", entry)   # nothing after the seam reads one task directly

    def test_the_de_tag_is_minimap2s(self):
        """The awk of the task on CIGARs with known answers: (mismatches + gap openings) / (matches + mismatches + gap
        openings), a gap counted once whatever its length; an unmapped record passes unchanged."""
        import subprocess, tempfile, textwrap
        cmd = command("ugc_wgw_pbalign_align_asm")
        awk = textwrap.dedent(cmd[cmd.index("<<'AWK'\n") + len("<<'AWK'\n"):cmd.index("\n    AWK\n")])
        rows = [("r1", "90=5X5="), ("r2", "10S50=2D48=10I40="), ("r3", "100="), ("r4", "*")]
        sam = "@HD\tVN:1.6\n" + "".join(f"{n}\t0\tc\t1\t60\t{c}\t*\t0\t0\tA\t*\tNM:i:0\n" for n, c in rows)
        with tempfile.NamedTemporaryFile("w", suffix=".awk") as fh:
            fh.write(awk)
            fh.flush()
            out = subprocess.run(["awk", "-f", fh.name], input=sam, capture_output=True, text=True, check=True).stdout.splitlines()
        self.assertEqual(out[0], "@HD\tVN:1.6")
        tags = [line.split("\t")[-1] for line in out[1:]]
        self.assertEqual(tags, ["de:f:0.0500", "de:f:0.0143", "de:f:0.0000", "NM:i:0"])

    def test_one_image_by_digest_in_the_manifest(self):
        pins = set(re.findall(r'docker: "~\{ugc_wgw_container_registry\}/(pblab@sha256:[0-9a-f]{64})"', WDL))
        self.assertEqual(len(pins), 1, pins)
        self.assertEqual(WDL.count("docker:"), 5)
        self.assertIn("/" + pins.pop(), (REPO / "image_manifest.ugc-wgw.txt").read_text())
