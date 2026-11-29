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
        for flag in ("--num-threads ~{threads}", '--prefix "~{prefix}"', "reads.fofn"):
            self.assertIn(flag, cmd)
        self.assertNotIn("yak", body)                                 # no trio binning: the entrypoint refuses the combination
        entry = (REPO / "workflows" / "ugc_wgw_assembly.wdl").read_text()
        self.assertIn('assembler == "pbhifiasm" && is_trio', entry)
        self.assertIn('assembler == "pbhifiasm" && !is_trio', entry)

    def test_one_image_by_digest_in_the_manifest(self):
        pins = set(re.findall(r'docker: "~\{ugc_wgw_container_registry\}/(pblab@sha256:[0-9a-f]{64})"', WDL))
        self.assertEqual(len(pins), 1, pins)
        self.assertEqual(WDL.count("docker:"), 4)
        self.assertIn("/" + pins.pop(), (REPO / "image_manifest.ugc-wgw.txt").read_text())
