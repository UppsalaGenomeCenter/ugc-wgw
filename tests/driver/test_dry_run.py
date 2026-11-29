import json
import tempfile
import unittest
from pathlib import Path

from ugc_wgw import engine
from ugc_wgw.db import DB

from .helpers import VERSION, make_project, run_cli, write_bam, write_ids, write_tsv


class DryRunTest(unittest.TestCase):
    def test_dry_run_prints_commands_and_changes_nothing(self):
        tmp = Path(tempfile.mkdtemp())
        cfg = make_project(tmp)
        proj = str(cfg.project_dir)
        run_cli(["--project", proj, "samples", "add", str(write_tsv(tmp, [{"sample_id": "S1", "hifi_reads": "a.bam"},
                                                                          {"sample_id": "S2", "hifi_reads": "b.bam"}]))])
        run_cli(["--project", proj, "cohort", "freeze", "C1", "--samples", str(write_ids(tmp, ["S1", "S2"]))])
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "standalone", "--cohort", "C1", "--dry-run"])
        self.assertEqual(code, 0, err)
        self.assertIn("runnable=2 blocked=6", out)   # cohort_qc, cohort_merge, cohort_freq, cohort_tr, cohort_methyl, cohort_mqtl
        self.assertEqual(out.count("miniwdl run"), 0)  # the fake is not called miniwdl; check the command shape instead
        cmds = [l for l in out.splitlines() if " run " in l and "ugc_wgw_singleton.wdl" in l]
        self.assertEqual(len(cmds), 2)
        self.assertIn("--cfg", cmds[0])
        self.assertIn(f"/{VERSION}/singleton/attempt-1/.", cmds[0])
        self.assertIn("-o", cmds[0])
        self.assertIn('"ugc_wgw_singleton.sample_id": "S1"', out)
        self.assertEqual(out.count("# inputs: 1 read file(s), 0.0 GB, present and complete"), 2)
        self.assertIn("blocked: cohort C1 / cohort_merge: waiting for singleton", out)
        db = DB(cfg.db_path)
        self.assertEqual(db.active_runs(), [])
        self.assertIsNone(db.latest_run("sample", "S1", "singleton", VERSION))
        db.close()
        self.assertFalse((cfg.results_dir / "samples").exists())
        # inputs command
        code, out, err = run_cli(["--project", proj, "inputs", "S1", "--stage", "singleton"])
        self.assertEqual(code, 0, err)
        self.assertIn('"ugc_wgw_singleton.hifi_reads"', out)
        code, out, err = run_cli(["--project", proj, "inputs", "C1", "--stage", "cohort_merge"])
        self.assertEqual(code, 1)
        self.assertIn("no output", err)
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "assembly", "--dry-run"])
        self.assertEqual(code, 0, err)
        self.assertIn("runnable=2 blocked=3", out)   # assembly_call waits for assembly; cohort_pangenome for --cohort
        self.assertIn("cohort_pangenome needs --cohort", out)
        self.assertEqual(len([l for l in out.splitlines() if " run " in l and "ugc_wgw_assembly.wdl" in l]), 2)

    def test_gpu_type_goes_to_the_plugin_not_the_inputs(self):
        tmp = Path(tempfile.mkdtemp())
        cfg = make_project(tmp, deepvariant="parabricks", gpu_type="l40s")
        proj = str(cfg.project_dir)
        run_cli(["--project", proj, "samples", "add", str(write_tsv(tmp, [{"sample_id": "S1", "hifi_reads": "a.bam"}]))])
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "standalone", "--samples", "S1", "--dry-run"])
        self.assertEqual(code, 0, err)
        self.assertIn("# env: MINIWDL__UGC_WGW__GPU_TYPE='l40s'", out)
        self.assertNotIn("gpuType", out)
        env_log = tmp / "env.txt"
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "standalone", "--samples", "S1"],
                                 env={"UGC_WGW_FAKE_ENV_LOG": str(env_log)})
        self.assertEqual(code, 0, err)
        self.assertIn("MINIWDL__UGC_WGW__GPU_TYPE='l40s'", env_log.read_text())
        db = DB(cfg.db_path)
        run = db.latest_run("sample", "S1", "singleton", VERSION)
        manifest = json.loads((run.run_path / "run_manifest.json").read_text())
        self.assertEqual(manifest["gpu_type"], "l40s")
        self.assertEqual(manifest["tools"], {"aligner": "pbmm2", "small_variant_caller": "parabricks_deepvariant", "small_variant_device": "gpu"})
        inputs_doc = json.loads((run.run_path / "inputs.json").read_text())
        self.assertFalse(any(k.endswith(".gpuType") for k in inputs_doc), inputs_doc.keys())
        submitted = [json.loads(l) for l in (cfg.logs_dir / "events.jsonl").read_text().splitlines() if '"run.submitted"' in l][0]
        self.assertEqual(submitted["detail"]["env"], {"MINIWDL__UGC_WGW__GPU_TYPE": "l40s", "MINIWDL__UGC_WGW__RESOURCE_RETRY_FACTOR": "2",
                                                      "MINIWDL__UGC_WGW__RESOURCE_RETRY_MAX": "2"})
        db.close()
        # the cpu flavour sets nothing: no environment line, no manifest type
        (tmp / "cpu").mkdir()
        (tmp / "any").mkdir()
        cfg2 = make_project(tmp / "cpu")
        self.assertEqual(engine.run_env(cfg2), {})
        # pblab's tools chosen at init (pbweave, the aligner's name until pblab 20261021, is read as pbalign): the
        # inputs, the manifest's tools block, no GPU type without a GPU flavour
        (tmp / "pb").mkdir()
        cfg4 = make_project(tmp / "pb", deepvariant="pbdv-cpu", aligner="pbweave")
        proj4 = str(cfg4.project_dir)
        run_cli(["--project", proj4, "samples", "add", str(write_tsv(tmp / "pb", [{"sample_id": "S1", "hifi_reads": "a.bam"}]))])
        code, out, err = run_cli(["--project", proj4, "submit", "--mode", "standalone", "--samples", "S1"])
        self.assertEqual(code, 0, err)
        db4 = DB(cfg4.db_path)
        run4 = db4.latest_run("sample", "S1", "singleton", VERSION)
        m4 = json.loads((run4.run_path / "run_manifest.json").read_text())
        self.assertEqual((m4["tools"], m4["gpu_type"]),
                         ({"aligner": "pbalign", "small_variant_caller": "pbdv", "small_variant_device": "cpu"}, None))
        i4 = json.loads((run4.run_path / "inputs.json").read_text())
        self.assertEqual((i4["ugc_wgw_singleton.aligner"], i4["ugc_wgw_singleton.use_pbdv"], i4["ugc_wgw_singleton.use_gpu"]), ("pbalign", True, False))
        db4.close()
        cfg3 = make_project(tmp / "any", deepvariant="parabricks", gpu_type="")
        self.assertEqual(engine.run_env(cfg3), {"MINIWDL__UGC_WGW__GPU_TYPE": ""})   # any GPU of the partition

    def test_preflight_fails_the_run_without_a_launch(self):
        tmp = Path(tempfile.mkdtemp())
        cfg = make_project(tmp)
        proj = str(cfg.project_dir)
        run_cli(["--project", proj, "samples", "add", str(write_tsv(tmp, [{"sample_id": "S1", "hifi_reads": "a.bam,b.bam"}]))])
        db = DB(cfg.db_path)
        a, b = db.get_sample("S1").hifi_reads
        good = Path(b).read_bytes()
        write_bam(Path(b), reads=300, truncated=True)
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "standalone", "--samples", "S1", "--dry-run"])
        self.assertEqual(code, 0, err)
        self.assertIn(f"# input problem: {b}: size changed since registration", out)
        self.assertNotIn("# inputs:", out)
        trace = tmp / "trace.txt"
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "standalone", "--samples", "S1"],
                                 env={"UGC_WGW_FAKE_TRACE": str(trace)})
        self.assertEqual(code, 1)
        self.assertFalse(trace.exists())   # miniwdl was never launched
        run = db.latest_run("sample", "S1", "singleton", VERSION)
        self.assertEqual((run.status, run.error_class, run.error_kind, run.attempt, run.pid), ("failed", "InputError", "input", 1, None))
        self.assertIn("1 input file problem(s) before launch", run.error_message)
        self.assertIn("size changed since registration", run.error_message)
        self.assertEqual(run.meta["slurm_job_ids"], [])
        self.assertTrue((run.run_path / "run_manifest.json").exists())
        events = [json.loads(l) for l in (cfg.logs_dir / "events.jsonl").read_text().splitlines() if '"run_id": "' + run.run_id in l]
        self.assertEqual([e["event"] for e in events], ["run.created", "run.failed"])
        code, out, _ = run_cli(["--project", proj, "status", "--failed", "--json"])
        self.assertEqual(json.loads(out)[0]["singleton"], "failed")
        # a second submit does not retry an input failure on its own
        code, out, err = run_cli(["--project", proj, "submit", "--mode", "standalone", "--samples", "S1", "--dry-run"])
        self.assertIn("blocked: sample S1 / singleton: failed (attempt 1, InputError, input)", out)
        # the data is restored (same size): retry runs it
        Path(b).write_bytes(good)
        code, out, err = run_cli(["--project", proj, "retry", "--mode", "standalone", "--stage", "singleton", "--samples", "S1"])
        self.assertEqual(code, 0, err)
        run = db.latest_run("sample", "S1", "singleton", VERSION)
        self.assertEqual((run.status, run.attempt), ("success", 2))
        events = [json.loads(l) for l in (cfg.logs_dir / "events.jsonl").read_text().splitlines() if '"run_id": "' + run.run_id in l]
        self.assertEqual([e["event"] for e in events][:3], ["run.created", "run.preflight", "run.submitted"])
        self.assertEqual(events[1]["detail"]["files"], 2)
        db.close()


if __name__ == "__main__":
    unittest.main()
