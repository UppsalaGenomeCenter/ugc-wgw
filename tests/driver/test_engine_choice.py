"""The project's WDL engine: miniwdl by default, ugc-wdl as an option (config.json `engine`). Both take the same
command line and write the same files, so the driver changes little: where an install keeps the engine, what
applies the resource policy, and the job's end state that ugc-wdl's error document names."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from bin.ugc_wgw import config, engine, failures, outputs
from bin.ugc_wgw.util import UgcError

from .helpers import FAKE, REPO, make_project, run_cli, write_ids, write_tsv
from .test_upgrade import REPO_VERSION, fake_install


def with_ugc_wdl(v: Path, hook: bool = True) -> Path:
    """What a bundle from 1.6.0 on adds to an installed version: the one-file engine and its configuration."""
    (v / "bin").mkdir()
    (v / "bin" / "ugc-wdl").write_text("#!/bin/sh\necho 'ugc-wdl 0.3.1 (40474c2)'\n")
    (v / "bin" / "ugc-wdl").chmod(0o755)
    hook_line = f'hook = ["/usr/bin/python3", "{v}/code/bin/ugc-wgw-task-hook"]\n' if hook else ""
    (v / "ugc-wdl.cfg").write_text(f"[scheduler]\ncontainer_backend = slurm_singularity\n[task_runtime]\n{hook_line}"
                                   f"[singularity]\nimage_cache = {v}/sif\n[slurm]\nscratch_env = SNIC_TMP\nscratch_mount = /scratch\n")
    return v


class EngineChoiceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.v = fake_install(self.tmp, REPO_VERSION)
        self.ref_map = self.v / "references" / "ugc_wgw_ref_map.GRCh38_GIABv3.tsv"

    def test_the_paths_of_an_install_by_engine(self):
        with self.assertRaisesRegex(UgcError, "incomplete for engine ugc-wdl; missing miniwdl: .*bin/ugc-wdl, cfg: .*ugc-wdl.cfg .*1.6.0"):
            config.derive_from_install(self.v, "ugc-wdl")
        with_ugc_wdl(self.v)
        paths = config.derive_from_install(self.v, "ugc-wdl")
        self.assertEqual((paths["miniwdl"], paths["cfg"], paths["venv"]), (self.v / "bin" / "ugc-wdl", self.v / "ugc-wdl.cfg", None))
        self.assertEqual(config.derive_from_install(self.v)["miniwdl"], self.v / "venv" / "bin" / "miniwdl")     # the default is unchanged
        with self.assertRaisesRegex(UgcError, "engine is 'cromwell'; it is one of miniwdl, ugc-wdl"):
            config.derive_from_install(self.v, "cromwell")

    def test_init_with_the_engine_and_what_the_manifest_will_say(self):
        with_ugc_wdl(self.v)
        proj = self.tmp / "proj"
        code, _out, err = run_cli(["init", str(proj), "--install", str(self.v), "--ref-map", str(self.ref_map), "--engine", "ugc-wdl"])
        self.assertEqual(code, 0, err)
        doc = json.loads((proj / ".ugc-wgw" / "config.json").read_text())
        self.assertEqual((doc["engine"], doc["miniwdl"], doc["miniwdl_cfg"], doc["venv_dir"]),
                         ("ugc-wdl", str(self.v / "bin" / "ugc-wdl"), str(self.v / "ugc-wdl.cfg"), None))
        cfg = config.load(proj)
        info = engine.probe(cfg)
        self.assertEqual((info["engine"], info["miniwdl"], info["miniwdl_slurm"], info["ugc_wgw_miniwdl"]),
                         ("ugc-wdl", "ugc-wdl 0.3.1 (40474c2)", "built in", "task hook"))
        # a configuration without the hook: nothing applies the policy rows, and the driver says so as it does for the plugin
        (self.v / "ugc-wdl.cfg").write_text("[task_runtime]\nhook = []\n")
        self.assertEqual(engine.probe(cfg)["ugc_wgw_miniwdl"], "unknown")
        self.assertIn("hook of the engine's configuration does not name ugc-wgw-task-hook", engine.NO_POLICY["ugc-wdl"])
        # a project of an earlier version has no `engine` key: miniwdl
        doc.pop("engine")
        (proj / ".ugc-wgw" / "config.json").write_text(json.dumps(doc))
        self.assertEqual(config.load(proj).engine, "miniwdl")
        doc["engine"] = "cromwell"
        (proj / ".ugc-wgw" / "config.json").write_text(json.dumps(doc))
        with self.assertRaisesRegex(UgcError, "engine is 'cromwell'"):
            config.load(proj)

    def test_a_change_of_engine_alone_and_back(self):
        with_ugc_wdl(self.v)
        cfg = config.init_project(self.tmp / "proj", code=self.v / "code", miniwdl=self.v / "venv" / "bin" / "miniwdl",
                                  cfg=self.v / "miniwdl.cfg", venv=self.v / "venv", ref_map=self.ref_map)
        proj = str(cfg.project_dir)
        code, _out, err = run_cli(["--project", proj, "upgrade", "--install", str(self.v), "--engine", "ugc-wdl"])
        self.assertEqual(code, 0, err)
        for line in ("engine: miniwdl -> ugc-wdl", f"miniwdl: {self.v}/venv/bin/miniwdl -> {self.v}/bin/ugc-wdl",
                     f"miniwdl_cfg: {self.v}/miniwdl.cfg -> {self.v}/ugc-wdl.cfg", f"venv_dir: {self.v}/venv -> None"):
            self.assertIn(line, err)
        cfg = config.load(Path(proj))
        self.assertEqual((cfg.engine, cfg.venv_dir), ("ugc-wdl", None))
        self.assertEqual(config.check_engine_paths(cfg) if (self.v / "code").resolve() == REPO.resolve() else cfg.engine, cfg.engine)
        # an upgrade without --engine keeps it; with miniwdl it goes back
        code, _out, err = run_cli(["--project", proj, "upgrade", "--install", str(self.v)])
        self.assertIn("nothing changed", err)
        code, _out, err = run_cli(["--project", proj, "upgrade", "--install", str(self.v), "--engine", "miniwdl"])
        self.assertEqual(code, 0, err)
        cfg = config.load(Path(proj))
        self.assertEqual((cfg.engine, cfg.miniwdl, cfg.venv_dir), ("miniwdl", self.v / "venv" / "bin" / "miniwdl", self.v / "venv"))

    def test_the_engine_configuration_is_read_with_ugc_wdls_scratch_settings(self):
        from bin.ugc_wgw import resources
        with_ugc_wdl(self.v)
        eng = resources.read_engine_cfg(self.v / "ugc-wdl.cfg")
        self.assertEqual((eng.backend, eng.scratch_env, eng.scratch_mount), ("slurm_singularity", "SNIC_TMP", "/scratch"))
        self.assertEqual(engine.task_hook(self.v / "ugc-wdl.cfg")[1], f"{self.v}/code/bin/ugc-wgw-task-hook")
        self.assertEqual(engine.task_hook(self.tmp / "absent.cfg"), [])


class ClaimsTest(unittest.TestCase):
    """Whether the engine itself keeps runs started together from computing a shared call twice."""

    def test_only_ugc_wdl_from_the_release_that_has_claims_with_them_switched_on(self):
        tmp = Path(tempfile.mkdtemp())
        v = with_ugc_wdl(fake_install(tmp, REPO_VERSION))
        cfg = config.init_project(tmp / "proj", code=v / "code", miniwdl=v / "bin" / "ugc-wdl", cfg=v / "ugc-wdl.cfg",
                                  ref_map=v / "references" / "ugc_wgw_ref_map.GRCh38_GIABv3.tsv", engine="ugc-wdl")
        new, old = {"miniwdl": "ugc-wdl 0.3.2 (ced6eb1)"}, {"miniwdl": "ugc-wdl 0.3.1 (8d5172f)"}
        self.assertEqual(engine.ugc_wdl_version(new["miniwdl"]), (0, 3, 2))
        self.assertEqual(engine.ugc_wdl_version("miniwdl v1.15.0"), ())
        self.assertFalse(engine.claims(cfg, new))                        # the configuration does not ask for them
        (v / "ugc-wdl.cfg").write_text("[call_cache]\nput = true\nget = true\nclaim = true\n")
        self.assertTrue(engine.claims(cfg, new))
        self.assertFalse(engine.claims(cfg, old))                        # 0.3.1 reads the key and ignores it
        self.assertFalse(engine.claims(cfg, {"miniwdl": "unknown"}))
        (v / "ugc-wdl.cfg").write_text("[call_cache]\nput = true\nget = false\nclaim = true\n")
        self.assertFalse(engine.claims(cfg, new))                        # nothing is looked up: nothing to wait for
        (v / "ugc-wdl.cfg").write_text("[call_cache]\nput = true\nget = true\nclaim = true\n")
        cfg.engine = "miniwdl"
        self.assertFalse(engine.claims(cfg, new))


class RunsUnderTheOtherEngineTest(unittest.TestCase):
    def test_a_project_on_ugc_wdl_runs_and_refuses_what_needs_miniwdls_library(self):
        """The same command line starts either engine (here the tests' stand-in under the other engine's name)."""
        tmp = Path(tempfile.mkdtemp())
        cfg = make_project(tmp, engine="ugc-wdl")
        proj = str(cfg.project_dir)
        for args in (["samples", "add", str(write_tsv(tmp, [{"sample_id": "S1", "sex": "FEMALE", "hifi_reads": "s1.bam"}]))],
                     ["cohort", "freeze", "C1", "--samples", str(write_ids(tmp, ["S1"]))],
                     ["submit", "--mode", "standalone", "--cohort", "C1", "--stage", "singleton"]):
            code, _out, err = run_cli(["--project", proj] + args, env={"UGC_WGW_FAKE_INFERRED_SEX": "S1=FEMALE"})
            self.assertEqual(code, 0, err)
        manifest = json.loads(next((cfg.results_dir / "samples" / "S1").glob("*/singleton/attempt-1/run_manifest.json")).read_text())
        self.assertEqual(manifest["engine"]["engine"], "ugc-wdl")
        self.assertEqual(json.loads(cfg.config_path.read_text())["miniwdl"], str(FAKE))
        code, _out, err = run_cli(["--project", proj, "stage-inputs", "--stage", "singleton", "--nested"])
        self.assertEqual(code, 1)
        self.assertIn("which engine ugc-wdl does not have", err)


class SlurmStateTest(unittest.TestCase):
    """ugc-wdl's error document names the failed job's end state; the driver takes it before it looks for evidence."""

    def doc(self, state):
        return {"error": "RunFailed", "from_dir": "/r/call-a", "cause": {"error": "CommandFailed", "exit_status": 1, "run": "call-a",
                                                                         "dir": "/r/call-a", "slurm_job": "4711", "slurm_state": state}}

    def test_classified_from_the_state(self):
        tmp = Path(tempfile.mkdtemp())
        self.assertEqual(outputs.error_info(self.doc("TIMEOUT")).slurm_state, "TIMEOUT")
        self.assertIsNone(outputs.error_info({"error": "RunFailed", "cause": {"error": "CommandFailed", "exit_status": 3}}).slurm_state)
        for state, kind, resource in (("TIMEOUT", "resource", "time"), ("OUT_OF_MEMORY", "resource", "memory"), ("DEADLINE", "resource", "time"),
                                      ("NODE_FAIL", "transient", None), ("PREEMPTED", "transient", None), ("FAILED", "tool", None)):
            (tmp / "error.json").write_text(json.dumps(self.doc(state)))
            result = engine.read_result(tmp, 1)
            self.assertEqual(result.slurm_state, state)
            c = failures.classify(result, tmp)
            self.assertEqual((c.kind, c.resource, c.evidence.get("slurm_state")), (kind, resource, state), state)


if __name__ == "__main__":
    unittest.main()
