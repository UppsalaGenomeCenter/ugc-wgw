"""bin/ugc-wgw-task-hook: the resource policy as a task hook of ugc-wdl. The program is run as ugc-wdl runs it
(one JSON object on standard input, the answer on standard output), with the interpreter of the tests and, when
there is one, with the system's (which has no miniwdl, as on a cluster)."""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HOOK = Path(__file__).resolve().parents[2] / "bin" / "ugc-wgw-task-hook"
GIB = 1024 ** 3


def hook_input(runtime, *, task="align", cfg=None, limits=None, attempt=1, previous=None, run_dir="/runs/x"):
    return {"hook": "task", "version": 1, "task": task, "call": f"call-{task}-0", "call_path": f"call-{task}-0", "run_dir": run_dir,
            "attempt": attempt, "previous": previous,
            "runtime": runtime, "limits": limits or {"cpu": None, "mem_bytes": None}, "config": cfg or {}}


def run_hook(doc, python=sys.executable):
    p = subprocess.run([python, str(HOOK)], input=doc if isinstance(doc, str) else json.dumps(doc), capture_output=True, text=True, check=False)
    return p.returncode, (json.loads(p.stdout) if p.stdout.strip() else {}), p.stderr


class TaskHookTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.policy = self.tmp / "resources.tsv"
        self.policy.write_text("task\tcpu\tmemory\ttime\tpartition\tconstraint\nalign\t16\t64G\t12:00:00\tlong\t-\n")
        self.cfg = {"ugc_wgw": {"resources": str(self.policy)}, "slurm": {"extra_args": ""}, "task_runtime": {"memory_max": str(256 * GIB)}}

    def test_a_policy_row_changes_the_request_and_is_logged_as_the_plugin_logs_it(self):
        code, out, err = run_hook(hook_input({"docker": "x", "cpu": 8, "memory_reservation": 16 * GIB}, cfg=self.cfg))
        self.assertEqual(code, 0, err)
        self.assertEqual(out["runtime"], {"cpu": 16, "memory_reservation": 64 * GIB, "time_minutes": 720, "slurm_partition": "long"})
        (rec,) = out["log"]
        self.assertEqual((rec["level"], rec["message"]), ("notice", "ugc-wgw resource policy applied"))
        self.assertEqual(rec["fields"]["changes"]["cpu"], [8, 16])            # what wdllog.py reads: changes.cpu[1], summary
        self.assertIn("cpu 8", rec["fields"]["summary"])
        self.assertEqual(rec["fields"]["policy"], str(self.policy))

    def test_nothing_to_change_answers_nothing(self):
        code, out, err = run_hook(hook_input({"docker": "x", "cpu": 2}, task="other", cfg=self.cfg))
        self.assertEqual((code, out), (0, {}), err)
        code, out, err = run_hook(hook_input({"docker": "x", "cpu": 2}))            # no configuration at all
        self.assertEqual((code, out), (0, {}), err)

    def test_gpu_type_from_the_configuration_and_an_empty_type_taken_away(self):
        cfg = dict(self.cfg, ugc_wgw={"resources": "", "gpu_type": "a100"})
        code, out, err = run_hook(hook_input({"cpu": 4, "gpuCount": 2, "gpuType": ""}, task="deepvariant", cfg=cfg))
        self.assertEqual(code, 0, err)
        self.assertEqual(out["runtime"], {"gpuType": "a100"})
        self.assertEqual([(r["message"], r["fields"]["gres"], r["fields"]["gpu_type_from"]) for r in out["log"]], [("ugc-wgw gpu request", "gpu:a100:2", "config")])
        # no type configured: upstream's empty type must not reach the scheduler as gpu::2
        code, out, err = run_hook(hook_input({"cpu": 4, "gpuCount": 2, "gpuType": ""}, task="deepvariant", cfg={}))
        self.assertEqual(out["runtime"], {"gpuType": None})
        self.assertEqual(out["log"][0]["fields"]["gres"], "gpu:2")
        # a row's partition goes to the GPU partition too
        self.policy.write_text("task\tcpu\tmemory\ttime\tpartition\tconstraint\ndeepvariant\t-\t-\t-\tgpu-long\t-\n")
        code, out, err = run_hook(hook_input({"cpu": 4, "gpuCount": 1, "gpuType": "v100"}, task="deepvariant", cfg=self.cfg))
        self.assertEqual(out["runtime"], {"slurm_partition": "gpu-long", "slurm_partition_gpu": "gpu-long"})

    def test_the_drivers_escalation_arrives_through_the_configuration(self):
        cfg = dict(self.cfg)
        cfg["ugc_wgw"] = dict(cfg["ugc_wgw"], escalations=json.dumps({"align": {"time_factor": 2, "memory_min": 400 * GIB}}))
        code, out, err = run_hook(hook_input({"cpu": 8, "memory_reservation": 16 * GIB, "time_minutes": 60}, cfg=cfg))
        self.assertEqual(code, 0, err)
        # the row first (64G, 12 h), then the escalation on top: twice the time, and the learned memory up to the site's cap
        self.assertEqual(out["runtime"]["time_minutes"], 1440)
        self.assertEqual(out["runtime"]["memory_reservation"], 256 * GIB)
        self.assertEqual([r["message"] for r in out["log"]], ["ugc-wgw resource policy applied", "ugc-wgw resource escalation applied"])
        self.assertEqual(out["log"][1]["fields"]["changes"]["time_minutes"], [720, 1440])

    def test_a_policy_that_cannot_be_read_fails_the_task_with_its_line(self):
        self.policy.write_text("task\tcpu\tmemory\ttime\tpartition\tconstraint\nalign\tmany\t-\t-\t-\t-\n")
        code, out, err = run_hook(hook_input({"cpu": 8}, cfg=self.cfg))
        self.assertEqual(code, 1)
        self.assertIn("ugc-wgw resource policy:", err)
        self.assertIn(f"{self.policy}:2", err)

    def test_input_that_is_not_a_task_hooks(self):
        self.assertEqual(run_hook("not json")[0], 2)
        code, _out, err = run_hook({"hook": "other"})
        self.assertEqual(code, 2)
        self.assertIn("not a task hook's input", err)

    # ---- before a retry (ugc-wdl's hook_retries): the plugin's rules for a task killed inside its run ----

    TIMEOUT = {"error": "CommandFailed", "exit_status": 1, "slurm_job": "4711", "slurm_state": "TIMEOUT", "timed_out": True, "out_of_memory": False}

    def retry(self, runtime, previous, *, attempt=2, cfg=None, task="align"):
        return run_hook(hook_input(runtime, task=task, cfg=self.cfg if cfg is None else cfg, attempt=attempt, previous=previous,
                                   run_dir=str(self.tmp)))

    def test_a_time_kill_is_retried_with_more_until_the_maximum(self):
        # the row is not applied again before a retry: the values are what the first attempt ran with
        code, out, err = self.retry({"cpu": 16, "time_minutes": 720, "memory_reservation": 64 * GIB}, self.TIMEOUT)
        self.assertEqual(code, 0, err)
        self.assertEqual(out["runtime"], {"time_minutes": 1440})
        self.assertNotIn("retry", out)
        (rec,) = out["log"]
        self.assertEqual((rec["level"], rec["message"]), ("notice", "ugc-wgw resource escalation applied"))
        f = rec["fields"]   # what wdllog.py reads of an escalation made inside a run
        self.assertEqual((f["in_run"], f["resource"], f["run_factor"], f["n"], f["max"], f["job"]), (True, "time", 2.0, 1, 2, "4711"))
        self.assertEqual(f["changes"], {"time_minutes": [720, 1440]})
        self.assertEqual(json.loads((self.tmp / "ugc-wgw-hook.json").read_text()), {"steps": {"time": 1}})
        # the second kill: the last escalation; the third: none is left, and the task is not submitted again
        code, out, err = self.retry({"cpu": 16, "time_minutes": 1440}, self.TIMEOUT, attempt=3)
        self.assertEqual(out["runtime"], {"time_minutes": 2880})
        self.assertEqual(out["log"][0]["fields"]["run_factor"], 4.0)
        code, out, err = self.retry({"cpu": 16, "time_minutes": 2880}, self.TIMEOUT, attempt=4)
        self.assertEqual(code, 0, err)
        self.assertEqual((out["retry"], out["reason"]), (False, "escalation exhausted (2 of 2)"))
        self.assertNotIn("runtime", out)
        (rec,) = out["log"]
        self.assertEqual((rec["level"], rec["message"], rec["fields"]["code"]), ("warning", "ugc-wgw resource kill not resubmitted", "exhausted"))

    def test_the_drivers_escalations_count_and_its_factor_is_used(self):
        cfg = dict(self.cfg)
        cfg["ugc_wgw"] = dict(cfg["ugc_wgw"], escalations=json.dumps({"align": {"time_factor": 3}}), resource_retry_factor="3", resource_retry_max="2")
        code, out, err = self.retry({"time_minutes": 300}, self.TIMEOUT, cfg=cfg)
        self.assertEqual(out["runtime"], {"time_minutes": 900})            # the project's factor, and the second escalation of two
        self.assertEqual(out["log"][0]["fields"]["n"], 2)
        code, out, err = self.retry({"time_minutes": 900}, self.TIMEOUT, cfg=cfg, attempt=3)
        self.assertEqual(out["retry"], False)

    def test_a_memory_kill_and_the_sites_cap(self):
        oom = {"error": "CommandFailed", "exit_status": 1, "slurm_job": "9", "slurm_state": "OUT_OF_MEMORY", "timed_out": False, "out_of_memory": True}
        code, out, err = self.retry({"memory_reservation": 100 * GIB, "memory_limit": 100 * GIB}, oom)
        self.assertEqual(out["runtime"], {"memory_reservation": 200 * GIB, "memory_limit": 200 * GIB})
        code, out, err = self.retry({"memory_reservation": 200 * GIB}, oom, attempt=3)
        self.assertEqual(out["runtime"], {"memory_reservation": 256 * GIB})       # [task_runtime] memory_max
        (self.tmp / "ugc-wgw-hook.json").unlink()
        code, out, err = self.retry({"memory_reservation": 256 * GIB}, oom)
        self.assertEqual(out["retry"], False)
        self.assertEqual(out["log"][0]["fields"]["code"], "capped")
        # a kill the engine does not name: the exit status of a container out of memory, and Parabricks' clean exit
        code, out, err = self.retry({"memory_reservation": GIB}, {"error": "CommandFailed", "exit_status": 137, "timed_out": False, "out_of_memory": False})
        self.assertEqual(out["runtime"], {"memory_reservation": 2 * GIB})
        (self.tmp / "ugc-wgw-hook.json").unlink()
        stderr = self.tmp / "stderr.txt"
        stderr.write_text("pbrun: cudaErrorMemoryAllocation: out of memory\n")
        code, out, err = self.retry({"memory_reservation": GIB}, {"error": "CommandFailed", "exit_status": 255, "stderr_file": str(stderr)})
        self.assertEqual(out["runtime"], {"memory_reservation": 2 * GIB})
        self.assertIn("cudaErrorMemoryAllocation", out["log"][0]["fields"]["evidence"])

    def test_a_request_sbatch_refused_is_not_offered_again_and_another_failure_changes_nothing(self):
        (self.tmp / "slurm_singularity.log.txt").write_text("sbatch: error: Batch job submission failed: Requested time limit is invalid (missing or exceeds some limit)\n")
        code, out, err = self.retry({"time_minutes": 99999}, {"error": "CommandFailed", "exit_status": 1})
        self.assertEqual(code, 0, err)
        self.assertEqual(out["retry"], False)
        self.assertIn("sbatch refused the request", out["reason"])
        self.assertEqual(out["log"][0]["fields"]["code"], "refused")
        (self.tmp / "slurm_singularity.log.txt").unlink()
        # a command that failed for its own reasons is retried as it was
        code, out, err = self.retry({"cpu": 4, "time_minutes": 60}, {"error": "CommandFailed", "exit_status": 3, "slurm_job": "5", "slurm_state": "FAILED"})
        self.assertEqual((code, out), (0, {}), err)
        self.assertFalse((self.tmp / "ugc-wgw-hook.json").exists())

    @unittest.skipUnless(os.access("/usr/bin/python3", os.X_OK), "no system python3")
    def test_with_the_systems_python_which_has_no_miniwdl(self):
        code, out, err = run_hook(hook_input({"docker": "x", "cpu": 8, "memory_reservation": 16 * GIB}, cfg=self.cfg), python="/usr/bin/python3")
        self.assertEqual(code, 0, err)
        self.assertEqual(out["runtime"]["cpu"], 16)
        self.assertEqual(out["log"][0]["fields"]["changes"]["cpu"], [8, 16])


if __name__ == "__main__":
    unittest.main()
