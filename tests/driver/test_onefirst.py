"""One run first (onefirst.py): the steps every sample of a stage shares go into the call cache once."""
import json
import tempfile
import unittest
from pathlib import Path

from ugc_wgw import onefirst
from ugc_wgw.db import DB
from ugc_wgw.stages import MODES, STAGES, declared_calls, wdl_path

from .helpers import REPO, VERSION, make_project, run_cli, write_ids, write_tsv


class PassedTest(unittest.TestCase):
    def test_the_finish_line_of_the_top_level_workflow(self):
        """miniwdl logs `finish` for a call at the top-level workflow when the call has returned, which is after its
        result was stored; a task's own `done` comes just before the store, and a nested call's lines do not count."""
        log = Path(tempfile.mkdtemp()) / "workflow.log.json"
        top = "wdl.w:ugc_wgw_upstream"
        lines = [{"message": "ready", "job": "call-process_trgt_catalog", "source": top},
                 {"message": "done", "source": top + ".w:call-process_trgt_catalog"},
                 {"message": "finish", "job": "call-process_trgt_catalog", "source": top + ".w:call-upstream"}]
        log.write_text("".join(json.dumps(l) + "\n" for l in lines) + "not json\n")
        self.assertFalse(onefirst.passed(log, "ugc_wgw_upstream", ("process_trgt_catalog",)))
        with open(log, "a") as fh:
            fh.write(json.dumps({"message": "finish", "job": "call-process_trgt_catalog", "source": top}) + "\n")
        self.assertTrue(onefirst.passed(log, "ugc_wgw_upstream", ("process_trgt_catalog",)))
        self.assertFalse(onefirst.passed(log, "ugc_wgw_upstream", ("process_trgt_catalog", "another")))
        self.assertFalse(onefirst.passed(log.parent / "absent", "ugc_wgw_upstream", ("process_trgt_catalog",)))
        self.assertTrue(onefirst.passed(log.parent / "absent", "ugc_wgw_upstream", ()))

    def test_the_named_calls_exist(self):
        """A shared call is a top-level call of its stage's entrypoint; only per-sample stages have them."""
        named = {s: spec.shared_calls for s, spec in STAGES.items() if spec.shared_calls}
        self.assertEqual(named, {"singleton": ("process_trgt_catalog",), "upstream": ("process_trgt_catalog",),
                                 "downstream": ("filter_trgt_catalog",)})
        for stage, calls in named.items():
            self.assertEqual(STAGES[stage].subject_type, "sample")
            self.assertLessEqual(set(calls), set(declared_calls(wdl_path(REPO, stage))), stage)
        self.assertIn("singleton", MODES["standalone"])


class OneFirstTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.cfg = make_project(self.tmp)
        self.proj = str(self.cfg.project_dir)
        code, _, err = run_cli(["--project", self.proj, "samples", "add", str(write_tsv(self.tmp, [
            {"sample_id": s, "hifi_reads": f"{s.lower()}.bam"} for s in ("S1", "S2", "S3")]))])
        self.assertEqual(code, 0, err)
        code, _, err = run_cli(["--project", self.proj, "cohort", "freeze", "C1", "--samples", str(write_ids(self.tmp, ["S1", "S2", "S3"]))])
        self.assertEqual(code, 0, err)
        self.trace = self.tmp / "trace.txt"

    def submit(self, **env: str) -> tuple[int, str]:
        code, _, err = run_cli(["--project", self.proj, "submit", "--mode", "standalone", "--cohort", "C1", "--stage", "singleton",
                                "--max-inflight", "3"], env={"UGC_WGW_FAKE_TRACE": str(self.trace), **env})
        return code, err

    def times(self) -> tuple[dict[str, float], dict[str, float]]:
        lines = [l.split() for l in self.trace.read_text().splitlines()]
        return ({l[1]: float(l[2]) for l in lines if l[0] == "start"}, {l[1]: float(l[2]) for l in lines if l[0] == "end"})

    def events(self) -> list[dict]:
        return [json.loads(l) for l in (self.cfg.logs_dir / "events.jsonl").read_text().splitlines()]

    def test_the_others_start_when_the_first_has_passed_the_shared_step(self):
        code, err = self.submit(UGC_WGW_FAKE_SHARED_AFTER="0.6", UGC_WGW_FAKE_SLEEP="0.8")
        self.assertEqual(code, 0, err)
        start, end = self.times()
        first = min(start, key=start.get)
        others = sorted(set(start) - {first})
        self.assertEqual(len(others), 2)
        for s in others:
            self.assertGreaterEqual(start[s] - start[first], 0.55, (s, start))   # held while the first computed the shared step
            self.assertLess(start[s], end[first], (s, start, end))               # and started before the first run ended
        names = [e["event"] for e in self.events() if e["event"].startswith("submit.one_first")]
        self.assertEqual(names, ["submit.one_first", "submit.one_first_passed"])
        held = next(e for e in self.events() if e["event"] == "submit.one_first")["detail"]
        self.assertEqual((held["stage"], held["subject"], held["calls"], held["waiting"]), ("singleton", first, ["process_trgt_catalog"], 2))
        db = DB(self.cfg.db_path)
        self.assertEqual({db.latest_run("sample", s, "singleton", VERSION).status for s in start}, {"success"})

    def test_an_engine_that_claims_shared_calls_needs_no_run_to_go_first(self):
        """ugc-wdl with [call_cache] claim sees to the shared step itself: all runs start together, none is held."""
        from unittest import mock
        with mock.patch("bin.ugc_wgw.engine.claims", return_value=True), mock.patch("ugc_wgw.engine.claims", return_value=True):
            code, err = self.submit(UGC_WGW_FAKE_SHARED_AFTER="0.6", UGC_WGW_FAKE_SLEEP="0.8")
        self.assertEqual(code, 0, err)
        start, _end = self.times()
        self.assertLess(max(start.values()) - min(start.values()), 0.5, start)
        self.assertEqual([e["event"] for e in self.events() if e["event"].startswith("submit.one_first")], [])

    def test_a_run_that_replays_the_shared_step_holds_nobody_for_long(self):
        code, err = self.submit(UGC_WGW_FAKE_SLEEP="0.8")   # the step is logged as finished at once
        self.assertEqual(code, 0, err)
        start, end = self.times()
        first = min(start, key=start.get)
        self.assertLess(max(start.values()) - start[first], 0.5, start)
        self.assertLess(max(start.values()), end[first])

    def test_the_setting_turns_it_off(self):
        doc = json.loads(self.cfg.config_path.read_text())
        doc["one_first"] = False
        self.cfg.config_path.write_text(json.dumps(doc))
        code, err = self.submit(UGC_WGW_FAKE_SHARED_AFTER="0.6", UGC_WGW_FAKE_SLEEP="0.8")
        self.assertEqual(code, 0, err)
        start, _ = self.times()
        self.assertLess(max(start.values()) - min(start.values()), 0.4, start)
        self.assertFalse([e for e in self.events() if e["event"].startswith("submit.one_first")])

    def test_a_first_run_that_fails_hands_over_and_one_that_ends_releases(self):
        """S1 fails without having logged the step: the next sample goes first in its place; when that one has ended
        (its log never named the step either) the last one starts."""
        code, err = self.submit(UGC_WGW_FAKE_SHARED_AFTER="never", UGC_WGW_FAKE_SLEEP="0.3", UGC_WGW_FAKE_FAIL="S1")
        self.assertEqual(code, 1, err)
        db = DB(self.cfg.db_path)
        self.assertEqual([db.latest_run("sample", s, "singleton", VERSION).status for s in ("S1", "S2", "S3")][1:], ["success", "success"])
        start, end = self.times()
        order = sorted((s for s in start if s in ("S2", "S3")), key=start.get)
        self.assertGreaterEqual(start[order[0]], end["S1"] - 0.05, (start, end))
        self.assertGreaterEqual(start[order[1]], end[order[0]] - 0.05, (start, end))


if __name__ == "__main__":
    unittest.main()
