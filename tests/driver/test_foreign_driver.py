"""A driver of another installed version, called by its path, on a project that stays on its own version: the
commands that start no run work (summary, report, export, samples check), the others are refused as before."""
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from ugc_wgw.db import DB, SCHEMA_VERSION

from .helpers import VERSION, make_project, run_cli, write_ids, write_tsv


class ForeignDriverTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.cfg = make_project(self.tmp)
        self.proj = str(self.cfg.project_dir)
        for args in (["samples", "add", str(write_tsv(self.tmp, [{"sample_id": s, "hifi_reads": f"{s.lower()}.bam"} for s in ("S1", "S2")]))],
                     ["cohort", "freeze", "C1", "--samples", str(write_ids(self.tmp, ["S1", "S2"]))],
                     ["submit", "--mode", "standalone", "--cohort", "C1", "--stage", "singleton"]):
            code, _, err = run_cli(["--project", self.proj] + args)
            self.assertEqual(code, 0, err)
        self.newer = self.tmp / "newer"
        self.newer.mkdir()
        (self.newer / "VERSION").write_text("9.9.9\n")

    def as_newer(self):
        return mock.patch("ugc_wgw.config.driver_code_dir", return_value=self.newer)

    def test_pages_from_a_newer_driver_and_the_project_stays(self):
        before = self.cfg.config_path.read_text()
        with self.as_newer():
            code, out, err = run_cli(["--project", self.proj, "summary", "--cohort", "C1", "--mode", "standalone", "--out-dir", str(self.tmp / "pages")])
            self.assertEqual(code, 0, err)
            self.assertIn(f"this driver is ugc-wgw 9.9.9; the project runs {VERSION} and stays there", err)
            digest = json.loads((self.tmp / "pages" / "S1.summary.json").read_text())
            self.assertEqual({r["ugc_wgw_version"] for r in digest["runs"].values()}, {VERSION})
            self.assertTrue((self.tmp / "pages" / "C1.summary.html").exists())
            for args in (["samples", "check", "--stored"], ["report", "--out", str(self.tmp / "report.html")]):
                code, _, err = run_cli(["--project", self.proj] + args)
                self.assertEqual(code, 0, (args, err))
            # everything that starts or plans a run is the project's own driver's
            for args in (["submit", "--mode", "standalone", "--cohort", "C1", "--dry-run"], ["status"], ["samples", "add", str(self.tmp / "samples.tsv")]):
                code, _, err = run_cli(["--project", self.proj] + args)
                self.assertNotEqual(code, 0, args)
                self.assertIn(f"this driver is ugc-wgw 9.9.9 ({self.newer}) but the project's code_dir is version {VERSION}", err)
        self.assertEqual(self.cfg.config_path.read_text(), before)
        code, _, err = run_cli(["--project", self.proj, "submit", "--mode", "standalone", "--cohort", "C1", "--dry-run"])   # its own driver still does
        self.assertEqual(code, 0, err)

    def test_not_when_the_database_would_be_migrated(self):
        """Opening an older database migrates it, and the project's own driver refuses a newer one: a driver whose
        schema is another leaves the project alone."""
        self.assertEqual(DB.stored_schema(self.cfg.db_path), SCHEMA_VERSION)
        self.assertIsNone(DB.stored_schema(self.tmp / "absent.sqlite"))
        with mock.patch("ugc_wgw.cli.SCHEMA_VERSION", SCHEMA_VERSION + 1), self.as_newer():
            code, _, err = run_cli(["--project", self.proj, "summary", "--cohort", "C1", "--mode", "standalone", "--out-dir", str(self.tmp / "pages")])
        self.assertNotEqual(code, 0)
        self.assertIn(f"whose database is schema {SCHEMA_VERSION} (this driver's is {SCHEMA_VERSION + 1})", err)
        self.assertIn("upgrade --install", err)
        self.assertFalse((self.tmp / "pages").exists())
        conn = sqlite3.connect(str(self.cfg.db_path))
        self.assertEqual(conn.execute("SELECT MAX(version) FROM schema_version").fetchone()[0], SCHEMA_VERSION)
        conn.close()


if __name__ == "__main__":
    unittest.main()
