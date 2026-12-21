import hashlib
import tempfile
import unittest
from pathlib import Path

from ugc_wgw import cohorts, samples
from ugc_wgw.db import DB
from ugc_wgw.log import Events
from ugc_wgw.util import UgcError

from .helpers import make_project, write_ids, write_tsv


class CohortsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.cfg = make_project(self.tmp)
        self.db = DB(self.cfg.db_path)
        self.events = Events(self.db, self.cfg.logs_dir / "events.jsonl")
        samples.add_samples(self.db, self.events, write_tsv(self.tmp, [
            {"sample_id": s, "hifi_reads": f"{s}.bam"} for s in ("S1", "S2", "S3")]))

    def tearDown(self):
        self.db.close()

    def test_freeze_order_sha_immutable(self):
        ids = write_ids(self.tmp, ["S3", "S1", "# comment", "", "S2"])
        cohort = cohorts.freeze(self.db, self.events, "C1", ids)
        self.assertEqual(cohort.members, ["S3", "S1", "S2"])
        self.assertEqual(cohort.sample_list_sha256, hashlib.sha256(b"S3\nS1\nS2\n").hexdigest())
        with self.assertRaises(UgcError):
            cohorts.freeze(self.db, self.events, "C1", ids)
        # adding a sample later does not change membership
        samples.add_samples(self.db, self.events, write_tsv(self.tmp, [{"sample_id": "S4", "hifi_reads": "s4.bam"}], "s4.tsv"))
        self.assertEqual(self.db.get_cohort("C1").members, ["S3", "S1", "S2"])

    def test_a_list_that_is_not_there_is_an_error_not_a_traceback(self):
        from ugc_wgw import cohorts
        from ugc_wgw.util import UgcError
        with self.assertRaisesRegex(UgcError, "cannot read the list of sample IDs .*absent.txt"):
            cohorts.read_ids(Path(tempfile.mkdtemp()) / "absent.txt")

    def test_guide_example_list(self):
        example = Path(__file__).resolve().parents[2] / "docs" / "guide" / "examples" / "cohort.txt"
        self.assertEqual(cohorts.read_ids(example), ["HG002", "HG003", "HG004", "NA12878"])

    def test_freeze_warns_about_known_duplicates(self):
        from .helpers import seed_files
        cohorts.freeze(self.db, self.events, "C1", write_ids(self.tmp, ["S1", "S2", "S3"]))
        pairs = ("#sample_a\tsample_b\trelatedness\tibs0\tibs2\texpected_relatedness\texpected\nS1\tS2\t0.995\t0\t400\t-1.0\t\nS2\tS3\t0.45\t0\t300\t-1.0\t\n")
        seed_files(self.cfg, self.db, "cohort_qc", "cohort", "C1", {"qc_related_pairs": pairs, "qc_members": "sample_id\n", "qc_summary": "section\n"})
        self.assertEqual(cohorts.duplicate_warnings(self.db, ["S1", "S2", "S3"], 0.9), ["S1 and S2 look like the same individual (relatedness 0.995 in cohort_qc of C1)"])
        self.assertEqual(cohorts.duplicate_warnings(self.db, ["S1", "S3"], 0.9), [])
        self.assertEqual(len(cohorts.duplicate_warnings(self.db, ["S1", "S2", "S3"], 0.4)), 2)
        cohort = cohorts.freeze(self.db, self.events, "C2", write_ids(self.tmp, ["S2", "S1"], "c2.txt"), duplicate_threshold=0.9)
        self.assertEqual(cohort.members, ["S2", "S1"])
        warnings = [e for e in (self.cfg.logs_dir / "events.jsonl").read_text().splitlines() if '"cohort.warning"' in e]
        self.assertEqual(len(warnings), 1)
        self.assertIn("same individual", warnings[0])

    def test_unknown_and_duplicate_ids(self):
        with self.assertRaises(UgcError):
            cohorts.freeze(self.db, self.events, "C2", write_ids(self.tmp, ["S1", "NOPE"]))
        with self.assertRaises(UgcError):
            cohorts.freeze(self.db, self.events, "C3", write_ids(self.tmp, ["S1", "S1"]))
        self.assertIsNone(self.db.get_cohort("C2"))


if __name__ == "__main__":
    unittest.main()
