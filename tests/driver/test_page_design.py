"""The look of the pages (page_style, the section and side-list helpers, the table helper, the page script)."""
import json
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from ugc_wgw import page_help, page_style, report, summary, summary_cohort
from ugc_wgw import summary_parsers as sp
from ugc_wgw import summary_svg as sv
from ugc_wgw.report import Raw, _table

from .helpers import make_project, run_cli


class StyleTest(unittest.TestCase):
    def test_self_contained_and_plain_colours(self):
        """Nothing from the network, and no CSS colour function: every tint is a computed token, so an old browser
        draws the status pills as a new one does."""
        css = page_style.CSS + summary.SUMMARY_CSS
        for needle in ("http", "@import", "url(", "color-mix", "@font-face"):
            self.assertNotIn(needle, css, needle)
        self.assertNotIn("http", page_style.JS + page_style.HEAD_JS + summary.NAV_JS + summary.SECTION_JS)
        self.assertEqual(page_style.mix("#000000", "#ffffff", 0.5), "#808080")
        self.assertEqual(page_style.mix("#2f8a55", "#fffeff", 0.18), "#dae9e0")

    def test_every_token_is_defined_in_both_themes(self):
        used = set(re.findall(r"var\(--([a-z0-9-]+)\)", page_style.CSS + summary.SUMMARY_CSS))
        layout = {"font", "mono", "nav", "gutter"}
        self.assertEqual(used - layout - set(page_style.LIGHT), set())
        self.assertEqual(set(page_style.LIGHT), set(page_style.DARK))
        # light by default, dark by the system unless the reader chose light, dark by choice, light on paper
        t = page_style.TOKENS_CSS
        self.assertLess(t.index(":root{"), t.index("@media (prefers-color-scheme:dark){:root:not([data-theme=light])"))
        self.assertLess(t.index(":root[data-theme=dark]"), t.index("@media print"))

    def test_status_is_not_told_by_colour_alone(self):
        css = page_style.CSS + summary.SUMMARY_CSS
        self.assertIn(".status-fail{color:var(--on-bad);background:var(--bad)}", css)               # fail: a full pill
        self.assertIn(".status-warn{color:var(--warn-fg);background:var(--warn-bg);border-color:var(--warn)}", css)   # warn: an outlined one
        self.assertIn("a[data-status=warn]::before{background:repeating-linear-gradient(", css)    # a warn band is hatched
        self.assertIn("a[data-status=fail]::before{background:var(--bad)}", css)                    # a fail band is full
        self.assertIn("svg circle.bad{fill:var(--panel);stroke:var(--bad)", css)                    # an outlier is a ring
        self.assertIn("nav.side .dot-warn{background:var(--panel);box-shadow:inset 0 0 0 2px var(--warn)}", css)

    def test_page_head_and_switch(self):
        page = summary._page("t", summary._nav("C1 · proj", [("sec-a", "A")]), "<p>x</p>")
        head = page.split("</head>")[0]
        self.assertIn("<meta name='viewport'", head)
        self.assertIn(page_style.HEAD_JS, head)                       # the theme is set before the page draws
        self.assertEqual(page.count('class="theme-switch"'), 1)
        self.assertIn('<div class="brand"><b>C1</b><span>proj</span></div>', page)
        self.assertIn("IntersectionObserver", page)


class RunReportTest(unittest.TestCase):
    def test_the_title_names_the_project(self):
        """The run report in the shared design: the project's name in the browser title (a loop over the reference
        bundles had taken the variable, and the title named the last bundle), the theme set in the head, the switch."""
        with tempfile.TemporaryDirectory() as tmp:
            cfg = make_project(Path(tmp))
            out = Path(tmp) / "report.html"
            code, _out, err = run_cli(["--project", str(cfg.project_dir), "report", "--out", str(out)])
            self.assertEqual(code, 0, err)
            page = out.read_text()
        self.assertIn(f"<title>{cfg.project_dir.name} run report</title>", page)
        self.assertIn(page_style.HEAD_JS, page.split("</head>")[0])
        self.assertIn('class="theme-switch"', page)
        self.assertNotIn("color-mix", page)
        # the summary pages' layout: a side list of the sections, "Needs attention" first, provenance last
        self.assertIn('<nav class="side"><div class="brand"><b>run report</b>', page)
        ids = re.findall(r'<section id="(sec-[a-z]+)"', page)
        self.assertEqual((ids[0], ids[1], ids[-1], len(ids)), ("sec-attention", "sec-overview", "sec-provenance", 15))
        self.assertEqual(re.findall(r'<a href="#(sec-[a-z]+)"', page.split("</nav>")[0]), ids)
        self.assertIn("<p>No runs yet.</p>", page)
        self.assertNotIn("cohort pages", page)
        self.assertEqual(subprocess.run(["python3", "-c", "import html.parser,sys; html.parser.HTMLParser().feed(sys.stdin.read())"],
                                        input=page, text=True).returncode, 0)

    def test_needs_attention_and_the_links_to_the_cohort_pages(self):
        """What an operator looks at first: who failed and was not run again with success, task tries that failed
        and were run again inside their run, runs that got through at a later attempt. And the report beside the
        summary pages links to the cohort page, which links back."""
        tmp = Path(tempfile.mkdtemp())
        cfg = make_project(tmp)
        proj = str(cfg.project_dir)
        from .helpers import write_ids, write_tsv
        for args in (["samples", "add", str(write_tsv(tmp, [{"sample_id": s, "sex": "FEMALE", "hifi_reads": f"{s.lower()}.bam"} for s in ("S1", "S2", "S3")]))],
                     ["cohort", "freeze", "C1", "--samples", str(write_ids(tmp, ["S1", "S2", "S3"]))]):
            self.assertEqual(run_cli(["--project", proj] + args)[0], 0)
        env = {"UGC_WGW_FAKE_TASK_LOG": "1", "UGC_WGW_FAKE_INFERRED_SEX": "S1=FEMALE,S2=FEMALE,S3=FEMALE"}
        code, _o, _e = run_cli(["--project", proj, "submit", "--mode", "standalone", "--cohort", "C1", "--stage", "singleton"], env={**env, "UGC_WGW_FAKE_FAIL": "S2,S3"})
        self.assertEqual(code, 1)
        code, _o, err = run_cli(["--project", proj, "retry", "--mode", "standalone", "--cohort", "C1", "--stage", "singleton"], env={**env, "UGC_WGW_FAKE_FAIL": "S3"})
        # one task try of S1's run failed and was run again by the engine
        log = next((cfg.results_dir / "samples" / "S1").glob("*/singleton/attempt-1/workflow.log.json"))
        lines = log.read_text().splitlines()
        setup = next(i for i, l in enumerate(lines) if '"task setup"' in l)
        first = json.loads(lines[setup])
        lines.insert(setup + 1, json.dumps({"level": "NOTICE", "message": "failed task will be retried", "source": first["source"],
                                            "timestamp": first["timestamp"] + 0.5}))
        log.write_text("\n".join(lines) + "\n")
        pages_dir = tmp / "pages"
        code, _o, err = run_cli(["--project", proj, "summary", "--cohort", "C1", "--out-dir", str(pages_dir), "--run-report"], env=env)
        self.assertEqual(code, 0, err)
        page = (pages_dir / "run-report.html").read_text()
        attention = page.split('<section id="sec-attention"')[1].split("</section>")[0]
        for needle in ("failed and not run again with success", ">1</td>", "1 singleton (", "task tries that failed and were run again inside their run",
                       "1 of ", "whose stage failed and succeeded at a later attempt", '<a href="#sec-failures">Failures</a>',
                       '<span class="status status-fail">fail</span>', '<span class="status status-warn">warn</span>', "ugc-wgw status --failed"):
            self.assertIn(needle, attention, needle)
        nav = page.split("</nav>")[0]
        for needle in ('<a href="#sec-attention" data-status="fail"', '<a href="#sec-failures" data-status="fail"', '<a href="#sec-tasks" data-status="warn"',
                       "<div class='sub'>cohort pages</div><a href=\"C1.summary.html\">C1</a>"):
            self.assertIn(needle, nav, needle)
        self.assertIn(">tries run again</th>", page)
        cohort = (pages_dir / "C1.summary.html").read_text()
        self.assertIn('<a href="run-report.html" title="how the runs went: failures, tasks run again, usage, timeline">Run report</a>', cohort.split("</nav>")[0])
        # a report written elsewhere has no cohort page beside it; a summary without the report does not link to one
        code, _o, err = run_cli(["--project", proj, "report", "--out", str(tmp / "elsewhere" / "r.html")], env=env)
        self.assertEqual(code, 0, err)
        self.assertNotIn("cohort pages", (tmp / "elsewhere" / "r.html").read_text())
        code, _o, err = run_cli(["--project", proj, "summary", "--cohort", "C1", "--out-dir", str(tmp / "pages2")], env=env)
        self.assertNotIn("run-report.html", (tmp / "pages2" / "C1.summary.html").read_text())
        self.assertFalse((tmp / "pages2" / "run-report.html").exists())
        # and the report made into the folder of pages that are already there finds them
        code, _o, err = run_cli(["--project", proj, "report", "--out", str(tmp / "pages2" / "run-report.html")], env=env)
        self.assertIn('<a href="C1.summary.html">C1</a>', (tmp / "pages2" / "run-report.html").read_text())


class SectionTest(unittest.TestCase):
    def test_section(self):
        s = summary._sec("sec-tr", "Tandem repeats (cohort_tr)", "<p>b</p>", flags=[("fail", "2 fail"), ("note", "3 outliers")])
        self.assertEqual(s, '<section id="sec-tr"><header class="sec-head"><h2>Tandem repeats <small>cohort_tr</small></h2>'
                            '<p class="sec-flags"><span class="fail">2 fail</span><span class="note">3 outliers</span></p></header>'
                            '<div class="sec-body"><p>b</p></div></section>')
        self.assertIn('<section id="sec-m" class="wide">', summary._sec("sec-m", "Members", "", wide=True))
        self.assertNotIn("sec-flags", summary._sec("sec-m", "Members (all)", ""))
        self.assertIn("<h2>Members (all)</h2>", summary._sec("sec-m", "Members (all)", ""))   # only a stage name is set small

    def test_side_list_marks(self):
        items = [("sec-overview", "Overview"), ("sec-members", "Members"), ("sec-sex", "Sex consistency"), ("sec-tr", "Tandem repeats (cohort_tr)")]
        nav = summary._nav("C1 · proj", items, marks={"sec-members": ("fail", 4, "2 fail, 2 warn"), "sec-sex": ("warn", 1, "1 sex_mismatch"),
                                                       "sec-gone": ("fail", 1, "x")})
        self.assertIn('<a href="#sec-members" class="cen" data-status="fail" title="2 fail, 2 warn">Members<span class="n">4</span></a>', nav)
        self.assertIn('<a href="#sec-sex" data-status="warn" title="1 sex_mismatch">Sex consistency<span class="n">1</span></a>', nav)
        self.assertIn('<a href="#sec-tr">Tandem repeats <small>cohort_tr</small></a>', nav)
        self.assertIn('<a href="#sec-overview">Overview</a>', nav)
        self.assertNotIn("sec-gone", nav)
        self.assertEqual(summary._nav("C1", items[:2]).count('class="cen"'), 0)     # no pinch on a list of two

    def test_flag_sections(self):
        for code, sample, cohort in (("low_depth", "sec-coverage", "sec-distributions"), ("sex_mismatch", "sec-coverage", "sec-sex"),
                                     ("asm_flagger_err", "sec-assembly", "sec-assembly"), ("related_hub", "sec-identity", "sec-identity"),
                                     ("tr_outlier_count_high", "sec-tr", "sec-tr"), ("something_new", "sec-overview", "sec-members")):
            self.assertEqual((summary.flag_section(code, False), summary.flag_section(code, True)), (sample, cohort), code)
        self.assertEqual(summary.status_notes(2, 0), [("fail", "2 fail")])
        self.assertEqual(summary.status_notes(0, 0), [])


class TableTest(unittest.TestCase):
    def test_number_columns_and_row_status(self):
        rows = [[Raw('<a href="a.html">A</a>'), "35.6", "2.0 Mb", "2026-12-16T15:42:58Z", "1.0.2", "17m 27s", "31.6 / 31.2", "FEMALE (declared)"],
                ["B", "–", "648 kb", "2026-12-16T15:42:59Z", "1.0.2", "2h 05m", "6,274,552 (99.93%)", ""]]
        t = _table(["sample", "depth", "NG50", "when", "version", "time", "pair", "sex"], rows, row_status=["fail", "pass"])
        self.assertTrue(t.startswith('<div class="wrap"><table class="sortable">') and t.endswith("</table></div>"))
        heads = re.findall(r"<th( class=\"num\")?>([^<]*)</th>", t)
        self.assertEqual([h for cls, h in heads if cls], ["depth", "NG50", "time", "pair"])
        self.assertIn('<tr data-status="fail"><td><a href="a.html">A</a></td><td class="num">35.6</td>', t)
        self.assertIn('<tr><td>B</td><td class="num">–</td>', t)          # an empty cell of a number column is aligned with it
        self.assertEqual(report._number_columns([["x", "1"], ["y", "n/a"], ["z", "2"]]), set())    # two of three is not a number column

    def test_flag_table_rows_carry_their_severity(self):
        t = summary._flags_table({"flags": [{"severity": "fail", "code": "low_depth", "message": "m", "value": 17.4, "threshold": 20.0},
                                            {"severity": "info", "code": "messages", "message": "m"}]})
        self.assertIn('<tr data-status="fail"><td><span class="status status-fail">fail</span></td><td>low_depth</td>', t)
        self.assertIn('<tr><td><span class="status status-info">info</span></td>', t)


class OutliersBySexTest(unittest.TestCase):
    def test_two_populations(self):
        """chrX depth over the autosomes: about 0.5 in XY members, about 1.0 in XX. Over all members the median lies
        in the larger group and every member of the other one is an outlier; within a sex only the odd one is."""
        values = {f"m{i}": 0.50 + 0.002 * i for i in range(7)}
        values.update({f"f{i}": 1.00 + 0.002 * i for i in range(5)})
        values["f9"] = 0.74                                       # an XX member with a chrX ratio between the two
        sex = {k: ("MALE" if k.startswith("m") else "FEMALE") for k in values}
        _med, _mad, pooled = summary_cohort._outliers(values)
        self.assertEqual(len(pooled), 6)                          # every FEMALE member
        out, groups, ref = summary_cohort._outliers_by_sex(values, sex)
        self.assertEqual(out, ["f9"])
        self.assertEqual({g: v["n"] for g, v in groups.items()}, {"FEMALE": 6, "MALE": 7})
        self.assertAlmostEqual(ref["f9"], groups["FEMALE"]["median"])
        out, groups, _ref = summary_cohort._outliers_by_sex({"a": 1.0, "b": 0.5}, {})
        self.assertEqual((out, list(groups)), ([], ["unknown"]))


class ChartTest(unittest.TestCase):
    def test_a_long_label_has_room(self):
        long = "assembly: contigs telomeric at both ends (max over haplotypes)"
        svg = sv.strip([{"label": long, "points": [("a", 1.0), ("b", 2.0), ("c", 3.0), ("d", 40.0)], "outliers": ["d"], "beyond": ["a"]}], width=700)
        x = float(re.search(r'<text x="([0-9.]+)" y="[0-9.]+" text-anchor="end">assembly', svg).group(1))
        self.assertGreater(x, len(long) * 5.5)                    # the label ends right of its own length: not cut at the left edge
        self.assertEqual(svg.count('<circle class="bad"'), 2)     # the outlier and the member past the threshold
        short = sv.strip([{"label": "depth", "points": [("a", 1.0), ("b", 2.0)]}], width=700, label_w=170)
        self.assertIn('<text x="164"', short)


class HelpTest(unittest.TestCase):
    def test_flag_words_are_the_guides(self):
        """The pages say about a flag what guide chapter 13 says, word for word: one text, kept in two places."""
        guide = {}
        for line in (Path(__file__).resolve().parents[2] / "docs" / "guide" / "13-qc-flags.md").read_text().splitlines():
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if line.startswith("| `") and len(cells) == 5:
                guide[cells[0].strip("`")] = (cells[2], cells[4])
        self.assertEqual(page_help.FLAG_HELP, guide)
        self.assertGreater(len(guide), 20)
        self.assertEqual(page_help.inline("check `het_outlier` & <b>"), "check <code>het_outlier</code> &amp; &lt;b&gt;")

    def test_every_metric_and_flag_has_words(self):
        self.assertEqual(set(page_help.METRIC_HELP), {m[0] for m in summary_cohort.MEMBER_METRICS})
        for code in summary.FLAG_SECTIONS:
            if code != "graph_gt_missing_rate":                    # a list of the cohort page, not a member's flag
                self.assertIn(code, page_help.FLAG_HELP, code)
        for code, (what, do) in page_help.FLAG_HELP.items():
            self.assertTrue(what.endswith(".") and do.endswith("."), code)


class ContextTest(unittest.TestCase):
    def cdigest(self):
        values = {f"m{i}": 20.0 + i for i in range(11)}            # 20 .. 30
        chrx = {f"m{i}": (0.5 if i % 2 else 1.0) + i / 1000 for i in range(11)}
        return {"members": [{"id": f"m{i}", "present": True, "sex_used": "MALE" if i % 2 else "FEMALE"} for i in range(11)],
                "distributions": {"depth_mean": {"values": values, "threshold": 22.0, "outliers": [], "beyond_threshold": ["m0", "m1"]},
                                  "chrx_ratio": {"values": chrx, "threshold": None, "outliers": ["m3"], "beyond_threshold": []}}}

    def test_member_context(self):
        ctx = summary_cohort.member_context(self.cdigest())
        depth = {sid: rows[0] for sid, rows in ctx.items()}
        self.assertEqual([depth[s]["pct"] for s in ("m0", "m5", "m10")], [0.0, 50.0, 100.0])
        self.assertEqual((depth["m5"]["med"], depth["m5"]["lo"], depth["m5"]["hi"], depth["m5"]["n"], depth["m5"]["of"]), (25.0, 20.0, 30.0, 11, "11 members"))
        self.assertTrue(depth["m0"]["flagged"] and not depth["m5"]["flagged"])
        self.assertEqual(depth["m5"]["help"], page_help.METRIC_HELP["depth_mean"])
        chrx = {sid: rows[1] for sid, rows in ctx.items()}
        self.assertEqual((chrx["m1"]["n"], chrx["m1"]["of"], chrx["m0"]["n"], chrx["m0"]["of"]), (5, "5 male members", 6, "6 female members"))
        self.assertEqual((chrx["m1"]["pct"], chrx["m9"]["pct"], chrx["m3"]["flagged"]), (0.0, 100.0, True))   # among its own sex
        self.assertLess(chrx["m9"]["hi"], 0.6)

    def test_context_chart(self):
        rows = summary_cohort.member_context(self.cdigest())["m0"]
        svg = sv.context(rows)
        self.assertEqual(svg.count('<path class="me bad"'), 1)       # past the depth threshold: a ring, not the diamond
        self.assertEqual(svg.count('<path class="me"'), 1)
        for needle in (">lowest</text>", "this sample: 20.0", "threshold 22.0", "5th to 95th percentile of 6 female members"):
            self.assertIn(needle, svg, needle)
        self.assertEqual([sv._ordinal(p) for p in (0, 1, 2, 3, 11, 12, 13, 21, 50.4, 99.6, None)],
                         ["lowest", "1st percentile", "2nd percentile", "3rd percentile", "11th percentile", "12th percentile", "13th percentile",
                          "21st percentile", "50th percentile", "highest", ""])

    def test_a_large_cohorts_rows_carry_every_value(self):
        ids = [f"m{i}" for i in range(200)]
        groups = [{"label": "depth", "points": [(m, float(i)) for i, m in enumerate(ids) if m != "m5"], "outliers": ["m199"]}]
        svg = sv.strip_or_band(groups, order=ids)
        row = re.search(r'<g class="row" data-lo="([^"]+)" data-hi="([^"]+)" data-x0="([^"]+)" data-w="([^"]+)" data-yc="([^"]+)" data-v="([^"]*)">', svg)
        self.assertIsNotNone(row)
        vals = row.group(6).split(",")
        self.assertEqual((len(vals), vals[0], vals[5], vals[199]), (200, "0", "", "199"))   # in the members' order, empty where there is none
        self.assertEqual(svg.count("<g "), svg.count("</g>"))
        self.assertIn('<circle class="bad" data-m="m199"', svg)
        small = sv.strip_or_band([{"label": "depth", "points": [("a", 1.0), ("b", 2.0)]}], order=["a", "b"])
        self.assertNotIn("data-v=", small)                           # a row that draws every member needs no list
        self.assertIn('data-m="a"', small)


class GenomeAndGenesTest(unittest.TestCase):
    GENES = {"chr1": [(1000, 3000, "AAA"), (2500, 6000, "BBB")], "chr2": [(0, 1000, "CCC")]}

    def test_depth_per_gene_in_the_pass_over_the_windows(self):
        lines = [b"chr1\t%d\t%d\t%s\n" % (s, s + 500, str(d).encode()) for s, d in
                 ((0, 30.0), (500, 30.0), (1000, 20.0), (1500, 4.0), (2000, 12.0), (2500, 10.0), (3000, 40.0), (5500, 9.9))]
        r = sp.aggregate_region_bed(lines, bin_bp=1000, genes=self.GENES)
        self.assertEqual(r["genes"]["AAA"], {"windows": 4, "mean": 11.5, "covered": 0.75, "min": 4.0})     # windows 1000..3000
        self.assertEqual(r["genes"]["BBB"], {"windows": 3, "mean": 19.97, "covered": 0.6667, "min": 9.9})   # 2500, 3000, 5500
        self.assertNotIn("CCC", r["genes"])                                                                  # no window on chr2
        self.assertEqual(r["chroms"]["chr1"]["bins"][:2], [30.0, 12.0])                                      # the bins as before
        self.assertNotIn("genes", sp.aggregate_region_bed(lines, bin_bp=1000))
        self.assertEqual(sp.read_genes_bed(["## header", "chr1\t5\t9\tG2", "chr1\t1\t4\tG1", "bad line"]), {"chr1": [(1, 4, "G1"), (5, 9, "G2")]})

    def test_places_of_runs_blocks_and_large_svs(self):
        roh = sp.parse_roh_out([b"# RG\t[2]Sample\n", b"RG\tS\tchr1\t100\t400100\t400000\t50\t90\n", b"RG\tS\tchr1\t900000\t900500\t500\t5\t90\n"])
        self.assertEqual((roh["n"], roh["segments"]), (2, {"chr1": [[100, 400100]]}))                        # the long one with its place
        vcf = [b"##x\n", b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
               b"chr1\t1000\ta\tA\t<DEL>\t9\tPASS\tSVTYPE=DEL;END=31000;SVLEN=30000\tGT\t0/1\n",
               b"chr1\t2000\tb\tA\t<INS>\t9\tPASS\tSVTYPE=INS;SVLEN=300\tGT\t0/1\n",
               b"chr1\t5000\tc\tA\t<DUP>\t9\tMinQUAL\tSVTYPE=DUP;END=95000;SVLEN=90000\tGT\t0/1\n",
               b"chr2\t7\td\tA\tA]chr1:5]\t9\tPASS\tSVTYPE=BND\tGT\t0/1\n"]
        svd = sp.parse_sv_vcf(vcf)
        self.assertEqual((svd["large"], svd["n_large"]), ([["chr1", 1000, 31000, "DEL"]], 1))                # PASS, 10 kb and more
        self.assertEqual(svd["_spans"], {"chr1": [(1000, 31000, "DEL"), (2000, 2001, "INS")]})               # an insertion is a point
        self.assertEqual(svd["counts"], {"DEL": 1, "INS": 1, "DUP": 1, "BND": 1})
        pb = sp.parse_phase_blocks(["source_block_index\tsample_name\tphase_block_id\tchrom\tstart\tend\tnum_variants",
                                    "0\tS\t1\tchr1\t0\t300000\t9", "1\tS\t2\tchr1\t310000\t320000\t3"])
        self.assertEqual((pb["n"], pb["segments"], pb["_blocks"]), (2, {"chr1": [[0, 300000]]}, {"chr1": [(0, 300000), (310000, 320000)]}))
        self.assertEqual(sp.read_bed_intervals(["chr1\t10\t20", "chr1\t15\t30", "chr1\t50\t60", "chrUn\t1\t2"]), {"chr1": [(10, 30), (50, 60)]})
        self.assertEqual([sp.overlap_bp([(10, 30), (50, 60)], a, b) for a, b in ((0, 100), (20, 55), (30, 50), (59, 61))], [30, 15, 0, 1])

    def test_gene_rows_and_states(self):
        depth = {"AAA": {"mean": 30.0, "covered": 1.0, "min": 22.0}, "BBB": {"mean": 8.0, "covered": 0.4, "min": 0.0}}
        rows = summary.gene_rows(self.GENES, depth, {"chr1": [(0, 2900), (2950, 9000)]}, {"chr1": [[2000, 4000]]},
                                 {"chr1": [[0, 2400, 2.0], [2400, 9000, 3.0]]}, {"chr1": [(2600, 2700, "DEL"), (2800, 2801, "INS"), (5000, 20000, "DUP")]},
                                 {"chr1": [(0, 2600)]}, {"chr1": [(0, 2000)]})
        by = {r[0]: dict(zip(summary.GENE_COLUMNS, r)) for r in rows}
        a, b, c = by["AAA"], by["BBB"], by["CCC"]
        self.assertEqual((a["depth"], a["covered"], a["phase_blocks"], a["phased"], a["roh"], a["cn"], a["svs"], a["svs_large"], a["asm_both"], a["asm_reliable"]),
                         (30.0, 1.0, 2, 0.95, 0.5, "3", "1 DEL, 1 INS", 0, 0.8, 0.5))
        # small variants in a gene are the rule: they are counted, and do not make the gene one to look at
        self.assertEqual(summary.gene_state(a), {"covered": True, "phased": True, "assembled": False, "cn": True, "sv": False})
        self.assertEqual((b["covered"], b["phase_blocks"], b["svs"], b["svs_large"], summary.gene_state(b)["covered"], summary.gene_state(b)["sv"]),
                         (0.4, 2, "1 DEL, 1 DUP, 1 INS", 1, False, True))
        # chrX of a male sample is expected at one copy
        xg = {"chrX": [(0, 1000, "XG")]}
        for male, want in ((True, ""), (False, "1")):
            row = dict(zip(summary.GENE_COLUMNS, summary.gene_rows(xg, {}, None, None, {"chrX": [[0, 5000, 1.0]]}, {}, None, None, male=male)[0]))
            self.assertEqual(row["cn"], want, male)
        self.assertEqual((c["depth"], c["phase_blocks"], c["phased"], c["cn"], c["svs"], c["svs_large"], c["asm_both"]), (None, 0, 0.0, "", "", 0, 0.0))   # a gene without a window
        self.assertEqual(summary.gene_state(c)["covered"], None)
        bare = summary.gene_rows(self.GENES, depth, None, None, {}, {}, None, None)   # a sample with reads' depth only
        row = dict(zip(summary.GENE_COLUMNS, bare[0]))
        self.assertEqual((row["phase_blocks"], row["phased"], row["roh"], row["asm_both"]), (None, None, None, None))
        block = {"list": "genes.bed", "columns": summary.GENE_COLUMNS, "rows": rows}
        page = summary._genes_html(block, 30.0)
        for needle in ("A research aid, not a clinical report: it says how well the data cover", "Genes worth a look", "all 3 genes", "<td>BBB</td>", "1 DEL, 1 DUP, 1 INS",
                       "(0.27 of the mean)", "with a structural variant of 10 kb or more",
                       "95.0% in one of 2", "both haplotypes assembled"):
            self.assertIn(needle, page, needle)

    def test_cohort_genes(self):
        def member(mean, covered, asm=None):
            rows = [["AAA", "chr1", 1000, 3000, mean, covered, 1.0, 1, 1.0, 0.0, "", "", 0, asm, asm]]
            return {"coverage": {"mean": 30.0}, "genes": {"list": "genes.bed", "columns": summary.GENE_COLUMNS, "rows": rows}}
        block = summary_cohort.cohort_genes({"m1": member(30.0, 1.0, 1.0), "m2": member(15.0, 0.5, 0.2), "m3": member(33.0, 0.99), "m4": {"coverage": {}}})
        g = block["genes"][0]
        self.assertEqual((block["members"], block["lists"], g["n"], g["covered"], g["not_covered"], g["asm_n"], g["assembled"], g["phased"], g["depth_rel_median"]),
                         (3, ["genes.bed"], 3, 2, ["m2"], 2, 1, 3, 1.0))
        page = summary_cohort._genes_html(block, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ("Genes not covered in every member", "<td>AAA</td>", "66.7%", "<a>m2</a>", "50.0%"):
            self.assertIn(needle, page, needle)
        self.assertEqual(summary_cohort.cohort_genes({"m4": {"coverage": {}}})["available"], False)

    def test_genome_picture(self):
        rows = [{"chrom": "chr1", "len": 5_000_000, "bins": [30, 31, 29, 15, 30], "bin_bp": 1_000_000, "steps": [[0, 5e6, 2]],
                 "phase": [[0, 2_000_000], [2_100_000, 4_900_000]], "roh": [[1_000_000, 1_600_000]], "sv": [[3_000_000, 3_050_000, "DEL"]], "asm": [1, 1, 0.5, 0, 1]},
                {"chrom": "chr2", "len": 2_000_000, "bins": [30, 30], "bin_bp": 1_000_000, "phase": [], "roh": [], "sv": [], "asm": [1, 1]}]
        svg = sv.karyogram(rows, baseline=30.0)
        self.assertEqual(svg.count('<rect class="lane"'), 2 * 5)                 # depth and four lanes, per chromosome
        for needle in ("chr1: 2 phase blocks of 2.0 Mb to 2.8 Mb", "chr1: 1 run of homozygosity, the longest 600 kb at 1.0 Mb", 'class="m4"', "chr1: DEL 50 kb at 3.0 Mb", 'fill-opacity="0.50"', 'class="base"'):
            self.assertIn(needle, svg, needle)
        self.assertEqual(sv._runs([1, 1, 1, 0.5, 0.52, None, 0, 1]), [(0, 3, 1.0), (3, 2, 0.5), (5, 2, 0.0), (7, 1, 1.0)])
        reads_only = sv.karyogram([{"chrom": "chr1", "len": 2_000_000, "bins": [30, 30], "bin_bp": 1_000_000, "phase": None, "roh": None, "sv": None, "asm": None}])
        self.assertEqual(reads_only.count('<rect class="lane"'), 1)             # no lane for a result the sample does not have


class BatchTest(unittest.TestCase):
    RG = [{"ID": "a/0--0", "PL": "PACBIO", "PU": "m84039_231005_222902_s1", "PM": "REVIO", "SM": "x", "LB": "lib", "CM": "R/P1-C1/5.0-25M",
           "DS": "READTYPE=CCS;BINDINGKIT=102-739-100;SEQUENCINGKIT=102-118-800;BASECALLERVERSION=5.0;FRAMERATEHZ=100.000000"},
          {"ID": "b/0--0", "PL": "PACBIO", "PU": "m84039_230928_213653_s3", "PM": "REVIO", "CM": "R/P1-C1/5.0-25M", "DS": "READTYPE=CCS;BINDINGKIT=102-739-100"},
          {"ID": "c", "PU": "odd-name"}]

    def test_sequencing_block(self):
        b = sp.sequencing_block(self.RG)
        self.assertEqual(b, {"read_groups": 3, "movies": ["m84039_231005_222902_s1", "m84039_230928_213653_s3", "odd-name"],
                             "runs": ["m84039_231005_222902", "m84039_230928_213653"], "instruments": ["m84039"], "dates": ["2023-09-28", "2023-10-05"],
                             "models": ["REVIO"], "binding_kits": ["102-739-100"], "sequencing_kits": ["102-118-800"], "basecallers": ["5.0"],
                             "chemistry": ["R/P1-C1/5.0-25M"], "run_ids": [], "cell_ids": [], "cell_kits": [],
                             "cells": [{"movie": m, "run_id": "", "cell_id": "", "cell_kit": ""} for m in b["movies"]]})   # an older header has neither
        self.assertNotIn("lib", json.dumps(b))                       # the library and sample names of the header are not kept
        self.assertEqual(sp.sequencing_block([])["movies"], [])
        page = summary._sequencing_html(b)
        for needle in ("<h3>Sequencing</h3>", "m84039 (REVIO)", "2023-09-28, 2023-10-05", "R/P1-C1/5.0-25M"):
            self.assertIn(needle, page, needle)
        self.assertEqual(summary._sequencing_html({}), "")

    def rows(self):
        out = []
        for i in range(14):
            run = f"m84039_2310{i // 3 + 1:02d}_101010"            # five runs: four of three members, one of two
            out.append({"id": f"s{i}", "present": True, "runs": [run], "movies": [f"{run}_s{i % 3 + 1}"], "run_date": f"2023-10-{i // 3 + 1:02d}",
                        "instrument": "m84039", "depth_mean": 30.0 + i % 3, "read_n50": 17000.0, "read_q_median": 33.0 + 0.2 * (i // 3) if i // 3 != 2 else 25.0,
                        "block_ng50": 500000.0})
        out.append({"id": "novcf", "present": True, "runs": [], "movies": [], "run_date": None, "instrument": ""})
        return out

    def test_cohort_batches(self):
        b = summary_cohort.cohort_batches(self.rows())
        self.assertEqual((b["available"], len(b["runs"]), b["without"], b["instruments"]), (True, 5, ["novcf"], [{"instrument": "m84039", "members": 14, "runs": 5}]))
        third = b["runs"][2]
        self.assertEqual((third["date"], third["n"], third["cells"], third["medians"]["read_q_median"], third["odd"]),
                         ("2023-10-03", 3, ["m84039_231003_101010_s1", "m84039_231003_101010_s2", "m84039_231003_101010_s3"], 25.0, ["read_q_median"]))
        self.assertEqual([r["odd"] for r in b["runs"] if r is not third], [[], [], [], []])
        self.assertEqual(b["runs"][4]["n"], 2)                      # a run of two members: listed, not counted among the runs' medians
        page = summary_cohort._batches_html(b, self.rows(), {}, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ('<button type="button" class="dl mark" data-ids="s6 s7 s8">mark</button>', 'class="flag-warn"', "median read quality (median)",
                       'data-m="s0"', "2023-10-01", "Without read groups", "loads with a median apart from the others"):
            self.assertIn(needle, page, needle)
        self.assertEqual(summary_cohort.cohort_batches([{"id": "x", "present": True, "runs": []}])["available"], False)

    def test_runs_are_cells_started_together(self):
        """A Revio starts its four cells half an hour apart, each a movie with its own time: one run, not four."""
        movies = ["m84999_261113_101058_s1", "m84999_261113_104016_s2", "m84999_261113_111143_s3", "m84999_261113_114310_s4",
                  "m84999_261114_210810_s1", "m84999_261114_232230_s4", "m84999_261115_003000_s2",     # a run across midnight
                  "m84011_261113_101500_s1", "odd-name"]
        runs = sp.sequencing_runs(movies)
        self.assertEqual({runs[m] for m in movies[:4]}, {"m84999_261113_101058"})
        self.assertEqual(len(set(runs.values())), 4)
        self.assertEqual({runs[m] for m in movies[4:7]}, {"m84999_261114_210810"})
        self.assertEqual((runs["m84011_261113_101500_s1"], runs["odd-name"]), ("m84011_261113_101500", "odd-name"))   # another instrument; not a movie
        self.assertEqual(sp.movie_start("m84999_261113_101058_s1")[0], "m84999")
        self.assertIsNone(sp.movie_start("m84999_261340_101058_s1"))                           # no such date
        rows = [{"id": "a", "present": True, "movies": movies[:4], "runs": [m[:-3] for m in movies[:4]], "instrument": "m84999", "depth_mean": 30.0},
                {"id": "b", "present": True, "movies": movies[2:7], "runs": [], "instrument": "m84999", "depth_mean": 20.0}]
        b = summary_cohort.cohort_batches(rows)
        self.assertEqual([(r["run"], r["date"], len(r["cells"]), r["members"]) for r in b["runs"]],
                         [("m84999_261113_101058", "2026-11-13", 4, ["a", "b"]), ("m84999_261114_210810", "2026-11-14", 3, ["b"])])
        self.assertEqual((rows[0]["runs"], rows[1]["runs"]), (["m84999_261113_101058"], ["m84999_261113_101058", "m84999_261114_210810"]))
        self.assertEqual(b["instruments"], [{"instrument": "m84999", "members": 2, "runs": 2}])

    def test_cells_that_are_used_again(self):
        """SMRT Link 26 writes the run and the SMRT cell's id into every read group. A cell that is used again keeps
        its id and is started again within the same instrument run, a day or more later: the loads are what the
        samples share, the run and the use are facts about a load."""
        def rg(movie, cell, run):
            return {"PU": movie, "PM": "REVIO", "CM": "R/P2-C3/5.0-25M", "LB": "pool-1", "SM": "S1",
                    "DS": f"READTYPE=CCS;BINDINGKIT=103-496-900;SEQUENCINGKIT=103-726-100;BASECALLERVERSION=5.0;SMRTCELLKIT=103-483-800;SMRTCELLID={cell};"
                          f"RUNID={run};ICSVERSION=13.5.0.286960;MOVIELENGTH=1800.0;BarcodeQuality=Score"}
        first, second = "r84999_20261113_100251", "r84999_20261127_092221"
        groups = [rg("m84999_261113_101058_s1", "EA000001", first), rg("m84999_261113_104016_s2", "EA000002", first),
                  rg("m84999_261114_210810_s1", "EA000001", first), rg("m84999_261114_215254_s2", "EA000002", first),
                  rg("m84999_261117_103915_s1", "EA000001", first),
                  rg("m84999_261127_110251_s4", "EA000009", second), rg("m84999_261128_224256_s4", "EA000009", second)]
        b = sp.sequencing_block(groups)
        self.assertEqual((b["run_ids"], b["cell_ids"], b["cell_kits"]), ([first, second], ["EA000001", "EA000002", "EA000009"], ["103-483-800"]))
        self.assertEqual(b["cells"][-1], {"movie": "m84999_261128_224256_s4", "run_id": second, "cell_id": "EA000009", "cell_kit": "103-483-800"})
        self.assertNotIn("pool-1", json.dumps(b))
        self.assertEqual(sp.cell_uses({c["movie"]: c["cell_id"] for c in b["cells"]}),
                         {"m84999_261113_101058_s1": 1, "m84999_261114_210810_s1": 2, "m84999_261117_103915_s1": 3, "m84999_261113_104016_s2": 1,
                          "m84999_261114_215254_s2": 2, "m84999_261127_110251_s4": 1, "m84999_261128_224256_s4": 2})
        rows = [{"id": "a", "present": True, "movies": b["movies"], "seq_cells": b["cells"], "instrument": "m84999", "depth_mean": 30.0},
                {"id": "b", "present": True, "movies": b["movies"][:2], "seq_cells": b["cells"][:2], "instrument": "m84999", "depth_mean": 25.0}]
        block = summary_cohort.cohort_batches(rows)
        self.assertEqual([(r["run"], r["date"], r["run_ids"], r["cell_uses"], r["members"]) for r in block["runs"]],
                         [("m84999_261113_101058", "2026-11-13", [first], [["EA000001", 1], ["EA000002", 1]], ["a", "b"]),
                          ("m84999_261114_210810", "2026-11-14", [first], [["EA000001", 2], ["EA000002", 2]], ["a"]),
                          ("m84999_261117_103915", "2026-11-17", [first], [["EA000001", 3]], ["a"]),
                          ("m84999_261127_110251", "2026-11-27", [second], [["EA000009", 1]], ["a"]),
                          ("m84999_261128_224256", "2026-11-28", [second], [["EA000009", 2]], ["a"])])   # the run began the day before
        self.assertEqual([(c["cell"], c["kit"], [(u["use"], u["date"], u["members"]) for u in c["uses"]]) for c in block["cells"]][0],
                         ("EA000001", "103-483-800", [(1, "2026-11-13", 2), (2, "2026-11-14", 1), (3, "2026-11-17", 1)]))
        self.assertEqual((rows[0]["cell_use_mean"], rows[1]["cell_use_mean"]), (round(12 / 7, 3), 1.0))
        page = summary_cohort._batches_html(block, rows, {}, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ("<h3>Loads</h3>", "<th>instrument run</th>", '<span class="nw">EA000001 (2)</span><br><span class="nw">EA000002 (2)</span>', '<div class="who">', "<h3>SMRT cells</h3>", "<th>use 3</th>",
                       "cells used more than once", '2026-11-17</span> · <span class="nw">1 member</span>', "among the movies of the members that have results"):
            self.assertIn(needle, page, needle)
        data = summary_cohort.explorer_data({"members": rows, "distributions": {}})
        self.assertEqual([(m["key"], m["v"]) for m in data["metrics"]], [("cell_use_mean", [round(12 / 7, 3), 1.0])])
        sample = summary._sequencing_html(b, block["movie_use"]) + summary._movies_html(b, block["movie_use"])
        for needle in ("SMRT cell and use (7)", "3: EA000001, EA000002, EA000009", "<td>EA000009</td>", second):
            self.assertIn(needle, sample, needle)

    def test_uses_are_counted_over_every_registered_file(self):
        """With 96 of a thousand members through, a cell's first use may hold none of them: counted among the present
        members its second use would be called the first. The project's record of every read file names its cell, so
        the count is over all of them, and the table says how many of a load's registered samples have results."""
        from ugc_wgw import bam
        from .helpers import write_bam
        tmp = Path(tempfile.mkdtemp())
        m1, m2, m3 = "m84999_261113_101058_s1", "m84999_261114_210810_s1", "m84999_261117_103915_s1"
        ds = "READTYPE=CCS;BINDINGKIT=103-496-900;SMRTCELLKIT=103-483-800;SMRTCELLID=EA000001;RUNID=r84999_20261113_100251;MOVIELENGTH=1800.0"
        info = bam.inspect(write_bam(tmp / "a.bam", movie=m2, read_group_ds=ds))
        self.assertEqual(info.cells, [{"movie": m2, "run_id": "r84999_20261113_100251", "cell_id": "EA000001", "cell_kit": "103-483-800"}])
        self.assertEqual(bam.inspect(write_bam(tmp / "b.bam", movie=m1)).cells, [{"movie": m1, "run_id": "", "cell_id": "", "cell_kit": ""}])   # an older header
        self.assertEqual(bam.BamInfo.from_dict(info.to_dict()).cells, info.cells)

        def rec(movie, cell="EA000001"):
            return {"movies": [movie], "cells": [{"movie": movie, "run_id": "r84999_20261113_100251", "cell_id": cell, "cell_kit": "103-483-800"}]}
        files = [("a", rec(m2)), ("a", rec(m3)), ("b", rec(m1)), ("c", rec(m1)), ("b", rec(m2)), ("d", {"movies": ["m84999_261113_104016_s2"]}),
                 ("e", rec("m84999_261113_104016_s2", ""))]
        registered = sp.registered_cells(files)
        self.assertEqual(registered, {m2: {"cell_id": "EA000001", "run_id": "r84999_20261113_100251", "cell_kit": "103-483-800", "samples": 2},
                                      m3: {"cell_id": "EA000001", "run_id": "r84999_20261113_100251", "cell_kit": "103-483-800", "samples": 1},
                                      m1: {"cell_id": "EA000001", "run_id": "r84999_20261113_100251", "cell_kit": "103-483-800", "samples": 2}})
        cells = [{"movie": m, "run_id": "r84999_20261113_100251", "cell_id": "EA000001", "cell_kit": "103-483-800"} for m in (m2, m3)]
        row = {"id": "a", "present": True, "movies": [m2, m3], "seq_cells": cells, "seq_inputs": [], "instrument": "m84999"}
        alone = summary_cohort.cohort_batches([dict(row)])
        self.assertEqual((alone["uses_over"], alone["movie_use"]), ("present", {m2: 1, m3: 2}))            # what 1.3.1 said
        block = summary_cohort.cohort_batches([dict(row)], registered)
        self.assertEqual((block["uses_over"], block["movie_use"]), ("registered", {m2: 2, m3: 3}))
        self.assertEqual([r["cell_uses"] for r in block["runs"]], [[["EA000001", 2]], [["EA000001", 3]]])
        self.assertEqual([(u["use"], u["movie"], u["members"], u["registered"]) for u in block["cells"][0]["uses"]], [(1, m1, 0, 2), (2, m2, 1, 2), (3, m3, 1, 1)])
        page = summary_cohort._batches_html(block, [dict(row)], {}, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ('2026-11-13</span> · <span class="nw">0 of 2 samples</span>', '<span class="nw">1 of 2 samples</span>', ">uses known</th>",
                       "over every read file registered in the project", "EA000001 (2)"):
            self.assertIn(needle, page, needle)
        self.assertNotIn("among the movies of the members that have results", page)

    def test_a_samples_reads_by_use_of_a_cell(self):
        """The project knows each sample's read files per movie (reads, bases, sampled quality): with the cells' uses
        that is the sample's share of bases by use, and over the cohort the uses compared."""
        from ugc_wgw import bam
        from .helpers import write_bam
        tmp = Path(tempfile.mkdtemp())
        info = bam.inspect(write_bam(tmp / "a.bam", reads=20, read_len=1000, movie="m84999_261113_101058_s1", rq=0.9999, pbi_reads=20))
        self.assertEqual((info.reads, info.reads_exact, info.bases, info.bases_exact, info.quality_sampled, info.read_n50), (20, True, 20000, False, 40.0, None))
        # a whole index: every read's length and quality. The file's first reads (1,000 bases each) say nothing of the rest
        whole = bam.inspect(write_bam(tmp / "w.bam", reads=6, read_len=1000, rq=0.99, pbi_lengths=[5000, 4000, 3000, 2000, 1000, 500],
                                      pbi_quality=[0.999, 0.9999, 0.999, 0.99, 0.999, 1.0]))
        self.assertEqual((whole.reads, whole.reads_exact, whole.bases, whole.bases_exact, whole.read_n50, whole.quality_median, whole.quality_sampled),
                         (6, True, 15500, True, 4000, 30.0, 20.0))
        self.assertEqual(bam.pbi_stats(tmp / "w.bam"), {"reads": 6, "bases": 15500, "n50": 4000, "quality": 30.0})
        self.assertIsNone(bam.pbi_stats(tmp / "a.bam"))                                        # its index stops after the header
        self.assertIsNone(bam.pbi_stats(write_bam(tmp / "z.bam", reads=3, pbi_lengths=[100, 0, 50])))   # an index without lengths
        self.assertIsNone(bam.pbi_stats(tmp / "absent.bam"))
        stored_whole = {"/w.bam": whole.to_dict()}
        self.assertEqual(sp.input_yields(["/w.bam"], stored_whole),
                         [{"movie": "m84000_240101_000000_s1", "reads": 6, "bases": 15500, "reads_exact": True, "bases_exact": True, "n50": 4000, "quality": 30.0}])
        self.assertIsNone(bam.inspect(write_bam(tmp / "b.bam", reads=5)).quality_sampled)       # reads without the tag
        self.assertEqual((bam.phred(1.0), round(bam.phred(0.999), 1)), (60.0, 30.0))

        def f(movie, reads, length, q, exact=True):
            return {"movies": [movie], "reads": reads, "bases": reads * length, "reads_exact": exact, "quality_sampled": q}
        m1, m2, m3, n1 = "m84999_261113_101058_s1", "m84999_261114_210810_s1", "m84999_261117_103915_s1", "m84999_261113_104016_s2"
        stored = {"/x/1.bam": f(m1, 1000, 16000, 38.0), "/x/2.bam": f(m2, 900, 15000, 37.0), "/x/3.bam": f(m3, 500, 12000, 35.0),
                  "/x/4.bam": {"movies": [m1, m2], "reads": 5, "bases": 50}, "/x/5.bam": {"movies": [n1]}}
        files = sp.input_yields(list(stored), stored)
        self.assertEqual([(x["movie"], x["reads"], x["bases"], x["quality"]) for x in files],
                         [(m1, 1000, 16000000, 38.0), (m2, 900, 13500000, 37.0), (m3, 500, 6000000, 35.0), (None, 5, 50, None)])
        self.assertNotIn("/x/", json.dumps(files))
        self.assertEqual(sp.pool_yields(files[:2]), {"reads": 1900, "bases": 29500000, "mean_read_length": 15526, "reads_exact": True, "bases_exact": False,
                                                    "n50": None, "quality": round((38.0 * 1000 + 37.0 * 900) / 1900, 2)})
        self.assertIsNone(sp.pool_yields([]))
        cells = [{"movie": m, "run_id": "r84999_20261113_100251", "cell_id": "EA000001", "cell_kit": "103-483-800"} for m in (m1, m2, m3)]
        other = {"/y/1.bam": f(m1, 1000, 16000, 38.0), "/y/2.bam": f(m2, 1000, 16000, 38.0, exact=False)}
        rows = [{"id": "a", "present": True, "movies": [m1, m2, m3], "seq_cells": cells, "seq_inputs": files, "instrument": "m84999"},
                {"id": "b", "present": True, "movies": [m1, m2], "seq_cells": cells[:2], "seq_inputs": sp.input_yields(list(other), other), "instrument": "m84999"},
                {"id": "c", "present": True, "movies": [m1], "seq_cells": cells[:1], "seq_inputs": [], "instrument": "m84999"}]
        block = summary_cohort.cohort_batches(rows)
        self.assertEqual(rows[0]["use_share"], {"1": round(16.0 / 35.5, 4), "2": round(13.5 / 35.5, 4), "3": round(6.0 / 35.5, 4)})
        self.assertEqual((rows[0]["cell_use_mean"], rows[0]["cell_use_weighted"]), (round((16.0 + 2 * 13.5 + 3 * 6.0) / 35.5, 3), True))
        self.assertEqual((rows[1]["use_share"], rows[1]["cell_use_mean"]), ({"1": 0.5, "2": 0.5}, 1.5))
        self.assertEqual((rows[2].get("use_share"), rows[2]["cell_use_mean"], rows[2].get("cell_use_weighted")), (None, 1.0, None))   # no record: by cells
        self.assertEqual([(u["use"], u["cells"], u["bases"], u["mean_read_length"], u["quality"]) for u in block["by_use"]],
                         [(1, 1, 32000000, 16000, 38.0), (2, 1, 29500000, 15526, round((37.0 * 900 + 38.0 * 1000) / 1900, 2)), (3, 1, 6000000, 12000, 35.0)])
        # within a sample and a cell: a's second use is 13.5 of 16.0 and b's 16.0 of 16.0, the median 0.92; only a has a third.
        # One of b's counts is estimated, so this cohort is compared by bases
        self.assertEqual([(u["samples"], u["bases_per_sample"], u["reads_per_sample"], u["pairs"], u["ratio_first"]) for u in block["by_use"]],
                         [(2, 16000000, 1000, None, None), (2, 14750000, 950, 2, round((13.5 / 16 + 1.0) / 2, 4)), (1, 6000000, 500, 1, 0.375)])
        self.assertEqual((block["yield_members"], block["yield_exact"], block["yield_basis"], block["yield_basis_exact"], block["yield_bases_exact"]),
                         (2, False, "bases", False, False))
        # every count exact: by reads (a's second use 900 of 1000, the third 500 of 1000), and so are the shares
        exact_rows = [dict(rows[0], id="a"), {"id": "c", "present": True, "movies": [m1], "seq_cells": cells[:1], "seq_inputs": [], "instrument": "m84999"}]
        by_reads = summary_cohort.cohort_batches(exact_rows)
        self.assertEqual((by_reads["yield_basis"], by_reads["yield_basis_exact"], [u["ratio_first"] for u in by_reads["by_use"]]), ("reads", True, [None, 0.9, 0.5]))
        self.assertEqual(exact_rows[0]["use_share"], {"1": round(1000 / 2400, 4), "2": 0.375, "3": round(500 / 2400, 4)})
        page_reads = summary_cohort._batches_html(by_reads, exact_rows, {}, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ("reads against its first use (pairs)", ">90 % (1)</td>", "The read counts are exact", "7 to 20 % long", "Gb, estimated", "· <span class=\"nw\">≈ 0.0 Gb"):
            self.assertIn(needle, page_reads, needle)
        # every file's index gave lengths and quality: by bases, exact, with the N50
        full = [dict(x, bases_exact=True, n50=n) for x, n in zip(files[:3], (17000, 16000, 13000))]
        exact_rows = [dict(rows[0], id="a", seq_inputs=full)]
        by_bases = summary_cohort.cohort_batches(exact_rows)
        self.assertEqual((by_bases["yield_basis"], by_bases["yield_basis_exact"], by_bases["yield_bases_exact"], [u["ratio_first"] for u in by_bases["by_use"]],
                          [u["n50"] for u in by_bases["by_use"]]), ("bases", True, True, [None, round(13.5 / 16, 4), 0.375], [17000, 16000, 13000]))
        page_bases = summary_cohort._batches_html(by_bases, exact_rows, {}, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ("bases against its first use (pairs)", "Every figure is exact", ">read N50</th>", ">16,000</td>", "bases a sample and cell (Gb)"):
            self.assertIn(needle, page_bases, needle)
        self.assertNotIn("estimated", page_bases.split("The uses compared")[1].split("</table>")[0])
        exact_page = summary._movies_html({"movies": [m1, m2, m3], "cells": cells, "inputs": full}, by_bases["movie_use"], {"read_count": 2400.0, "read_length_mean": 14791.7})
        for needle in (">share of bases</th>", ">read N50</th>", "all exact", "The files hold 2,400 reads and 35.5 Mb; the sample's aligned reads are 2,400 with 35.5 Mb.", "45.1 %"):
            self.assertIn(needle, exact_page, needle)
        self.assertNotIn("How far off", exact_page)
        none = summary_cohort.cohort_batches([{"id": "c", "present": True, "movies": [m1, m2], "seq_cells": cells[:2], "seq_inputs": [], "instrument": "m84999"}])
        self.assertIn("The uses cannot be compared yet", summary_cohort._batches_html(none, [], {}, lambda x: summary.Raw(f"<a>{x}</a>")))
        block = summary_cohort.cohort_batches(rows)
        self.assertEqual([r["held"]["bases"] for r in block["runs"]], [32000000, 29500000, 6000000])
        self.assertEqual([u["held"]["bases"] for u in block["cells"][0]["uses"]], [32000000, 29500000, 6000000])
        page = summary_cohort._batches_html(block, rows, {}, lambda x: summary.Raw(f"<a>{x}</a>"))
        for needle in ("<h3>The uses compared</h3>", ">bases (Gb)</th>", "bases against its first use (pairs)", ">92 % (2)</td>", ">38 % (1)</td>", "here some are estimated",
                       "· <span class=\"nw\">≈ 0.0 Gb</span>", "samples check"):
            self.assertIn(needle, page, needle)
        data = summary_cohort.explorer_data({"members": rows, "distributions": {}, "batches": block})
        self.assertEqual([(m["key"], m["label"], m["v"]) for m in data["metrics"]],
                         [("cell_use_mean", "mean use of the member's bases", [rows[0]["cell_use_mean"], 1.5, 1.0]),
                          ("use_share_1", "bases from use 1 of a SMRT cell (%)", [45.07, 50.0, None]),
                          ("use_share_2", "bases from use 2 of a SMRT cell (%)", [38.03, 50.0, None]),
                          ("use_share_3", "bases from use 3 of a SMRT cell (%)", [16.9, 0.0, None])])
        seq = {"movies": [m1, m2, m3], "cells": cells, "inputs": files, "instruments": ["m84999"], "models": ["REVIO"], "dates": ["2026-11-13"]}
        sample = summary._movies_html(seq, block["movie_use"])
        for needle in (">share of reads</th>", "41.7 %", "Share of the sample's reads by use of the cell: use 1 <b>42&nbsp;%</b>, use 2 <b>38&nbsp;%</b>, use 3 <b>21&nbsp;%</b>",
                       "<details open>", "and what the sample got from it", ">bases, estimated</th>", "exact (from each file", "16.0 Mb", ">38.0</td>"):
            self.assertIn(needle, sample, needle)
        checked = summary._movies_html(seq, block["movie_use"], {"read_count": 2500.0, "read_length_mean": 14000.0})
        self.assertIn("the files hold 2,400 reads, the sample's aligned reads are 2,500; the bases estimated for the files are 35.5 Mb, "
                      "the aligned reads have 35.0 Mb: the estimate is 101&nbsp;% of what is there.", checked)
        self.assertNotIn("How far off", sample)
        estimated = summary._movies_html({**seq, "inputs": [dict(x, reads_exact=False) for x in files[:3]]}, block["movie_use"])
        for needle in (">share of bases</th>", "45.1 %", "Share of the sample's bases by use"):
            self.assertIn(needle, estimated, needle)
        self.assertNotIn(">share of", summary._movies_html({**seq, "inputs": files[:1]}, block["movie_use"]))
        self.assertEqual(summary._sequencing_parts({}), ("", ""))   # not every movie: no shares

    def test_the_project_record_reaches_the_digest_at_every_summary(self):
        from .helpers import make_project, run_cli, write_bam, write_tsv
        tmp = Path(tempfile.mkdtemp())
        cfg = make_project(tmp)
        ds = "READTYPE=CCS;SMRTCELLKIT=103-483-800;SMRTCELLID=EA000001;RUNID=r84999_20261113_100251"
        a = write_bam(tmp / "a.bam", reads=30, read_len=2000, movie="m84999_261113_101058_s1", sample="S1", rq=0.999, pbi_reads=30, read_group_ds=ds)
        b = write_bam(tmp / "b.bam", reads=10, read_len=1000, movie="m84999_261114_210810_s1", sample="S1", rq=0.99, read_group_ds=ds)
        code, _, err = run_cli(["--project", str(cfg.project_dir), "samples", "add", str(write_tsv(tmp, [{"sample_id": "S1", "hifi_reads": f"{a},{b}"}]))])
        self.assertEqual(code, 0, err)
        from ugc_wgw.db import DB
        digest = {"sequencing": {"movies": []}}
        summary._input_yields(DB(cfg.db_path), "S1", digest)
        self.assertEqual(digest["sequencing"]["inputs"],
                         [{"movie": "m84999_261113_101058_s1", "reads": 30, "bases": 60000, "reads_exact": True, "bases_exact": False, "n50": None, "quality": 30.0},
                          {"movie": "m84999_261114_210810_s1", "reads": 10, "bases": 10000, "reads_exact": True, "bases_exact": False, "n50": None, "quality": 20.0}])
        # and the cell of every registered movie, for the count of a cell's uses over the project
        self.assertEqual(sp.registered_cells(DB(cfg.db_path).read_file_infos()),
                         {m: {"cell_id": "EA000001", "run_id": "r84999_20261113_100251", "cell_kit": "103-483-800", "samples": 1}
                          for m in ("m84999_261113_101058_s1", "m84999_261114_210810_s1")})
        untouched = {"sequencing": None}
        summary._input_yields(DB(cfg.db_path), "S1", untouched)
        self.assertEqual(untouched, {"sequencing": None})

    def test_homozygosity_is_compared_on_the_autosomes(self):
        """With one X, all of chrX is a run: a total over every chromosome is 100 to 150 Mb larger in an XY sample."""
        digest = {"small_variants": {"roh": {"total_bp": 990e6, "by_chrom": {"chr1": 60e6, "chr2": 40e6, "chrX": 153e6, "chrY": 23e6}}}}
        path = next(m[4] for m in summary_cohort.MEMBER_METRICS if m[0] == "roh_total")
        self.assertEqual(summary_cohort._dig(digest, path), 100e6)
        self.assertIsNone(summary_cohort._dig({"small_variants": {"roh": {"by_chrom": {}}}}, path))

    def test_over_time(self):
        svg = sv.over_time([("a", "2023-10-01", 30.0), ("b", "2023-10-11", 20.0), ("c", "not a date", 1.0)], title="mean depth", digits=1, unit="x", flagged=["b"])
        self.assertEqual((svg.count("<circle"), svg.count('class="bad"')), (2, 1))
        for needle in ('<g class="row" data-yc="0">', ">2023-10-01</text>", ">2023-10-11</text>", "b: 20.0x, 2023-10-11", ">mean depth</text>"):
            self.assertIn(needle, svg, needle)
        self.assertIn("No data", sv.over_time([]))


class ExplorerTest(unittest.TestCase):
    def cdigest(self):
        members = [{"id": f"m{i}", "present": True, "qc_status": "fail" if i == 0 else "pass", "sex_used": "MALE" if i % 2 else "FEMALE",
                    "instrument": "m84011" if i < 3 else "m84046", "runs": [f"m84011_25010{i}_101010"], "chemistry": "C1", "tools": "pbmm2 + deepvariant",
                    "flags": ["low_depth"] if i == 0 else []} for i in range(5)] + [{"id": "gone", "present": False}]
        return {"cohort": {"id": "C1"}, "members": members,
                "distributions": {"depth_mean": {"label": "mean depth", "digits": 1, "unit": "x", "values": {f"m{i}": 20.0 + i for i in range(5)}},
                                  "snv": {"label": "SNVs", "digits": 0, "unit": "", "values": {"m0": 3.9e6, "m1": 4.0e6, "m3": 4.1e6}},
                                  "lonely": {"label": "one value", "digits": 0, "values": {"m0": 1.0}}},
                "callsets": {"cohort_qc": {"ancestry": {"m0": "EUR", "m1": "EUR", "m2": "AFR"}}}}

    def test_explorer_data(self):
        data = summary_cohort.explorer_data(self.cdigest())
        self.assertEqual(data["ids"], ["m0", "m1", "m2", "m3", "m4"])                       # the members with results, in the cohort's order
        self.assertEqual([m["key"] for m in data["metrics"]], ["depth_mean", "snv"])         # a metric one member has is not one to plot
        self.assertEqual(data["metrics"][1]["v"], [3.9e6, 4.0e6, None, 4.1e6, None])
        by = {g["key"]: g["v"] for g in data["groups"]}
        self.assertEqual(sorted(by), ["ancestry", "flag:low_depth", "instrument", "run", "sex", "status"])   # chemistry and tools say the same of everyone
        self.assertEqual((by["ancestry"], by["flag:low_depth"][:2], by["status"][:2]), (["EUR", "EUR", "AFR", "", ""], ["flagged", "not flagged"], ["fail", "pass"]))

    def test_explorer_page(self):
        page = summary_cohort.render_explorer(self.cdigest(), project_name="proj")
        for needle in ('id="ugc-explore"', '<select name="x"', '<script type="application/json" id="ugc-data">{"ids":["m0"', 'href="C1.summary.html"',
                       "Spearman", "<noscript>", '<svg class="plot" viewBox="0 0 780 520"'):
            self.assertIn(needle, page, needle)
        script = page.split("<script>")[-1].replace("http://www.w3.org/2000/svg", "")   # the SVG namespace is a name, not an address
        for needle in ("http", "fetch(", "XMLHttpRequest", "import("):
            self.assertNotIn(needle, script, needle)                                       # the page loads nothing
        few = dict(self.cdigest(), distributions={})
        self.assertIn("nothing to plot", summary_cohort.render_explorer(few, project_name="proj"))
        self.assertNotIn("ugc-explore", summary._page("t", summary._nav("C1", [("sec-a", "A")]), "<p>x</p>").split("<script>")[-1])

    @unittest.skipUnless(shutil.which("node"), "node is not installed: the explorer's rank correlation is not run")
    def test_rank_correlation(self):
        js = summary.EXPLORE_JS
        fn = js[js.index("function ranks"):js.index("fill(sx,")]
        script = fn + ("\nconsole.log(JSON.stringify([ranks([10,20,20,5]), spearman([1,2,3,4],[10,20,30,40]), spearman([1,2,3,4],[4,3,2,1]),"
                       " spearman([1,2,3,4,5],[2,1,4,3,5]), spearman([1,2],[1,2]), spearman([1,1,1],[1,2,3])]));\n")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "rho.js"
            path.write_text(script)
            out = json.loads(subprocess.run(["node", str(path)], capture_output=True, text=True, check=True).stdout)
        self.assertEqual(out[0], [2, 3.5, 3.5, 1])                                        # ties share the mean rank
        self.assertEqual((out[1], out[2], round(out[3], 6), out[4], out[5]), (1, -1, 0.8, None, None))


class ParaphaseAbsentTest(unittest.TestCase):
    """Paraphase marks its chrY regions failed for coverage in a sample without a Y chromosome (five of 166 on a whole
    genome): that is the result, not a failure, and no reason to warn about every XX sample."""

    def para(self, sex, y_failed=True, other_failed=False):
        regions = [{"region": "smn1", "phase_region": "38:chr5:70900000-70960000", "sample_sex": sex, "failed": other_failed, "total_cn": None if other_failed else 4},
                   {"region": "BPY2", "phase_region": "38:chrY:22984263-23005465", "sample_sex": sex, "failed": y_failed, "total_cn": None if y_failed else 1},
                   {"region": "PRY", "phase_region": "38:chrY:22490397-22514637", "sample_sex": sex, "failed": y_failed, "total_cn": None if y_failed else 1}]
        return {"n_regions": 3, "n_failed": sum(1 for r in regions if r["failed"]), "n_with_cn": sum(1 for r in regions if r["total_cn"] is not None), "regions": regions}

    def flags(self, para):
        digest = {"sample": {"id": "s", "sex_sheet": "FEMALE"}, "stats": {}, "identity": {}, "targeted": {"paraphase": para}}
        return [(f["code"], f["severity"], f["message"]) for f in summary.qc_flags(digest, dict(summary.DEFAULT_THRESHOLDS))["flags"]
                if f["code"] in ("tool_status", "paraphase_coverage")]

    def test_absent_is_not_failed(self):
        self.assertEqual(sp.paraphase_failed(self.para("female")), [])
        self.assertEqual(sp.paraphase_failed(self.para("male")), ["BPY2", "PRY"])             # a Y chromosome without reads there is a failure
        self.assertEqual(sp.paraphase_failed(self.para("female", other_failed=True)), ["smn1"])
        self.assertEqual(sp.paraphase_failed({}), [])
        self.assertEqual(self.flags(self.para("female")), [])
        # a region without the coverage is information, not a warning (1.3.2): one member in ten has one at 20x
        self.assertEqual(self.flags(self.para("male")), [("paraphase_coverage", "info", "Paraphase: 2 of 3 regions failed for coverage (BPY2, PRY)")])
        self.assertEqual(self.flags(self.para("female", other_failed=True)), [("paraphase_coverage", "info", "Paraphase: 1 of 3 regions failed for coverage (smn1)")])
        digest = {"sample": {"id": "s", "sex_sheet": "FEMALE"}, "stats": {}, "identity": {}, "targeted": {"paraphase": self.para("female", other_failed=True)}}
        self.assertEqual(summary.qc_flags(digest, dict(summary.DEFAULT_THRESHOLDS))["status"], "info")
        self.assertEqual(summary.flag_section("paraphase_coverage", False), "sec-targeted")

    def test_export_rows(self):
        from ugc_wgw import export
        rows = {r["region"]: r for r in export.cn_rows({"s": {"targeted": {"paraphase": self.para("female", other_failed=True)}}})}
        self.assertEqual([(rows[k]["failed"], rows[k]["absent"], rows[k]["called"]) for k in ("smn1", "BPY2")], [(True, False, False), (False, True, False)])


class PagerTest(unittest.TestCase):
    def test_page_scripts_follow_what_the_page_holds(self):
        nav = summary._nav("S1 · proj", [("sec-a", "A")], top='<div class="pager" data-me="S1"></div>')
        page = summary._page("t", nav, "<p>x</p>", before_script='<script src="C1.summary.members.js"></script>')
        self.assertIn("UGC_MEMBERS", page.split("<script>")[-1])
        self.assertLess(page.index('<script src="C1.summary.members.js">'), page.rindex("<script>"))
        self.assertLess(page.index('class="theme-switch"'), page.index('class="pager"'))
        plain = summary._page("t", summary._nav("S1 · proj", [("sec-a", "A")]), "<p>x</p>")
        self.assertNotIn("UGC_MEMBERS", plain)
        self.assertNotIn("sel-mark')", plain.split("<script>")[-1])
        picked = summary._page("t", summary._nav("C1", [("sec-a", "A")]), '<input class="pick">')
        self.assertIn("ugc-ids", picked.split("<script>")[-1])


@unittest.skipUnless(shutil.which("node"), "node is not installed: the page script's sort key is not run")
class SortKeyTest(unittest.TestCase):
    def test_sort_key(self):
        js = page_style.JS
        fn = js[js.index("var SORT_UNIT"):js.index("document.querySelectorAll('table.sortable th')")]
        cases = [["3,971,501", 3971501], ["809,483", 809483], ["2.0 Mb", 2e6], ["648 kb", 648e3], ["99.93%", 99.93], ["31.40x", 31.4],
                 ["16,046 bp", 16046], ["6,274,552 (99.93%)", 6274552], ["17m 27s", 1047], ["2h 05m", 7500], ["16s", 16], ["40.0 GB", 40e9],
                 ["0.002", 0.002], ["-3.5", -3.5], ["2026-12-16T15:42:59Z", "2026-12-16t15:42:59z"], ["1.0.2", "1.0.2"], ["EX_0010", "ex_0010"],
                 ["FEMALE (declared)", "female (declared)"], ["–", ""], ["", ""], ["NA", ""], ["31.6 / 31.2", 31.6], ["0", 0]]
        script = (fn + "\nfunction td(text,v){return {getAttribute:function(){return v===undefined?null:v},textContent:text};}\n"
                  f"var cases={json.dumps(cases)};\n"
                  "var bad=cases.filter(function(c){return sortKey(td(c[0]))!==c[1];}).map(function(c){return c[0]+' -> '+JSON.stringify(sortKey(td(c[0])));});\n"
                  "if(sortKey(td('2.0 Mb','2032365'))!==2032365)bad.push('data-v');\n"
                  "console.log(JSON.stringify(bad));\n")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sortkey.js"
            path.write_text(script)
            out = subprocess.run(["node", str(path)], capture_output=True, text=True, check=True).stdout
        self.assertEqual(json.loads(out), [])


if __name__ == "__main__":
    unittest.main()
