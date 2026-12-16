"""The look of the pages (page_style, the section and side-list helpers, the table helper, the page script)."""
import json
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from ugc_wgw import page_style, report, summary, summary_cohort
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
        self.assertIn('class="theme-switch top"', page)
        self.assertNotIn("color-mix", page)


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
