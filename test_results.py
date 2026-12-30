"""Offline checks for the release, data boundaries and negative cases."""

import json, re, unittest, tempfile
from fetch import ROOT, INDEX, verify
from reproduce import compare
from build_page import results
import numpy as np

evidence = json.loads((ROOT / "docs/evidence.json").read_text())


class TestRelease(unittest.TestCase):
    def test_mapping_decisions(self):
        from verify_annotations import classify

        def call(names, ids):
            return list(classify("GPL23126", "example", names, ids))

        self.assertEqual(call({"MCM2"}, {"4171"})[0][4], "1")
        self.assertEqual(call({"MCM2", "other"}, {"---"})[0][4], "0")
        self.assertEqual(call({"MCM2"}, {"---"})[0][4], "0")
        self.assertEqual(call({"other"}, {"4171"})[0][4], "0")
        self.assertEqual(call({"other"}, {"---"}), [])

    def test_claim_scope(self):
        page = (ROOT / "docs/index.html").read_text(encoding="utf8")
        intro = re.search(r'<p class="intro">(.*?)</p>', page)[1]
        self.assertIn("signed fractions", intro)
        self.assertIn("remain unresolved", intro)
        self.assertIn(intro, (ROOT / "README.md").read_text(encoding="utf8"))
        self.assertIn(f'<meta name="description" content="{intro}">', page)
        for tag in ['property="og:description"', 'name="twitter:description"']:
            summary = re.search(r'<meta ' + tag + r' content="([^"]+)"', page)[1]
            self.assertIn("−0.011 log₂ units (95% CI −0.590 to +0.568)", summary)
        abstract = page.split('<section class="abstract">', 1)[1].split("</section>", 1)[0]
        self.assertIn("+36.1% (nominal 95% CI −11.7% to +67.7%)", abstract)
        self.assertIn("77.6%", abstract)

    def test_render(self):
        html = (ROOT / "docs/index.html").read_text(encoding="utf8")
        self.assertNotIn("@@", html)
        for k in re.findall(r'href="#([^"]+)"', html):
            self.assertIn('id="' + k + '"', html)
        for field in results()[0].values():
            self.assertIn(field, html)
        for k in [
            "estimates.csv",
            "evidence.json",
            "METHODS.md",
            "README.md",
            "inputs.json",
        ]:
            self.assertIn(k, html)

    def test_change_detection(self):
        with self.assertRaises(ValueError):
            compare({"mean": 0.5}, {"mean": 0.4})
        with self.assertRaisesRegex(ValueError, "results.n"):
            compare({"n": 17}, {"n": 18})
        with tempfile.TemporaryDirectory() as directory:
            f = ROOT.__class__(directory) / "example"
            f.write_bytes(b"short")
            with self.assertRaises(ValueError):
                verify(f, {"bytes": 5, "sha256": "0" * 64})

    def test_design(self):
        from design import design

        sets = design()
        a, b = [set(x["gsm"] for x in sets[k]) for k in ("original", "extension")]
        self.assertEqual((len(a), len(b), len(a & b)), (150, 220, 99))
        self.assertEqual(a | b, set(INDEX))
        self.assertEqual(sum(x["bytes"] for x in INDEX.values()), 2260592041)

    def test_original(self):
        d = evidence["original"]
        self.assertEqual(d["contrast"], "supported")
        self.assertEqual(len(d["estimates"]), 45)
        (e,) = [
            x
            for x in d["estimates"]
            if x["cohort"] == "GSE137218" and x["dropped_gene"] == "CXCL10"
        ]
        self.assertFalse(e["numerical_gate"])
        self.assertFalse(e["baseline_gate"])
        self.assertEqual(e["bootstrap_nonpositive_denominators"], 1233)
        self.assertEqual(
            d["diagnostics"]["GSE137218"]["omitParticipant"]["notClearing"], 6
        )

    def test_pairing(self):
        from analysis import contrasts

        v = np.array([[[2.0, 4.0], [1.0, 1.0], [0.0, 3.0], [1.0, 2.0]]])
        out = contrasts(v)[0]
        np.testing.assert_allclose(out[3], [-2.0, -2.0, 0.0])
        np.testing.assert_allclose(out[4] - out[3], out[5])
        np.testing.assert_allclose(out[:, 0] - out[:, 1], out[:, 2])

    def test_follow_up(self):
        x = evidence["extension"]
        self.assertEqual(len(x["estimates"]), 54)
        (d,) = [
            r
            for r in x["estimates"]
            if r["arm"] == "difference"
            and r["module"] == "gap"
            and r["contrast"] == "change"
        ]
        self.assertAlmostEqual(d["estimate"], -0.01131453)
        self.assertLess(d["low"], 0)
        self.assertGreater(d["high"], 0)
        self.assertTrue(x["ratios_stable"])
        self.assertAlmostEqual(x["ratio_pp"]["difference"]["W"]["gap"][0], 34.86368038)
        a = x["sensitivity"]["omitGene"]["CXCL10"]
        self.assertAlmostEqual(a["p_bonferroni"], a["p_nominal"] * 6)
