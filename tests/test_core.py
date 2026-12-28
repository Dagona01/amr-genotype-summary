import os
import tempfile
import unittest

from amr_genotype_summary.core import filter_hits, prevalence, summarise, wilson, write_outputs

HITS = [
    {"sample": "S1", "gene": "mecA", "class": "beta-lactam", "identity": "100", "coverage": "100"},
    {"sample": "S1", "gene": "ermC", "class": "macrolide", "identity": "99", "coverage": "100"},
    {"sample": "S1", "gene": "aac(6')-aph(2'')", "class": "aminoglycoside", "identity": "98", "coverage": "100"},
    {"sample": "S2", "gene": "blaZ", "class": "beta-lactam", "identity": "97", "coverage": "100"},
    {"sample": "S2", "gene": "tet(K)", "class": "tetracycline", "identity": "85", "coverage": "100"},  # below identity cut-off
    {"sample": "S4", "gene": "blaZ", "class": "beta-lactam", "identity": "96", "coverage": "50"},     # below coverage cut-off
]


class TestSummary(unittest.TestCase):
    def setUp(self):
        self.hits = filter_hits(HITS, "identity", "coverage", 90.0, 60.0)
        self.res = summarise(self.hits, samples=["S1", "S2", "S3", "S4"])

    def test_filtering_removes_weak_hits(self):
        self.assertEqual(len(self.hits), 4)

    def test_mdr_proxy_and_mec(self):
        p = self.res["per_sample"]
        self.assertTrue(p["S1"]["mdr_proxy"])
        self.assertTrue(p["S1"]["mrsa_gene"])
        self.assertFalse(p["S2"]["mdr_proxy"])
        self.assertEqual(p["S3"]["n_genes"], 0)  # isolate with no hits is kept
        self.assertEqual(p["S4"]["n_genes"], 0)

    def test_prevalence_counts(self):
        rows = prevalence(self.res)
        mdr = [r for r in rows if r["name"] == "mdr_proxy_3plus_classes"][0]
        self.assertEqual((mdr["n"], mdr["count"]), (4, 1))
        bl = [r for r in rows if r["type"] == "class" and r["name"] == "beta-lactam"][0]
        self.assertEqual(bl["count"], 2)

    def test_group_prevalence(self):
        rows = prevalence(self.res, {"S1": "A", "S2": "A", "S3": "B", "S4": "B"})
        a = [r for r in rows if r["group"] == "A" and r["name"] == "mecA_present"][0]
        self.assertEqual((a["n"], a["count"]), (2, 1))

    def test_wilson_interval(self):
        lo, hi = wilson(2, 4)
        self.assertAlmostEqual(lo, 0.150, places=2)
        self.assertAlmostEqual(hi, 0.850, places=2)
        self.assertTrue(all(x != x for x in wilson(0, 0)))  # NaN for empty group

    def test_outputs_written(self):
        with tempfile.TemporaryDirectory() as d:
            write_outputs(self.res, prevalence(self.res), d)
            for f in ("presence_matrix.csv", "sample_summary.csv", "prevalence.csv"):
                self.assertTrue(os.path.exists(os.path.join(d, f)))


if __name__ == "__main__":
    unittest.main()
