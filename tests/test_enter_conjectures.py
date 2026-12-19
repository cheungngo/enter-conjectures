import re, sys, unittest
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from enter_conjectures.pipeline_108B import (
    GOVERNANCE, bh_fdr, hedges_g, hedges_g_to_r, paired_cohens_dz, score_module_z, ols_coef_p
)

class TestEnterConjecturesV2(unittest.TestCase):
    def test_governance_locks(self):
        self.assertEqual(GOVERNANCE["framework"], "ENTER-SIS 4.0")
        self.assertEqual(GOVERNANCE["bar_increment"], 0)
        self.assertIn("bot_MISS != 0.0", GOVERNANCE["bot_miss_policy"])

    def test_bh_fdr_monotonic(self):
        q = bh_fdr([0.001, 0.01, 0.04, 0.5, np.nan])
        self.assertTrue(q[0] <= q[1] <= q[2] <= q[3])
        self.assertTrue(np.isnan(q[4]))

    def test_paired_cohens_dz_detects_shift(self):
        pre = np.array([10.0, 11.0, 12.0, 13.0, 14.0, 15.0])
        post = pre - np.array([1.2, 1.0, 1.3, 1.1, 1.2, 1.0])
        dz, se, p, n = paired_cohens_dz(post, pre)
        self.assertEqual(n, 6)
        self.assertLess(dz, -5.0)
        self.assertLess(p, 1e-4)

    def test_hedges_g_to_r_bounds(self):
        self.assertAlmostEqual(hedges_g_to_r(0.0), 0.0)
        self.assertGreater(hedges_g_to_r(2.0), 0.7)
        self.assertLess(hedges_g_to_r(-2.0), -0.7)

    def test_xenopus_laevis_homoeolog_strip(self):
        raw = ["brca1.L", "bard1.L", "rad51.L", "rad51.S", "tp53bp1.S"]
        stripped = [re.sub(r"\.[LS]$", "", s, flags=re.I).upper() for s in raw]
        self.assertEqual(stripped, ["BRCA1", "BARD1", "RAD51", "RAD51", "TP53BP1"])

    def test_leakage_free_module_z(self):
        df = pd.DataFrame({
            "tr1": [1.0, 10.0], "tr2": [2.0, 20.0], "tr3": [3.0, 30.0],
            "te1": [100.0, 1000.0],
        }, index=["G1", "G2"])
        z_fit = score_module_z(df, ["G1", "G2"], fit_cols=["tr1", "tr2", "tr3"])
        self.assertAlmostEqual(float(z_fit[["tr1", "tr2", "tr3"]].mean()), 0.0, places=6)
        self.assertGreater(float(z_fit["te1"]), 50.0)

    def test_ols_coef_p_confounder_adjustment(self):
        rng = np.random.default_rng(7)
        tp = np.array([0]*10 + [1]*10, dtype=float)
        age = np.array([0]*8 + [1]*2 + [0]*2 + [1]*8, dtype=float)
        y = 5.0 * tp + rng.normal(0, 0.1, size=20)
        X = np.column_stack([np.ones(20), age, tp])
        beta, se, p = ols_coef_p(X, y, coef_idx=1)
        self.assertGreater(p, 0.05)

if __name__ == "__main__":
    unittest.main()
