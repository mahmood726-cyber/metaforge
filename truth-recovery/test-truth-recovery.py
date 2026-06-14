"""test-truth-recovery.py — assert the measured truth-recovery invariants.

Run:  python truth-recovery/test-truth-recovery.py
      (or: python -m unittest from the truth-recovery/ dir)

These lock in the honest findings from REPORT.md so a future engine change
that breaks them is caught. Monte-Carlo tolerances are loose (per house
rules: coverage simulations use ~0.03-0.05 slack, never tight point asserts).
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from harness import run_method  # noqa: E402
from engine import pool_inverse_variance  # noqa: E402

N = 3000
SEED = 4242


class TruthRecovery(unittest.TestCase):

    def test_dl_wald_undercovers_at_small_k(self):
        """RevMan-style DL+Wald under-covers the true mu at small k."""
        r = run_method(0.3, 0.10, 5, "none", N, SEED, "DL", knha=False)
        self.assertLess(r["coverage"], 0.92,
                        f"DL+Wald should under-cover at k=5, got {r['coverage']:.3f}")

    def test_pm_hksj_default_recovers_truth(self):
        """metaforge's shipped default (PM+HKSJ) recovers true mu near nominal."""
        r = run_method(0.3, 0.10, 5, "none", N, SEED + 1, "PM", knha=True)
        self.assertGreater(r["coverage"], 0.92,
                           f"PM+HKSJ should be near-nominal at k=5, got {r['coverage']:.3f}")
        # And it beats DL+Wald in coverage on the same config.
        d = run_method(0.3, 0.10, 5, "none", N, SEED + 1, "DL", knha=False)
        self.assertGreater(r["coverage"], d["coverage"],
                           "PM+HKSJ should out-cover DL+Wald under heterogeneity")

    def test_hksj_recovery_gain_is_material(self):
        """The HKSJ-over-Wald coverage gain at small k is >= 3 points."""
        pm = run_method(0.3, 0.05, 5, "none", N, SEED + 2, "PM", knha=True)
        dl = run_method(0.3, 0.05, 5, "none", N, SEED + 2, "DL", knha=False)
        self.assertGreaterEqual(pm["coverage"] - dl["coverage"], 0.03,
                                f"HKSJ gain too small: {pm['coverage']-dl['coverage']:.3f}")

    def test_estimators_unbiased_without_selection(self):
        """Point estimate is ~unbiased when there is no publication selection."""
        for tm, kn in (("DL", False), ("PM", True), ("REML", True)):
            r = run_method(0.3, 0.10, 10, "none", N, SEED + 3, tm, knha=kn)
            self.assertLess(abs(r["bias"]), 0.02,
                            f"{tm} bias should be ~0 w/o selection, got {r['bias']:.4f}")

    def test_strong_step_selection_collapses_coverage(self):
        """Under strong step selection, IV intervals collapse (expected)."""
        r = run_method(0.3, 0.10, 8, "step_strong", N, SEED + 4, "PM", knha=True)
        self.assertLess(r["coverage"], 0.70,
                        f"strong selection must collapse coverage, got {r['coverage']:.3f}")
        self.assertGreater(r["bias"], 0.10,
                           "strong step selection should bias mu upward")

    def test_engine_default_is_pm_hksj(self):
        """Guard: the shipped default really is PM tau^2 + Knapp-Hartung."""
        p = pool_inverse_variance([0.1, 0.3, 0.2, 0.4, 0.15],
                                  [0.04, 0.05, 0.03, 0.06, 0.05])
        self.assertEqual(p.tau2_method, "PM")
        # HKSJ on by default => wider than the plain-Wald CI on the same data.
        pw = pool_inverse_variance([0.1, 0.3, 0.2, 0.4, 0.15],
                                   [0.04, 0.05, 0.03, 0.06, 0.05],
                                   tau2_method="PM", knha=False)
        self.assertGreaterEqual((p.ci_high - p.ci_low), (pw.ci_high - pw.ci_low) - 1e-9)


if __name__ == "__main__":
    unittest.main(verbosity=2)
