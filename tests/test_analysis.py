"""Tests for the analysis stack: fits recover known coefficients,
bootstrap intervals contain the truth, degenerate inputs fail loudly,
and the optional-dependency fallbacks work.
"""

import unittest

import numpy as np

from terracell import analysis
from terracell.chamber import run_protocol
from terracell.instruments import apply_instruments


class TestFits(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sim_run = apply_instruments(run_protocol(), seed=0)

    def test_thermal_recovers_alpha(self):
        fit = analysis.fit_thermal(self.sim_run, n_boot=50, seed=0)
        self.assertTrue(fit["recovered"], fit)
        self.assertAlmostEqual(fit["tau_s"], 0.08, delta=0.02)

    def test_photoacoustic_recovers_gruneisen(self):
        fit = analysis.fit_photoacoustic(self.sim_run, n_boot=50, seed=0)
        self.assertTrue(fit["recovered"], fit)

    def test_lorentz_recovers_coupling(self):
        fit = analysis.fit_lorentz(self.sim_run, n_boot=50, seed=0)
        self.assertTrue(fit["recovered"], fit)

    def test_henry_recovers_dkh_dt(self):
        fit = analysis.fit_henry(self.sim_run, n_boot=30, seed=0)
        self.assertTrue(fit["recovered"], fit)

    def test_pneumatic_recovers_slope(self):
        fit = analysis.fit_pneumatic(self.sim_run, n_boot=50, seed=0)
        self.assertTrue(fit["recovered"], fit)

    def test_faraday_recovers_verdet(self):
        fit = analysis.fit_faraday(self.sim_run, n_boot=50, seed=0)
        self.assertTrue(fit["recovered"], fit)

    def test_medium_duality_recovers_slope(self):
        fit = analysis.fit_medium_duality(self.sim_run, n_boot=50, seed=0)
        self.assertTrue(fit["recovered"], fit)

    def test_fit_all_seven(self):
        fits = analysis.fit_all(self.sim_run, n_boot=50, n_boot_henry=30, seed=0)
        self.assertEqual(len(fits), 7)
        for fit in fits:
            self.assertTrue(fit["recovered"], fit)


class TestDegenerateFits(unittest.TestCase):
    def test_constant_temperature_raises(self):
        # Clean dark run: no optical power at all, so the thermal fit
        # has nothing to fit and must fail loudly.
        run = run_protocol(scenario="dark")
        with self.assertRaises(ValueError):
            analysis.fit_thermal(run, n_boot=10, seed=0)

    def test_flat_acoustic_regression_raises(self):
        # Clean dark run: the photoacoustic regressor is exactly zero.
        run = run_protocol(scenario="dark")
        with self.assertRaises(ValueError):
            analysis.fit_photoacoustic(run, n_boot=10, seed=0)

    def test_bootstrap_needs_points(self):
        with self.assertRaises(ValueError):
            analysis.bootstrap_ci(
                lambda x, y: float(np.mean(y)),
                np.array([1.0]), np.array([2.0]), n_boot=10)


class TestFallbacks(unittest.TestCase):
    """Optional-dependency fallbacks: stdlib fits and lagged xcorr."""

    def test_stdlib_thermal_fit(self):
        run = apply_instruments(run_protocol(), seed=0)
        old_scipy, old_fit = analysis.HAS_SCIPY, analysis._scipy_curve_fit
        try:
            analysis.HAS_SCIPY = False
            analysis._scipy_curve_fit = None
            fit = analysis.fit_thermal(run, n_boot=30, seed=0)
            self.assertIn("stdlib", fit["method"])
            self.assertTrue(fit["recovered"], fit)
        finally:
            analysis.HAS_SCIPY, analysis._scipy_curve_fit = old_scipy, old_fit

    def test_stdlib_henry_fit(self):
        run = apply_instruments(run_protocol(), seed=0)
        old_scipy, old_fit = analysis.HAS_SCIPY, analysis._scipy_curve_fit
        try:
            analysis.HAS_SCIPY = False
            analysis._scipy_curve_fit = None
            fit = analysis.fit_henry(run, n_boot=10, seed=0)
            self.assertIn("stdlib", fit["method"])
            self.assertTrue(fit["recovered"], fit)
        finally:
            analysis.HAS_SCIPY, analysis._scipy_curve_fit = old_scipy, old_fit

    def test_directionality_fallback_without_statsmodels(self):
        run = apply_instruments(run_protocol(), seed=0)
        old = analysis.HAS_STATSMODELS
        try:
            analysis.HAS_STATSMODELS = False
            results = analysis.directionality(run)
            self.assertEqual(len(results), 2)
            for r in results:
                self.assertIn("NOT a Granger test", r["method"])
        finally:
            analysis.HAS_STATSMODELS = old

    def test_directionality_with_statsmodels(self):
        run = apply_instruments(run_protocol(), seed=0)
        if not analysis.HAS_STATSMODELS:
            self.skipTest("statsmodels not installed")
        results = analysis.directionality(run)
        self.assertEqual(len(results), 2)
        for r in results:
            self.assertIn("Granger", r["method"])
            self.assertIn("best_p", r)


class TestEnergyAccounting(unittest.TestCase):
    def test_ledger_closes(self):
        run = apply_instruments(run_protocol(), seed=0)
        acc = analysis.energy_accounting(run)
        self.assertTrue(acc["closes"])
        self.assertLess(acc["relative_closure_error"], 1e-3)

    def test_accounting_rows_sum(self):
        run = apply_instruments(run_protocol(), seed=0)
        acc = analysis.energy_accounting(run)
        total = sum(v for label, v, _ in acc["rows"][1:])
        self.assertAlmostEqual(total, run["ledger"]["e_in_j"], delta=1e-3)


if __name__ == "__main__":
    unittest.main()
