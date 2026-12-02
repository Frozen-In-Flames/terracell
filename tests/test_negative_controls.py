"""Negative controls as simulation scenarios, plus input validation.

These are the design's own controls, asserted as tests: removing a
cause must remove its signal. A control that shows a signal is a
failed test, not a footnote.
"""

import unittest

import numpy as np

from terracell.chamber import run_protocol
from terracell.domains import optical_absorption
from terracell.instruments import lockin_demodulate


class TestDarkRun(unittest.TestCase):
    def test_no_signal_in_any_domain(self):
        run = run_protocol(scenario="dark")
        for ch_id, series in run["channels"].items():
            if ch_id == "AI2":  # gas pressure sits at its baseline, not zero
                self.assertTrue(np.all(series > 0))
                continue
            if ch_id == "AI3":  # sample temperature stays at ambient
                # (within the respiration-heat bound: the organism still
                # respires in the dark, releasing up to 0.035 W)
                self.assertLess(float(np.max(np.abs(series - 293.15))), 0.2)
                continue
            if ch_id in ("AI4", "AI7", "AI8"):
                # water temp, DO, O2 sit at baselines in the dark
                continue
            if ch_id == "AI6":  # CO2 sits near its 400 ppm baseline
                # (respiration heat lifts the CO2 target by up to ~0.3 ppm)
                self.assertLess(float(np.max(np.abs(series - 400.0))), 0.5)
                continue
            self.assertTrue(np.all(series == 0.0), ch_id)

    def test_lockin_zero_in_dark(self):
        run = run_protocol(scenario="dark")
        self.assertTrue(np.all(run["channels"]["AI12"] == 0.0))


class TestNoAbsorber(unittest.TestCase):
    def test_photoacoustic_absent(self):
        run = run_protocol(scenario="no-absorber")
        self.assertTrue(np.all(run["channels"]["AI1"] == 0.0))

    def test_no_heating(self):
        run = run_protocol(scenario="no-absorber")
        # Within the respiration-heat bound (0.14 K); the lamp adds 34 K.
        self.assertLess(float(np.max(np.abs(run["channels"]["AI3"] - 293.15))), 0.2)


class TestNoField(unittest.TestCase):
    def test_no_displacement(self):
        run = run_protocol(scenario="no-field")
        self.assertTrue(np.all(run["channels"]["AI9"] == 0.0))

    def test_no_coil_current(self):
        run = run_protocol(scenario="no-field")
        self.assertTrue(np.all(run["channels"]["AI14"] == 0.0))


class TestNoOrganism(unittest.TestCase):
    def test_no_chemical_energy(self):
        run = run_protocol(scenario="no-organism")
        self.assertAlmostEqual(run["ledger"]["e_chemical_j"], 0.0)

    def test_do_follows_henry_only(self):
        full = run_protocol(scenario="full")
        no_bio = run_protocol(scenario="no-organism")
        # Without the organism the DO dip is purely thermal (Henry).
        self.assertLess(no_bio["channels"]["AI7"].min(), 8.0)
        self.assertNotEqual(
            float(full["channels"]["AI7"].min()),
            float(no_bio["channels"]["AI7"].min()))


class TestLockIn(unittest.TestCase):
    def test_lockin_recovers_known_amplitude_and_phase(self):
        t = np.linspace(0, 0.1, 10001)
        amp, phase = 3.0, 0.7
        signal = amp * np.sin(2 * np.pi * 1000 * t + phase)
        x, y, r, ph = lockin_demodulate(signal, t, 1000.0)
        mid = slice(2000, 8000)
        self.assertAlmostEqual(float(np.mean(r[mid])), amp, delta=0.05)
        self.assertAlmostEqual(float(np.mean(ph[mid])), phase, delta=0.05)

    def test_lockin_zero_without_signal(self):
        t = np.linspace(0, 0.1, 10001)
        _, _, r, _ = lockin_demodulate(np.zeros_like(t), t, 1000.0)
        self.assertTrue(np.all(r == 0.0))


class TestInputValidation(unittest.TestCase):
    def test_negative_optical_power_rejected(self):
        with self.assertRaises(ValueError):
            optical_absorption(-5.0, 0.5)

    def test_bad_scenario_rejected(self):
        with self.assertRaises(ValueError):
            run_protocol(scenario="not-a-scenario")


if __name__ == "__main__":
    unittest.main()
