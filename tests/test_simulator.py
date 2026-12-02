"""Tests for the chamber simulator and the run protocol."""

import unittest

import numpy as np

from terracell.chamber import CHANNELS, run_protocol
from terracell.instruments import apply_instruments


class TestProtocol(unittest.TestCase):
    def setUp(self):
        self.run = run_protocol()

    def test_all_channels_present(self):
        self.assertEqual(set(self.run["channels"]), set(CHANNELS))

    def test_channel_lengths_match_time(self):
        n = len(self.run["time"])
        for ch_id, series in self.run["channels"].items():
            self.assertEqual(len(series), n, ch_id)

    def test_duration(self):
        self.assertAlmostEqual(self.run["time"][-1], 0.80)
        self.assertAlmostEqual(self.run["time"][1] - self.run["time"][0], 1e-4)

    def test_lamp_off_in_baseline(self):
        mask = self.run["time"] < 0.10
        self.assertTrue(np.all(self.run["channels"]["AI0"][mask] == 0.0))

    def test_temperature_rises_under_illumination(self):
        t = self.run["time"]
        temp = self.run["channels"]["AI3"]
        self.assertGreater(temp[(t >= 0.45) & (t < 0.50)].mean(), temp[t < 0.10].mean() + 20.0)

    def test_temperature_returns_toward_ambient_in_cooldown(self):
        t = self.run["time"]
        temp = self.run["channels"]["AI3"]
        self.assertLess(temp[-1], temp[(t >= 0.45) & (t < 0.50)].mean())

    def test_lockin_active_only_during_modulation(self):
        t = self.run["time"]
        r = self.run["channels"]["AI12"]
        self.assertGreater(r[(t >= 0.52) & (t < 0.58)].mean(), 1.0)
        self.assertLess(abs(r[t < 0.10]).max(), 1e-9)


class TestLedger(unittest.TestCase):
    def test_energy_ledger_closes(self):
        run = run_protocol()
        led = run["ledger"]
        rel = abs(led["closure_residual_j"]) / led["e_in_j"]
        self.assertLess(rel, 1e-3)

    def test_energy_input_positive(self):
        run = run_protocol()
        self.assertGreater(run["ledger"]["e_in_j"], 0.0)

    def test_dark_run_has_zero_energy_input(self):
        run = run_protocol(scenario="dark")
        self.assertEqual(run["ledger"]["e_in_j"], 0.0)


class TestDeterminism(unittest.TestCase):
    def test_clean_run_is_deterministic(self):
        a = run_protocol()
        b = run_protocol()
        for ch_id in a["channels"]:
            np.testing.assert_array_equal(a["channels"][ch_id], b["channels"][ch_id])

    def test_measured_run_is_deterministic_for_a_seed(self):
        a = apply_instruments(run_protocol(), seed=7)
        b = apply_instruments(run_protocol(), seed=7)
        for ch_id in a["channels"]:
            np.testing.assert_array_equal(a["channels"][ch_id], b["channels"][ch_id])

    def test_different_seeds_differ(self):
        a = apply_instruments(run_protocol(), seed=1)
        b = apply_instruments(run_protocol(), seed=2)
        self.assertFalse(np.array_equal(a["channels"]["AI1"], b["channels"]["AI1"]))

    def test_unknown_scenario_rejected(self):
        with self.assertRaises(ValueError):
            run_protocol(scenario="explode")


if __name__ == "__main__":
    unittest.main()
