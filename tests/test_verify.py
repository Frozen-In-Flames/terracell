"""Tests for the verification protocol and the control scenarios."""

import unittest

from terracell.chamber import run_protocol
from terracell.instruments import apply_instruments
from terracell.verify import run_all_controls, run_control, verify_run


class TestVerification(unittest.TestCase):
    def test_full_run_passes(self):
        run = apply_instruments(run_protocol(), seed=0)
        verdict = verify_run(run)
        for step in verdict["steps"]:
            self.assertTrue(step["passed"], step)
        self.assertEqual(verdict["verdict"], "PASS")

    def test_dark_run_fails_verification(self):
        run = apply_instruments(run_protocol(scenario="dark"), seed=0)
        verdict = verify_run(run)
        self.assertEqual(verdict["verdict"], "FAIL")

    def test_phase_coherence_positive(self):
        run = apply_instruments(run_protocol(), seed=0)
        verdict = verify_run(run)
        self.assertGreater(verdict["phase_coherence_gamma"], 0.5)


class TestControls(unittest.TestCase):
    def test_dark_control(self):
        c = run_control("dark")
        self.assertTrue(c["passed"], c)

    def test_no_absorber_control(self):
        c = run_control("no-absorber")
        self.assertTrue(c["passed"], c)

    def test_no_field_control(self):
        c = run_control("no-field")
        self.assertTrue(c["passed"], c)

    def test_no_organism_control(self):
        c = run_control("no-organism")
        self.assertTrue(c["passed"], c)

    def test_all_controls(self):
        controls = run_all_controls()
        self.assertEqual(len(controls), 4)
        for c in controls:
            self.assertTrue(c["passed"], c)

    def test_unknown_control_rejected(self):
        with self.assertRaises(Exception):
            run_control("explode")


if __name__ == "__main__":
    unittest.main()
