"""Unit tests for the seven domain models."""

import math
import unittest

from terracell import domains


class TestOptical(unittest.TestCase):
    def test_absorption(self):
        self.assertAlmostEqual(domains.optical_absorption(10.0, 0.85), 8.5)

    def test_absorption_rejects_negative_power(self):
        with self.assertRaises(ValueError):
            domains.optical_absorption(-1.0, 0.5)

    def test_absorption_rejects_bad_absorptivity(self):
        with self.assertRaises(ValueError):
            domains.optical_absorption(1.0, 1.5)


class TestThermal(unittest.TestCase):
    def test_steady_rise(self):
        self.assertAlmostEqual(domains.thermal_steady_rise(8.5, 0.25), 34.0)

    def test_time_constant(self):
        self.assertAlmostEqual(domains.thermal_time_constant(0.02, 0.25), 0.08)

    def test_step_response_converges(self):
        t = domains.thermal_response(1.0, 293.15, 34.0, 0.08)
        self.assertAlmostEqual(t, 293.15 + 34.0, places=3)

    def test_thermal_step_rejects_bad_dt(self):
        with self.assertRaises(ValueError):
            domains.thermal_step(293.15, 1.0, 0.0, 0.02, 0.25, 293.15)


class TestAcoustic(unittest.TestCase):
    def test_photoacoustic_scales_with_power(self):
        a = domains.photoacoustic_amplitude(0.5, 2e-4, 8.5, coupling_pa_per_w=2e4)
        b = domains.photoacoustic_amplitude(0.5, 2e-4, 4.25, coupling_pa_per_w=2e4)
        self.assertAlmostEqual(a, 2.0 * b)

    def test_photoacoustic_zero_without_power(self):
        self.assertEqual(
            domains.photoacoustic_amplitude(0.5, 2e-4, 0.0, coupling_pa_per_w=2e4), 0.0)


class TestMagnetic(unittest.TestCase):
    def test_lorentz_zero_without_field(self):
        self.assertEqual(domains.lorentz_force(1e-6, 30.0, 0.0), 0.0)

    def test_faraday(self):
        self.assertAlmostEqual(domains.faraday_rotation(5.0, 0.05, 0.01), 0.0025)


class TestGaseous(unittest.TestCase):
    def test_henry_falls_with_temperature(self):
        c_hot = domains.henry_concentration(320.0, 293.15, 8.0, -0.02)
        self.assertLess(c_hot, 8.0)

    def test_sound_speed_rises_with_temperature(self):
        self.assertGreater(
            domains.sound_speed(320.0, 293.15, 343.0, 0.6), 343.0)


class TestMechanical(unittest.TestCase):
    def test_resonant_frequency(self):
        f0 = domains.resonant_frequency(100.0, 0.001)
        self.assertAlmostEqual(f0, math.sqrt(100.0 / 0.001) / (2 * math.pi))

    def test_static_displacement(self):
        self.assertAlmostEqual(domains.static_displacement(1e-6, 100.0), 1e-8)

    def test_ideal_gas_rejects_bad_volume(self):
        with self.assertRaises(ValueError):
            domains.ideal_gas_pressure(1.0, 300.0, 0.0)


class TestBiological(unittest.TestCase):
    def test_no_organism_no_exchange(self):
        self.assertEqual(
            domains.bio_exchange_rate(1.0, 300.0, base_rate_mg_per_l_s=0.0), 0.0)

    def test_photosynthesis_positive_in_light(self):
        self.assertGreater(
            domains.bio_exchange_rate(1.0, 293.15, base_rate_mg_per_l_s=0.005), 0.0)

    def test_respiration_negative_in_dark(self):
        self.assertLess(
            domains.bio_exchange_rate(0.0, 293.15, base_rate_mg_per_l_s=0.005), 0.0)


if __name__ == "__main__":
    unittest.main()
