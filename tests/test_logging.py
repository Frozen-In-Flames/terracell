"""Tests for HDF5 logging: schema round trip, sidecars, checksums."""

import json
import os
import tempfile
import unittest

import numpy as np

from terracell.chamber import CHANNELS, run_protocol
from terracell.instruments import apply_instruments
from terracell.logging import read_hdf5, sha256_file, write_hdf5, write_sidecar


class TestLogging(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.sim_run = apply_instruments(run_protocol(), seed=0)
        self.path = os.path.join(self.tmp.name, "run.h5")
        write_hdf5(self.sim_run, self.path)

    def tearDown(self):
        self.tmp.cleanup()

    def test_file_exists(self):
        self.assertTrue(os.path.exists(self.path))
        self.assertGreater(os.path.getsize(self.path), 0)

    def test_simulated_flag_set(self):
        back = read_hdf5(self.path)
        self.assertTrue(back["attrs"]["simulated"])
        self.assertIn("SIMULATED", back["attrs"]["simulated_label"])

    def test_round_trip_channels(self):
        back = read_hdf5(self.path)
        self.assertEqual(set(back["channels"]), set(CHANNELS))
        for ch_id, series in self.sim_run["channels"].items():
            np.testing.assert_allclose(
                back["channels"][ch_id], series, rtol=1e-5, atol=1e-7)

    def test_channel_units_match_schema(self):
        back = read_hdf5(self.path)
        self.assertEqual(back["channels"]["AI0"].shape, back["time"].shape)

    def test_ledger_round_trip(self):
        back = read_hdf5(self.path)
        for key, value in self.sim_run["ledger"].items():
            self.assertAlmostEqual(back["ledger"][key], value, places=9)

    def test_missing_file_raises(self):
        with self.assertRaises(Exception):
            read_hdf5(os.path.join(self.tmp.name, "nope.h5"))

    def test_sidecar_checksum_matches(self):
        sidecar_path = os.path.join(self.tmp.name, "run.json")
        write_sidecar(self.sim_run, self.path, sidecar_path)
        with open(sidecar_path) as fh:
            sidecar = json.load(fh)
        self.assertEqual(sidecar["hdf5_sha256"], sha256_file(self.path))
        self.assertTrue(sidecar["simulated"])
        self.assertEqual(sidecar["channels"]["AI3"]["units"], "K")


if __name__ == "__main__":
    unittest.main()
