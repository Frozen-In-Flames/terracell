"""CLI smoke tests: version, simulate, analyze, verify, demo."""

import json
import os
import subprocess
import sys
import tempfile
import unittest

ENV = dict(os.environ)
ENV["PYTHONPATH"] = os.pathsep.join([
    os.path.expanduser("~/.local/lib/python3.12/site-packages"),
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    ENV.get("PYTHONPATH", ""),
])


def run_cli(*args, cwd=None):
    return subprocess.run(
        [sys.executable, "-m", "terracell.cli", *args],
        capture_output=True, text=True, env=ENV, cwd=cwd)


class TestCLI(unittest.TestCase):
    def test_version(self):
        r = run_cli("--version")
        self.assertEqual(r.returncode, 0)
        self.assertIn("1.0.0", r.stdout)

    def test_simulate_analyze_verify(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5 = os.path.join(tmp, "run.h5")
            r = run_cli("simulate", "--out", h5, "--seed", "0")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertTrue(os.path.exists(h5))
            self.assertTrue(os.path.exists(os.path.join(tmp, "run.json")))
            r = run_cli("analyze", h5, "--out", os.path.join(tmp, "a.json"),
                        "--n-boot", "20")
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            with open(os.path.join(tmp, "a.json")) as fh:
                data = json.load(fh)
            self.assertTrue(data["simulated"])
            self.assertEqual(len(data["fits"]), 7)
            r = run_cli("verify", h5, "--out", os.path.join(tmp, "v.json"))
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_demo_small_boot(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = os.path.join(tmp, "out")
            r = run_cli("demo", "--out", outdir, "--n-boot", "20", "--seed", "0")
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            for name in ("demo_run.h5", "demo_run.json", "analysis.json",
                         "verification.json", "report.md"):
                self.assertTrue(os.path.exists(os.path.join(outdir, name)), name)
            with open(os.path.join(outdir, "report.md")) as fh:
                report = fh.read()
            self.assertIn("SIMULATED", report)


if __name__ == "__main__":
    unittest.main()
