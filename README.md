# TerraCell

One sealed chamber, one photon, seven physical domains.

TerraCell is a photon-through-domains simulator with instrument models,
HDF5 logging, a coupling-coefficient analysis stack, and a closed-loop
verification protocol. It implements the TerraCell chamber design of the
Aries Hilton Energy Transduction Framework (AHETF): a single photon's
energy is followed through seven physical domains, optical, thermal,
acoustic, magnetic, gaseous, mechanical, and biological, with one
unified theorem stack, one named instrument map, one HDF5 log, and one
analysis stack that fits every coupling coefficient with a bootstrap
confidence interval.

**Every output of this package is simulated.** There is no chamber yet,
no real photon measurement, and no measured efficiency claim anywhere
in this repo. See [Honest scope](#honest-scope) and
[BUILD-REPORT.md](BUILD-REPORT.md).

Live demo (recorded run plus an in-browser simulator):
https://frozen-in-flames.github.io/terracell/

## Install

```sh
pip install -r requirements.txt
pip install -e .
```

Core: Python 3.10+, numpy, h5py. Optional tiers degrade gracefully:
scipy and matplotlib for curve fitting and plots, statsmodels for
Granger causality. Without scipy the fits fall back to stdlib
least-squares implementations; without statsmodels the directionality
test falls back to lagged cross-correlation and the report says so.

## Use

```sh
# End-to-end demo: simulate the protocol, fit all seven coupling
# coefficients, run the verification protocol and the four controls.
sh demo/run_demo.sh

# Or step by step:
terracell simulate --out run.h5 --seed 0
terracell analyze run.h5 --out analysis.json
terracell verify run.h5 --out verification.json
terracell report run.h5 analysis.json verification.json --out report.md
```

Control scenarios (each has an expected zero, asserted by the tests):

```sh
terracell simulate --out dark.h5 --scenario dark
terracell simulate --out noabs.h5 --scenario no-absorber
terracell simulate --out nofield.h5 --scenario no-field
terracell simulate --out norg.h5 --scenario no-organism
```

## What is in the package

| Module | Contents |
| --- | --- |
| `terracell/chamber.py` | Chamber model (2 cubic metre TerraCell, gas mixture, zones, thermal jacket, respiration module) and the run protocol: baseline, ramp, steady illumination, 1 kHz modulation, magnetic sweep, cooldown |
| `terracell/domains.py` | The seven domain models with their governing equations and stated, adjustable parameters |
| `terracell/instruments.py` | Instrument models for each named instrument and sensor, with sampling rates and noise floors; lock-in demodulator |
| `terracell/logging.py` | HDF5 writer and reader in the design's schema (per-channel groups, timestamps, metadata attributes, JSON sidecars, SHA256 checksums) |
| `terracell/analysis.py` | The seven transformation fits, bootstrap confidence intervals, Granger causality (statsmodels, lagged cross-correlation fallback), energy accounting |
| `terracell/verify.py` | The closed-loop verification protocol (seven steps, energy bookkeeping, phase coherence index, per-domain efficiencies on simulated data) and the four control scenarios |
| `terracell/cli.py` | `terracell simulate`, `analyze`, `verify`, `demo`, `report` |
| `docs/instrument-map.md` | Canonical instrument map, calibration steps, error budget, bench protocol for a real build |

The demo run (seed 0) recovers all seven coupling coefficients from the
simulated log inside their 95 percent bootstrap intervals. Recorded
numbers are in [demo/out/report.md](demo/out/report.md).

## Honest scope

Read this before using any number from this repo.

1. **No hardware build.** The chamber is physical hardware and cannot be
   built as a repo. This is a simulation plus analysis package. The
   instrument map, calibration steps, and bench protocol ship as
   documentation for a real build later. No hardware fabrication
   instructions beyond what the design states.
2. **No measured-efficiency claims.** The source article's loop
   efficiencies (61.8 percent, 12.7 percent, and about 92 percent in
   different places) are internally inconsistent and unproven. This
   package never prints, plots, or asserts any of them. The simulator's
   energy accounting is a test of the accounting code on simulated
   inputs. The simulated loop efficiency printed by the demo
   (0.846 in the recorded run) comes from the simulator's own energy
   partition and is not a measurement of anything real.
3. **No journal or DOI claim.** No publication claim appears anywhere
   in this repo. A DOI that appears in the source article is not
   repeated here, and no manuscript is drafted from this repo.
4. **No article numbers as fact.** Every numeric result in the source
   article is unproven and is recorded as such in BUILD-REPORT.md,
   never carried into code, defaults, or copy. The simulator uses its
   own stated, adjustable parameters, and the demo report prints the
   parameters actually used.
5. **Simulated, labeled everywhere.** Every output is labeled simulated:
   in the HDF5 metadata, in the report, in the plots, and in this
   README. The instrument models are forward models with stated noise
   floors and sampling rates, not measurements from real instruments.
6. **One canonical instrument map.** The source gives two chamber sizes
   and two DAQ maps. This build adopts one canonical map (the first DAQ
   map, AI0-AI14 plus DIO0, and the 2 cubic metre TerraCell as the named
   chamber, with the 30 cm bench chamber recorded as the article's
   alternate scale) and records the discrepancy in BUILD-REPORT.md
   rather than silently picking numbers.
7. **Analysis reimplemented cleanly.** The analysis code shown in the
   source article was degraded (broken loops, mangled definitions, a
   bootstrap that added fresh noise to a fitted value instead of
   refitting resamples). This package reimplements the same seven
   transformation fits, the bootstrap, the Granger tests, and the
   energy accounting from the governing equations, with tests that
   recover known coefficients from simulated data. The bootstrap
   resamples residuals and refits, as it should.

## Unproven in v1 (labeled, not asserted)

- Every numeric result in the source article (loop efficiencies,
  Gruneisen parameter, absorption coefficient, thermal time constant,
  displacement, induced voltage, Kerr rotation, Verdet constant,
  susceptibility slope, dkH/dT, dissolved O2 changes, phase coherence,
  acoustic resonance, R squared, energy shares, input power, and sample
  preparation details). The full list is in BUILD-REPORT.md.
- Any publication or DOI attribution.
- The 850 Hz chamber acoustic resonance and the R squared 0.96 fits.
- Real photon measurements of any kind; all v1 outputs are simulated.
- The meta-wave equation at the end of the source article (carried as
  an unproven symbolic statement in docs/instrument-map.md, no claim
  attached).
- Hardware validation of any instrument model (no chamber exists yet;
  the instrument models are forward models, not calibrations).

## Tests

```sh
python3 -m unittest discover -s tests
```

81 tests, including the four control scenarios as negative controls
(dark, no absorber, no field, no organism), determinism checks, HDF5
round trips, fit recovery against known simulator inputs, degenerate
input rejection, and the optional-dependency fallbacks. All green
before release.

## License

Apache-2.0. See [LICENSE](LICENSE).
