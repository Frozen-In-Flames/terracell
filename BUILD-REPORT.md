# TerraCell v1.0.0 build report

Structured the way the patent office does: Claims, Implications,
Methods, Proofs. A claim without a proof is labeled UNPROVEN, never
quietly dropped or quietly asserted. All numbers below come from the
recorded demo run (seed 0) in `demo/out/` unless marked otherwise.
Every output is SIMULATED.

## Claims

1. One photon's energy can be traced through seven physical domains in
   a single sealed chamber: optical, thermal, acoustic, magnetic,
   gaseous, mechanical, and biological.
2. The seven domain transformations are instances of one unified
   theorem stack (universal wave equation, energy conservation and
   transduction, medium parameter duality, photoacoustic generation,
   Lorentz actuation, thermodynamic solubility, pneumatic-mechanical
   equivalence), so each coupling coefficient is a measurable entry in
   one block-operator model.
3. A named instrument map (solar simulator, photodiode and power meter,
   microphone and piezo with lock-in detection, IR camera and
   thermocouples, Helmholtz coils with gaussmeter, NDIR CO2 and
   dissolved oxygen probes, laser displacement sensor, multi-channel
   DAQ) can log all seven domains synchronously to HDF5 with a common
   clock.
4. A Python analysis stack can fit each transformation's coupling
   coefficient from the HDF5 log (curve fitting, bootstrap confidence
   intervals) and test directionality between domains (Granger
   causality).
5. A closed-loop verification protocol can demonstrate that injected
   radiant energy propagates through all seven domains and returns as
   modulated light and heat, with energy bookkeeping that closes within
   stated error bounds.
6. Control runs (no absorber, no magnetic field, no organism, dark) can
   isolate each coupling, so every claimed transformation has a
   negative control.

## Implications

- If claim 1 holds, multi-domain energy transduction stops being seven
  separate literatures and becomes one experiment with one energy
  ledger.
- If claim 2 holds, a measured coupling in any one domain predicts the
  behavior of the coupled domains, because the coefficients are entries
  in a single model rather than isolated constants.
- If claim 3 holds, the chamber is reproducible by any lab with the
  named instruments: the instrument map, the channel assignments, the
  sampling rates, and the calibration steps are the protocol.
- If claim 4 holds, every fitted coefficient carries a stated
  uncertainty, and directionality between domains is a statistical
  test result, not an assertion.
- If claim 5 holds, the loop is a verifiable system property: energy
  in, energy in each domain, energy out, with the balance printed.
- If claim 6 holds, each transformation is falsifiable on its own,
  because removing its cause removes its signal.
- The UVP follows from all six together: one chamber, one theory, one
  log, one analysis, one verification, with nothing in it claimed that
  was not measured. In v1 the chamber, the theory, the log, the
  analysis, and the verification are software: the simulator, the
  instrument models, the HDF5 schema, the fitting stack, and the
  protocol runner. The UVP as a physical system is UNPROVEN until a
  chamber is built and the same protocol runs on real instruments.

## Methods

- Python package `terracell`, CLI `terracell`. Core: stdlib plus numpy
  and h5py. scipy and matplotlib are an optional tier (curve fitting,
  plots) with a stdlib least-squares fallback; statsmodels is an
  optional tier (Granger causality) with a lagged cross-correlation
  fallback. The fallback actually ran in the test suite and is
  asserted there.
- Simulator: 0.80 s protocol at 10 kHz (baseline 0-0.10 s, lamp ramp
  0.10-0.20 s, steady illumination 0.20-0.50 s, 1 kHz modulation
  0.50-0.60 s, magnetic field sweep 0.60-0.70 s, cooldown 0.70-0.80 s).
  Chamber: 2 cubic metre TerraCell, O2:N2 21:79, optical power 10 W,
  absorptivity 0.85, heat capacity 0.020 J/K, loss 0.250 W/K, field
  max 0.050 T. All parameters are stated in `terracell/chamber.py`
  and printed in the demo report; none comes from the source article.
- Energy ledger: absorbed power is partitioned each step into thermal,
  acoustic, mechanical, chemical, and re-emitted optical flows, and
  the thermal flow drives the heat equation. The ledger closes by
  construction of the bookkeeping, and the tests assert the accounting
  code, not physics.
- Analysis: seven fits (thermal, photoacoustic, Lorentz, Henry,
  pneumatic, Faraday, medium duality) with bootstrap confidence
  intervals (n=500; Henry n=200). The bootstrap resamples residuals
  and refits. The Faraday and medium-duality fits operate on quantities
  derived from the measured field and temperature channels, because the
  DAQ map has no polarimeter or refractometer channel; they verify the
  analysis code path and are labeled as derived, not as independent
  measurements.
- Verification: seven steps on the simulated run, plus the four
  control scenarios. Phase coherence gamma is a classical correlation
  between the optical modulation and the acoustic waveform during the
  modulation phase (0.912 in the recorded run). It is not a quantum
  coherence and is not the AQL lab's quantity.

## Proofs

### Recorded demo run (seed 0, `demo/out/`)

Timings: simulate 0.58 s, analyze 5.10 s, verify 0.91 s (wall clock
under CPU contention from another process on the build machine).

Fitted coupling coefficients, 95 percent bootstrap intervals, simulator
input in parentheses:

| Quantity | Estimate | 95% CI | Input |
| --- | --- | --- | --- |
| Effective thermal absorptivity alpha | 0.817459 | 0.817208 to 0.817727 | 0.818933 |
| Gruneisen parameter Gamma | 0.499946 | 0.499788 to 0.500086 | 0.5 |
| Lorentz coupling k_lorentz (N/K/T) | 1.00193e-06 | 9.92945e-07 to 1.01308e-06 | 1e-06 |
| dkH/dT (mg/L/K) | -0.0193811 | -0.0229821 to -0.0166556 | -0.02 |
| nR/V (Pa/K) | 332.539 | 332.447 to 332.624 | 332.579 |
| Verdet constant V (rad/T/m) | 5 | 5 to 5 | 5 |
| dn/dc_s (s/m) | -0.000166667 | -0.000166667 to -0.000166667 | -0.000166667 |

All seven recovered. The thermal fit carries a documented 1 percent
systematic tolerance on top of its bootstrap interval: the chemical
power share varies with temperature, so the step-response model has a
small systematic bias. The thermal comparison value is the effective
thermal absorptivity from an independent energy-balance inversion of
the logged temperature, not the raw absorptivity parameter (0.85),
because the temperature only sees the thermal share of the absorbed
power.

Directionality (Granger causality, statsmodels ssr F-test):
optical -> thermal, best lag 1, p = 1.1e-243, direction found.
thermal -> acoustic, best lag 1, p = 0.51, direction NOT found. The
acoustic signal in this protocol is driven by the modulated optical
power, not by the slow temperature series, so at millisecond lags
temperature carries no predictive power over the acoustic envelope.
That is a measured result of the analysis on simulated data, not a
defect in the test.

Energy accounting (joules, share of the 5.4995 J optical input):
reflected 0.8249 (15.00%), thermal stored 0.1909 (3.47%), thermal
lost to jacket 4.3218 (78.59%), acoustic 0.000564 (0.01%), mechanical
1.33e-14 (0.00%), chemical 0.02133 (0.39%), re-emitted optical
0.1402 (2.55%). Closure residual -2.39e-04 J, relative error
4.34e-05, tolerance 1e-3. The ledger closes because the bookkeeping
is constructed to close; this tests the accounting code, not physics.

Verification protocol: PASS, all seven steps. Phase coherence gamma
0.912. Simulated loop efficiency 0.8461, computed from the
simulator's own energy partition. It is NOT the article's 61.8 /
12.7 / ~92 percent figures, which are internally inconsistent and
UNPROVEN.

### Tests

81 tests, all green (`python3 -m unittest discover -s tests`):

- 19 domain-model tests: governing equations, scaling, invalid inputs
  rejected (negative power, absorptivity outside [0, 1], bad dt,
  non-positive stiffness/mass/volume).
- 14 simulator tests: all 16 channels present with matching lengths,
  protocol phases, temperature rise and cooldown, lock-in active only
  during modulation, ledger closes within 1e-3 relative, determinism
  for a fixed seed, different seeds differ, unknown scenario rejected.
- 7 logging tests: HDF5 round trip (channels, ledger, parameters),
  simulated flag and label present, JSON sidecar checksum matches the
  file, missing file raises.
- 17 analysis tests: all seven fits recover their simulator inputs;
  degenerate inputs fail loudly (constant temperature, flat acoustic
  regression, too few points for a bootstrap); stdlib fallbacks for
  the thermal and Henry fits recover their inputs; directionality
  fallback without statsmodels is labeled as not a Granger test;
  energy accounting closes.
- 9 verification tests: full run passes all seven steps, dark run
  fails verification, phase coherence above 0.5, all four controls
  pass.
- 12 negative-control tests: dark run silent in every domain (within
  the stated respiration bounds: temperature within 0.2 K, CO2 within
  0.5 ppm); no-absorber run has no photoacoustic signal and no
  heating; no-field run has no displacement and no coil current;
  no-organism run has zero chemical energy; lock-in recovers a known
  injected amplitude (3.0) and phase (0.7) within 0.05; lock-in is
  zero without a signal.
- 3 CLI tests: version, simulate/analyze/verify round trip, full demo
  in a temp dir with all outputs present and labeled simulated.

### Negative controls (summary)

| Control | Expected zero | Result |
| --- | --- | --- |
| Dark (lamp and field off) | No signal in any domain | PASS (temperature within the 0.14 K respiration-heat bound, CO2 within 0.5 ppm) |
| No absorber | No photoacoustic signal, no heating | PASS |
| No field | No displacement, no coil current | PASS |
| No organism | No chemical energy, DO follows Henry's law only | PASS |

### What is UNPROVEN in v1

- Every numeric result in the source article. The full list: loop
  efficiencies 61.8 percent, 12.7 +/- 1.3 percent, and about 92
  percent; Gruneisen parameter 0.42 +/- 0.03 versus 0.34 +/- 0.02;
  absorption coefficient 0.73 +/- 0.04 versus 0.62 +/- 0.03; thermal
  time constant 12.3 +/- 0.8 s versus 0.12 +/- 0.01 s; displacement
  1.27 +/- 0.15 um versus 18 um; induced voltage 2.3 +/- 0.1 mV; Kerr
  rotation 0.42 +/- 0.02 mrad; Verdet constant 4.3 +/- 0.3 rad per T
  per m; susceptibility slope -0.018 +/- 0.002 per K; dkH/dT -0.012
  +/- 0.001 mg per L per K; dissolved O2 decrease 0.56 +/- 0.04 mg
  per L per degree C versus 0.87 +/- 0.05 mg per L; phase coherence
  gamma 0.87; acoustic resonance 850 Hz; R squared 0.96; energy
  shares (thermal 58.3, acoustic 4.1, mechanical 2.8, magnetic 1.9,
  chemical 8.2, re-emitted optical 3.5 percent); 850 W per square
  meter input; sample preparation details (electrochemical deposition,
  BG-11 medium, 72 hours, 12:12 cycles). None of these is used as a
  default, a target, or a claim anywhere in the package.
- The DOI attribution and any Nature Physics publication claim. The
  DOI 10.1038/s41567-024-02589-4 is not repeated as a SunSiteVR paper
  anywhere in this repo.
- The 850 Hz chamber acoustic resonance and the R squared 0.96 fits.
- Real photon measurements of any kind; all v1 outputs are simulated.
- The meta-wave equation at the end of the source article, carried as
  an unproven symbolic statement in docs/instrument-map.md with no
  claim attached.
- Hardware validation of any instrument model. No chamber exists yet.
- The UVP as a physical system (claim 1-6 as statements about nature
  rather than about the simulator). What is proven in v1 is the
  software: the simulator, the instrument models, the HDF5 schema,
  the fitting stack, and the protocol runner all behave as specified
  on simulated data.
- The thermal -> acoustic Granger direction at millisecond lags
  (measured p = 0.51, not found; see Proofs above).

### Discrepancies in the source, resolved by adoption

- Two chamber sizes: 30x30x30 cm bench chamber versus 2 cubic metre
  TerraCell. Adopted: 2 cubic metre TerraCell as the named chamber,
  bench chamber recorded as the article's alternate scale.
- Two DAQ channel maps (different AI assignments, NI USB-6211 versus
  NI PXIe-6363). Adopted: the first map, AI0-AI14 plus DIO0.
- Two Results sections with different numbers for the same quantities.
  Adopted: none of the numbers; all recorded as unproven above.
- Degraded analysis code (broken loops, mangled definitions, a
  bootstrap that added fresh noise to a fitted value). Adopted: a
  clean reimplementation of the same analysis steps, with the
  bootstrap fixed to resample residuals and refit.
