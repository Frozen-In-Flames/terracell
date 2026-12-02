# TerraCell demo report (SIMULATED DATA)

Every number in this report comes from the simulator or from
fits of simulated data. No real photon measurements exist in
this package. The article's efficiency figures (61.8 percent,
12.7 percent, about 92 percent) are internally inconsistent
and UNPROVEN; none of them appears here.

## Run

- Scenario: full
- Seed: 0
- Duration: 0.80 s at 10000 Hz
- Simulator parameters: optical power 10.0 W, absorptivity 0.85, heat capacity 0.020 J/K, loss 0.250 W/K, field max 0.050 T

## Fitted coupling coefficients (95 percent bootstrap intervals)

| Quantity | Estimate | 95% CI | Simulator input | Recovered |
| --- | --- | --- | --- | --- |
| effective thermal absorptivity alpha | 0.817459 | 0.817208 to 0.817727 | 0.818933 | yes |
| Gruneisen parameter Gamma | 0.499946 | 0.499788 to 0.500086 | 0.5 | yes |
| Lorentz coupling k_lorentz (N/K/T) | 1.00193e-06 | 9.92945e-07 to 1.01308e-06 | 1e-06 | yes |
| dkH/dT (mg/L/K) | -0.0193811 | -0.0229821 to -0.0166556 | -0.02 | yes |
| nR/V (Pa/K) | 332.539 | 332.447 to 332.624 | 332.579 | yes |
| Verdet constant V (rad/T/m) | 5 | 5 to 5 | 5 | yes |
| dn/dc_s (s/m) | -0.000166667 | -0.000166667 to -0.000166667 | -0.000166667 | yes |

## Directionality

- optical -> thermal: Granger causality (statsmodels ssr F-test)
  best lag 1, p = 1.121e-243, direction found: yes
- thermal -> acoustic: Granger causality (statsmodels ssr F-test)
  best lag 1, p = 0.5145, direction found: no

Note: thermal -> acoustic was not detected as a Granger direction at lags 1-3 ms (p = 0.51). The acoustic signal in this protocol is driven by the modulated optical power, not by the slow temperature series, so at millisecond lags temperature carries no predictive power over the acoustic envelope. That is a measured result of the analysis on simulated data, not a defect in the test.

## Energy accounting (joules)

| Flow | Joules | Share of input |
| --- | --- | --- |
| optical input | 5.4995 | 1.0000 |
| reflected (not absorbed) | 0.824925 | 0.1500 |
| thermal stored | 0.190873 | 0.0347 |
| thermal lost to jacket | 4.32181 | 0.7859 |
| acoustic | 0.000564343 | 0.0001 |
| mechanical | 1.33363e-14 | 0.0000 |
| chemical | 0.0213312 | 0.0039 |
| re-emitted optical | 0.140237 | 0.0255 |

Closure residual: -2.386e-04 J (relative 4.338e-05, tolerance 1e-3). Accounting check on simulated inputs: the ledger closes by construction of the bookkeeping code. This is a test of the accounting code, not a measurement of physics.

## Verification protocol: PASS

- Step 1 light injection: PASS
- Step 2 thermal tracking to steady state: PASS
- Step 3 photoacoustic excitation (lock-in): PASS
- Step 4 thermomagnetic coupling (field sweep): PASS
- Step 5 gas response (DO and CO2 vs temperature): PASS
- Step 6 mechanical resonance (diaphragm): PASS
- Step 7 optical re-emission: PASS
- Phase coherence gamma: 0.912
- Simulated loop efficiency: 0.8461 (Simulated loop efficiency from the simulator's own energy partition. It is NOT the article's 61.8 / 12.7 / ~92 percent figures, which are internally inconsistent and UNPROVEN.)

## Control scenarios

- dark: PASS
- no-absorber: PASS
- no-field: PASS
- no-organism: PASS

## Timings (seconds)

- simulate_s: 0.43
- analyze_s: 7.59
- verify_s: 1.89

