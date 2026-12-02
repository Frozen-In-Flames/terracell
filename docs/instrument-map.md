# TerraCell instrument map, calibration, and bench protocol

This document is the protocol for a real build of the TerraCell
chamber. Nothing in it is built: v1 of this repo is a simulator plus
an analysis package. The instrument models in `terracell/instruments.py`
are forward models of the instruments named here, not calibrations.

## Canonical chamber

TerraCell: a sealed transparent chamber, 2 cubic metres, filled with a
controlled gas mixture (O2:N2 = 21:79), with optical ports for laser
entry (400-700 nm), acoustic transducers on each wall (20 Hz-20 kHz),
magnetically shielded floor and electromagnet coils, thermal control
jacket, and a respiration module for a biological specimen interface
(biofilm or photosynthetic algae).

The source design also gives a 30x30x30 cm bench chamber. That scale
is recorded here as the article's alternate scale; the 2 cubic metre
TerraCell is the canonical chamber for this repo. Open question: which
scale is the prototype and which is the canonical build.

## Canonical DAQ channel map

The source design gives two different channel maps. This repo adopts
the first map. The second map (different AI assignments, NI PXIe-6363
instead of NI USB-6211) is recorded as the article's alternate map.

| Channel | Signal | Units | Instrument |
| --- | --- | --- | --- |
| AI0 | optical power | W | Thorlabs PM100D with S121C head / Newport 843-R |
| AI1 | raw acoustic | Pa | Bruel and Kjaer 4939-A-011 condenser microphone, B and K 2670 preamp |
| AI2 | gas pressure | Pa | PCB Piezotronics 106B / 106B50 pressure sensor |
| AI3 | sample temperature | K | Omega Type K thermocouple |
| AI4 | water temperature | K | Pt100 RTD |
| AI5 | magnetic field | T | Lake Shore 475 DSP gaussmeter (Lake Shore 480 flux meter as alternate) |
| AI6 | headspace CO2 | ppm | Senseair S8 / S8 LP NDIR CO2 sensor (0-2000 ppm) |
| AI7 | dissolved O2 | mg/L | YSI ProODO dissolved oxygen probe |
| AI8 | headspace O2 | % | Electrochemical O2 sensor |
| AI9 | displacement | m | Keyence LK-G5000 laser displacement sensor (Polytec OFV-505 laser Doppler vibrometer as alternate) |
| AI10 | lock-in X | Pa | Stanford Research SR830 lock-in amplifier |
| AI11 | lock-in Y | Pa | Stanford Research SR830 lock-in amplifier |
| AI12 | lock-in amplitude R | Pa | Stanford Research SR830 lock-in amplifier |
| AI13 | lock-in phase | rad | Stanford Research SR830 lock-in amplifier |
| AI14 | coil current | A | Kepco BOP 100-2M / 36-6M current supply, shunt voltage |
| DIO0 | IR camera trigger | bool | FLIR A655sc IR camera trigger |

Lock-in channels report demodulated acoustic pressure; the simulator
uses a 1 V per Pa scaling. The SR830 range is 1 mHz to 102.4 kHz.

Other named instruments: Newport 67005 / Oriel Sol3A solar simulator
(1000 W per square metre, AM1.5G, modulated to kHz); Thorlabs PDA100A2
photodiode; Bruel and Kjaer 4190-L-001 microphone; Lake Shore 410
Helmholtz coil; Ocean Insight Flame-T spectroradiometer; Thorlabs
PAX1000IR1 polarimeter; GPS-disciplined rubidium clock (+/- 10 ns);
Newport RS4000 optical table; mu-metal EMI shielding; NI USB-6211 DAQ
(16-bit, 250 kS/s aggregate).

## Sampling plan

- Acoustic channels: 5x the highest modulation frequency (500 kS/s
  for ultrasound to 100 kHz, 100 kS/s for audible).
- Optical: 10x modulation frequency.
- Thermal: 1-10 Hz (to 100 Hz for fast transients).
- Gas sensors: 0.1-1 Hz.
- Magnetic: 10x modulation (1-10 Hz for DC sweeps).
- Lock-in outputs: at the lock-in update rate.
- One digital trigger (lamp modulation TTL) distributed to the
  lock-in reference, the DAQ digital input, and the simulator
  modulator.

## Calibration steps

1. Optical: calibrate the power meter against a reference standard at
   the operating wavelength; record dark offset and gain.
2. Acoustic: calibrate the microphone and piezo with a pistonphone at
   250 Hz; record sensitivity in mV/Pa.
3. Thermal: two-point calibration of thermocouples and RTDs (ice point
   and boiling point, corrected for pressure); record offsets.
4. Magnetic: zero the gaussmeter in the mu-metal shield; calibrate
   against a reference magnet; record the coil constant (tesla per
   ampere).
5. Gas: span-calibrate the CO2 sensor at 0 and 1000 ppm; calibrate the
   dissolved oxygen probe in air-saturated water at the operating
   temperature.
6. Displacement: calibrate the laser displacement sensor against a
   gauge block over its range.
7. Lock-in: verify the reference phase with a known sine; record the
   time constant and filter slope.
8. Clock: discipline the rubidium clock to GPS; verify the 10 ns
   figure against the DAQ trigger before each run.

## Error budget (to be filled by a real build)

- Optical power: power meter accuracy plus lamp drift.
- Temperature: thermocouple accuracy plus jacket gradients.
- Acoustic: microphone noise floor plus chamber reflections.
- Magnetic: gaussmeter noise plus coil heating drift.
- Gas: sensor drift plus temperature cross-sensitivity.
- Displacement: laser noise plus table vibration.
- Timing: clock jitter plus DAQ skew between channels.

No error budget numbers are asserted here: the source article gives
no usable error budget, and its numbers are recorded as unproven in
BUILD-REPORT.md.

## Bench protocol (the article's protocol)

1. Baseline (lamp off): record dark offsets on all channels.
2. Lamp ramp: raise the solar simulator to full power.
3. Steady illumination: hold to thermal steady state.
4. Modulation: 1 kHz modulation, lock-in detection of the
   photoacoustic signal.
5. Magnetic sweep: ramp the Helmholtz field 0 to maximum, record
   displacement and Faraday rotation.
6. Cooldown: lamp off, field off, record the return to ambient.
7. Controls: dark run, no-absorber run (reflective surface),
   no-field run (coils off), no-organism run. Each control isolates
   one coupling.

## Data format

HDF5 in the schema implemented by `terracell/logging.py`: one group
per channel under `/channels`, each with `data` (float32) and `time`
(float64) datasets and metadata attributes (signal, units,
instrument, sample rate); file attributes for sample id, date, optical
power, modulation frequency, magnetic field max, scenario, and the
SIMULATED flag; a `/ledger` group with the energy terms; a
`/parameters` group with the run parameters; a JSON sidecar with the
same metadata plus the SHA256 checksum of the HDF5 file.

## Meta-wave equation (unproven symbolic statement, no claim attached)

The source article closes by unpacking a "meta-wave equation" in
terms of the five axioms of its theorem stack. It is commentary on
the theorem stack, not part of the chamber build. It is carried here
only so the build does not silently drop it: the equation is an
unproven symbolic statement, with no claim attached, and it is not
implemented anywhere in the package.
