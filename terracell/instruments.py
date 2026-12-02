"""Instrument models for the named TerraCell instruments.

Each instrument is a forward model: it takes a clean simulator signal and
returns what the named instrument would report, with its stated sampling
rate and noise floor. These are models, not measurements from real
instruments, and no chamber exists yet to calibrate them against.

Stated noise floors are the simulator's own values, chosen to make the
demo legible. They are not the article's numbers.
"""

import math

import numpy as np


def add_noise(signal, noise_std, rng, seed=None):
    """Add zero-mean Gaussian noise. Deterministic for a fixed seed."""
    if noise_std == 0.0:
        return np.array(signal, dtype=float)
    rng = rng if rng is not None else np.random.default_rng(seed)
    return np.asarray(signal, dtype=float) + rng.normal(0.0, noise_std, size=len(signal))


def lockin_demodulate(signal, time, ref_freq_hz, time_constant_s=None):
    """Demodulate a signal against a reference at ref_freq_hz.

    Returns (X, Y, R, phase) arrays. X and Y are the in-phase and
    quadrature components from a moving-average low-pass over one
    reference period, scaled so a pure sine of amplitude A at the
    reference frequency returns R = A.
    """
    signal = np.asarray(signal, dtype=float)
    time = np.asarray(time, dtype=float)
    if len(signal) < 2:
        zeros = np.zeros_like(signal)
        return zeros, zeros.copy(), zeros.copy(), zeros.copy()
    dt = float(time[1] - time[0])
    ref = 2.0 * math.pi * ref_freq_hz * time
    x_raw = 2.0 * signal * np.sin(ref)
    y_raw = 2.0 * signal * np.cos(ref)
    period = 1.0 / ref_freq_hz
    window = max(1, int(round(period / dt)))
    kernel = np.ones(window) / window
    x = np.convolve(x_raw, kernel, mode="same")
    y = np.convolve(y_raw, kernel, mode="same")
    r = np.sqrt(x ** 2 + y ** 2)
    phase = np.arctan2(y, x)
    return x, y, r, phase


class Instrument:
    """Base instrument model: gain, offset, noise floor, sample rate."""

    name = "instrument"
    sample_rate_hz = 10000.0
    noise_std = 0.0
    gain = 1.0
    offset = 0.0

    def measure(self, clean_signal, rng=None, seed=None):
        out = np.asarray(clean_signal, dtype=float) * self.gain + self.offset
        return add_noise(out, self.noise_std, rng, seed=seed)


class SolarSimulator(Instrument):
    name = "Newport 67005 / Oriel Sol3A solar simulator"
    sample_rate_hz = 10000.0
    noise_std = 0.01  # W


class PowerMeter(Instrument):
    name = "Thorlabs PM100D with S121C head"
    sample_rate_hz = 10000.0
    noise_std = 0.005  # W


class Microphone(Instrument):
    name = "Bruel and Kjaer 4939-A-011 condenser microphone"
    sample_rate_hz = 100000.0  # 5x the 20 kHz top of the audible band per the plan
    noise_std = 0.05  # Pa


class PressureSensor(Instrument):
    name = "PCB Piezotronics 106B pressure sensor"
    sample_rate_hz = 10000.0
    noise_std = 0.5  # Pa


class Thermocouple(Instrument):
    name = "Omega Type K thermocouple"
    sample_rate_hz = 10.0
    noise_std = 0.05  # K


class RTD(Instrument):
    name = "Pt100 RTD"
    sample_rate_hz = 10.0
    noise_std = 0.02  # K


class Gaussmeter(Instrument):
    name = "Lake Shore 475 DSP gaussmeter"
    sample_rate_hz = 10000.0
    noise_std = 1.0e-5  # T


class CO2Sensor(Instrument):
    name = "Senseair S8 NDIR CO2 sensor"
    sample_rate_hz = 1.0
    noise_std = 2.0  # ppm


class DissolvedOxygenProbe(Instrument):
    name = "YSI ProODO dissolved oxygen probe"
    sample_rate_hz = 1.0
    noise_std = 0.02  # mg/L


class OxygenSensor(Instrument):
    name = "electrochemical O2 sensor"
    sample_rate_hz = 1.0
    noise_std = 0.05  # %


class LaserDisplacement(Instrument):
    name = "Keyence LK-G5000 laser displacement sensor"
    sample_rate_hz = 10000.0
    noise_std = 1.0e-9  # m


class LockInAmplifier(Instrument):
    name = "Stanford Research SR830 lock-in amplifier"
    sample_rate_hz = 1000.0
    noise_std = 1.0e-4  # V


class CurrentShunt(Instrument):
    name = "Kepco BOP current supply, shunt voltage"
    sample_rate_hz = 10000.0
    noise_std = 1.0e-4  # A


class IRCamera(Instrument):
    name = "FLIR A655sc IR camera"
    sample_rate_hz = 50.0
    noise_std = 0.0  # trigger channel is digital; no analog noise


# Channel id -> instrument model used when logging a run.
CHANNEL_INSTRUMENTS = {
    "AI0": PowerMeter(),
    "AI1": Microphone(),
    "AI2": PressureSensor(),
    "AI3": Thermocouple(),
    "AI4": RTD(),
    "AI5": Gaussmeter(),
    "AI6": CO2Sensor(),
    "AI7": DissolvedOxygenProbe(),
    "AI8": OxygenSensor(),
    "AI9": LaserDisplacement(),
    "AI10": LockInAmplifier(),
    "AI11": LockInAmplifier(),
    "AI12": LockInAmplifier(),
    "AI13": LockInAmplifier(),
    "AI14": CurrentShunt(),
    "DIO0": IRCamera(),
}


def apply_instruments(run, seed=0):
    """Apply instrument models to a clean run, returning measured channels.

    Deterministic for a fixed seed. Returns a new dict with the same
    structure as the run dict, with 'channels' replaced by measured
    values and 'seed' recorded.
    """
    rng = np.random.default_rng(seed)
    measured = {}
    for ch_id, signal in run["channels"].items():
        inst = CHANNEL_INSTRUMENTS[ch_id]
        measured[ch_id] = inst.measure(signal, rng=rng)
    # DIO0 is a digital trigger: threshold the measured value back to 0/1.
    measured["DIO0"] = (measured["DIO0"] > 0.5).astype(float)
    result = dict(run)
    result["channels"] = measured
    result["seed"] = seed
    return result
