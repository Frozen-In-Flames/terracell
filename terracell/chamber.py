"""The TerraCell chamber model and run protocol.

The chamber is a 2 cubic metre sealed transparent chamber (the canonical
scale adopted from the design; the article's 30x30x30 cm bench chamber is
recorded as the alternate scale in the README). Gas mixture O2:N2 21:79,
optical ports 400-700 nm, acoustic transducers on each wall, Helmholtz
coils, thermal jacket, respiration module.

This module is the SIMULATOR. It produces clean (noise-free) time series
for every DAQ channel; instrument noise is added by terracell.instruments.
All outputs are labeled simulated in the HDF5 metadata and in every
report.

Run protocol (the article's own protocol):
    baseline    0.00-0.10 s   lamp off
    ramp        0.10-0.20 s   lamp ramps 0 to full
    steady      0.20-0.50 s   steady illumination
    modulation  0.50-0.60 s   1 kHz modulation
    mag sweep   0.60-0.70 s   magnetic field sweep 0 to B_max
    cooldown    0.70-0.80 s   lamp off, field off

Energy ledger: absorbed power is partitioned each step into thermal,
acoustic, mechanical, chemical, and re-emitted optical power flows, and
the thermal flow drives the heat equation. The ledger therefore closes
by construction of the bookkeeping, and the test suite asserts the
accounting code, not physics.
"""

import math
from dataclasses import dataclass, field

import numpy as np

from terracell import domains

# Canonical DAQ channel map (first map in the design, AI0-AI14 + DIO0).
CHANNELS = {
    "AI0": ("optical_power_w", "W", "Thorlabs PM100D / Newport 843-R power meter"),
    "AI1": ("acoustic_pa", "Pa", "Bruel and Kjaer 4939 microphone"),
    "AI2": ("gas_pressure_pa", "Pa", "PCB Piezotronics 106B pressure sensor"),
    "AI3": ("sample_temp_k", "K", "Omega Type K thermocouple"),
    "AI4": ("water_temp_k", "K", "Pt100 RTD"),
    "AI5": ("magnetic_field_t", "T", "Lake Shore 475 gaussmeter"),
    "AI6": ("co2_ppm", "ppm", "Senseair S8 NDIR CO2 sensor"),
    "AI7": ("dissolved_o2_mg_per_l", "mg/L", "YSI ProODO dissolved oxygen probe"),
    "AI8": ("headspace_o2_pct", "%", "electrochemical O2 sensor"),
    "AI9": ("displacement_m", "m", "Keyence LK-G5000 laser displacement sensor"),
    "AI10": ("lockin_x_v", "Pa", "Stanford Research SR830 lock-in, X (1 V per Pa in the simulator)"),
    "AI11": ("lockin_y_v", "Pa", "Stanford Research SR830 lock-in, Y (1 V per Pa in the simulator)"),
    "AI12": ("lockin_r_v", "Pa", "Stanford Research SR830 lock-in, R (1 V per Pa in the simulator)"),
    "AI13": ("lockin_phase_rad", "rad", "Stanford Research SR830 lock-in, phase"),
    "AI14": ("coil_current_a", "A", "Kepco BOP current supply, shunt"),
    "DIO0": ("ir_trigger", "bool", "FLIR A655sc IR camera trigger"),
}

PHASES = (
    ("baseline", 0.00, 0.10),
    ("ramp", 0.10, 0.20),
    ("steady", 0.20, 0.50),
    ("modulation", 0.50, 0.60),
    ("magnetic_sweep", 0.60, 0.70),
    ("cooldown", 0.70, 0.80),
)

DURATION_S = 0.80
DT_S = 1.0e-4  # 10 kHz sample rate


@dataclass
class ChamberParameters:
    """Stated, adjustable simulator parameters.

    These are the simulator's own values, chosen for a legible demo, not
    the article's numbers. Every article numeric result is UNPROVEN and
    is never used as a default here.
    """

    # Optical
    optical_power_w: float = 10.0       # lamp at full power (1000 W/m2 on 0.01 m2)
    absorptivity: float = 0.85          # absorber plate absorptivity
    reemit_fraction: float = 0.03       # re-emitted optical fraction of absorbed power
    # Thermal
    heat_capacity_j_per_k: float = 0.02
    loss_coeff_w_per_k: float = 0.25    # tau = 0.08 s, steady rise 34 K at full power
    ambient_k: float = 293.15
    # Photoacoustic
    gruneisen: float = 0.5
    beta_per_k: float = 2.0e-4
    pa_coupling_pa_per_w: float = 2.0e4
    modulation_freq_hz: float = 1000.0
    modulation_depth: float = 0.9
    # Magnetic / Lorentz
    field_max_t: float = 0.05
    k_lorentz_n_per_k_t: float = 1.0e-6
    verdet_rad_per_t_m: float = 5.0
    faraday_path_m: float = 0.01
    magnetocaloric_k_per_t: float = 0.02
    coil_constant_t_per_a: float = 0.005  # B = coil_constant * I
    # Gaseous
    do_ref_mg_per_l: float = 8.0
    dkh_dt_mg_per_l_k: float = -0.02
    co2_ref_ppm: float = 400.0
    dco2_dt_ppm_per_k: float = 3.0
    gas_tau_s: float = 1.0               # gas equilibration time constant
    ref_index: float = 1.0003
    dn_dt_per_k: float = -1.0e-4
    sound_speed_ref_m_per_s: float = 343.0
    dcs_dt_m_per_s_k: float = 0.6
    gas_volume_m3: float = 2.0
    gas_moles: float = 80.0
    # Mechanical
    stiffness_n_per_m: float = 100.0
    mass_kg: float = 0.001               # f0 about 50 Hz
    # Biological (gas-exchange oscillator only; no biofilm is cultured)
    bio_base_rate_mg_per_l_s: float = 0.005
    water_volume_l: float = 0.5
    chemical_energy_j_per_mg_per_l: float = 14.0  # bookkeeping factor, stated
    # Acoustic power conversion (pressure to power through mic area)
    mic_area_m2: float = 0.01
    air_density_kg_per_m3: float = 1.2

    def as_dict(self):
        return {k: getattr(self, k) for k in self.__dataclass_fields__}


@dataclass
class Chamber:
    """A TerraCell chamber with a parameter set and a scenario."""

    params: ChamberParameters = field(default_factory=ChamberParameters)
    scenario: str = "full"  # full, dark, no-absorber, no-field, no-organism

    def effective_params(self):
        p = ChamberParameters(**self.params.as_dict())
        if self.scenario == "dark":
            # Lamp off and field sweep off: the chamber at rest.
            p.optical_power_w = 0.0
            p.field_max_t = 0.0
        elif self.scenario == "no-absorber":
            p.absorptivity = 0.0
        elif self.scenario == "no-field":
            p.field_max_t = 0.0
        elif self.scenario == "no-organism":
            p.bio_base_rate_mg_per_l_s = 0.0
        elif self.scenario != "full":
            raise ValueError("unknown scenario %r" % self.scenario)
        return p


def _lamp_factor(t, phase):
    if phase == "baseline" or phase == "cooldown":
        return 0.0
    if phase == "ramp":
        return (t - 0.10) / 0.10
    return 1.0


def _field_factor(t, phase):
    if phase == "magnetic_sweep":
        return (t - 0.60) / 0.10
    return 0.0


def _phase_at(t):
    for name, t0, t1 in PHASES:
        if t0 <= t < t1:
            return name
    return "cooldown"


def run_protocol(params=None, scenario="full", dt=DT_S, duration=DURATION_S):
    """Run the protocol and return clean time series plus the energy ledger.

    Returns a dict with keys: time (s), channels (name -> np.ndarray),
    ledger (energy terms in joules), params (dict), scenario, phases.
    All channel values are noise-free simulator truth; instrument noise
    is added later by terracell.instruments.
    """
    chamber = Chamber(params=params or ChamberParameters(), scenario=scenario)
    p = chamber.effective_params()

    n = int(round(duration / dt)) + 1
    time = np.linspace(0.0, duration, n)

    # State
    temp_k = p.ambient_k
    water_k = p.ambient_k
    do_mg = p.do_ref_mg_per_l
    co2_ppm = p.co2_ref_ppm
    headspace_o2 = 20.9

    # Preallocate channels
    out = {name: np.zeros(n) for name in CHANNELS}
    gas_pressure = np.zeros(n)
    acoustic = np.zeros(n)

    # Energy ledger accumulators (joules)
    e_in = e_absorbed = e_reflected = 0.0
    e_thermal = e_acoustic = e_mech = e_chem = e_opt_out = e_thermal_lost = 0.0
    prev_x = 0.0

    tau_thermal = domains.thermal_time_constant(
        p.heat_capacity_j_per_k, p.loss_coeff_w_per_k)

    for i, t in enumerate(time):
        phase = _phase_at(t)
        lamp = _lamp_factor(t, phase)
        mod = 0.0
        if phase == "modulation":
            mod = p.modulation_depth * math.sin(2.0 * math.pi * p.modulation_freq_hz * t)
        lamp_inst = lamp * (1.0 + mod) if phase == "modulation" else lamp
        lamp_inst = max(0.0, lamp_inst)
        field = p.field_max_t * _field_factor(t, phase)

        p_opt = p.optical_power_w * lamp_inst
        p_abs = domains.optical_absorption(p_opt, p.absorptivity)

        # Photoacoustic pressure (oscillates at the modulation frequency)
        pa_amp = domains.photoacoustic_amplitude(
            p.gruneisen, p.beta_per_k, p_abs,
            modulation_depth=1.0, coupling_pa_per_w=p.pa_coupling_pa_per_w)
        if phase == "modulation":
            p_ac = pa_amp * math.sin(2.0 * math.pi * p.modulation_freq_hz * t)
        else:
            p_ac = 0.0

        # Lorentz force and displacement
        dT = temp_k - p.ambient_k
        force = domains.lorentz_force(p.k_lorentz_n_per_k_t, dT, field)
        x = domains.static_displacement(force, p.stiffness_n_per_m)
        velocity = (x - prev_x) / dt if i > 0 else 0.0
        prev_x = x

        # Gas targets and states. The light fraction for the biology
        # follows the actual optical power, not the protocol phase, so
        # a dark run respires instead of photosynthesizing.
        do_target = domains.henry_concentration(
            temp_k, p.ambient_k, p.do_ref_mg_per_l, p.dkh_dt_mg_per_l_k)
        co2_target = p.co2_ref_ppm + p.dco2_dt_ppm_per_k * dT
        if p.optical_power_w > 0:
            light_frac = min(p_opt / p.optical_power_w, 1.0)
        else:
            light_frac = 0.0
        bio = domains.bio_exchange_rate(
            light_frac, temp_k, ref_temp_k=p.ambient_k,
            base_rate_mg_per_l_s=p.bio_base_rate_mg_per_l_s)
        do_mg += ((do_target - do_mg) / p.gas_tau_s + bio) * dt
        co2_ppm += ((co2_target - co2_ppm) / p.gas_tau_s - 2.0 * bio) * dt
        headspace_o2 = 20.9 + 0.5 * (do_mg - p.do_ref_mg_per_l)

        # Water temperature lags the absorber
        tau_water = 2.0
        water_k += (temp_k - water_k) / tau_water * dt

        # Power flows (watts) for the energy ledger
        p_ac_power = (p_ac ** 2) * p.mic_area_m2 / (p.air_density_kg_per_m3 * p.sound_speed_ref_m_per_s)
        p_mech_power = force * velocity
        p_chem_power = bio * p.water_volume_l * p.chemical_energy_j_per_mg_per_l
        p_opt_out = p.reemit_fraction * p_abs
        p_thermal = p_abs - p_ac_power - p_mech_power - p_chem_power - p_opt_out
        if p_thermal < 0.0:
            p_thermal = 0.0

        # Heat equation step (thermal flow only)
        temp_k = domains.thermal_step(
            temp_k, p_thermal, dt, p.heat_capacity_j_per_k,
            p.loss_coeff_w_per_k, p.ambient_k)

        # Ledger integration
        e_in += p_opt * dt
        e_absorbed += p_abs * dt
        e_reflected += (p_opt - p_abs) * dt
        e_thermal += p_thermal * dt
        e_thermal_lost += p.loss_coeff_w_per_k * (temp_k - p.ambient_k) * dt
        e_acoustic += p_ac_power * dt
        e_mech += p_mech_power * dt
        e_chem += p_chem_power * dt
        e_opt_out += p_opt_out * dt

        # Channels
        out["AI0"][i] = p_opt
        out["AI1"][i] = p_ac
        acoustic[i] = p_ac
        gas_pressure[i] = domains.ideal_gas_pressure(
            p.gas_moles, temp_k, p.gas_volume_m3)
        out["AI2"][i] = gas_pressure[i]
        out["AI3"][i] = temp_k
        out["AI4"][i] = water_k
        out["AI5"][i] = field
        out["AI6"][i] = co2_ppm
        out["AI7"][i] = do_mg
        out["AI8"][i] = headspace_o2
        out["AI9"][i] = x
        out["AI14"][i] = field / p.coil_constant_t_per_a if p.coil_constant_t_per_a else 0.0
        out["DIO0"][i] = 1.0 if (phase in ("steady", "modulation") and p_opt > 0) else 0.0

    # Lock-in channels are computed from the acoustic channel afterwards.
    from terracell.instruments import lockin_demodulate
    lx, ly, lr, lphase = lockin_demodulate(
        acoustic, time, p.modulation_freq_hz)
    out["AI10"] = lx
    out["AI11"] = ly
    out["AI12"] = lr
    out["AI13"] = lphase

    e_thermal_stored = p.heat_capacity_j_per_k * (temp_k - p.ambient_k)
    thermal_residual = e_thermal - (e_thermal_stored + e_thermal_lost)
    ledger = {
        "e_in_j": e_in,
        "e_absorbed_j": e_absorbed,
        "e_reflected_j": e_reflected,
        "e_thermal_j": e_thermal,
        "e_thermal_stored_j": e_thermal_stored,
        "e_thermal_lost_j": e_thermal_lost,
        "e_acoustic_j": e_acoustic,
        "e_mechanical_j": e_mech,
        "e_chemical_j": e_chem,
        "e_optical_out_j": e_opt_out,
        "thermal_residual_j": thermal_residual,
        "total_accounted_j": (
            e_reflected + e_thermal_stored + e_thermal_lost + e_acoustic
            + e_mech + e_chem + e_opt_out),
        "closure_residual_j": e_in - (
            e_reflected + e_thermal_stored + e_thermal_lost + e_acoustic
            + e_mech + e_chem + e_opt_out),
    }

    return {
        "time": time,
        "channels": out,
        "ledger": ledger,
        "params": p.as_dict(),
        "scenario": scenario,
        "phases": PHASES,
        "tau_thermal_s": tau_thermal,
        "resonant_freq_hz": domains.resonant_frequency(
            p.stiffness_n_per_m, p.mass_kg),
    }
