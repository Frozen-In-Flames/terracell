"""The closed-loop verification protocol and the control scenarios.

Verification path (the design's own path):
    E_light -> E_heat -> E_sound -> E_motion -> E_magnetic
    -> E_chemical -> E_optical

Seven protocol steps, run on a simulated run: light injection, thermal
tracking to steady state, photoacoustic excitation (lock-in), thermomagnetic
coupling (field sweep), gas response, mechanical resonance, optical
re-emission. The verdict is PASS when every step's check holds on the
simulated data and the energy ledger closes within tolerance.

Control scenarios (the design's own controls): dark, no absorber,
no field, no organism. Each has an expected zero, and the check asserts
it. A control that fails to show its expected zero fails the run.
"""

import math

import numpy as np

from terracell import analysis
from terracell.chamber import CHANNELS, run_protocol
from terracell.instruments import apply_instruments


def _phase_mask(time, t0, t1):
    return (time >= t0) & (time < t1)


def _mean_in_phase(run, channel, t0, t1):
    t = run["time"]
    mask = _phase_mask(t, t0, t1)
    return float(np.mean(run["channels"][channel][mask]))


def _max_in_phase(run, channel, t0, t1):
    t = run["time"]
    mask = _phase_mask(t, t0, t1)
    return float(np.max(np.abs(run["channels"][channel][mask])))


def _phase_coherence(run):
    """Phase coherence index gamma: correlation between the optical
    input series and the acoustic waveform over the modulation phase.
    A classical correlation statistic on simulated energy series; it
    is not the quantum coherence of the AQL lab."""
    t = run["time"]
    mask = _phase_mask(t, 0.50, 0.60)
    a = run["channels"]["AI0"][mask]
    b = run["channels"]["AI1"][mask]
    if a.std() == 0 or b.std() == 0:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def verify_run(run):
    """Run the seven verification steps on a run. Returns the verdict dict."""
    t = run["time"]
    p = run["params"]
    led = run["ledger"]
    steps = []

    # Step 1: light injection. Optical power reaches full power in steady phase.
    p_steady = _mean_in_phase(run, "AI0", 0.20, 0.50)
    steps.append({
        "step": 1, "name": "light injection",
        "check": "mean optical power in steady phase equals lamp power",
        "value": p_steady, "expected": p["optical_power_w"],
        "passed": abs(p_steady - p["optical_power_w"]) < 0.05 * p["optical_power_w"],
    })

    # Step 2: thermal tracking to steady state.
    t_end_steady = _mean_in_phase(run, "AI3", 0.45, 0.50)
    rise = t_end_steady - p["ambient_k"]
    expected_rise = p["absorptivity"] * p["optical_power_w"] / p["loss_coeff_w_per_k"]
    steps.append({
        "step": 2, "name": "thermal tracking to steady state",
        "check": "absorber temperature rise approaches P_abs / k_loss",
        "value": rise, "expected": expected_rise,
        "passed": abs(rise - expected_rise) < 0.10 * expected_rise,
    })

    # Step 3: photoacoustic excitation (lock-in).
    lockin_r = _mean_in_phase(run, "AI12", 0.50, 0.60)
    expected_pa = (p["gruneisen"] * p["beta_per_k"] * p["absorptivity"]
                   * p["optical_power_w"] * p["pa_coupling_pa_per_w"])
    steps.append({
        "step": 3, "name": "photoacoustic excitation (lock-in)",
        "check": "lock-in R during modulation matches the photoacoustic amplitude",
        "value": lockin_r, "expected": expected_pa,
        "passed": abs(lockin_r - expected_pa) < 0.15 * expected_pa,
    })

    # Step 4: thermomagnetic coupling (field sweep).
    disp_sweep = _max_in_phase(run, "AI9", 0.60, 0.70)
    expected_disp = (p["k_lorentz_n_per_k_t"] * rise * p["field_max_t"]
                     / p["stiffness_n_per_m"])
    steps.append({
        "step": 4, "name": "thermomagnetic coupling (field sweep)",
        "check": "peak displacement during the sweep matches Lorentz prediction",
        "value": disp_sweep, "expected": expected_disp,
        "passed": abs(disp_sweep - expected_disp) < 0.20 * max(expected_disp, 1e-12),
    })

    # Step 5: gas response (DO and CO2 vs temperature).
    do_end = _mean_in_phase(run, "AI7", 0.65, 0.70)
    do_change = do_end - p["do_ref_mg_per_l"]
    steps.append({
        "step": 5, "name": "gas response (DO and CO2 vs temperature)",
        "check": "dissolved oxygen falls as temperature rises (Henry's law sign)",
        "value": do_change, "expected": "negative",
        "passed": do_change < 0,
    })

    # Step 6: mechanical resonance (diaphragm).
    f0 = run.get("resonant_freq_hz")
    if f0 is None:
        from terracell.domains import resonant_frequency
        f0 = resonant_frequency(p["stiffness_n_per_m"], p["mass_kg"])
    steps.append({
        "step": 6, "name": "mechanical resonance (diaphragm)",
        "check": "diaphragm resonant frequency from stiffness and mass is positive and finite",
        "value": f0, "expected": "positive",
        "passed": f0 > 0 and math.isfinite(f0),
    })

    # Step 7: optical re-emission.
    e_out = led["e_optical_out_j"]
    expected_out = p["reemit_fraction"] * led["e_absorbed_j"]
    steps.append({
        "step": 7, "name": "optical re-emission",
        "check": "re-emitted optical energy equals the re-emission fraction of absorbed energy",
        "value": e_out, "expected": expected_out,
        "passed": abs(e_out - expected_out) < 0.05 * max(expected_out, 1e-12),
    })

    # Energy bookkeeping and phase coherence.
    accounting = analysis.energy_accounting(run)
    gamma = _phase_coherence(run)
    loop_efficiency = (
        (led["e_optical_out_j"] + led["e_thermal_stored_j"] + led["e_thermal_lost_j"])
        / led["e_in_j"] if led["e_in_j"] else 0.0
    )
    all_steps = all(s["passed"] for s in steps)
    passed = bool(all_steps and accounting["closes"])
    return {
        "steps": steps,
        "energy_accounting": accounting,
        "phase_coherence_gamma": gamma,
        "loop_efficiency_simulated": loop_efficiency,
        "loop_efficiency_note": (
            "Simulated loop efficiency from the simulator's own energy "
            "partition. It is NOT the article's 61.8 / 12.7 / ~92 percent "
            "figures, which are internally inconsistent and UNPROVEN."),
        "passed": passed,
        "verdict": "PASS" if passed else "FAIL",
    }


# ---------------------------------------------------------------------------
# Control scenarios
# ---------------------------------------------------------------------------

CONTROL_EXPECTATIONS = {
    "dark": {
        "description": "lamp off: no signal in any domain",
        "checks": [
            ("AI0", 0.0, 1e-9, "optical power is zero"),
            ("AI1", 0.0, 1e-9, "acoustic signal is zero"),
            # The organism still respires in the dark, releasing up to
            # 0.035 W of heat, so the temperature may rise at most
            # 0.14 K above ambient (respiration-heat bound).
            ("AI3", 293.15, 0.2, "sample temperature stays at ambient within the respiration-heat bound"),
            ("AI9", 0.0, 1e-12, "displacement is zero"),
        ],
    },
    "no-absorber": {
        "description": "reflective surface: photoacoustic signal absent",
        "checks": [
            ("AI1", 0.0, 1e-9, "acoustic signal is zero"),
            ("AI3", 293.15, 0.2, "sample temperature stays at ambient within the respiration-heat bound"),
        ],
    },
    "no-field": {
        "description": "coils off: magnetomechanical and magneto-optical signals absent",
        "checks": [
            ("AI5", 0.0, 1e-12, "magnetic field is zero"),
            ("AI9", 0.0, 1e-12, "displacement is zero"),
        ],
    },
    "no-organism": {
        "description": "no organism: biological gas-exchange signal absent",
        "checks": [
            ("AI7", None, None, "dissolved oxygen follows Henry's law only (bio rate zero)"),
        ],
    },
}


def run_control(scenario, seed=0):
    """Run one control scenario and check its expected zeros.

    Returns a dict with per-check results and an overall pass flag.
    Checks run on the clean (noise-free) simulator output, so the
    expected zeros are exact.
    """
    run = run_protocol(scenario=scenario)
    p = run["params"]
    spec = CONTROL_EXPECTATIONS[scenario]
    checks = []
    for channel, expected, tol, description in spec["checks"]:
        if scenario == "no-organism" and channel == "AI7":
            # With no organism, DO must equal the pure Henry response:
            # simulate the same run with bio forced off is the run
            # itself, so check the bio term is zero via the ledger:
            # chemical energy must be zero.
            value = run["ledger"]["e_chemical_j"]
            passed = abs(value) < 1e-12
            checks.append({
                "channel": channel, "description": description,
                "value": value, "expected": 0.0, "passed": passed,
            })
            continue
        series = run["channels"][channel]
        value = float(np.max(np.abs(series - expected))) if channel != "AI3" else float(
            np.max(np.abs(series - p["ambient_k"])))
        checks.append({
            "channel": channel, "description": description,
            "value": value, "expected": expected, "passed": value <= tol,
        })
    return {
        "scenario": scenario,
        "description": spec["description"],
        "checks": checks,
        "passed": all(c["passed"] for c in checks),
    }


def run_all_controls(seed=0):
    """Run all four control scenarios."""
    return [run_control(s, seed=seed) for s in
            ("dark", "no-absorber", "no-field", "no-organism")]
