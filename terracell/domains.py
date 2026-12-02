"""The seven physical domains of TerraCell.

Each function implements one governing equation from the design, in its
strongest true form, with stated and adjustable parameters. These are
forward models for a simulator: they compute what a domain would do given
an input, they do not measure anything real.

The seven domains, in the order a photon's energy visits them:

    optical -> thermal -> acoustic -> magnetic -> gaseous -> mechanical
    -> biological -> (re-emitted) optical

Parameter values below are the simulator's own stated defaults. They are
NOT the article's numbers: every numeric result in the source article is
internally inconsistent and is recorded as UNPROVEN in the README and in
BUILD-REPORT.md. Nothing here is carried over from the article as fact.
"""

import math

DOMAINS = (
    "optical",
    "thermal",
    "acoustic",
    "magnetic",
    "gaseous",
    "mechanical",
    "biological",
)

# ---------------------------------------------------------------------------
# Optical: absorption of incident light by the absorber plate.
#   H = alpha * I          (absorbed power, W)
# ---------------------------------------------------------------------------


def optical_absorption(optical_power_w, absorptivity):
    """Absorbed power in watts from incident optical power.

    Raises ValueError on unphysical inputs (negative power, absorptivity
    outside [0, 1]).
    """
    if optical_power_w < 0:
        raise ValueError("optical power must be >= 0, got %r" % optical_power_w)
    if not 0.0 <= absorptivity <= 1.0:
        raise ValueError("absorptivity must be in [0, 1], got %r" % absorptivity)
    return absorptivity * optical_power_w


# ---------------------------------------------------------------------------
# Thermal: lumped heat equation for the absorber plate.
#   C_th dT/dt = P_abs - k_loss (T - T_amb)
#   Steady state: dT = P_abs / k_loss ; time constant tau = C_th / k_loss.
# ---------------------------------------------------------------------------


def thermal_steady_rise(absorbed_power_w, loss_coeff_w_per_k):
    if loss_coeff_w_per_k <= 0:
        raise ValueError("loss coefficient must be > 0")
    if absorbed_power_w < 0:
        raise ValueError("absorbed power must be >= 0")
    return absorbed_power_w / loss_coeff_w_per_k


def thermal_time_constant(heat_capacity_j_per_k, loss_coeff_w_per_k):
    if heat_capacity_j_per_k <= 0 or loss_coeff_w_per_k <= 0:
        raise ValueError("heat capacity and loss coefficient must be > 0")
    return heat_capacity_j_per_k / loss_coeff_w_per_k


def thermal_step(temp_k, absorbed_power_w, dt_s, heat_capacity_j_per_k,
                 loss_coeff_w_per_k, ambient_k):
    """One explicit Euler step of the lumped heat equation."""
    if dt_s <= 0:
        raise ValueError("dt must be > 0")
    dTdt = (absorbed_power_w - loss_coeff_w_per_k * (temp_k - ambient_k)) / heat_capacity_j_per_k
    return temp_k + dTdt * dt_s


def thermal_response(t_s, t_ambient_k, rise_k, tau_s):
    """Analytic step response T(t) = T_amb + rise * (1 - exp(-t/tau))."""
    if tau_s <= 0:
        raise ValueError("tau must be > 0")
    return t_ambient_k + rise_k * (1.0 - math.exp(-t_s / tau_s))


# ---------------------------------------------------------------------------
# Acoustic: photoacoustic generation.
#   Driven wave equation with a Gruneisen source term. At low frequency
#   the pressure amplitude is proportional to Gruneisen parameter,
#   thermal expansion, and absorbed power:
#       p = Gamma * beta * P_abs * modulation_depth
#   (phenomenological form; the proportionality is the claimed coupling).
# ---------------------------------------------------------------------------


def photoacoustic_amplitude(gruneisen, beta_per_k, absorbed_power_w,
                            modulation_depth=1.0, coupling_pa_per_w=1.0):
    if absorbed_power_w < 0:
        raise ValueError("absorbed power must be >= 0")
    if not 0.0 <= modulation_depth <= 1.0:
        raise ValueError("modulation depth must be in [0, 1]")
    return gruneisen * beta_per_k * absorbed_power_w * modulation_depth * coupling_pa_per_w


# ---------------------------------------------------------------------------
# Magnetic: Lorentz electromechanical actuation.
#   f = J_th x B, with thermoelectric current density proportional to the
#   temperature gradient. Phenomenological form:
#       F = k_lorentz * dT * B
#   and Faraday rotation: theta_F = V * B * L.
# ---------------------------------------------------------------------------


def lorentz_force(k_lorentz_n_per_k_t, temp_gradient_k, field_t):
    if field_t < 0:
        raise ValueError("magnetic field magnitude must be >= 0")
    return k_lorentz_n_per_k_t * temp_gradient_k * field_t


def faraday_rotation(verdet_rad_per_t_m, field_t, path_length_m):
    if field_t < 0:
        raise ValueError("magnetic field magnitude must be >= 0")
    if path_length_m < 0:
        raise ValueError("path length must be >= 0")
    return verdet_rad_per_t_m * field_t * path_length_m


def magnetocaloric_shift(slope_k_per_t, field_t):
    """Temperature shift linear in field (first-order magnetocaloric term)."""
    return slope_k_per_t * field_t


# ---------------------------------------------------------------------------
# Gaseous: thermodynamic solubility, Henry's law with thermal forcing.
#   C_eq(T) = k_H(T) * p_g ; linearised: C(T) = C0 + dkH_dT * (T - T0).
#   Sound speed and refractive index shift with temperature and density
#   (medium parameter duality): dn/dT and dc_s/dT are correlated.
# ---------------------------------------------------------------------------


def henry_concentration(temp_k, ref_temp_k, ref_conc_mg_per_l, dkh_dt_mg_per_l_k):
    return ref_conc_mg_per_l + dkh_dt_mg_per_l_k * (temp_k - ref_temp_k)


def refractive_index(temp_k, ref_temp_k, ref_index, dn_dt_per_k):
    return ref_index + dn_dt_per_k * (temp_k - ref_temp_k)


def sound_speed(temp_k, ref_temp_k, ref_speed_m_per_s, dcs_dt_m_per_s_k):
    return ref_speed_m_per_s + dcs_dt_m_per_s_k * (temp_k - ref_temp_k)


# ---------------------------------------------------------------------------
# Mechanical: pneumatic-mechanical equivalence.
#   P V = n R T for the gas pocket; linearised harmonic oscillator for
#   the diaphragm: m x'' + c x' + k x = F, with resonant frequency
#   f0 = (1 / 2 pi) sqrt(k / m). Displacement from a static force:
#   x = F / k.
# ---------------------------------------------------------------------------


def resonant_frequency(stiffness_n_per_m, mass_kg):
    if stiffness_n_per_m <= 0 or mass_kg <= 0:
        raise ValueError("stiffness and mass must be > 0")
    return math.sqrt(stiffness_n_per_m / mass_kg) / (2.0 * math.pi)


def static_displacement(force_n, stiffness_n_per_m):
    if stiffness_n_per_m <= 0:
        raise ValueError("stiffness must be > 0")
    return force_n / stiffness_n_per_m


def ideal_gas_pressure(n_mol, temp_k, volume_m3, gas_constant=8.314462618):
    if volume_m3 <= 0:
        raise ValueError("volume must be > 0")
    if temp_k <= 0:
        raise ValueError("temperature must be > 0 K")
    return n_mol * gas_constant * temp_k / volume_m3


# ---------------------------------------------------------------------------
# Biological: respiration module as a gas-exchange oscillator.
#   A photosynthetic culture draws down CO2 and releases O2 while lit,
#   and respires (the reverse) in the dark. Rates scale with light and
#   with temperature (Q10 style factor). This is a gas-exchange model
#   only; no biofilm is cultured here.
# ---------------------------------------------------------------------------


def bio_exchange_rate(light_fraction, temp_k, ref_temp_k=293.15,
                      base_rate_mg_per_l_s=0.0, q10=2.0):
    """Net O2 release rate in mg/L/s; positive means net photosynthesis.

    light_fraction in [0, 1]. With no organism the base rate is 0 and
    the exchange is exactly zero.
    """
    if not 0.0 <= light_fraction <= 1.0:
        raise ValueError("light fraction must be in [0, 1]")
    if base_rate_mg_per_l_s == 0.0:
        return 0.0
    # Q10 temperature factor, capped at 2x: beyond that the culture
    # leaves its physiological range and the model stops extrapolating.
    temp_factor = min(q10 ** ((temp_k - ref_temp_k) / 10.0), 2.0)
    # Photosynthesis while lit, respiration (negative) in the dark.
    return base_rate_mg_per_l_s * temp_factor * (2.0 * light_fraction - 1.0)
