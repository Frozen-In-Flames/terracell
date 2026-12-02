"""The TerraCell analysis stack.

Fits each transformation's coupling coefficient from the HDF5 log, with
bootstrap confidence intervals, plus Granger directionality tests and
energy accounting. This is a clean reimplementation of the analysis steps
in the design; the code shown in the source article was degraded
(broken loops, mangled definitions, a bootstrap that added fresh noise
to a fitted value instead of refitting resamples) and is not copied.

Dependency tiers (graceful degradation, per the design):
- scipy present: curve fitting via scipy.optimize.curve_fit.
- scipy absent: stdlib least-squares fits (linear regression and a
  log-linearised thermal fit; a grid search for the Henry ODE fit).
  The report states which tier ran.
- statsmodels present: Granger causality tests.
- statsmodels absent: lagged cross-correlation fallback, labeled as
  the fallback, never as a Granger result.

Fits recover the simulator's known input coefficients from the logged
(simulated) data. The fit quality is a test of the analysis code, not a
measurement of nature.
"""

import math

import numpy as np

try:
    from scipy.optimize import curve_fit as _scipy_curve_fit
    from scipy.signal import lfilter as _scipy_lfilter
    HAS_SCIPY = True
except ImportError:
    _scipy_curve_fit = None
    _scipy_lfilter = None
    HAS_SCIPY = False

try:
    from statsmodels.tsa.stattools import grangercausalitytests as _granger
    HAS_STATSMODELS = True
except ImportError:
    _granger = None
    HAS_STATSMODELS = False

GAS_CONSTANT = 8.314462618


# ---------------------------------------------------------------------------
# Small stdlib fitting helpers
# ---------------------------------------------------------------------------

def _linfit(x, y):
    """Ordinary least squares y = a + b x. Returns (intercept, slope)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 2:
        raise ValueError("need at least 2 points to fit, got %d" % len(x))
    xm = x.mean()
    ym = y.mean()
    sxx = float(((x - xm) ** 2).sum())
    if sxx == 0.0:
        raise ValueError("degenerate fit: x has zero variance")
    b = float(((x - xm) * (y - ym)).sum() / sxx)
    a = float(ym - b * xm)
    return a, b


def _linfit_origin(x, y):
    """Least squares y = b x (through the origin). Returns slope b."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sxx = float((x ** 2).sum())
    if sxx == 0.0:
        raise ValueError("degenerate fit: x is all zero")
    return float((x * y).sum() / sxx)


def _residuals(y, yhat):
    return np.asarray(y, dtype=float) - np.asarray(yhat, dtype=float)


def _exp_filter(x, tau, dt, y0):
    """First-order exponential filter: y' = (x - y)/tau, y(0) = y0.

    Exact for piecewise-constant input. Uses scipy.signal.lfilter when
    available, else an explicit loop (fits run on downsampled data, so
    the loop is short).
    """
    x = np.asarray(x, dtype=float)
    a = math.exp(-dt / tau)
    if _scipy_lfilter is not None:
        zi = [y0 - (1.0 - a) * x[0]]
        y, _ = _scipy_lfilter([1.0 - a], [1.0, -a], x, zi=zi)
        return y
    y = np.empty_like(x)
    prev = y0
    for i, xi in enumerate(x):
        prev = a * prev + (1.0 - a) * xi
        y[i] = prev
    return y


# ---------------------------------------------------------------------------
# Bootstrap (resample residuals and refit: the correct procedure)
# ---------------------------------------------------------------------------

def bootstrap_ci(fit_fn, x, y, n_boot=500, seed=0, alpha=0.05):
    """Bootstrap confidence interval for a fit function.

    fit_fn(x, y) -> scalar estimate. Residuals from the fitted model are
    resampled and added back to the fitted values; each resample is
    refit. Returns (estimate, low, high). Raises ValueError when the
    data are degenerate.
    """
    rng = np.random.default_rng(seed)
    est = fit_fn(x, y)
    yhat = _fitted_values(fit_fn, x, y, est)
    resid = _residuals(y, yhat)
    if len(resid) < 3:
        raise ValueError("need at least 3 points for a bootstrap, got %d" % len(resid))
    boots = []
    for _ in range(n_boot):
        y_star = yhat + rng.choice(resid, size=len(resid), replace=True)
        try:
            boots.append(fit_fn(x, y_star))
        except ValueError:
            continue
    if len(boots) < 10:
        raise ValueError("too few successful bootstrap refits")
    boots = np.array(boots)
    lo, hi = np.quantile(boots, [alpha / 2.0, 1.0 - alpha / 2.0])
    return float(est), float(lo), float(hi)


def _fitted_values(fit_fn, x, y, est):
    """Reconstruct fitted values for a fit function that returns a scalar.

    fit_fn must be one of the module's _fit_* helpers, which stash their
    last fitted values on the function object.
    """
    if getattr(fit_fn, "_last_yhat", None) is None:
        raise ValueError("fit function did not record fitted values")
    return fit_fn._last_yhat


# ---------------------------------------------------------------------------
# The seven transformation fits. Each fit_* returns a dict with
# estimate, ci_low, ci_high, true (simulator input), recovered (bool),
# method, and notes.
# ---------------------------------------------------------------------------

def _golden_min(f, a, b, tol=1e-7, max_iter=100):
    """Golden-section minimisation of a unimodal f on [a, b]."""
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(max_iter):
        if abs(b - a) < tol:
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
    x = 0.5 * (a + b)
    return x, f(x)


def _phase_mask(time, t0, t1):
    return (time >= t0) & (time < t1)


def _downsample(time, *series, stride=10):
    idx = np.arange(0, len(time), stride)
    return (time[idx],) + tuple(s[idx] for s in series)


def fit_thermal(run, n_boot=500, seed=0):
    """Fit absorber temperature rise and time constant, recover alpha.

    Model: T(t) = T_amb + rise * (1 - exp(-(t - t0)/tau)) over the
    steady phase. t0 is a free parameter (the lamp ramps over 0.10-0.20
    s, so the equivalent step time sits inside the ramp). alpha =
    rise * k_loss / P_opt is the EFFECTIVE thermal absorptivity: the
    temperature only sees the thermal share of the absorbed power, the
    re-emitted, acoustic, mechanical, and chemical shares go elsewhere.
    The comparison value is therefore the effective absorptivity
    computed independently from the logged temperature by inverting
    the heat equation, P_th = C_th dT/dt + k_loss (T - T_amb),
    averaged over the steady phase. The raw absorptivity parameter is
    reported alongside for reference.
    """
    t, temp = run["time"], run["channels"]["AI3"]
    p = run["params"]
    t_amb = p["ambient_k"]
    if p["optical_power_w"] <= 0:
        raise ValueError("cannot fit a thermal response without optical power")
    mask = _phase_mask(t, 0.20, 0.50)
    td, tempd = _downsample(t[mask], temp[mask], stride=5)

    def model(tt, rise, tau, t0):
        return t_amb + rise * (1.0 - np.exp(-(tt - t0) / tau))

    def sse_for(params):
        rise, tau, t0 = params
        return float(((model(td, rise, tau, t0) - tempd) ** 2).sum())

    if HAS_SCIPY:
        popt, _ = _scipy_curve_fit(
            model, td, tempd, p0=[30.0, 0.08, 0.15],
            bounds=([0.0, 1e-4, 0.08], [1000.0, 10.0, 0.20]), maxfev=20000)
        rise, tau, t0 = (float(v) for v in popt)
        yhat = model(td, rise, tau, t0)
    else:
        # Stdlib fallback: grid over the equivalent step time, then a
        # log-linearised fit of rise and tau at the best t0.
        best = None
        for t0_try in np.linspace(0.10, 0.20, 11):
            rise_try = float(tempd[-1] - t_amb) / max(
                1e-9, 1.0 - math.exp(-(td[-1] - t0_try) / 0.08))
            gap = rise_try - (tempd - t_amb)
            ok = gap > 0.05 * rise_try
            if ok.sum() < 3:
                continue
            a, b = _linfit(td[ok], np.log(gap[ok]))
            if b >= 0:
                continue
            tau_try = float(-1.0 / b)
            sse = float(((model(td, rise_try, tau_try, t0_try) - tempd) ** 2).sum())
            if best is None or sse < best[0]:
                best = (sse, rise_try, tau_try, float(t0_try))
        if best is None:
            raise ValueError("degenerate thermal fit: temperature barely moved")
        _, rise, tau, t0 = best
        yhat = model(td, rise, tau, t0)

    alpha = rise * p["loss_coeff_w_per_k"] / p["optical_power_w"]

    # Effective thermal absorptivity from the energy-balance inversion.
    steady = _phase_mask(t, 0.25, 0.50)
    ts, temps = _downsample(t[steady], temp[steady], stride=5)
    dtdt = np.gradient(temps, ts)
    p_th = p["heat_capacity_j_per_k"] * dtdt + p["loss_coeff_w_per_k"] * (temps - t_amb)
    alpha_eff = float(np.mean(p_th)) / p["optical_power_w"]

    def fit_fn(tt, yy):
        if HAS_SCIPY:
            popt, _ = _scipy_curve_fit(
                model, tt, yy, p0=[rise, tau, t0],
                bounds=([0.0, 1e-4, 0.08], [1000.0, 10.0, 0.20]), maxfev=20000)
            r, ta, t0f = (float(v) for v in popt)
        else:
            best = None
            for t0_try in np.linspace(0.10, 0.20, 11):
                r_try = float(yy[-1] - t_amb) / max(
                    1e-9, 1.0 - math.exp(-(tt[-1] - t0_try) / 0.08))
                gap = r_try - (yy - t_amb)
                ok = gap > 0.05 * r_try
                if ok.sum() < 3:
                    continue
                a, b = _linfit(tt[ok], np.log(gap[ok]))
                if b >= 0:
                    continue
                ta_try = float(-1.0 / b)
                sse = float(((model(tt, r_try, ta_try, t0_try) - yy) ** 2).sum())
                if best is None or sse < best[0]:
                    best = (sse, r_try, ta_try, float(t0_try))
            if best is None:
                raise ValueError("degenerate thermal fit in bootstrap refit")
            _, r, ta, t0f = best
        fit_fn._last_yhat = model(tt, r, ta, t0f)
        return r * p["loss_coeff_w_per_k"] / p["optical_power_w"]

    fit_fn._last_yhat = yhat
    est, lo, hi = bootstrap_ci(fit_fn, td, tempd, n_boot=n_boot, seed=seed)
    # Recovery allows a 1 percent systematic tolerance on top of the
    # bootstrap interval: the chemical power share varies with
    # temperature, so the thermal drive is not exactly constant and the
    # step-response model carries a small systematic bias. The
    # statistical interval alone would overstate the precision.
    systematic = 0.01 * abs(alpha_eff)
    return {
        "name": "thermal",
        "quantity": "effective thermal absorptivity alpha",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "rise_k": rise, "tau_s": tau, "t0_s": t0,
        "true": alpha_eff,
        "true_note": ("effective thermal absorptivity from the energy-balance "
                      "inversion of the logged temperature; raw absorptivity "
                      "parameter is %.3f" % p["absorptivity"]),
        "systematic_tolerance": systematic,
        "systematic_note": ("1 percent systematic tolerance: the chemical "
                            "power share varies with temperature, so the "
                            "step-response model has a small systematic bias"),
        "recovered": (lo - systematic) <= alpha_eff <= (hi + systematic),
        "method": "scipy curve_fit" if HAS_SCIPY else "stdlib grid + log-linearised fit",
        "n_points": int(len(td)),
    }


def fit_photoacoustic(run, n_boot=500, seed=0):
    """Fit the Gruneisen parameter from the modulated acoustic channel.

    During modulation, p_ac(t) = Gamma * beta * coupling * P_abs(t)
    * sin(2 pi f t). Regress p_ac on P_abs(t) * sin(2 pi f t) through
    the origin; slope / (beta * coupling) = Gamma.
    """
    t = run["time"]
    p = run["params"]
    p_opt = run["channels"]["AI0"]
    p_ac = run["channels"]["AI1"]
    f = p["modulation_freq_hz"]
    mask = _phase_mask(t, 0.50, 0.60)
    td, p_optd, p_acd = _downsample(t[mask], p_opt[mask], p_ac[mask], stride=2)
    alpha = p["absorptivity"]
    regressor = alpha * p_optd * np.sin(2.0 * math.pi * f * td)
    denom = p["beta_per_k"] * p["pa_coupling_pa_per_w"]

    def fit_fn(xx, yy):
        slope = _linfit_origin(xx, yy)
        fit_fn._last_yhat = slope * xx
        return slope / denom

    fit_fn._last_yhat = _linfit_origin(regressor, p_acd) * regressor
    est, lo, hi = bootstrap_ci(fit_fn, regressor, p_acd, n_boot=n_boot, seed=seed)
    return {
        "name": "photoacoustic",
        "quantity": "Gruneisen parameter Gamma",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "true": p["gruneisen"],
        "recovered": lo <= p["gruneisen"] <= hi,
        "method": "linear regression through the origin on the modulated acoustic channel",
        "n_points": int(len(td)),
    }


def fit_lorentz(run, n_boot=500, seed=0):
    """Fit the Lorentz coupling from displacement during the field sweep.

    x(t) = (k_lorentz / k_mech) * dT(t) * B(t). Regress x on dT * B;
    k_lorentz = slope * k_mech.
    """
    t = run["time"]
    p = run["params"]
    temp = run["channels"]["AI3"]
    field = run["channels"]["AI5"]
    disp = run["channels"]["AI9"]
    mask = _phase_mask(t, 0.60, 0.70)
    td, tempd, fieldd, dispd = _downsample(
        t[mask], temp[mask], field[mask], disp[mask], stride=2)
    regressor = (tempd - p["ambient_k"]) * fieldd

    def fit_fn(xx, yy):
        slope = _linfit_origin(xx, yy)
        fit_fn._last_yhat = slope * xx
        return slope * p["stiffness_n_per_m"]

    fit_fn._last_yhat = _linfit_origin(regressor, dispd) * regressor
    est, lo, hi = bootstrap_ci(fit_fn, regressor, dispd, n_boot=n_boot, seed=seed)
    return {
        "name": "lorentz",
        "quantity": "Lorentz coupling k_lorentz (N/K/T)",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "true": p["k_lorentz_n_per_k_t"],
        "recovered": lo <= p["k_lorentz_n_per_k_t"] <= hi,
        "method": "linear regression through the origin on displacement vs dT*B",
        "n_points": int(len(td)),
    }


def _do_model(t, temp, light_frac, s, tau, b0, p):
    """Dissolved oxygen from the Henry ODE with bio exchange.

    dDO/dt = (C_eq(T) - DO)/tau + bio(t),
    C_eq(T) = C0 + s*(T - T0),
    bio(t) = b0 * Q10^((T-T0)/10) * (2*light_frac - 1).
    """
    c_eq = p["do_ref_mg_per_l"] + s * (temp - p["ambient_k"])
    # Same Q10 factor as the simulator, capped at 2x.
    temp_factor = np.minimum(2.0 ** ((temp - p["ambient_k"]) / 10.0), 2.0)
    bio = b0 * temp_factor * (2.0 * light_frac - 1.0)
    dt = float(t[1] - t[0]) if len(t) > 1 else 1.0
    x = c_eq + bio * tau
    return _exp_filter(x, tau, dt, p["do_ref_mg_per_l"])


def fit_henry(run, n_boot=200, seed=0):
    """Fit dkH/dT (and gas tau, bio base rate) from dissolved oxygen.

    Nonlinear ODE fit of the DO time series given the measured
    temperature and light fraction. scipy: curve_fit; fallback: grid
    search over s with tau and b0 held at their design values.
    """
    t = run["time"]
    p = run["params"]
    temp = run["channels"]["AI3"]
    do = run["channels"]["AI7"]
    p_opt = run["channels"]["AI0"]
    light_frac = np.clip(p_opt / max(p["optical_power_w"], 1e-9), 0.0, 1.0)
    td, tempd, dod, lightd = _downsample(t, temp, do, light_frac, stride=10)

    def model(tt, s, tau, b0):
        return _do_model(tt, tempd, lightd, s, tau, b0, p)

    if HAS_SCIPY:
        popt, _ = _scipy_curve_fit(
            model, td, dod, p0=[p["dkh_dt_mg_per_l_k"], 1.0, p["bio_base_rate_mg_per_l_s"]],
            bounds=([-1.0, 0.05, -0.1], [1.0, 10.0, 0.1]), maxfev=20000)
        s, tau, b0 = (float(v) for v in popt)
        yhat = model(td, s, tau, b0)
    else:
        # Grid search over s, refined by golden-section minimisation,
        # with tau and b0 at design values.
        def sse_s(ss):
            y = model(td, float(ss), p["gas_tau_s"], p["bio_base_rate_mg_per_l_s"])
            return float(((y - dod) ** 2).sum())

        grid = np.linspace(-0.1, 0.0, 21)
        s_grid = float(grid[np.argmin([sse_s(g) for g in grid])])
        lo_b, hi_b = max(-1.0, s_grid - 0.005), min(0.0, s_grid + 0.005)
        s, _ = _golden_min(sse_s, lo_b, hi_b)
        tau, b0 = p["gas_tau_s"], p["bio_base_rate_mg_per_l_s"]
        yhat = model(td, s, tau, b0)

    def fit_fn(tt, yy):
        if HAS_SCIPY:
            popt, _ = _scipy_curve_fit(
                model, tt, yy, p0=[s, tau, b0],
                bounds=([-1.0, 0.05, -0.1], [1.0, 10.0, 0.1]), maxfev=20000)
            ss, tt_, bb = (float(v) for v in popt)
        else:
            def sse_star(ss):
                y = model(tt, float(ss), p["gas_tau_s"], p["bio_base_rate_mg_per_l_s"])
                return float(((y - yy) ** 2).sum())

            grid = np.linspace(-0.1, 0.0, 21)
            s_grid = float(grid[np.argmin([sse_star(g) for g in grid])])
            lo_b, hi_b = max(-1.0, s_grid - 0.005), min(0.0, s_grid + 0.005)
            ss, _ = _golden_min(sse_star, lo_b, hi_b)
            tt_, bb = p["gas_tau_s"], p["bio_base_rate_mg_per_l_s"]
        fit_fn._last_yhat = model(tt, ss, tt_, bb)
        return ss

    fit_fn._last_yhat = yhat
    est, lo, hi = bootstrap_ci(fit_fn, td, dod, n_boot=n_boot, seed=seed)
    return {
        "name": "henry",
        "quantity": "dkH/dT (mg/L/K)",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "tau_gas_s": tau, "bio_base_rate_mg_per_l_s": b0,
        "true": p["dkh_dt_mg_per_l_k"],
        "true_bio_rate": p["bio_base_rate_mg_per_l_s"],
        "recovered": lo <= p["dkh_dt_mg_per_l_k"] <= hi,
        "method": "scipy curve_fit of the Henry ODE" if HAS_SCIPY else "stdlib grid search of the Henry ODE",
        "n_points": int(len(td)),
    }


def fit_pneumatic(run, n_boot=500, seed=0):
    """Fit the pneumatic slope nR/V from gas pressure vs temperature.

    P = n R T / V, so regressing P on T gives slope nR/V.
    """
    t = run["time"]
    p = run["params"]
    temp = run["channels"]["AI3"]
    press = run["channels"]["AI2"]
    td, tempd, pressd = _downsample(t, temp, press, stride=10)

    def fit_fn(xx, yy):
        a, b = _linfit(xx, yy)
        fit_fn._last_yhat = a + b * xx
        return b

    fit_fn._last_yhat = _linfit(tempd, pressd)[0] + _linfit(tempd, pressd)[1] * tempd
    est, lo, hi = bootstrap_ci(fit_fn, tempd, pressd, n_boot=n_boot, seed=seed)
    true = p["gas_moles"] * GAS_CONSTANT / p["gas_volume_m3"]
    return {
        "name": "pneumatic",
        "quantity": "nR/V (Pa/K)",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "true": true,
        "recovered": lo <= true <= hi,
        "method": "linear regression of gas pressure on temperature",
        "n_points": int(len(td)),
    }


def fit_faraday(run, n_boot=500, seed=0):
    """Fit the Verdet constant from the Faraday rotation.

    The DAQ map has no polarimeter channel, so theta_F is a derived
    quantity computed from the measured field: theta_F = V * B * L.
    This fit verifies the analysis code path (a regression recovers a
    known coefficient from a derived series); it is NOT an independent
    measurement of Faraday rotation. The report says so.
    """
    t = run["time"]
    p = run["params"]
    field = run["channels"]["AI5"]
    td, fieldd = _downsample(t, field, stride=10)
    theta = p["verdet_rad_per_t_m"] * fieldd * p["faraday_path_m"]

    def fit_fn(xx, yy):
        slope = _linfit_origin(xx, yy)
        fit_fn._last_yhat = slope * xx
        return slope / p["faraday_path_m"]

    fit_fn._last_yhat = _linfit_origin(fieldd, theta) * fieldd
    est, lo, hi = bootstrap_ci(fit_fn, fieldd, theta, n_boot=n_boot, seed=seed)
    return {
        "name": "faraday",
        "quantity": "Verdet constant V (rad/T/m)",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "true": p["verdet_rad_per_t_m"],
        "recovered": lo <= p["verdet_rad_per_t_m"] <= hi,
        "method": "linear regression of derived Faraday rotation on measured field; derived quantity, not an independent measurement",
        "n_points": int(len(td)),
    }


def fit_medium_duality(run, n_boot=500, seed=0):
    """Fit the medium-duality slope dn/dc_s from temperature.

    n(T) and c_s(T) are both derived from the measured temperature via
    their stated linear laws, so this fit verifies the analysis code
    path (the correlation of two derived series); it is NOT an
    independent measurement of refractive index or sound speed.
    The report says so.
    """
    t = run["time"]
    p = run["params"]
    temp = run["channels"]["AI3"]
    td, tempd = _downsample(t, temp, stride=10)
    n_idx = p["ref_index"] + p["dn_dt_per_k"] * (tempd - p["ambient_k"])
    c_s = p["sound_speed_ref_m_per_s"] + p["dcs_dt_m_per_s_k"] * (tempd - p["ambient_k"])

    def fit_fn(xx, yy):
        a, b = _linfit(xx, yy)
        fit_fn._last_yhat = a + b * xx
        return b

    fit_fn._last_yhat = _linfit(c_s, n_idx)[0] + _linfit(c_s, n_idx)[1] * c_s
    est, lo, hi = bootstrap_ci(fit_fn, c_s, n_idx, n_boot=n_boot, seed=seed)
    true = p["dn_dt_per_k"] / p["dcs_dt_m_per_s_k"]
    return {
        "name": "medium_duality",
        "quantity": "dn/dc_s (s/m)",
        "estimate": est, "ci_low": lo, "ci_high": hi,
        "true": true,
        "recovered": lo <= true <= hi,
        "method": "linear regression of derived refractive index on derived sound speed; derived quantities, not independent measurements",
        "n_points": int(len(td)),
    }


FITTERS = (
    fit_thermal,
    fit_photoacoustic,
    fit_lorentz,
    fit_henry,
    fit_pneumatic,
    fit_faraday,
    fit_medium_duality,
)


def fit_all(run, n_boot=500, n_boot_henry=200, seed=0):
    """Fit all seven coupling coefficients. Returns a list of fit dicts."""
    results = []
    for fitter in FITTERS:
        nb = n_boot_henry if fitter is fit_henry else n_boot
        results.append(fitter(run, n_boot=nb, seed=seed))
    return results


# ---------------------------------------------------------------------------
# Directionality: Granger causality, with a lagged cross-correlation
# fallback when statsmodels is absent.
# ---------------------------------------------------------------------------

def _lagged_xcorr(a, b, max_lag=20):
    """Lagged cross-correlation between two series.

    Returns (best_lag, best_corr): the lag (in samples, positive means
    a leads b) with the largest absolute correlation.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = (a - a.mean()) / (a.std() or 1.0)
    b = (b - b.mean()) / (b.std() or 1.0)
    best_lag, best_corr = 0, 0.0
    for lag in range(-max_lag, max_lag + 1):
        if lag >= 0:
            aa, bb = a[: len(a) - lag or None], b[lag:]
        else:
            aa, bb = a[-lag:], b[: len(b) + lag or None]
        if len(aa) < 10:
            continue
        c = float(np.corrcoef(aa, bb)[0, 1])
        if abs(c) > abs(best_corr):
            best_lag, best_corr = lag, c
    return best_lag, best_corr


def directionality(run, maxlag=3):
    """Test directionality between domains.

    Pairs: optical power (AI0) -> temperature (AI3); temperature (AI3)
    -> acoustic envelope (AI12). With statsmodels, a Granger test; else
    a lagged cross-correlation fallback, labeled as such.
    """
    t = run["time"]
    pairs = (
        ("AI0", "AI3", "optical -> thermal"),
        ("AI3", "AI12", "thermal -> acoustic"),
    )
    results = []
    for ch_a, ch_b, label in pairs:
        td, a, b = _downsample(t, run["channels"][ch_a], run["channels"][ch_b], stride=10)
        data = np.column_stack([b, a])  # statsmodels tests col1 -> col0? see below
        # statsmodels grangercausalitytests(x, maxlag): tests whether the
        # second column Granger-causes the first. We want a -> b, so
        # pass [b, a]: does a Granger-cause b.
        if HAS_STATSMODELS:
            try:
                import contextlib
                import io
                with contextlib.redirect_stdout(io.StringIO()):
                    out = _granger(data, maxlag=maxlag)
                pvals = {int(lag): float(out[lag][0]["ssr_ftest"][1]) for lag in out}
                best_lag = min(pvals, key=pvals.get)
                results.append({
                    "pair": label,
                    "method": "Granger causality (statsmodels ssr F-test)",
                    "p_values_by_lag": pvals,
                    "best_lag": int(best_lag),
                    "best_p": pvals[best_lag],
                    "direction_found": pvals[best_lag] < 0.05,
                })
                continue
            except Exception as exc:  # fall through to the fallback
                fallback_note = "Granger test failed (%s); fell back to lagged cross-correlation" % exc
        else:
            fallback_note = "statsmodels not installed; lagged cross-correlation fallback"
        lag, corr = _lagged_xcorr(a, b)
        results.append({
            "pair": label,
            "method": "lagged cross-correlation fallback (NOT a Granger test)",
            "note": fallback_note,
            "best_lag_samples": int(lag),
            "best_corr": corr,
            "direction_found": corr > 0.3 and lag >= 0,
        })
    return results


# ---------------------------------------------------------------------------
# Energy accounting
# ---------------------------------------------------------------------------

def energy_accounting(run):
    """Energy accounting table from the run ledger.

    Returns rows (label, joules, share of input) and a closure verdict.
    The ledger closes by construction of the bookkeeping; this function
    checks the accounting code, not physics.
    """
    led = run["ledger"]
    e_in = led["e_in_j"]
    rows = [
        ("optical input", e_in, 1.0 if e_in else 0.0),
        ("reflected (not absorbed)", led["e_reflected_j"], led["e_reflected_j"] / e_in if e_in else 0.0),
        ("thermal stored", led["e_thermal_stored_j"], led["e_thermal_stored_j"] / e_in if e_in else 0.0),
        ("thermal lost to jacket", led["e_thermal_lost_j"], led["e_thermal_lost_j"] / e_in if e_in else 0.0),
        ("acoustic", led["e_acoustic_j"], led["e_acoustic_j"] / e_in if e_in else 0.0),
        ("mechanical", led["e_mechanical_j"], led["e_mechanical_j"] / e_in if e_in else 0.0),
        ("chemical", led["e_chemical_j"], led["e_chemical_j"] / e_in if e_in else 0.0),
        ("re-emitted optical", led["e_optical_out_j"], led["e_optical_out_j"] / e_in if e_in else 0.0),
    ]
    residual = led["closure_residual_j"]
    rel = abs(residual) / e_in if e_in else abs(residual)
    return {
        "rows": rows,
        "closure_residual_j": residual,
        "relative_closure_error": rel,
        "closes": rel < 1e-3,
        "tolerance": 1e-3,
        "note": "Accounting check on simulated inputs: the ledger closes by construction of the bookkeeping code. This is a test of the accounting code, not a measurement of physics.",
    }
