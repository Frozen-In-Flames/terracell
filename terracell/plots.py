"""Publication figures for the TerraCell demo run.

Optional tier: requires matplotlib. Every figure is labeled SIMULATED.
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def make_plots(run, fits, outdir):
    t = run["time"]
    ch = run["channels"]
    plt.rcParams["figure.figsize"] = (10, 8)

    fig, axes = plt.subplots(4, 1, sharex=True)
    axes[0].plot(t, ch["AI0"], label="optical power (W)")
    axes[0].plot(t, ch["AI3"] - 293.15, label="sample temp rise (K)")
    axes[0].set_ylabel("optical / thermal")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[1].plot(t, ch["AI1"], label="acoustic (Pa)")
    axes[1].plot(t, ch["AI12"], label="lock-in R (Pa)")
    axes[1].set_ylabel("acoustic")
    axes[1].legend(loc="upper right", fontsize=8)
    axes[2].plot(t, ch["AI5"] * 1000, label="B field (mT)")
    axes[2].plot(t, ch["AI9"] * 1e9, label="displacement (nm)")
    axes[2].set_ylabel("magnetic / mech.")
    axes[2].legend(loc="upper right", fontsize=8)
    axes[3].plot(t, ch["AI7"], label="dissolved O2 (mg/L)")
    axes[3].plot(t, ch["AI6"], label="CO2 (ppm)")
    axes[3].set_ylabel("gas")
    axes[3].set_xlabel("time (s)")
    axes[3].legend(loc="upper right", fontsize=8)
    fig.suptitle("TerraCell demo run (SIMULATED DATA)")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "channels.png"), dpi=120)
    plt.close(fig)

    # Fitted coefficients vs simulator inputs.
    names = [f["quantity"] for f in fits]
    est = np.array([f["estimate"] for f in fits])
    lo = np.array([f["ci_low"] for f in fits])
    hi = np.array([f["ci_high"] for f in fits])
    true = np.array([f["true"] for f in fits])
    # Normalise by the true value so seven different units share one axis.
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(true != 0, est / true, np.nan)
        rlo = np.where(true != 0, lo / true, np.nan)
        rhi = np.where(true != 0, hi / true, np.nan)
    fig, ax = plt.subplots()
    y = np.arange(len(names))
    ax.errorbar(ratio, y,
                xerr=[np.maximum(ratio - rlo, 0.0), np.maximum(rhi - ratio, 0.0)],
                fmt="o", capsize=4)
    ax.axvline(1.0, color="gray", linestyle="--", label="simulator input (= 1.0)")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("fitted value / simulator input")
    ax.set_title("Coupling-coefficient recovery (SIMULATED DATA)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fits.png"), dpi=120)
    plt.close(fig)
    return ["channels.png", "fits.png"]
