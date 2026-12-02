"""HDF5 logging in the article's schema, plus JSON sidecars and checksums.

Schema (per the design): one group per channel under /channels, each with
a float32 data array and a float64 time array, plus per-channel metadata
attributes (units, instrument, sample rate). File attributes carry the
run metadata: sample id, date, optical power, modulation frequency,
magnetic field max, and the SIMULATED flag. A JSON sidecar carries the
same metadata plus the SHA256 of the HDF5 file, per the article's
storage spec.

Requires h5py (Tier 1). If h5py is absent the writer raises an
ImportError with install instructions; the rest of the package still
imports and the simulator still runs.
"""

import hashlib
import json
import os
from datetime import datetime, timezone

try:
    import h5py
except ImportError:  # pragma: no cover - exercised in the fallback test
    h5py = None

import numpy as np

from terracell.chamber import CHANNELS

SCHEMA_VERSION = "1.0"


def require_h5py():
    if h5py is None:
        raise ImportError(
            "h5py is required for HDF5 logging. Install it with: "
            "pip install h5py"
        )


def write_hdf5(run, path, sample_id="terracell-demo-001"):
    """Write a run (from terracell.chamber.run_protocol, optionally with
    instruments applied) to HDF5. Returns the path written."""
    require_h5py()
    params = run["params"]
    time = np.asarray(run["time"], dtype=np.float64)
    with h5py.File(path, "w") as f:
        f.attrs["schema_version"] = SCHEMA_VERSION
        f.attrs["simulated"] = True
        f.attrs["simulated_label"] = "SIMULATED DATA - no real photon measurements"
        f.attrs["chamber"] = "TerraCell 2 cubic metre sealed chamber"
        f.attrs["framework"] = "AHETF (Aries Hilton Energy Transduction Framework)"
        f.attrs["sample_id"] = sample_id
        f.attrs["date"] = datetime.now(timezone.utc).isoformat()
        f.attrs["scenario"] = run.get("scenario", "full")
        f.attrs["optical_power_w"] = float(params["optical_power_w"])
        f.attrs["modulation_frequency_hz"] = float(params["modulation_freq_hz"])
        f.attrs["magnetic_field_max_t"] = float(params["field_max_t"])
        f.attrs["seed"] = int(run.get("seed", -1))
        f.attrs["duration_s"] = float(time[-1])
        f.attrs["sample_rate_hz"] = float(1.0 / (time[1] - time[0])) if len(time) > 1 else 0.0
        grp = f.create_group("channels")
        for ch_id, (signal_name, units, instrument) in CHANNELS.items():
            ch = grp.create_group(ch_id)
            ch.create_dataset("data", data=np.asarray(
                run["channels"][ch_id], dtype=np.float32))
            ch.create_dataset("time", data=time)
            ch.attrs["signal"] = signal_name
            ch.attrs["units"] = units
            ch.attrs["instrument"] = instrument
        # Ledger as a group of scalar datasets.
        led = f.create_group("ledger")
        for key, value in run["ledger"].items():
            led.create_dataset(key, data=float(value))
            led[key].attrs["units"] = "J"
        # Parameters as a group of scalar datasets.
        par = f.create_group("parameters")
        for key, value in params.items():
            par.create_dataset(key, data=float(value))
    return path


def read_hdf5(path):
    """Read an HDF5 log back into a run-shaped dict."""
    require_h5py()
    with h5py.File(path, "r") as f:
        attrs = {k: f.attrs[k] for k in f.attrs}
        channels = {}
        time = None
        for ch_id in f["channels"]:
            ch = f["channels"][ch_id]
            channels[ch_id] = np.asarray(ch["data"][:], dtype=float)
            time = np.asarray(ch["time"][:], dtype=float)
        ledger = {k: float(f["ledger"][k][()]) for k in f["ledger"]}
        params = {k: float(f["parameters"][k][()]) for k in f["parameters"]}
    return {
        "time": time,
        "channels": channels,
        "ledger": ledger,
        "params": params,
        "attrs": attrs,
        "scenario": attrs.get("scenario", "full"),
    }


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sidecar(run, hdf5_path, sidecar_path, sample_id="terracell-demo-001"):
    """Write the JSON sidecar: experiment metadata plus the HDF5 checksum."""
    checksum = sha256_file(hdf5_path)
    sidecar = {
        "sample_id": sample_id,
        "schema_version": SCHEMA_VERSION,
        "simulated": True,
        "simulated_label": "SIMULATED DATA - no real photon measurements",
        "chamber": "TerraCell 2 cubic metre sealed chamber",
        "framework": "AHETF (Aries Hilton Energy Transduction Framework)",
        "scenario": run.get("scenario", "full"),
        "seed": int(run.get("seed", -1)),
        "duration_s": float(run["time"][-1]),
        "hdf5_file": os.path.basename(hdf5_path),
        "hdf5_sha256": checksum,
        "channels": {
            ch_id: {"signal": sig, "units": units, "instrument": inst}
            for ch_id, (sig, units, inst) in CHANNELS.items()
        },
        "ledger_j": {k: float(v) for k, v in run["ledger"].items()},
        "parameters": {k: float(v) for k, v in run["params"].items()},
    }
    with open(sidecar_path, "w") as fh:
        json.dump(sidecar, fh, indent=2)
    return sidecar_path
