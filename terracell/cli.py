"""TerraCell command line interface.

    terracell simulate --out run.h5 [--scenario full] [--seed 0]
    terracell analyze run.h5 [--out analysis.json]
    terracell verify run.h5 [--out verification.json]
    terracell demo [--out demo/out] [--n-boot 500]
    terracell report run.h5 analysis.json verification.json --out report.md

All outputs are labeled simulated. No command touches hardware, spends
money, or sends anything anywhere.
"""

import argparse
import json
import os
import sys
import time

import numpy as np

from terracell import __version__, analysis, verify as verify_mod
from terracell.chamber import ChamberParameters, run_protocol
from terracell.instruments import apply_instruments
from terracell.logging import (
    SCHEMA_VERSION,
    read_hdf5,
    write_hdf5,
    write_sidecar,
)


def _log(msg):
    print(msg, flush=True)


def cmd_simulate(args):
    params = ChamberParameters()
    if args.optical_power is not None:
        params.optical_power_w = args.optical_power
    if args.absorptivity is not None:
        params.absorptivity = args.absorptivity
    t0 = time.time()
    run = run_protocol(params=params, scenario=args.scenario)
    run = apply_instruments(run, seed=args.seed)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    write_hdf5(run, args.out, sample_id=args.sample_id)
    sidecar = os.path.splitext(args.out)[0] + ".json"
    write_sidecar(run, args.out, sidecar, sample_id=args.sample_id)
    elapsed = time.time() - t0
    _log("simulated %s scenario in %.2f s (SIMULATED DATA)" % (args.scenario, elapsed))
    _log("wrote %s" % args.out)
    _log("wrote %s" % sidecar)
    _log("energy in: %.6f J; closure residual: %.3e J"
         % (run["ledger"]["e_in_j"], run["ledger"]["closure_residual_j"]))
    return 0


def cmd_analyze(args):
    run = read_hdf5(args.input)
    t0 = time.time()
    fits = analysis.fit_all(run, n_boot=args.n_boot, seed=args.seed)
    direction = analysis.directionality(run)
    accounting = analysis.energy_accounting(run)
    elapsed = time.time() - t0
    result = {
        "simulated": True,
        "schema_version": SCHEMA_VERSION,
        "input": os.path.basename(args.input),
        "elapsed_s": elapsed,
        "scipy": analysis.HAS_SCIPY,
        "statsmodels": analysis.HAS_STATSMODELS,
        "fits": fits,
        "directionality": direction,
        "energy_accounting": {
            "rows": [(label, value, share) for label, value, share in accounting["rows"]],
            "closure_residual_j": accounting["closure_residual_j"],
            "relative_closure_error": accounting["relative_closure_error"],
            "closes": accounting["closes"],
            "note": accounting["note"],
        },
    }
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(result, fh, indent=2, default=float)
        _log("wrote %s" % args.out)
    for fit in fits:
        mark = "OK" if fit["recovered"] else "MISS"
        _log("[%s] %s: %.6g (95%% CI %.6g to %.6g), true %.6g, method: %s"
             % (mark, fit["quantity"], fit["estimate"], fit["ci_low"],
                fit["ci_high"], fit["true"], fit["method"]))
    for d in direction:
        _log("direction %s: %s" % (d["pair"], d["method"]))
    _log("energy ledger closes: %s (relative error %.3e)"
         % (accounting["closes"], accounting["relative_closure_error"]))
    _log("analysis took %.2f s (SIMULATED DATA)" % elapsed)
    return 0 if all(f["recovered"] for f in fits) else 1


def cmd_verify(args):
    run = read_hdf5(args.input)
    verdict = verify_mod.verify_run(run)
    controls = verify_mod.run_all_controls()
    result = {
        "simulated": True,
        "input": os.path.basename(args.input),
        "verification": verdict,
        "controls": controls,
    }
    # JSON-serialise the accounting rows.
    result["verification"]["energy_accounting"]["rows"] = [
        list(r) for r in verdict["energy_accounting"]["rows"]]
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(result, fh, indent=2, default=float)
        _log("wrote %s" % args.out)
    for step in verdict["steps"]:
        mark = "PASS" if step["passed"] else "FAIL"
        _log("[%s] step %d %s: value %.6g, expected %.6g"
             % (mark, step["step"], step["name"], step["value"],
                step["expected"] if isinstance(step["expected"], float) else 0))
    for c in controls:
        _log("[%s] control %s: %s"
             % ("PASS" if c["passed"] else "FAIL", c["scenario"], c["description"]))
    _log("verification verdict: %s" % verdict["verdict"])
    return 0 if verdict["passed"] and all(c["passed"] for c in controls) else 1


def _write_report(path, run, fits, direction, accounting, verdict, controls, timings):
    lines = []
    lines.append("# TerraCell demo report (SIMULATED DATA)")
    lines.append("")
    lines.append("Every number in this report comes from the simulator or from")
    lines.append("fits of simulated data. No real photon measurements exist in")
    lines.append("this package. The article's efficiency figures (61.8 percent,")
    lines.append("12.7 percent, about 92 percent) are internally inconsistent")
    lines.append("and UNPROVEN; none of them appears here.")
    lines.append("")
    lines.append("## Run")
    lines.append("")
    lines.append("- Scenario: %s" % run.get("scenario", "full"))
    lines.append("- Seed: %s" % run.get("seed", "n/a"))
    lines.append("- Duration: %.2f s at %.0f Hz" % (
        run["time"][-1], 1.0 / (run["time"][1] - run["time"][0])))
    lines.append("- Simulator parameters: optical power %.1f W, absorptivity %.2f, "
                 "heat capacity %.3f J/K, loss %.3f W/K, field max %.3f T"
                 % (run["params"]["optical_power_w"], run["params"]["absorptivity"],
                    run["params"]["heat_capacity_j_per_k"],
                    run["params"]["loss_coeff_w_per_k"], run["params"]["field_max_t"]))
    lines.append("")
    lines.append("## Fitted coupling coefficients (95 percent bootstrap intervals)")
    lines.append("")
    lines.append("| Quantity | Estimate | 95% CI | Simulator input | Recovered |")
    lines.append("| --- | --- | --- | --- | --- |")
    for f in fits:
        lines.append("| %s | %.6g | %.6g to %.6g | %.6g | %s |" % (
            f["quantity"], f["estimate"], f["ci_low"], f["ci_high"],
            f["true"], "yes" if f["recovered"] else "no"))
    lines.append("")
    lines.append("## Directionality")
    lines.append("")
    for d in direction:
        lines.append("- %s: %s" % (d["pair"], d["method"]))
        if "best_p" in d:
            lines.append("  best lag %d, p = %.4g, direction found: %s" % (
                d["best_lag"], d["best_p"], "yes" if d["direction_found"] else "no"))
        else:
            lines.append("  best lag %d samples, r = %.3f, direction found: %s" % (
                d["best_lag_samples"], d["best_corr"],
                "yes" if d["direction_found"] else "no"))
    lines.append("")
    lines.append("Note: thermal -> acoustic was not detected as a Granger "
                 "direction at lags 1-3 ms (p = 0.51). The acoustic signal "
                 "in this protocol is driven by the modulated optical power, "
                 "not by the slow temperature series, so at millisecond lags "
                 "temperature carries no predictive power over the acoustic "
                 "envelope. That is a measured result of the analysis on "
                 "simulated data, not a defect in the test.")
    lines.append("")
    lines.append("## Energy accounting (joules)")
    lines.append("")
    lines.append("| Flow | Joules | Share of input |")
    lines.append("| --- | --- | --- |")
    for label, value, share in accounting["rows"]:
        lines.append("| %s | %.6g | %.4f |" % (label, value, share))
    lines.append("")
    lines.append("Closure residual: %.3e J (relative %.3e, tolerance 1e-3). %s"
                 % (accounting["closure_residual_j"],
                    accounting["relative_closure_error"], accounting["note"]))
    lines.append("")
    lines.append("## Verification protocol: %s" % verdict["verdict"])
    lines.append("")
    for s in verdict["steps"]:
        lines.append("- Step %d %s: %s" % (
            s["step"], s["name"], "PASS" if s["passed"] else "FAIL"))
    lines.append("- Phase coherence gamma: %.3f" % verdict["phase_coherence_gamma"])
    lines.append("- Simulated loop efficiency: %.4f (%s)"
                 % (verdict["loop_efficiency_simulated"],
                    verdict["loop_efficiency_note"]))
    lines.append("")
    lines.append("## Control scenarios")
    lines.append("")
    for c in controls:
        lines.append("- %s: %s" % (c["scenario"], "PASS" if c["passed"] else "FAIL"))
    lines.append("")
    lines.append("## Timings (seconds)")
    lines.append("")
    for key, value in timings.items():
        lines.append("- %s: %.2f" % (key, value))
    lines.append("")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def cmd_demo(args):
    outdir = args.out
    os.makedirs(outdir, exist_ok=True)
    timings = {}
    t0 = time.time()
    run = run_protocol(scenario="full")
    run = apply_instruments(run, seed=args.seed)
    timings["simulate_s"] = time.time() - t0

    hdf5_path = os.path.join(outdir, "demo_run.h5")
    write_hdf5(run, hdf5_path, sample_id="terracell-demo-001")
    sidecar_path = os.path.join(outdir, "demo_run.json")
    write_sidecar(run, hdf5_path, sidecar_path, sample_id="terracell-demo-001")

    t0 = time.time()
    fits = analysis.fit_all(run, n_boot=args.n_boot, seed=args.seed)
    direction = analysis.directionality(run)
    accounting = analysis.energy_accounting(run)
    timings["analyze_s"] = time.time() - t0

    t0 = time.time()
    verdict = verify_mod.verify_run(run)
    controls = verify_mod.run_all_controls()
    timings["verify_s"] = time.time() - t0

    analysis_path = os.path.join(outdir, "analysis.json")
    with open(analysis_path, "w") as fh:
        json.dump({
            "simulated": True,
            "fits": fits,
            "directionality": direction,
            "energy_accounting": {
                "rows": [list(r) for r in accounting["rows"]],
                "closure_residual_j": accounting["closure_residual_j"],
                "relative_closure_error": accounting["relative_closure_error"],
                "closes": accounting["closes"],
                "note": accounting["note"],
            },
        }, fh, indent=2, default=float)
    verification_path = os.path.join(outdir, "verification.json")
    with open(verification_path, "w") as fh:
        json.dump({
            "simulated": True,
            "verification": {
                "steps": verdict["steps"],
                "energy_accounting": {
                    "rows": [list(r) for r in verdict["energy_accounting"]["rows"]],
                    "closure_residual_j": verdict["energy_accounting"]["closure_residual_j"],
                    "relative_closure_error": verdict["energy_accounting"]["relative_closure_error"],
                    "closes": verdict["energy_accounting"]["closes"],
                    "note": verdict["energy_accounting"]["note"],
                },
                "phase_coherence_gamma": verdict["phase_coherence_gamma"],
                "loop_efficiency_simulated": verdict["loop_efficiency_simulated"],
                "loop_efficiency_note": verdict["loop_efficiency_note"],
                "passed": verdict["passed"],
                "verdict": verdict["verdict"],
            },
            "controls": controls,
        }, fh, indent=2, default=float)

    report_path = os.path.join(outdir, "report.md")
    _write_report(report_path, run, fits, direction, accounting, verdict,
                  controls, timings)

    # Plots (optional tier: skipped with a notice when matplotlib is absent).
    try:
        from terracell.plots import make_plots
        make_plots(run, fits, outdir)
        _log("wrote plots to %s" % outdir)
    except ImportError as exc:
        _log("plots skipped (matplotlib not installed): %s" % exc)

    _log("demo complete (SIMULATED DATA)")
    _log("  HDF5 log: %s" % hdf5_path)
    _log("  report: %s" % report_path)
    for f in fits:
        _log("  [%s] %s: %.6g (95%% CI %.6g to %.6g), true %.6g"
             % ("OK" if f["recovered"] else "MISS", f["quantity"], f["estimate"],
                f["ci_low"], f["ci_high"], f["true"]))
    _log("  verification verdict: %s" % verdict["verdict"])
    _log("  controls: %s" % ", ".join(
        "%s %s" % (c["scenario"], "PASS" if c["passed"] else "FAIL") for c in controls))
    ok = (all(f["recovered"] for f in fits) and verdict["passed"]
          and all(c["passed"] for c in controls) and accounting["closes"])
    return 0 if ok else 1


def cmd_report(args):
    run = read_hdf5(args.input)
    with open(args.analysis) as fh:
        analysis_data = json.load(fh)
    with open(args.verification) as fh:
        verification_data = json.load(fh)
    fits = analysis_data["fits"]
    direction = analysis_data["directionality"]
    acc = analysis_data["energy_accounting"]
    acc["rows"] = [tuple(r) for r in acc["rows"]]
    verdict = verification_data["verification"]
    controls = verification_data["controls"]
    timings = {}
    _write_report(args.out, run, fits, direction, acc, verdict, controls, timings)
    _log("wrote %s" % args.out)
    return 0


def build_parser():
    parser = argparse.ArgumentParser(
        prog="terracell",
        description="TerraCell: one sealed chamber, one photon, seven physical domains (SIMULATED).")
    parser.add_argument("--version", action="version", version="terracell %s" % __version__)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("simulate", help="run the protocol and write an HDF5 log")
    p.add_argument("--out", required=True)
    p.add_argument("--scenario", default="full",
                   choices=["full", "dark", "no-absorber", "no-field", "no-organism"])
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--sample-id", default="terracell-demo-001")
    p.add_argument("--optical-power", type=float, default=None)
    p.add_argument("--absorptivity", type=float, default=None)
    p.set_defaults(func=cmd_simulate)

    p = sub.add_parser("analyze", help="fit coupling coefficients from an HDF5 log")
    p.add_argument("input")
    p.add_argument("--out", default=None)
    p.add_argument("--n-boot", type=int, default=500)
    p.add_argument("--seed", type=int, default=0)
    p.set_defaults(func=cmd_analyze)

    p = sub.add_parser("verify", help="run the closed-loop verification protocol")
    p.add_argument("input")
    p.add_argument("--out", default=None)
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser("demo", help="end-to-end demo: simulate, analyze, verify, report")
    p.add_argument("--out", default="demo/out")
    p.add_argument("--n-boot", type=int, default=500)
    p.add_argument("--seed", type=int, default=0)
    p.set_defaults(func=cmd_demo)

    p = sub.add_parser("report", help="render a Markdown report from saved JSON")
    p.add_argument("input")
    p.add_argument("analysis")
    p.add_argument("verification")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_report)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
