#!/bin/sh
# TerraCell end-to-end demo: simulate the article's protocol, fit all
# seven coupling coefficients with bootstrap intervals, run the
# directionality tests, the energy accounting, the closed-loop
# verification protocol, and the four control scenarios.
# All outputs are SIMULATED DATA.
set -e
cd "$(dirname "$0")/.."
export PYTHONPATH="$HOME/.local/lib/python3.12/site-packages:$PYTHONPATH"
python3 -m terracell.cli demo --out demo/out --n-boot "${N_BOOT:-500}" --seed 0
