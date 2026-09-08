#!/usr/bin/env python3
"""V-18: regenerate the figure of each part from its own results."""
import os
import subprocess
import sys

CASE = os.path.dirname(os.path.abspath(__file__))
for part in ("q1_threading", "q2_drift", "q3_anchor"):
    d = os.path.join(CASE, part)
    if not os.path.exists(os.path.join(d, "plot.py")):
        continue
    print(f"--- {part}")
    subprocess.run([sys.executable, "plot.py"], cwd=d, check=False)
