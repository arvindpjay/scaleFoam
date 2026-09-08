#!/usr/bin/env python3
"""Regenerate every figure of this case.

The case-folder standard asks for one plot.py per case.  The figures are
produced by the scripts named below, which are kept because other documents
reference them by name; this file is the single entry point.  Every figure is
saved as .png and .pdf beside this file, with a non-interactive backend.
"""
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

SCRIPTS = ["plot_w04_results.py", "plot_twall_options.py"]

for name in SCRIPTS:
    path = HERE / name
    if not path.is_file():
        continue
    print(f"--- {name} ---")
    sys.argv = [str(path)]
    runpy.run_path(str(path), run_name="__main__")
