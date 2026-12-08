"""Rebuild all RiboTriad manuscript figures (Mode C, Stage M2) from frozen results/ JSONs.

Usage (any Python with matplotlib >= 3.8 + numpy; built with micromamba env `chimera`):
    cd scripts && PYTHONDONTWRITEBYTECODE=1 python build_all_figures.py
"""
from __future__ import annotations

import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "plot_fig1_hierarchy.py",
    "plot_fig2_negative_controls.py",
    "plot_fig3_concordance.py",
    "plot_fig4_replication.py",
    "plot_fig5_synthetic_calibration.py",
    "plot_edfig1_governance.py",
]

if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(HERE))
    for s in SCRIPTS:
        runpy.run_path(str(HERE / s), run_name="__main__")
