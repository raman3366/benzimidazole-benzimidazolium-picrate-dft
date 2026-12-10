#!/usr/bin/env python3
"""Orchestrator for the Crystal Growth & Design (CGD) 7-figure + TOC suite.

Usage:
  tools/paper-env/bin/python papers/btp/figures/scripts_cgd/make_cgd_figures.py --fig1
  tools/paper-env/bin/python papers/btp/figures/scripts_cgd/make_cgd_figures.py --mock --out-dir /tmp/cgd_figs_mock
  tools/paper-env/bin/python papers/btp/figures/scripts_cgd/make_cgd_figures.py --all
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
FIG_DIR = REPO / "papers" / "btp" / "figures"

SCRIPTS = [
    ("fig1", "fig1_crystal_motif.py", "fig1_crystal_motif", False),
    ("fig2", "fig2_functional_panel.py", "fig2_functional_panel", True),
    ("fig3", "fig3_dielectric_crossover.py", "fig3_dielectric_crossover", True),
    ("fig4", "fig4_dvr_potentials.py", "fig4_dvr_potentials", True),
    ("fig5", "fig5_periodic_crystal.py", "fig5_periodic_crystal", True),
    ("fig6", "fig6_bcp_energetics.py", "fig6_bcp_energetics", True),
    ("fig7", "fig7_vibrations.py", "fig7_vibrations", True),
    ("toc", "fig_toc_cgd.py", "fig_toc_cgd", True),
]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig1", action="store_true", help="Build only real Figure 1 from BTP.cif")
    ap.add_argument("--all", action="store_true", help="Build all 7 figures + TOC from master_summary.json")
    ap.add_argument("--mock", action="store_true", help="Smoke-test Figures 2-7 + TOC with mock data (requires /tmp out-dir)")
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args(argv)

    if args.mock:
        out_dir = args.out_dir or Path("/tmp/cgd_figs_mock")
        if not str(out_dir.resolve()).startswith("/tmp"):
            raise SystemExit("Refusing --mock write outside /tmp (use --out-dir /tmp/...)")
        targets = [s for s in SCRIPTS if s[3]]
    elif args.fig1:
        out_dir = args.out_dir or FIG_DIR
        targets = [SCRIPTS[0]]
    elif args.all:
        out_dir = args.out_dir or FIG_DIR
        targets = SCRIPTS
    else:
        ap.print_help()
        return 2

    out_dir.mkdir(parents=True, exist_ok=True)
    for tag, script, stem, supports_mock in targets:
        cmd = [sys.executable, str(HERE / script), "--out", str(out_dir / stem)]
        if args.mock and supports_mock:
            cmd.append("--mock")
        r = subprocess.run(cmd, capture_output=True, text=True)
        sys.stdout.write(r.stdout)
        if r.stderr:
            sys.stderr.write(r.stderr)
        if r.returncode != 0:
            return r.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
