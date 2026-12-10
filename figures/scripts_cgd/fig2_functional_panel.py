#!/usr/bin/env python3
"""Figure 2 (CGD): Panoramic comparison of Delta NH and individual N-H bond lengths across all verified models.

Reads data/revision/master_summary.json and data/revision/stage2/c6c_crystal.json to compare
M1 (B3LYP, B3LYP-D3(BJ), CAM-B3LYP-D3(BJ) vacuum), M2 (crystal-frame eps=1 and eps=78.36),
M3 (6,223-charge Madelung embedded hybrid, zero continuum), and M4 (periodic optB88-vdW & PBE-D3(BJ)).
Supports `--mock` for layout testing.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cgd_style as st

REPO = Path(__file__).resolve().parents[4]
DEFAULT_MASTER = REPO / "data" / "revision" / "master_summary.json"
DEFAULT_C6C = REPO / "data" / "revision" / "stage2" / "c6c_crystal.json"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig2_functional_panel"


def mock_data():
    return {
        "models": [
            (r"M1 CAM-B3LYP-D3 ($\varepsilon=1$)", 1.06353, 1.04262, +0.02091, "vac"),
            (r"M1 B3LYP ($\varepsilon=1$)", 1.06280, 1.04423, +0.01857, "vac"),
            (r"M1 B3LYP-D3 ($\varepsilon=1$)", 1.06174, 1.04424, +0.01750, "vac"),
            (r"M2 Crystal-frame ($\varepsilon=1$)", 1.05670, 1.04749, +0.00921, "vac_cf"),
            (r"M2 Crystal-frame ($\varepsilon=78.4$)", 1.03906, 1.05455, -0.01549, "pcm"),
            ("M3 Embedded hybrid\n(6,223 charges, no PCM)", 1.03664, 1.05215, -0.01551, "cryst"),
            ("M4 Periodic optB88-vdW", 1.04884, 1.06812, -0.01929, "cryst"),
            ("M4 Periodic PBE-D3(BJ)", 1.05175, 1.07439, -0.02265, "cryst"),
        ]
    }


def extract_data(master: dict, c6c_path: Path):
    opts = master.get("cluster_stage2_opts") or {}
    c6c_pts = (json.loads(c6c_path.read_text()).get("points") or {}) if c6c_path.exists() else {}
    c10 = ((master.get("c10_embedded") or {}).get("models") or {}).get("lowdin", {}).get("pyscf_hopt") or {}
    pq = master.get("periodic_qe") or {}

    def _g(rec):
        g = (rec or {}).get("geometry", rec) or {}
        return (g.get("d_N5_H5_A"), g.get("d_N4_H4A_A"), g.get("dNH_A"))

    def _qe(rec):
        g = (rec or {}).get("geometry") or {}
        return (g.get("N5_H5_A"), g.get("N4_H4A_A"), g.get("dNH_A"))

    return {
        "models": [
            (r"M1 CAM-B3LYP-D3 ($\varepsilon=1$)", *_g(opts.get("c4_gas")), "vac"),
            (r"M1 B3LYP ($\varepsilon=1$)", *_g(opts.get("c2_gas")), "vac"),
            (r"M1 B3LYP-D3 ($\varepsilon=1$)", *_g(opts.get("c3_gas")), "vac"),
            (r"M2 Crystal-frame ($\varepsilon=1$)", *_g(c6c_pts.get("1.0")), "vac_cf"),
            (r"M2 Crystal-frame ($\varepsilon=78.4$)", *_g(c6c_pts.get("78.3553")), "pcm"),
            ("M3 Embedded hybrid\n(no PCM)", *_g(c10), "cryst"),
            ("M4 Periodic optB88-vdW", *_qe(pq.get("p1b_optb88")), "cryst"),
            ("M4 Periodic PBE-D3(BJ)", *_qe(pq.get("p1_relax")), "cryst"),
        ]
    }


def _u_minus(s: str) -> str:
    return s.replace("-", "\u2212")


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    rows = data["models"]
    labels = [r[0] for r in rows]
    y = np.arange(len(labels))
    d5 = [r[1] for r in rows]
    d4 = [r[2] for r in rows]
    dnh_mA = [r[3] * 1000.0 for r in rows]
    cat_cols = {
        "vac": st.OI["vermilion"],
        "vac_cf": st.OI["orange"],
        "pcm": st.OI["blue"],
        "cryst": st.OI["green"],
    }
    colors = [cat_cols[r[4]] for r in rows]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(st.DOUBLE_W, 3.35), sharey=True,
                                   gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.12})

    # Panel (a): Diverging Delta NH bars (mA)
    ax1.axvline(0.0, color=st.OI["grey"], ls="--", lw=0.85, zorder=1)
    ax1.axhline(3.5, color=st.OI["lightgrey"], ls=":", lw=0.95, zorder=1)
    ax1.barh(y, dnh_mA, height=0.56, color=colors, edgecolor="#222222", lw=0.5, zorder=3)
    for idx, val in enumerate(dnh_mA):
        txt = _u_minus(f"{val:+.1f}")
        if val >= 0:
            ax1.text(val + 0.9, idx, txt, va="center", ha="left", fontsize=6.2, color=colors[idx], fontweight="bold")
        else:
            ax1.text(val - 0.9, idx, txt, va="center", ha="right", fontsize=6.2, color=colors[idx], fontweight="bold")

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=6.4)
    ax1.set_ylim(len(labels) - 0.35, -0.75)
    ax1.set_xlim(-31.5, 29.5)
    ax1.set_xlabel(r"$\Delta\mathrm{NH} = d(\mathrm{N5–H5}) - d(\mathrm{N4–H4A})$ (mÅ)")
    ax1.text(14.0, -0.52, r"N5–H5$\cdots$O7$^-$ longer", fontsize=6.2, color=st.OI["vermilion"], ha="center", fontweight="bold")
    ax1.text(-15.5, -0.52, r"N4–H4A$\cdots$N6 longer", fontsize=6.2, color=st.OI["green"], ha="center", fontweight="bold")
    ax1.set_title(r"$\mathbf{(a)}$ Donor-load inversion across M1–M4", loc="left", fontsize=7.7, pad=8)

    # Panel (b): Individual N-H bond lengths (dumbbell showing asymmetric crossover + GGA shift)
    ax2.axhline(3.5, color=st.OI["lightgrey"], ls=":", lw=0.95, zorder=1)
    for idx, (v5, v4) in enumerate(zip(d5, d4)):
        ax2.plot([v4, v5], [idx, idx], color="#cccccc", lw=2.0, zorder=2)
        ax2.scatter(v5, idx, color=st.OI["vermilion"], s=36, zorder=4,
                    label=r"$d(\mathrm{N5–H5})$" if idx == 0 else None)
        ax2.scatter(v4, idx, color=st.OI["blue"], marker="s", s=34, zorder=4,
                    label=r"$d(\mathrm{N4–H4A})$" if idx == 0 else None)
    ax2.set_xlim(1.031, 1.080)
    ax2.set_xlabel(r"Covalent bond length $d(\mathrm{N–H})$ (Å)")
    leg = ax2.legend(loc="center right", bbox_to_anchor=(0.985, 0.44), fontsize=6.4, frameon=True,
                     facecolor="white", edgecolor=st.OI["grey"], framealpha=1.0)
    leg.get_frame().set_linewidth(0.5)
    ax2.set_title(r"$\mathbf{(b)}$ Individual N–H bond lengths", loc="left", fontsize=7.7, pad=8)

    if is_mock:
        fig.text(0.99, 0.01, "MOCK LAYOUT TEST", fontsize=6.5, color=st.OI["vermilion"],
                 ha="right", va="bottom", fontweight="bold")
    return st.save_fig(fig, out_stem, dpi=st.DPI_LINE)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    ap.add_argument("--c6c", type=Path, default=DEFAULT_C6C)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args(argv)
    data = mock_data() if args.mock else extract_data(json.loads(args.master.read_text()), args.c6c)
    paths = plot(data, args.out, is_mock=args.mock)
    print(f"[Fig 2] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
