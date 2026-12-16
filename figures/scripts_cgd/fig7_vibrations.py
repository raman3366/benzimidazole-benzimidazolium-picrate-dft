#!/usr/bin/env python3
"""Figure 7 (CGD; Chemical Physics labels 15 Dec 2026): N-H stretching splitting, M1 gas -> M2 crystal PCM, vs FTIR.

Reads data/revision/stage2/c7a_dvr_c3_gas.json and data/revision/p1_local/c7a_dvr_p1_crystal.json
(90 B3LYP-D3(BJ)/6-311++G(d,p) SPs) and compares with Jagadesan et al. (2019) reported FTIR bands
(with explicit unit-cell mismatch caveat). Supports `--mock`.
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
DEFAULT_C3_DVR = REPO / "data" / "revision" / "stage2" / "c7a_dvr_c3_gas.json"
DEFAULT_P1_DVR = REPO / "data" / "revision" / "p1_local" / "c7a_dvr_p1_crystal.json"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig7_vibrations"


def mock_data():
    return {
        "rows": [
            (r"M1 Harmonic ($m_\mathrm{H}$, $\varepsilon=1$)", 2585.4, 2860.1),
            (r"M1 1D DVR ($m_\mathrm{H}$, $\varepsilon=1$)", 2151.7, 2528.3),
            (r"M1 1D DVR ($\mu_{\mathrm{NH}}$, $\varepsilon=1$)", 2223.0, 2608.7),
            (r"M2-P 1D DVR ($m_\mathrm{H}$, $\varepsilon=1$)", 2381.0, 2367.6),
            (r"M2-P Harmonic ($m_\mathrm{H}$, $\varepsilon=78.4$)", 2964.5, 2592.3),
            (r"M2-P 1D DVR ($m_\mathrm{H}$, $\varepsilon=78.4$)", 2654.3, 2085.8),
            (r"M2-P 1D DVR ($\mu_{\mathrm{NH}}$, $\varepsilon=78.4$)", 2738.8, 2154.0),
        ],
        "exp_ftir": [3126.0, 3226.0, 3312.0],
    }


def extract_data(c3_path: Path, p1_path: Path):
    if not c3_path.exists() or not p1_path.exists():
        return None
    rc3 = json.loads(c3_path.read_text())
    rp1 = json.loads(p1_path.read_text())
    if rc3.get("status") != "ok" or rp1.get("status") != "ok":
        return None
    c5, c4 = rc3["scans"]["gas_N5_H5"], rc3["scans"]["gas_N4_H4A"]
    g5, g4 = rp1["scans"]["gas_N5_H5"], rp1["scans"]["gas_N4_H4A"]
    p5, p4 = rp1["scans"]["pcm_N5_H5"], rp1["scans"]["pcm_N4_H4A"]
    return {
        "rows": [
            (r"M1 Harmonic ($m_\mathrm{H}$, $\varepsilon=1$)",
             c5["dvr_proton_rigid"]["omega_harm_cm1"], c4["dvr_proton_rigid"]["omega_harm_cm1"]),
            (r"M1 1D DVR ($m_\mathrm{H}$, $\varepsilon=1$)",
             c5["dvr_proton_rigid"]["nu_0_1_cm1"], c4["dvr_proton_rigid"]["nu_0_1_cm1"]),
            (r"M1 1D DVR ($\mu_{\mathrm{NH}}$, $\varepsilon=1$)",
             c5["dvr_nh_reduced"]["nu_0_1_cm1"], c4["dvr_nh_reduced"]["nu_0_1_cm1"]),
            (r"M2-P 1D DVR ($m_\mathrm{H}$, $\varepsilon=1$)",
             g5["dvr_proton_rigid"]["nu_0_1_cm1"], g4["dvr_proton_rigid"]["nu_0_1_cm1"]),
            (r"M2-P Harmonic ($m_\mathrm{H}$, $\varepsilon=78.4$)",
             p5["dvr_proton_rigid"]["omega_harm_cm1"], p4["dvr_proton_rigid"]["omega_harm_cm1"]),
            (r"M2-P 1D DVR ($m_\mathrm{H}$, $\varepsilon=78.4$)",
             p5["dvr_proton_rigid"]["nu_0_1_cm1"], p4["dvr_proton_rigid"]["nu_0_1_cm1"]),
            (r"M2-P 1D DVR ($\mu_{\mathrm{NH}}$, $\varepsilon=78.4$)",
             p5["dvr_nh_reduced"]["nu_0_1_cm1"], p4["dvr_nh_reduced"]["nu_0_1_cm1"]),
        ],
        "exp_ftir": [3126.0, 3226.0, 3312.0],
    }


def _u_minus(s: str) -> str:
    return s.replace("-", "\u2212")


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    rows = data["rows"]
    labels = [r[0] for r in rows]
    y = np.arange(len(labels))

    fig, ax = plt.subplots(figsize=(st.ONE_HALF_W + 0.35, 3.35))

    ax.axhline(2.5, color=st.OI["lightgrey"], ls=":", lw=0.95, zorder=1)
    ax.axhline(3.5, color=st.OI["lightgrey"], ls=":", lw=0.95, zorder=1)

    for vexp in data["exp_ftir"]:
        ax.axvline(vexp, color=st.OI["green"], ls="--", lw=0.95, alpha=0.75, zorder=1)
    ax.text(3126, -0.78, "FTIR\n3126*", fontsize=5.9, color=st.OI["green"],
            ha="center", va="bottom", clip_on=False)
    ax.text(3226, -0.78, "FTIR\n3226*", fontsize=5.9, color=st.OI["green"],
            ha="center", va="bottom", clip_on=False)
    ax.text(3312, -0.78, "FTIR\n3312*", fontsize=5.9, color=st.OI["green"],
            ha="center", va="bottom", clip_on=False)

    for i, (_, v5, v4) in enumerate(rows):
        ax.plot([v4, v5], [i, i], color="#cccccc", lw=2.2, zorder=2)
        diff = v5 - v4
        if abs(diff) > 100:
            ax.text(0.5 * (v4 + v5), i - 0.19, _u_minus(f"{diff:+.0f}") + r" cm$^{-1}$",
                    ha="center", va="bottom", fontsize=5.7, color="#333333", fontweight="bold")
        ax.scatter(v5, i, color=st.OI["vermilion"], s=38, zorder=4,
                   label=r"$\nu(\mathrm{N5–H5}\cdots\mathrm{O7}^-)$" if i == 0 else None)
        dx5 = 34 if v5 >= v4 else -34
        ax.text(v5 + dx5, i, f"{v5:.0f}", ha="left" if dx5 > 0 else "right",
                va="center", fontsize=5.9, color=st.OI["vermilion"])

        ax.scatter(v4, i, color=st.OI["blue"], marker="s", s=35, zorder=4,
                   label=r"$\nu(\mathrm{N4–H4A}\cdots\mathrm{N6})$" if i == 0 else None)
        dx4 = -34 if v4 <= v5 else 34
        ax.text(v4 + dx4, i, f"{v4:.0f}", ha="right" if dx4 < 0 else "left",
                va="center", fontsize=5.9, color=st.OI["blue"])

    # Full reversal callout (upper left, clear of data and FTIR lines)
    d_m1 = rows[1][1] - rows[1][2]   # -376.6 cm^-1
    d_m2 = rows[5][1] - rows[5][2]   # +568.5 cm^-1
    ax.text(
        0.015, 0.985,
        "1D-DVR splitting, M1 → M2-P\n"
        + rf"($m_\mathrm{{H}}$): {_u_minus(f'{d_m1:+.0f}')} " + r"$\to$" + f" +{d_m2:.0f} cm" + r"$^{-1}$" + "\n"
        + rf"change {d_m2 - d_m1:.0f} cm" + r"$^{-1}$" + " (window-limited)",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.7,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=st.OI["grey"], lw=0.55, alpha=1.0),
        zorder=6,
    )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6.1)
    ax.set_ylim(len(labels) - 0.15, -0.68)
    ax.set_xlim(1920, 3440)
    ax.set_xlabel(r"N–H stretching wavenumber (cm$^{-1}$)")
    leg = ax.legend(loc="lower right", bbox_to_anchor=(0.985, 0.03), fontsize=6.0,
                    frameon=True, facecolor="white", edgecolor=st.OI["grey"], framealpha=1.0)
    leg.get_frame().set_linewidth(0.55)
    leg.set_zorder(6)
    ax.text(0.015, 0.016, "*FTIR bands of Jagadesan (2019) (unit-cell mismatch caveat)", transform=ax.transAxes,
            fontsize=5.5, color=st.OI["grey"], ha="left", va="bottom", zorder=6)
    if is_mock:
        fig.text(0.99, 0.98, "MOCK LAYOUT TEST", fontsize=6.3, color=st.OI["vermilion"],
                 ha="right", va="top", fontweight="bold")
    return st.save_fig(fig, out_stem, dpi=st.DPI_LINE)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--c3-dvr", type=Path, default=DEFAULT_C3_DVR)
    ap.add_argument("--p1-dvr", type=Path, default=DEFAULT_P1_DVR)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args(argv)
    if args.mock:
        data = mock_data()
    else:
        data = extract_data(args.c3_dvr, args.p1_dvr)
        if data is None:
            raise SystemExit("[Fig 7] DVR data missing; run with --mock.")
    paths = plot(data, args.out, is_mock=args.mock)
    print(f"[Fig 7] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
