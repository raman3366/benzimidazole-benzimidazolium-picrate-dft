#!/usr/bin/env python3
"""ACS Crystal Growth & Design TOC Graphic (exact 3.25 x 1.75 in = 8.25 x 4.45 cm, 600 DPI).

Reads data/revision/master_summary.json (`c6_relaxed_eps_scan`, `c6c_crystal_eps_scan`,
`periodic_qe`, `c10_embedded`). Supports `--mock` for layout testing.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cgd_style as st
from fig3_dielectric_crossover import extract_data, f_onsager, mock_data

REPO = Path(__file__).resolve().parents[4]
DEFAULT_MASTER = REPO / "data" / "revision" / "master_summary.json"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig_toc_cgd"


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    fig = plt.figure(figsize=(st.TOC_W, st.TOC_H))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.00, 1.25], wspace=0.46, left=0.02, right=0.97, top=0.91, bottom=0.23)
    axL = fig.add_subplot(gs[0])
    axR = fig.add_subplot(gs[1])

    # Left panel: minimal chemical donor-competition diagram
    axL.axis("off")
    axL.set_xlim(-0.45, 10.45)
    axL.set_ylim(0, 10)
    boxes = [
        (-0.05, 3.65, 2.00, 2.8, st.OI["vermilion"], r"Pic$^-$" + "\nO7$^-$"),
        (3.85, 3.30, 2.25, 3.5, st.OI["black"], r"BzH$^+$" + "\nN5  N4"),
        (8.05, 3.65, 2.00, 2.8, st.OI["blue"], "Bz\nN6"),
    ]
    for x0, y0, w, h, col, txt in boxes:
        rect = mpatches.FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.15",
                                       facecolor="white", edgecolor=col, lw=1.15)
        axL.add_patch(rect)
        axL.text(x0 + w / 2, y0 + h / 2, txt, ha="center", va="center", fontsize=5.6,
                 color=col, fontweight="bold")
    # Clean dashed H-bond bridges with H5 / H4A labels centered with generous margin
    axL.plot([2.20, 3.60], [5.05, 5.05], ls="--", color=st.OI["vermilion"], lw=1.25)
    axL.text(2.90, 5.65, "H5", ha="center", va="bottom", fontsize=4.3, color=st.OI["vermilion"], fontweight="bold")
    axL.plot([6.35, 7.80], [5.05, 5.05], ls="--", color=st.OI["blue"], lw=1.25)
    axL.text(7.08, 5.65, "H4A", ha="center", va="bottom", fontsize=4.3, color=st.OI["blue"], fontweight="bold")
    axL.text(5.0, 8.75, "One Cation, Two Donors", ha="center", va="center", fontsize=6.4, fontweight="bold")
    axL.text(5.0, 1.25, r"$\Delta\mathrm{NH} = d(\mathrm{N5–H5}) - d(\mathrm{N4–H4A})$",
             ha="center", va="center", fontsize=5.3, color=st.OI["grey"])

    # Right panel: Vacuum -> eps* -> Crystal screening curve
    axR.axhline(0.0, color=st.OI["grey"], ls="--", lw=0.7, zorder=1)
    curve = data["c6"] if len(data.get("c6") or []) >= 2 else data.get("c6c") or []
    if curve:
        fx = [f_onsager(e) for e, _ in curve]
        dy = [d * 1000.0 for _, d in curve]
        axR.plot(fx, dy, "-s", color=st.OI["orange"], lw=1.35, ms=2.8, zorder=4)
    if data.get("f_star") is not None and data.get("eps_star") is not None:
        fs, es = data["f_star"], data["eps_star"]
        axR.axvline(fs, color=st.OI["vermilion"], ls=":", lw=0.8, zorder=2)
        axR.scatter([fs], [0.0], color=st.OI["vermilion"], marker="D", s=24, zorder=5)
        axR.text(fs + 0.08, 4.5, rf"$\varepsilon^* = {es:.2f}$",
                 fontsize=5.9, color=st.OI["vermilion"], fontweight="bold")
    cryst = [v * 1000.0 for v in (data.get("p1_dnh"), data.get("p1b_dnh"), data.get("c10_dnh")) if v is not None]
    if cryst:
        axR.axhspan(min(cryst), max(cryst), color=st.OI["green"], alpha=0.22, zorder=1)
        axR.axhline(data["c10_dnh"] * 1000.0, color=st.OI["green"], lw=0.85, zorder=2)
        axR.text(0.36, 0.5 * (min(cryst) + max(cryst)), "Crystal", fontsize=5.8, color=st.OI["green"],
                 va="center", fontweight="bold")

    axR.set_xlim(-0.05, 1.05)
    axR.set_ylim(-26, 15)
    axR.set_xlabel(r"Screening $f(\varepsilon)$", fontsize=6.2, labelpad=2)
    axR.set_ylabel(r"$\Delta\mathrm{NH}$ (mÅ)", fontsize=6.2, labelpad=1)
    axR.tick_params(labelsize=5.5)

    if is_mock:
        fig.text(0.99, 0.98, "MOCK", fontsize=5.5, color=st.OI["vermilion"], ha="right", va="top", fontweight="bold")

    # Save exact 3.25 x 1.75 in (1950 x 1050 px at 600 dpi) ACS TOC dimensions
    plt.rcParams["savefig.bbox"] = "standard"
    out = []
    for ext in ("png", "pdf"):
        p = Path(out_stem).with_suffix(f".{ext}")
        p.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(p, dpi=st.DPI_LINE, bbox_inches=None)
        out.append(p)
    plt.close(fig)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args(argv)
    data = mock_data() if args.mock else extract_data(json.loads(args.master.read_text()))
    paths = plot(data, args.out, is_mock=args.mock)
    print(f"[TOC] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
