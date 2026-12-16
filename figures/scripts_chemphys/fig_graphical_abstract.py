#!/usr/bin/env python3
"""Graphical abstract for Chemical Physics (Elsevier): 13 x 5 cm (w x h), 600 dpi (3071 x 1181 px).

Elsevier asks for at least 1328 x 531 px (w x h), readable at 13 x 5 cm, as TIFF, EPS, PDF or MS Office.
Panels: (a) the donor competition in one BzH+ cation; (b) the crystal-frame dielectric scan with the
crossover eps* and the band of explicit crystal models; (c) the N-D prediction from the 1D DVR rerun.

Reads data/revision/master_summary.json (through scripts_cgd/fig3_dielectric_crossover.extract_data) and
data/revision/nd_isotope/c7a_dvr_nd_isotope.json (written by calcs/dvr/run_nd_isotope.py). No number is typed.

Usage: tools/paper-env/bin/python papers/btp/figures/scripts_chemphys/fig_graphical_abstract.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts_cgd"))
import cgd_style as st  # noqa: E402
from fig3_dielectric_crossover import extract_data, f_onsager  # noqa: E402

REPO = Path(__file__).resolve().parents[4]
MASTER = REPO / "data" / "revision" / "master_summary.json"
ND = REPO / "data" / "revision" / "nd_isotope" / "c7a_dvr_nd_isotope.json"
OUT = REPO / "papers" / "btp" / "figures" / "fig_graphical_abstract_chemphys"

W_CM, H_CM = 13.0, 5.0
INK = "#222222"        # text ink
SUB = "#555555"        # secondary text ink
VER, BLU, ORA, GRN = st.OI["vermilion"], st.OI["blue"], st.OI["orange"], st.OI["green"]


def panel_title(ax, txt):
    ax.text(0.0, 1.035, txt, transform=ax.transAxes, ha="left", va="bottom", fontsize=7.4,
            fontweight="bold", color=INK)


def draw_motif(ax):
    ax.axis("off")
    ax.set_xlim(0, 10.2)
    ax.set_ylim(0, 10)
    # (x0, y0, w, h, edge colour, label)
    boxes = [(0.15, 4.1, 1.75, 2.4, VER, "Pic$^-$"), (3.55, 3.8, 2.9, 3.0, INK, "BzH$^+$"),
             (8.3, 4.1, 1.75, 2.4, BLU, "Bz")]
    for x0, y0, w, h, col, txt in boxes:
        ax.add_patch(mpatches.FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.12", facecolor="white",
                                             edgecolor=col, lw=1.3, clip_on=False))
        ax.text(x0 + w / 2, y0 + h - 0.35, txt, ha="center", va="top", fontsize=7.2, color=INK,
                fontweight="bold")
    # atom labels inside the boxes, kept clear of the box edges
    ax.text(1.03, 4.75, "O7", ha="center", va="center", fontsize=6.4, color=INK)
    ax.text(3.8, 4.75, "N5", ha="left", va="center", fontsize=6.4, color=INK)
    ax.text(6.2, 4.75, "N4", ha="right", va="center", fontsize=6.4, color=INK)
    ax.text(9.18, 4.75, "N6", ha="center", va="center", fontsize=6.4, color=INK)
    # the two competing hydrogen bonds: dashed marks carry the colour, labels stay in text ink
    ax.plot([2.12, 3.33], [4.75, 4.75], ls=(0, (2.2, 1.4)), color=VER, lw=1.6)
    ax.plot([6.67, 8.08], [4.75, 4.75], ls=(0, (2.2, 1.4)), color=BLU, lw=1.6)
    ax.text(2.72, 5.0, "H5", ha="center", va="bottom", fontsize=6.2, color=INK)
    ax.text(7.375, 5.0, "H4A", ha="center", va="bottom", fontsize=6.2, color=INK)
    ax.text(5.1, 2.45, r"$\Delta\mathrm{NH} = d(\mathrm{N5{-}H5}) - d(\mathrm{N4{-}H4A})$", ha="center",
            va="center", fontsize=6.6, color=INK)
    ax.text(5.1, 1.1, "BZP crystal, CCDC 1426073", ha="center", va="center", fontsize=6.0, color=SUB)
    ax.text(5.1, 8.55, "Which N–H donor is stronger?", ha="center", va="center", fontsize=6.6, color=SUB,
            style="italic")


def draw_screening(ax, data):
    curve = data["c6c"]
    fx = [f_onsager(e) for e, _ in curve]
    dy = [d * 1000.0 for _, d in curve]
    cryst = [v * 1000.0 for v in (data["p1_dnh"], data["p1b_dnh"], data["c10_dnh"])]
    ax.axhline(0.0, color="#999999", lw=0.7, zorder=1)
    ax.axhspan(min(cryst), max(cryst), color=GRN, alpha=0.20, lw=0, zorder=1)
    ax.plot(fx, dy, "-o", color=ORA, lw=1.6, ms=3.2, mec="white", mew=0.6, zorder=4)
    fs, es = data["f_star"], data["eps_star"]
    ax.plot([fs], [0.0], marker="D", ms=4.2, color=VER, mec="white", mew=0.6, zorder=5)
    ax.annotate(rf"$\varepsilon^* = {es:.2f}$", xy=(fs, 0.0), xytext=(fs + 0.12, 4.2), fontsize=6.6,
                color=INK, fontweight="bold", arrowprops=dict(arrowstyle="-", lw=0.6, color=SUB))
    ax.text(1.02, 0.5 * (min(cryst) + max(cryst)), "crystal\n(M3, M4)", ha="right", va="center",
            fontsize=6.0, color=INK)
    ax.text(1.02, 12.8, "N5–H5 longer ↑", ha="right", va="center", fontsize=5.9, color=SUB)
    ax.text(0.0, -9.5, "N4–H4A longer ↓", ha="left", va="center", fontsize=5.9, color=SUB)
    ax.text(fx[0] + 0.05, dy[0], "vacuum (X-ray frame)", ha="left", va="center", fontsize=6.0, color=INK)
    ax.set_xlim(-0.03, 1.05)
    ax.set_ylim(-26, 16)
    ax.set_xlabel(r"screening $f(\varepsilon)$", fontsize=6.6, labelpad=1.5, color=INK)
    ax.set_ylabel(r"$\Delta$NH (mÅ)", fontsize=6.6, labelpad=1.0, color=INK)
    ax.tick_params(labelsize=6.0, length=2.0, pad=1.5, colors=INK)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def draw_isotope(ax, nd):
    s1, s2 = nd["models"]["M1_gas"]["summary"], nd["models"]["M2_pcm"]["summary"]
    groups = [("relaxed\nvacuum (M1)", s1, VER), ("screened\ncrystal (M2-P)", s2, BLU)]
    w = 0.34
    for i, (lab, s, col) in enumerate(groups):
        h, d = s["H_rigid"]["dX0_A"] * 1000.0, s["D_rigid"]["dX0_A"] * 1000.0
        ax.bar(i - w / 2 - 0.03, h, w, color=col, edgecolor=col, lw=0.8, zorder=3)
        ax.bar(i + w / 2 + 0.03, d, w, color="white", edgecolor=col, hatch="//////", lw=0.8, zorder=3)
        sgn = 1 if h > 0 else -1
        for x, v, t in ((i - w / 2 - 0.03, h, "H"), (i + w / 2 + 0.03, d, "D")):
            ax.text(x, v + sgn * 1.3, f"{v:+.1f}".replace("-", "\u2212"), ha="center",
                    va="bottom" if sgn > 0 else "top", fontsize=5.6, color=INK)
            ax.text(x, -sgn * 1.4, "N–" + t, ha="center", va="top" if sgn > 0 else "bottom", fontsize=5.9,
                    color=INK)
        ax.text(i, sgn * 42.5, "N–D: sign kept", ha="center", va="center", fontsize=6.2, color=INK,
                fontweight="bold")
        ax.text(i, -50.0, lab, ha="center", va="top", fontsize=6.2, color=SUB, style="italic", clip_on=False)
    ax.axhline(0.0, color="#999999", lw=0.7, zorder=2)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(-46, 46)
    ax.set_xticks([])
    ax.set_ylabel(r"$\Delta$NH$_0$ or $\Delta$ND$_0$ (mÅ)", fontsize=6.6, labelpad=1.0, color=INK)
    ax.tick_params(labelsize=6.0, length=2.0, pad=1.5, colors=INK)
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)


def main() -> int:
    data = extract_data(json.loads(MASTER.read_text()))
    nd = json.loads(ND.read_text())
    st.apply()
    fig = plt.figure(figsize=(W_CM / 2.54, H_CM / 2.54))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.05, 1.08], wspace=0.40, left=0.012, right=0.99,
                          top=0.86, bottom=0.17)
    a, b, c = (fig.add_subplot(gs[i]) for i in range(3))
    draw_motif(a)
    draw_screening(b, data)
    draw_isotope(c, nd)
    panel_title(a, "(a) One cation, two donors")
    panel_title(b, "(b) Screening switches the donor")
    panel_title(c, "(c) N–D prediction")
    plt.rcParams["savefig.bbox"] = "standard"
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".pdf"), dpi=600)
    fig.savefig(OUT.with_suffix(".png"), dpi=600)
    # Elsevier artwork: RGB TIFF without an alpha channel (EM and production checks)
    from PIL import Image
    Image.open(OUT.with_suffix(".png")).convert("RGB").save(
        OUT.with_suffix(".tif"), compression="tiff_lzw", dpi=(600, 600))
    plt.close(fig)
    print(f"wrote {OUT.relative_to(REPO)}.pdf/.png/.tif ({W_CM} x {H_CM} cm, 600 dpi)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
