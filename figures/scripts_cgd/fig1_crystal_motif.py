#!/usr/bin/env python3
"""Figure 1 (CGD): Crystallographic H-bonded motif and pi-stacking coplanarity from BTP.cif.

Generates papers/btp/figures/fig1_crystal_motif.{png,pdf} directly from molecules/btp/input/BTP.cif
(CCDC 1426073; double-column ACS CGD width = 7.0 in, 300 DPI, Okabe-Ito palette):
  (a) In-plane projection of the 3-component H-bonded trimer (picrate- · BzH+ · Bz) plus the
      4th-molecule neighboring picrate accepting N7-H7...O2 (3.007 A), annotated with exact
      X-ray heavy-atom contacts N5...O7 (2.632 A), N5...O3 (2.898 A), and N4...N6 (2.795 A).
  (b) Edge-on projection along the BzH+ ring plane showing the crystallographic 6.0 deg
      BzH+/Bz coplanarity and both crystal pi-stacking columns (Cg...Cg = 3.419 and 3.585 A).
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import gemmi
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cgd_style as st
from cif_adp_check import _strip_su, cell_matrices

REPO = Path(__file__).resolve().parents[4]
DEFAULT_CIF = REPO / "molecules" / "btp" / "input" / "BTP.cif"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig1_crystal_motif"

COV_R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}

PIC_ALL = ["C1", "C2", "C3", "C4", "C5", "C6", "H4", "H6",
           "N1", "N2", "N3", "O1", "O2", "O3", "O4", "O5", "O6", "O7"]
BZH_ALL = ["C7", "C8", "C9", "C10", "C11", "C12", "C13",
           "H8", "H9", "H10", "H11", "H13", "N4", "H4A", "N5", "H5"]
BZ_ALL = ["C14", "C15", "C16", "C17", "C18", "C19", "C20",
          "H15", "H16", "H17", "H18", "H20", "N6", "N7", "H7"]


def load_cif_sites(cif_path: Path):
    doc = gemmi.cif.read_file(str(cif_path))
    blk = doc.sole_block()
    a = _strip_su(blk.find_value("_cell_length_a"))
    b = _strip_su(blk.find_value("_cell_length_b"))
    c = _strip_su(blk.find_value("_cell_length_c"))
    alpha = _strip_su(blk.find_value("_cell_angle_alpha"))
    beta = _strip_su(blk.find_value("_cell_angle_beta"))
    gamma = _strip_su(blk.find_value("_cell_angle_gamma"))
    A, _, _ = cell_matrices(a, b, c, alpha, beta, gamma)
    tab = blk.find("_atom_site_", ["label", "type_symbol", "fract_x", "fract_y", "fract_z"])
    sites = {}
    for row in tab:
        sites[row[0]] = (
            row[1],
            np.array([_strip_su(row[2]), _strip_su(row[3]), _strip_su(row[4])], dtype=float),
        )
    return A, sites


def build_fragment(A: np.ndarray, sites: dict, labels: list[str], inv: bool, shift: tuple[int, int, int]):
    sh = np.array(shift, dtype=float)
    coords = {}
    elems = {}
    for l in labels:
        el, f = sites[l]
        f2 = (-f if inv else f) + sh
        coords[l] = A @ f2
        elems[l] = el
    return coords, elems


def bonds_in_frag(coords: dict[str, np.ndarray], elems: dict[str, str]):
    labs = list(coords)
    bonds = []
    for i in range(len(labs)):
        for j in range(i + 1, len(labs)):
            a, b = labs[i], labs[j]
            d = float(np.linalg.norm(coords[a] - coords[b]))
            if d < 1.25 * (COV_R[elems[a]] + COV_R[elems[b]]):
                bonds.append((a, b))
    return bonds


def make_basis(bzh_coords: dict[str, np.ndarray], pic_coords: dict[str, np.ndarray], bz_coords: dict[str, np.ndarray]):
    """Orthonormal basis (ex, ey, ez) with ez normal to BzH+ ring and ex pointing picrate -> Bz."""
    ring = np.array([bzh_coords[l] for l in ["C7", "C8", "C9", "C10", "C11", "C12", "C13", "N4", "N5"]])
    origin = ring.mean(axis=0)
    _, _, vt = np.linalg.svd(ring - origin)
    ez = vt[-1] / np.linalg.norm(vt[-1])
    v_pb = bz_coords["N6"] - pic_coords["O7"]
    ex = v_pb - np.dot(v_pb, ez) * ez
    ex = ex / np.linalg.norm(ex)
    ey = np.cross(ez, ex)
    if np.dot(bzh_coords["C13"] - origin, ey) < 0:
        ey = -ey
        ez = -ez
    return origin, np.vstack([ex, ey, ez])


def draw_frag_2d(ax, coords, elems, origin, R, axes=(0, 1), alpha=1.0, edge_col=None,
                 show_h=True, lw=1.35, ms_heavy=22, ms_h=10, zbase=2):
    proj = {l: (R @ (p - origin)) for l, p in coords.items()}
    ix, iy = axes
    for a, b in bonds_in_frag(coords, elems):
        if not show_h and (elems[a] == "H" or elems[b] == "H"):
            continue
        pa, pb = proj[a], proj[b]
        col = edge_col if edge_col else "#555555"
        ax.plot([pa[ix], pb[ix]], [pa[iy], pb[iy]], color=col, lw=lw, alpha=alpha,
                solid_capstyle="round", zorder=zbase)
    iz = 3 - ix - iy
    for l in sorted(coords, key=lambda k: proj[k][iz]):
        el = elems[l]
        if not show_h and el == "H":
            continue
        p = proj[l]
        fc = st.ELEM_COLOR[el] if edge_col is None else edge_col
        ec = "#222222" if edge_col is None else edge_col
        sz = ms_h if el == "H" else ms_heavy
        ax.scatter(p[ix], p[iy], s=sz, facecolor=fc, edgecolor=ec, linewidth=0.5,
                   alpha=alpha, zorder=zbase + 1)
    return proj


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif", type=Path, default=DEFAULT_CIF)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)

    st.apply()
    A, sites = load_cif_sites(args.cif)

    pic_c, pic_e = build_fragment(A, sites, PIC_ALL, False, (0, 0, 0))
    bzh_c, bzh_e = build_fragment(A, sites, BZH_ALL, False, (0, -1, 0))
    bz_c, bz_e = build_fragment(A, sites, BZ_ALL, True, (1, 0, 0))
    pic4_c, pic4_e = build_fragment(A, sites, PIC_ALL, False, (0, 0, -1))

    # Locate exact nearest pi-stacking Bz images over BzH+ and Picrate
    bzh_im = np.mean([bzh_c[l] for l in ["C7", "C12", "C13", "N4", "N5"]], axis=0)
    pic_ring_c = np.mean([pic_c[l] for l in ["C1", "C2", "C3", "C4", "C5", "C6"]], axis=0)
    best_bz_stack = None
    best_pic_stack = None
    for inv in (False, True):
        for tx in (-2, -1, 0, 1, 2):
            for ty in (-2, -1, 0, 1, 2):
                for tz in (-2, -1, 0, 1, 2):
                    c_try, e_try = build_fragment(A, sites, BZ_ALL, inv, (tx, ty, tz))
                    im_c = np.mean([c_try[l] for l in ["C14", "C19", "C20", "N6", "N7"]], axis=0)
                    d1 = float(np.linalg.norm(im_c - bzh_im))
                    if d1 > 1.0 and (best_bz_stack is None or d1 < best_bz_stack[0]):
                        best_bz_stack = (d1, c_try, e_try)
                    d2 = float(np.linalg.norm(im_c - pic_ring_c))
                    if d2 > 1.0 and (best_pic_stack is None or d2 < best_pic_stack[0]):
                        best_pic_stack = (d2, c_try, e_try)

    d_n5_o7 = float(np.linalg.norm(bzh_c["N5"] - pic_c["O7"]))
    d_n5_o3 = float(np.linalg.norm(bzh_c["N5"] - pic_c["O3"]))
    d_n4_n6 = float(np.linalg.norm(bzh_c["N4"] - bz_c["N6"]))
    d_n7_o2 = float(np.linalg.norm(bz_c["N7"] - pic4_c["O2"]))

    def _pnorm(cdict, labs):
        pts = np.array([cdict[l] for l in labs])
        _, _, vt = np.linalg.svd(pts - pts.mean(axis=0))
        return vt[-1] / np.linalg.norm(vt[-1])

    ang_bzh_bz = math.degrees(math.acos(min(1.0, abs(float(np.dot(
        _pnorm(bzh_c, ["C7", "C8", "C9", "C10", "C11", "C12", "C13", "N4", "N5"]),
        _pnorm(bz_c, ["C14", "C15", "C16", "C17", "C18", "C19", "C20", "N6", "N7"]),
    ))))))

    origin, R = make_basis(bzh_c, pic_c, bz_c)

    fig = plt.figure(figsize=(st.DOUBLE_W, 3.65))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.32, 1.0], wspace=0.24)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    # ---- Panel (a): In-plane trimer + 4th-molecule cooperative contact ----
    p_pic = draw_frag_2d(ax1, pic_c, pic_e, origin, R, axes=(0, 1), alpha=1.0, zbase=3)
    p_bzh = draw_frag_2d(ax1, bzh_c, bzh_e, origin, R, axes=(0, 1), alpha=1.0, zbase=4)
    p_bz = draw_frag_2d(ax1, bz_c, bz_e, origin, R, axes=(0, 1), alpha=1.0, zbase=3)
    p_pic4 = draw_frag_2d(ax1, pic4_c, pic4_e, origin, R, axes=(0, 1), alpha=0.42,
                          edge_col=st.OI["grey"], show_h=False, lw=1.0, ms_heavy=13, zbase=1)

    # H-bond lines
    ax1.plot([p_bzh["H5"][0], p_pic["O7"][0]], [p_bzh["H5"][1], p_pic["O7"][1]],
             color=st.OI["vermilion"], ls="-", lw=1.9, zorder=6)
    ax1.plot([p_bzh["H5"][0], p_pic["O3"][0]], [p_bzh["H5"][1], p_pic["O3"][1]],
             color=st.OI["orange"], ls=":", lw=1.4, zorder=6)
    ax1.plot([p_bzh["H4A"][0], p_bz["N6"][0]], [p_bzh["H4A"][1], p_bz["N6"][1]],
             color=st.OI["blue"], ls="-", lw=1.9, zorder=6)
    ax1.plot([p_bz["H7"][0], p_pic4["O2"][0]], [p_bz["H7"][1], p_pic4["O2"][1]],
             color=st.OI["green"], ls="--", lw=1.6, zorder=6)

    # Non-overlapping H-bond callouts placed in clear open regions
    mid_n5o7 = 0.5 * (p_bzh["H5"][:2] + p_pic["O7"][:2])
    mid_n5o3 = 0.5 * (p_bzh["H5"][:2] + p_pic["O3"][:2])
    mid_n4n6 = 0.5 * (p_bzh["H4A"][:2] + p_bz["N6"][:2])
    mid_n7o2 = 0.5 * (p_bz["H7"][:2] + p_pic4["O2"][:2])

    callouts = [
        (mid_n5o7, (mid_n5o7[0] + 2.3, mid_n5o7[1] + 4.3),
         f"N5–H5···O7$^-$\n{d_n5_o7:.3f} Å", st.OI["vermilion"], True),
        (mid_n5o3, (mid_n5o3[0] - 2.3, mid_n5o3[1] - 3.3),
         f"N5···O3\n{d_n5_o3:.3f} Å", st.OI["orange"], False),
        (mid_n4n6, (mid_n4n6[0] + 0.2, mid_n4n6[1] - 3.1),
         f"N4–H4A···N6\n{d_n4_n6:.3f} Å", st.OI["blue"], True),
        (mid_n7o2, (mid_n7o2[0] + 2.3, mid_n7o2[1] - 0.1),
         f"N7–H7···O2\n{d_n7_o2:.3f} Å", st.OI["green"], True),
    ]
    for xy, xytext, txt, col, bold in callouts:
        ax1.annotate(
            txt, xy=xy, xytext=xytext,
            fontsize=6.5, color=col, fontweight="bold" if bold else "normal",
            ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color=col, lw=0.7, shrinkA=2, shrinkB=2),
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, lw=0.45, alpha=0.92),
            zorder=9,
        )

    # Subtle key atom labels tucked cleanly outside bonds
    for txt, pt, (dx, dy), col in [
        ("O7", p_pic["O7"], (-0.55, -0.50), st.OI["vermilion"]),
        ("O3", p_pic["O3"], (-0.70, 0.05), st.OI["orange"]),
        ("N5", p_bzh["N5"], (-0.48, 0.72), st.OI["black"]),
        ("N4", p_bzh["N4"], (0.35, -0.62), st.OI["black"]),
        ("N6", p_bz["N6"], (-0.30, 0.80), st.OI["blue"]),
        ("N7", p_bz["N7"], (0.58, 0.20), st.OI["green"]),
        ("O2*", p_pic4["O2"], (-0.75, 0.05), st.OI["grey"]),
    ]:
        ax1.text(pt[0] + dx, pt[1] + dy, txt, fontsize=6.3, color=col, fontweight="bold",
                 ha="center", va="center", zorder=10)

    # Fragment headers well clear of rings & arrows
    c_pic = np.mean([p_pic[l][:2] for l in ["C1", "C2", "C3", "C4", "C5", "C6"]], axis=0)
    c_bzh = np.mean([p_bzh[l][:2] for l in ["C7", "C8", "C9", "C10", "C11", "C12"]], axis=0)
    c_bz = np.mean([p_bz[l][:2] for l in ["C14", "C15", "C16", "C17", "C18", "C19"]], axis=0)
    c_p4 = np.mean([p_pic4[l][:2] for l in ["C1", "C2", "C3", "C4", "C5", "C6"]], axis=0)

    ax1.text(c_pic[0] - 0.5, c_pic[1] + 3.9, r"Picrate$^-$ (1_555)", fontsize=7.0, ha="center",
             color=st.OI["vermilion"], fontweight="bold")
    ax1.text(c_bzh[0], c_bzh[1] - 2.85, r"BzH$^+$ (1_545)", fontsize=7.0, ha="center",
             color=st.OI["black"], fontweight="bold")
    ax1.text(c_bz[0] + 2.6, c_bz[1] - 3.35, "Neutral Bz (2_655)", fontsize=7.0, ha="center",
             color=st.OI["blue"], fontweight="bold")
    ax1.text(c_p4[0] - 2.6, c_p4[1] + 0.4, "Neighbor\nPicrate$^-$ ($x,y,z-1$)", fontsize=6.3, ha="right",
             va="center", color=st.OI["grey"])

    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_xlim(-8.8, 9.6)
    ax1.set_ylim(-6.3, 13.0)
    ax1.set_title(r"$\mathbf{(a)}$ Crystallographic trimer (X-ray, 293 K) + external N7–H7···O2",
                  loc="left", fontsize=7.5, pad=6)

    # ---- Panel (b): Edge-on view showing 6.0 deg coplanarity + both pi-stacks ----
    p2_pic = draw_frag_2d(ax2, pic_c, pic_e, origin, R, axes=(0, 2), alpha=0.88, show_h=False, lw=1.1, ms_heavy=16, zbase=3)
    p2_bzh = draw_frag_2d(ax2, bzh_c, bzh_e, origin, R, axes=(0, 2), alpha=1.0, show_h=False, lw=1.4, ms_heavy=20, zbase=4)
    p2_bz = draw_frag_2d(ax2, bz_c, bz_e, origin, R, axes=(0, 2), alpha=1.0, show_h=False, lw=1.4, ms_heavy=20, zbase=4)
    p2_stk1 = draw_frag_2d(ax2, best_bz_stack[1], best_bz_stack[2], origin, R, axes=(0, 2),
                           alpha=0.55, edge_col=st.OI["sky"], show_h=False, lw=1.15, ms_heavy=13, zbase=2)
    p2_stk2 = draw_frag_2d(ax2, best_pic_stack[1], best_pic_stack[2], origin, R, axes=(0, 2),
                           alpha=0.55, edge_col=st.OI["purple"], show_h=False, lw=1.15, ms_heavy=13, zbase=2)

    cg_bzh = np.mean([p2_bzh[l] for l in ["C7", "C12", "C13", "N4", "N5"]], axis=0)
    cg_stk1 = np.mean([p2_stk1[l] for l in ["C14", "C19", "C20", "N6", "N7"]], axis=0)
    cg_pic = np.mean([p2_pic[l] for l in ["C1", "C2", "C3", "C4", "C5", "C6"]], axis=0)
    cg_stk2 = np.mean([p2_stk2[l] for l in ["C14", "C19", "C20", "N6", "N7"]], axis=0)

    ax2.annotate("", xy=(cg_stk1[0], cg_stk1[2]), xytext=(cg_bzh[0], cg_bzh[2]),
                 arrowprops=dict(arrowstyle="<->", color=st.OI["blue"], lw=1.15, ls="--"), zorder=7)
    ax2.text(0.5 * (cg_bzh[0] + cg_stk1[0]) + 0.55, 0.5 * (cg_bzh[2] + cg_stk1[2]),
             rf"$\pi$-stack (BzH$^+$/Bz)" + f"\n{best_bz_stack[0]:.3f} Å", fontsize=6.4, color=st.OI["blue"], va="center")

    ax2.annotate("", xy=(cg_stk2[0], cg_stk2[2]), xytext=(cg_pic[0], cg_pic[2]),
                 arrowprops=dict(arrowstyle="<->", color=st.OI["purple"], lw=1.15, ls="--"), zorder=7)
    ax2.text(0.5 * (cg_pic[0] + cg_stk2[0]) + 0.45, 0.5 * (cg_pic[2] + cg_stk2[2]) + 0.45,
             rf"$\pi$-stack (Pic$^-$/Bz)" + f"\n{best_pic_stack[0]:.3f} Å", fontsize=6.2, color=st.OI["purple"], ha="left", va="center")

    # Ring plane labels
    ax2.text(-4.6, -3.1, r"Picrate$^-$", fontsize=6.6, color=st.OI["vermilion"], ha="center", fontweight="bold")
    ax2.text(0.3, 1.0, r"BzH$^+$", fontsize=6.6, color=st.OI["black"], ha="center", fontweight="bold")
    ax2.text(5.2, 1.0, "Neutral Bz", fontsize=6.6, color=st.OI["blue"], ha="center", fontweight="bold")

    ax2.text(
        0.50, 0.04,
        f"Crystal BzH$^+$/Bz angle = {ang_bzh_bz:.1f}° (293 K, CCDC 1426073)\n"
        r"Dual $\pi\cdots\pi$ stacks lock rings coplanar",
        transform=ax2.transAxes, fontsize=6.6, ha="center", va="bottom",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8F8F8", edgecolor=st.OI["grey"], lw=0.6),
        zorder=9,
    )
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_xlim(-7.6, 8.2)
    ax2.set_ylim(-7.8, 6.2)
    ax2.set_title(r"$\mathbf{(b)}$ Edge-on packing: $\pi$-stacks lock ring coplanarity",
                  loc="left", fontsize=7.6, pad=6)

    out_paths = st.save_fig(fig, args.out, dpi=st.DPI_LINE)  # 600 dpi: Elsevier combination artwork needs >= 500
    print(f"[Fig 1] Generated {', '.join(str(p) for p in out_paths)} "
          f"(N5...O7={d_n5_o7:.3f}, N4...N6={d_n4_n6:.3f}, N7...O2={d_n7_o2:.3f}, angle={ang_bzh_bz:.2f} deg)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
