#!/usr/bin/env python3
"""Figure 4 (CGD): 1D Colbert-Miller DVR proton potentials V(r) and exact |psi_0(r)|^2 (90 DFT SPs).

Reads data/revision/stage2/c7a_dvr_c3_gas.json (30 SPs, M1 relaxed vacuum) and
data/revision/p1_local/c7a_dvr_p1_crystal.json (60 SPs, M2 P1 crystal frame in vacuum & IEF-PCM),
solving the exact Colbert-Miller 1D DVR ground-state wavefunction on the 301-point quintic B-spline grid.
Supports `--mock` for layout/typography smoke testing.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cgd_style as st

REPO = Path(__file__).resolve().parents[4]
DEFAULT_C3_DVR = REPO / "data" / "revision" / "stage2" / "c7a_dvr_c3_gas.json"
DEFAULT_P1_DVR = REPO / "data" / "revision" / "p1_local" / "c7a_dvr_p1_crystal.json"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig4_dvr_potentials"

BOHR_PER_ANG = 1.0 / 0.529177210903
HA_TO_KCAL = 627.5094740631
AMU_TO_ME = 1822.888486209
MASS_H_AMU = 1.00782503223


def _solve_wavefunction(r_in: np.ndarray, e_ha: np.ndarray, mass_amu: float = MASS_H_AMU, n_grid: int = 301):
    v_in = e_ha - np.min(e_ha)
    spl = make_interp_spline(r_in, v_in, k=5)
    r_fine = np.linspace(float(r_in[0]), float(r_in[-1]), n_grid)
    v_fine_ha = spl(r_fine)
    v_min_ha = float(np.min(v_fine_ha))
    v_shift_ha = v_fine_ha - v_min_ha

    dr_bohr = (r_fine[1] - r_fine[0]) * BOHR_PER_ANG
    mass_me = mass_amu * AMU_TO_ME
    idx = np.arange(n_grid, dtype=np.int64)
    diff = idx[:, None] - idx[None, :]
    T = np.zeros((n_grid, n_grid), dtype=np.float64)
    off = diff != 0
    d_off = diff[off].astype(np.float64)
    sign = np.where((diff[off] % 2) == 0, 1.0, -1.0)
    T[off] = sign * 2.0 / (d_off * d_off)
    np.fill_diagonal(T, (math.pi ** 2) / 3.0)
    T *= 1.0 / (2.0 * mass_me * dr_bohr * dr_bohr)

    H = T + np.diag(v_shift_ha)
    evals, evecs = eigh(H, subset_by_index=[0, 1])
    psi0_sq = evecs[:, 0] ** 2
    psi0_sq /= np.max(psi0_sq)
    return (
        r_fine,
        v_shift_ha * HA_TO_KCAL,
        (v_in - v_min_ha) * HA_TO_KCAL,
        float(evals[0]) * HA_TO_KCAL,
        psi0_sq,
    )


def _morse_demo(r, re, De=85.0, a=2.1):
    return De * (1.0 - np.exp(-a * (r - re))) ** 2


def mock_data():
    r = np.linspace(0.80, 1.50, 301)
    r_pts = np.linspace(0.80, 1.50, 15)
    specs = {
        "c3_gas": {
            "n5h5": (1.0618, 1.0967, 2151.7, 3.51, 64.0, 1.95),
            "n4h4a": (1.0443, 1.0716, 2528.3, 3.96, 82.0, 2.10),
        },
        "p1_gas": {
            "n5h5": (1.0544, 1.0839, 2381.0, 3.78, 72.0, 2.05),
            "n4h4a": (1.0508, 1.0810, 2367.6, 3.78, 74.0, 2.05),
        },
        "p1_pcm": {
            "n5h5": (1.0383, 1.0638, 2654.3, 4.12, 86.0, 2.15),
            "n4h4a": (1.0587, 1.0957, 2085.8, 3.50, 62.0, 1.95),
        },
    }
    out = {}
    for env, bdict in specs.items():
        out[env] = {}
        for bond, (re, r0, nu, e0, De, a) in bdict.items():
            out[env][bond] = {
                "r_pts": r_pts, "V_pts": _morse_demo(r_pts, re, De, a),
                "r": r, "V": _morse_demo(r, re, De, a),
                "r_eq": re, "r0": r0, "nu01": nu, "E0": e0,
                "psi2": np.exp(-0.5 * ((r - r0) / 0.082) ** 2),
            }
    return out


def _pack_scan(rec: dict) -> dict:
    r_pts = np.asarray(rec["r_A"], dtype=float)
    e_ha = np.asarray(rec["E_Ha"], dtype=float)
    dvr = rec["dvr_proton_rigid"]
    r_fine, v_fine_kcal, v_pts_kcal, e0_kcal, psi2 = _solve_wavefunction(r_pts, e_ha, MASS_H_AMU, 301)
    return {
        "r_pts": r_pts, "V_pts": v_pts_kcal, "r": r_fine, "V": v_fine_kcal,
        "r_eq": float(dvr["r_eq_A"]), "r0": float(dvr["r_mean_v0_A"]),
        "nu01": float(dvr["nu_0_1_cm1"]), "E0": e0_kcal, "psi2": psi2,
    }


def extract_data(c3_path: Path, p1_path: Path):
    if not c3_path.exists() or not p1_path.exists():
        return None
    raw_c3 = json.loads(c3_path.read_text())
    raw_p1 = json.loads(p1_path.read_text())
    if raw_c3.get("status") != "ok" or raw_p1.get("status") != "ok":
        return None
    sc3 = raw_c3["scans"]
    sp1 = raw_p1["scans"]
    return {
        "c3_gas": {"n5h5": _pack_scan(sc3["gas_N5_H5"]), "n4h4a": _pack_scan(sc3["gas_N4_H4A"])},
        "p1_gas": {"n5h5": _pack_scan(sp1["gas_N5_H5"]), "n4h4a": _pack_scan(sp1["gas_N4_H4A"])},
        "p1_pcm": {"n5h5": _pack_scan(sp1["pcm_N5_H5"]), "n4h4a": _pack_scan(sp1["pcm_N4_H4A"])},
    }


def _u_minus(s: str) -> str:
    return s.replace("-", "\u2212")


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    fig, axes = plt.subplots(1, 3, figsize=(st.DOUBLE_W, 2.95), sharey=True, gridspec_kw={"wspace": 0.08})
    panels = [
        (axes[0], "c3_gas", r"$\mathbf{(a)}$ M1 Gas ($\varepsilon=1$)", "+44%"),
        (axes[1], "p1_gas", r"$\mathbf{(b)}$ M2-P periodic frame ($\varepsilon=1$)", ""),
        (axes[2], "p1_pcm", r"$\mathbf{(c)}$ M2-P periodic frame ($\varepsilon=78.4$)", "+56%"),
    ]
    for ax, env, title, amp in panels:
        ed = data[env]
        for bond, col, mk, lbl in (
            ("n5h5", st.OI["vermilion"], "o", r"N5–H5 (to O7$^-$)"),
            ("n4h4a", st.OI["blue"], "s", "N4–H4A (to N6)"),
        ):
            bd = ed[bond]
            rr, vv = bd["r"], bd["V"]
            ax.plot(rr, vv, color=col, lw=1.35, label=lbl, zorder=3)
            ax.scatter(bd["r_pts"], bd["V_pts"], color=col, marker=mk, s=9, alpha=0.85, zorder=4)
            r0, e0 = bd["r0"], bd["E0"]
            mask = vv <= e0 + 0.35
            if np.any(mask):
                ax.plot([rr[mask][0], rr[mask][-1]], [e0, e0], color=col, lw=0.8, alpha=0.8, zorder=2)
            psi_scaled = 4.2 * bd["psi2"]
            ax.fill_between(rr, e0, e0 + psi_scaled, color=col, alpha=0.17, zorder=2)
            ax.plot(rr, e0 + psi_scaled, color=col, lw=0.6, alpha=0.65, zorder=2)
            ax.axvline(r0, color=col, ls=":", lw=0.8, alpha=0.85, zorder=1)

        dnh_re = ed["n5h5"]["r_eq"] - ed["n4h4a"]["r_eq"]
        dnh0 = ed["n5h5"]["r0"] - ed["n4h4a"]["r0"]
        amp_str = f" ({amp})" if amp else ""
        box_txt = (
            rf"$\langle r_5\rangle_0 = {ed['n5h5']['r0']:.4f}$ Å" + "\n"
            + rf"$\langle r_4\rangle_0 = {ed['n4h4a']['r0']:.4f}$ Å" + "\n"
            + rf"$\Delta r_e = {_u_minus(f'{dnh_re:+.4f}')}$ Å" + "\n"
            + rf"$\Delta\mathrm{{NH}}_0 = {_u_minus(f'{dnh0:+.4f}')}$ Å{amp_str}"
        )
        ax.text(
            0.97, 0.96, box_txt,
            transform=ax.transAxes, ha="right", va="top", fontsize=5.7,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=st.OI["grey"], lw=0.5, alpha=0.97),
            zorder=6,
        )

        if env == "p1_pcm":
            b_r = 1.45
            idx_b = int(np.argmin(np.abs(ed["n4h4a"]["r_pts"] - b_r)))
            v_bar = float(ed["n4h4a"]["V_pts"][idx_b])
            ax.annotate(
                f"scan maximum {v_bar:.2f}\n($E_0 = {ed['n4h4a']['E0']:.2f}$)",
                xy=(b_r, v_bar), xytext=(1.22, 16.5),
                fontsize=5.6, color=st.OI["blue"], fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=st.OI["blue"], lw=0.8),
                zorder=6,
            )

        ax.set_xlabel(r"$r(\mathrm{N–H})$ (Å)", fontsize=7.0)
        ax.set_xlim(0.80, 1.52)
        ax.set_ylim(0, 32)
        ax.tick_params(labelsize=6.4)
        ax.set_title(title, loc="left", fontsize=7.0, pad=5)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.51, 1.03),
               ncol=2, frameon=False, fontsize=6.8)
    axes[0].set_ylabel(r"Relative potential $V(r)$ (kcal mol$^{-1}$)", fontsize=7.2)

    if is_mock:
        fig.text(0.99, 0.01, "MOCK LAYOUT TEST", fontsize=6.5, color=st.OI["vermilion"],
                 ha="right", va="bottom", fontweight="bold")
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
            raise SystemExit("[Fig 4] DVR data missing; run with --mock.")
    paths = plot(data, args.out, is_mock=args.mock)
    print(f"[Fig 4] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
