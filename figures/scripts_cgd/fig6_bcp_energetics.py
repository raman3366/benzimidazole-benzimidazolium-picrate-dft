#!/usr/bin/env python3
"""Figure 6 (CGD): Energetic anticooperativity (BSSE E1 at M1 C3 & M2 P1) and QTAIM covalency inversion (X3).

Reads data/revision/master_summary.json and data/revision/stage2/e1_bsse_c3_gas.json. Supports `--mock`.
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
DEFAULT_E1_C3 = REPO / "data" / "revision" / "stage2" / "e1_bsse_c3_gas.json"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig6_bcp_energetics"


def mock_data():
    return {
        "bsse_series": [
            (r"M1 Gas CP ($\varepsilon=1$)", st.OI["vermilion"], -91.67, -27.45, +7.05),
            (r"M2-P Gas CP ($\varepsilon=1$)", st.OI["orange"], -87.91, -27.25, +7.15),
            (r"M1 IEF-PCM ($\varepsilon=78.4$)", st.OI["sky"], -12.80, -11.30, +0.59),
            (r"M2-P IEF-PCM ($\varepsilon=78.4$)", st.OI["blue"], -12.19, -12.57, +0.76),
        ],
        "bcp_series": [
            ("M1 CAM-B3LYP-D3 (gas)", st.OI["purple"], -0.01631, -0.00647),
            ("M1 B3LYP-D3 (gas)", st.OI["vermilion"], -0.01458, -0.00673),
            ("M3 Crystal (no PCM)", st.OI["green"], -0.00419, -0.01031),
            ("M2-P (vacuum)", st.OI["orange"], -0.00592, -0.01238),
            ("M2-P (IEF-PCM)", st.OI["blue"], -0.00535, -0.01259),
        ],
    }


def extract_data(master: dict, e1_c3_path: Path):
    e1_p1 = (master.get("p1_crystal_local") or {}).get("e1_bsse") or {}
    e1_c3 = json.loads(e1_c3_path.read_text()) if e1_c3_path.exists() else {}
    if e1_p1.get("status") != "done":
        return None

    bsse_series = []
    if e1_c3.get("status") == "ok":
        gc3 = e1_c3["gas_cp_kcal"]
        bsse_series.append((
            r"M1 Gas CP ($\varepsilon=1$)", st.OI["vermilion"],
            gc3["pairs_dimer_cp"]["picrate_cation"], gc3["pairs_dimer_cp"]["cation_neutral"],
            gc3["delta_3body_anticooperativity"],
        ))
    gp1 = e1_p1["gas_cp_kcal"]
    bsse_series.append((
        r"M2-P Gas CP ($\varepsilon=1$)", st.OI["orange"],
        gp1["pairs_dimer_cp"]["picrate_cation"], gp1["pairs_dimer_cp"]["cation_neutral"],
        gp1["delta_3body_anticooperativity"],
    ))
    if e1_c3.get("status") == "ok":
        pc3 = e1_c3["pcm_vertical_kcal"]
        bsse_series.append((
            r"M1 IEF-PCM ($\varepsilon=78.4$)", st.OI["sky"],
            pc3["pairs"]["picrate_cation"], pc3["pairs"]["cation_neutral"],
            pc3["delta_3body_apparent"],
        ))
    pp1 = e1_p1["pcm_vertical_kcal"]
    bsse_series.append((
        r"M2-P IEF-PCM ($\varepsilon=78.4$)", st.OI["blue"],
        pp1["pairs"]["picrate_cation"], pp1["pairs"]["cation_neutral"],
        pp1["delta_3body_apparent"],
    ))

    x3 = master.get("x3_multiwfn") or {}
    bcp_series = []
    specs = [
        ("c4_gas", "M1 CAM-B3LYP-D3 (gas)", st.OI["purple"]),
        ("c3_gas", "M1 B3LYP-D3 (gas)", st.OI["vermilion"]),
        ("c10_emb_hopt_lowdin", "M3 Crystal (no PCM)", st.OI["green"]),
        ("p1_crystal_gas", "M2-P (vacuum)", st.OI["orange"]),
        ("p1_crystal_pcm", "M2-P (IEF-PCM)", st.OI["blue"]),
    ]
    for key, label, color in specs:
        rec = x3.get(key) or {}
        if rec.get("status") != "done":
            continue
        sel = (rec.get("bcps") or {}).get("selected") or {}
        h5 = (sel.get("H5_O7") or {}).get("H_au")
        h4 = (sel.get("H4A_N6") or {}).get("H_au")
        if h5 is not None and h4 is not None:
            bcp_series.append((label, color, float(h5), float(h4)))

    # (4/4) A-CP: the IEF-PCM pair bars show the counterpoise-corrected pair energies (own-cavity scheme);
    # the IEF-PCM three-body bars stay apparent (not counterpoise-corrected) values.
    acp_dir = REPO / "data" / "revision" / "acp"
    for i, (lbl, col, e_pc, e_cn, d3) in enumerate(bsse_series):
        model = "m1" if lbl.startswith("M1 IEF-PCM") else ("m2p" if lbl.startswith("M2-P IEF-PCM") else None)
        if model is None:
            continue
        pairs = json.loads((acp_dir / model / "acp2_pcm_counterpoise.json").read_text())["pairs"]
        assert abs(pairs["picrate_cation"]["pcm_raw_kcal"] - e_pc) < 1e-2, (model, e_pc)
        assert abs(pairs["cation_neutral"]["pcm_raw_kcal"] - e_cn) < 1e-2, (model, e_cn)
        bsse_series[i] = (lbl.replace("IEF-PCM", "IEF-PCM, pairs CP"), col, pairs["picrate_cation"]["pcm_cp_kcal"],
                          pairs["cation_neutral"]["pcm_cp_kcal"], d3)

    return {"bsse_series": bsse_series, "bcp_series": bcp_series}


def _u_minus(s: str) -> str:
    return s.replace("-", "\u2212")


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(st.DOUBLE_W, 3.25), gridspec_kw={"wspace": 0.27})

    # Panel (a): Pairwise & 3-body decomposition at M1 C3 and M2 P1
    cats = [r"BzH$^+\cdots$Pic$^-$", r"BzH$^+\cdots$Bz", r"3-body $\Delta^3 E$"]
    x = np.arange(len(cats))
    bser = data["bsse_series"]
    n_b = len(bser)
    bw1 = 0.195
    offs1 = (np.arange(n_b) - 0.5 * (n_b - 1)) * bw1

    ax1.axhline(0.0, color=st.OI["grey"], lw=0.75)
    for off, (lbl, col, e_pc, e_cn, d3) in zip(offs1, bser):
        vals = [e_pc, e_cn, d3]
        ax1.bar(x + off, vals, width=bw1, color=col, edgecolor="#222222", lw=0.45, label=lbl)
        for j, v in enumerate(vals):
            va = "top" if v < 0 else "bottom"
            dy = -2.2 if v < 0 else +1.6
            ax1.text(j + off, v + dy, _u_minus(f"{v:+.1f}"), ha="center", va=va,
                     fontsize=5.3, color=col, fontweight="bold", rotation=90 if v < 0 else 0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=6.9)
    ax1.set_ylabel(r"Interaction energy $\Delta E$ (kcal mol$^{-1}$)")
    ax1.set_ylim(-112, 19)
    leg1 = ax1.legend(loc="lower right", fontsize=5.8, frameon=True, facecolor="white",
                      edgecolor=st.OI["grey"], framealpha=1.0)
    leg1.get_frame().set_linewidth(0.5)
    ax1.set_title(r"$\mathbf{(a)}$ Pairwise & 3-body anticooperativity", loc="left", fontsize=7.6, pad=6)

    # Panel (b): QTAIM total energy density H at BCPs across gas vs crystal environments
    b_cats = [r"H5$\cdots$O7$^-$", r"H4A$\cdots$N6"]
    xb = np.arange(len(b_cats))
    series = data["bcp_series"]
    n_s = max(len(series), 1)
    bw2 = 0.19 if n_s <= 4 else 0.16
    offs2 = (np.arange(n_s) - 0.5 * (n_s - 1)) * bw2

    ax2.axhline(0.0, color=st.OI["grey"], lw=0.75)
    for off, (lbl, col, h5, h4) in zip(offs2, series):
        vals = [h5 * 1000.0, h4 * 1000.0]
        ax2.bar(xb + off, vals, width=bw2, color=col, edgecolor="#222222", lw=0.45, label=lbl)
        for j, v in enumerate(vals):
            ax2.text(j + off, v - 0.45, _u_minus(f"{v:.1f}"),
                     ha="center", va="top", fontsize=5.6 if n_s <= 4 else 4.9, color=col, fontweight="bold")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(b_cats, fontsize=7.2)
    ax2.set_ylabel(r"BCP energy density $H(\mathbf{r}_c)$ ($10^{-3}$ a.u.)")
    ax2.set_ylim(-19.2, 2.2)
    leg2 = ax2.legend(loc="lower right", fontsize=5.8, frameon=True, facecolor="white",
                      edgecolor=st.OI["grey"], framealpha=1.0)
    leg2.get_frame().set_linewidth(0.5)
    ax2.set_title(r"$\mathbf{(b)}$ QTAIM covalency inversion ($H < 0$)", loc="left", fontsize=7.6, pad=6)

    if is_mock:
        fig.text(0.99, 0.01, "MOCK LAYOUT TEST", fontsize=6.5, color=st.OI["vermilion"],
                 ha="right", va="bottom", fontweight="bold")
    return st.save_fig(fig, out_stem, dpi=st.DPI_LINE)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    ap.add_argument("--e1-c3", type=Path, default=DEFAULT_E1_C3)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args(argv)
    if args.mock:
        data = mock_data()
    else:
        data = extract_data(json.loads(args.master.read_text()), args.e1_c3)
        if data is None:
            raise SystemExit("[Fig 6] e1_bsse is pending; run with --mock.")
    paths = plot(data, args.out, is_mock=args.mock)
    print(f"[Fig 6] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
