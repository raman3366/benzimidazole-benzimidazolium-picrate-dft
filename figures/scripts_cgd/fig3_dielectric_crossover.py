#!/usr/bin/env python3
"""Figure 3 (CGD): Continuous dielectric crossover Delta NH(eps) vs f(eps) and crystal placement.

Reads data/revision/master_summary.json (`c6_relaxed_eps_scan`, `c6c_crystal_eps_scan`,
`cluster_stage2_opts`, `periodic_qe`, `c10_embedded`). Supports `--mock` for layout testing.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cgd_style as st

REPO = Path(__file__).resolve().parents[4]
DEFAULT_MASTER = REPO / "data" / "revision" / "master_summary.json"
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig3_dielectric_crossover"


def f_onsager(eps: float) -> float:
    return 2.0 * (eps - 1.0) / (2.0 * eps + 1.0)


def mock_data():
    c6 = [
        (1.0, +0.0175), (1.5, +0.0055), (2.0, -0.0012), (2.5, -0.0058),
        (3.0, -0.0091), (4.0, -0.0130), (6.0, -0.0162), (10.0, -0.0185), (78.36, -0.0204),
    ]
    c6c = [
        (1.0, +0.00921), (2.0, -0.00304), (3.0, -0.00721), (4.0, -0.00930),
        (10.0, -0.01315), (78.3553, -0.01549),
    ]
    return {
        "c6": c6,
        "c6c": c6c,
        "eps_star": 1.88,
        "f_star": f_onsager(1.88),
        "eps_star_label": r"$\varepsilon^* \approx 1.88$",
        "eps_star_c6c": 1.645,
        "f_star_c6c": f_onsager(1.645),
        "p1_dnh": -0.02265,
        "p1b_dnh": -0.01929,
        "c10_dnh": -0.01551,
    }


def extract_data(master: dict):
    c6_rec = master.get("c6_relaxed_eps_scan") or {}
    c6c_rec = master.get("c6c_crystal_eps_scan") or {}
    c6 = [(p["eps"], p["dNH_A"]) for p in c6_rec.get("curve", [])]
    if not c6:
        c3g = ((master.get("cluster_stage2_opts") or {}).get("c3_gas") or {})
        if c3g.get("status") == "done" and c3g.get("dNH_A") is not None:
            c6 = [(1.0, float(c3g["dNH_A"]))]
    c6c = [(p["eps"], p["dNH_A"]) for p in c6c_rec.get("curve", [])]

    cross_c6 = (c6_rec.get("crossings") or [{}])[0]
    cross_c6c = (c6c_rec.get("crossings") or [{}])[0]

    if cross_c6.get("eps_star_onsager") is not None:
        eps_star = float(cross_c6["eps_star_onsager"])
        f_star = float(cross_c6["f_onsager_star"])
        eps_label = rf"$\varepsilon^* \approx {eps_star:.2f}$"
    elif cross_c6c.get("eps_star_onsager") is not None:
        eps_star = float(cross_c6c["eps_star_onsager"])
        f_star = float(cross_c6c["f_onsager_star"])
        eps_label = rf"$\varepsilon^*_{{\mathrm{{fixed}}}} = {eps_star:.2f}$"
    else:
        eps_star, f_star, eps_label = None, None, None

    pq = master.get("periodic_qe") or {}
    p1_dnh = ((pq.get("p1_relax") or {}).get("geometry") or {}).get("dNH_A")
    p1b_dnh = ((pq.get("p1b_optb88") or {}).get("geometry") or {}).get("dNH_A")
    c10_models = (master.get("c10_embedded") or {}).get("models") or {}
    c10_dnh = None
    for mv in c10_models.values():
        v = (mv.get("pyscf_hopt") or {}).get("dNH_A")
        if v is not None:
            c10_dnh = float(v)
            break

    return {
        "c6": c6,
        "c6c": c6c,
        "eps_star": eps_star,
        "f_star": f_star,
        "eps_star_label": eps_label,
        "eps_star_c6c": cross_c6c.get("eps_star_onsager"),
        "f_star_c6c": cross_c6c.get("f_onsager_star"),
        "p1_dnh": p1_dnh,
        "p1b_dnh": p1b_dnh,
        "c10_dnh": c10_dnh,
    }


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    fig, ax = plt.subplots(figsize=(st.ONE_HALF_W, 3.25))

    ax.axhline(0.0, color=st.OI["grey"], ls="--", lw=0.8, zorder=1)

    if data["c6"]:
        fx = [f_onsager(e) for e, _ in data["c6"]]
        dy = [d for _, d in data["c6"]]
        if len(fx) >= 2:
            ax.plot(fx, dy, "-o", color=st.OI["blue"], lw=1.6, ms=4.5,
                    label="M1 Relaxed trimer", zorder=4)
        else:
            ax.scatter(fx, dy, color=st.OI["blue"], marker="o", s=34, zorder=5,
                       label=r"M1 B3LYP-D3 gas ($\varepsilon = 1$)")

    if data["c6c"]:
        fx = [f_onsager(e) for e, _ in data["c6c"]]
        dy = [d for _, d in data["c6c"]]
        ax.plot(fx, dy, "-s" if len(data["c6"]) < 2 else "--s", color=st.OI["orange"],
                lw=1.55, ms=4.4, label="M2 Crystal-frame trimer", zorder=4)

    if data.get("f_star") is not None and data.get("eps_star") is not None:
        fs, lbl = data["f_star"], data["eps_star_label"]
        ax.axvline(fs, color=st.OI["vermilion"], ls=":", lw=1.1, zorder=2)
        ax.scatter([fs], [0.0], color=st.OI["vermilion"], marker="D", s=40, zorder=6)
        ax.annotate(
            lbl,
            xy=(fs, 0.0), xytext=(fs + 0.13, 0.0085),
            fontsize=7.3, color=st.OI["vermilion"], fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=st.OI["vermilion"], lw=0.85),
        )

    # Crystal placement horizontal band (M3 embedded, P1b optB88-vdW, P1 PBE-D3(BJ))
    cryst_items = [
        ("M3 hybrid", data.get("c10_dnh"), st.OI["green"], "-"),
        ("P1b optB88-vdW", data.get("p1b_dnh"), st.OI["sky"], "--"),
        ("P1 PBE-D3(BJ)", data.get("p1_dnh"), st.OI["purple"], ":"),
    ]
    cryst_vals = [v for _, v, _, _ in cryst_items if v is not None]
    if cryst_vals:
        lo, hi = min(cryst_vals), max(cryst_vals)
        ax.axhspan(lo, hi, color=st.OI["green"], alpha=0.14, zorder=1,
                   label="Crystal range (M3 / M4)")
        for name, val, col, ls in cryst_items:
            if val is not None:
                ax.axhline(val, color=col, ls=ls, lw=0.95, alpha=0.85, zorder=2)
        # Place band labels cleanly in open region right of the vertical crossover line
        tx = 0.34 if (data.get("f_star") or 0.0) < 0.33 else 0.02
        if data.get("c10_dnh") is not None:
            v = f"{data['c10_dnh']:+.4f}".replace("-", "\u2212")
            ax.text(tx, data["c10_dnh"] + 0.00055,
                    f"M3 hybrid ({v} Å)",
                    fontsize=6.2, color=st.OI["green"], va="bottom", fontweight="bold")
        if data.get("p1b_dnh") is not None:
            v = f"{data['p1b_dnh']:+.4f}".replace("-", "\u2212")
            ax.text(tx, data["p1b_dnh"] + 0.00035,
                    f"M4 optB88-vdW ({v} Å)",
                    fontsize=6.0, color="#1f6f9f", va="bottom")
        if data.get("p1_dnh") is not None:
            v = f"{data['p1_dnh']:+.4f}".replace("-", "\u2212")
            ax.text(tx, data["p1_dnh"] - 0.00055,
                    f"M4 PBE-D3(BJ) ({v} Å)",
                    fontsize=6.0, color=st.OI["purple"], va="top")

    ax.set_xlabel(r"Onsager reaction-field factor $f(\varepsilon) = 2(\varepsilon - 1)/(2\varepsilon + 1)$")
    ax.set_ylabel(r"$\Delta\mathrm{NH} = d(\mathrm{N5–H5}) - d(\mathrm{N4–H4A})$ (Å)")
    ax.set_xlim(-0.04, 1.03)
    ax.set_ylim(-0.0265, 0.0215)

    # Secondary top x-axis with physical epsilon ticks
    ax_top = ax.twiny()
    ax_top.spines["top"].set_visible(True)
    ax_top.spines["right"].set_visible(False)
    ax_top.set_xlim(ax.get_xlim())
    eps_ticks = [1, 1.5, 2, 3, 5, 10, 78.4]
    ax_top.set_xticks([f_onsager(e) for e in eps_ticks])
    ax_top.set_xticklabels([str(e) for e in eps_ticks], fontsize=6.6)
    ax_top.set_xlabel(r"Static dielectric permittivity $\varepsilon$", fontsize=7.5, labelpad=4)

    ax.legend(loc="upper right", fontsize=6.5, framealpha=0.92)
    if is_mock:
        fig.text(0.99, 0.01, "MOCK LAYOUT TEST", fontsize=6.5, color=st.OI["vermilion"],
                 ha="right", va="bottom", fontweight="bold")
    return st.save_fig(fig, out_stem, dpi=st.DPI_LINE)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args(argv)
    data = mock_data() if args.mock else extract_data(json.loads(args.master.read_text()))
    paths = plot(data, args.out, is_mock=args.mock)
    print(f"[Fig 3] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
