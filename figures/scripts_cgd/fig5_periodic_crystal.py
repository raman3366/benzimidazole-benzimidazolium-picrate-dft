#!/usr/bin/env python3
"""Figure 5 (CGD): Model-hierarchy validation — heavy-atom contacts and ring coplanarity.

Compares completed cluster (M1), tetramer (M3, when done), crystal-embedded hybrid (M4),
and periodic crystal (M5: PBE-D3(BJ) & optB88-vdW) models against 293 K X-ray (CCDC 1426073).
Reads data/revision/master_summary.json; supports `--mock`.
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
DEFAULT_OUT = REPO / "papers" / "btp" / "figures" / "fig5_periodic_crystal"


def mock_data():
    return {
        "models": [
            ("X-ray (293 K)", 2.632, 2.795, 5.96, None),
            (r"M1 B3LYP ($\varepsilon=1$)", 2.582, 2.847, 80.52, +0.0186),
            (r"M1 B3LYP-D3 ($\varepsilon=1$)", 2.564, 2.799, 54.15, +0.0175),
            (r"M1 B3LYP-D3 ($\varepsilon=78.4$)", 2.765, 2.804, 41.2, -0.0204),
            ("M3 Tetramer (67-atom)", 2.742, 2.778, 34.5, -0.0226),
            ("M3 Embedded (hybrid)", 2.640, 2.761, 6.00, -0.0155),
            ("M4 PBE-D3(BJ)", 2.640, 2.760, 6.00, -0.0226),
            ("M4 optB88-vdW", 2.660, 2.787, 5.53, -0.0193),
        ]
    }


def extract_data(master: dict):
    opts = master.get("cluster_stage2_opts") or {}
    pq = master.get("periodic_qe") or {}
    c10m = (master.get("c10_embedded") or {}).get("models") or {}
    c11p = (master.get("c11a_tetramer") or {}).get("points") or {}

    def _from_opt(rec):
        if not rec or rec.get("status") != "done":
            return None
        return (rec.get("d_N5_O7_A"), rec.get("d_N4_N6_A"), rec.get("BzH_Bz_angle9_deg"), rec.get("dNH_A"))

    def _from_qe(rec):
        g = (rec or {}).get("geometry") or {}
        if not g:
            return None
        return (g.get("N5_O7_A"), g.get("N4_N6_A"), g.get("BzH_Bz_angle9_deg"), g.get("dNH_A"))

    rows = [("X-ray (293 K)", 2.632, 2.795, 5.96, None)]

    candidates = [
        (r"M1 B3LYP ($\varepsilon=1$)", _from_opt(opts.get("c2_gas"))),
        (r"M1 B3LYP-D3 ($\varepsilon=1$)", _from_opt(opts.get("c3_gas"))),
        (r"M1 CAM-B3LYP-D3 ($\varepsilon=1$)", _from_opt(opts.get("c4_gas"))),
        (r"M1 B3LYP-D3 ($\varepsilon=78.4$)", _from_opt(opts.get("c3_pcm"))),
    ]
    c11_first = next(iter(c11p.values()), None)
    candidates.append(("M3 Tetramer (67-atom)", _from_opt(c11_first)))
    c10_first = (next(iter(c10m.values()), None) or {}).get("pyscf_hopt")
    candidates.append(("M3 Embedded (hybrid)", _from_opt(c10_first)))
    candidates.append(("M4 PBE-D3(BJ)", _from_qe(pq.get("p1_relax"))))
    candidates.append(("M4 optB88-vdW", _from_qe(pq.get("p1b_optb88"))))

    for label, vals in candidates:
        if vals is not None and vals[0] is not None:
            rows.append((label, *vals))

    return {"models": rows}


def plot(data: dict, out_stem: Path, is_mock: bool = False):
    st.apply()
    rows = data["models"]
    labels = [r[0] for r in rows]
    x = np.arange(len(labels))
    no = [r[1] for r in rows]
    nn = [r[2] for r in rows]
    ang = [r[3] for r in rows]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(st.DOUBLE_W, 3.15), gridspec_kw={"wspace": 0.24})

    # Panel (a): Heavy-atom donor-acceptor separations
    ax1.axhline(2.632, color=st.OI["vermilion"], ls=":", lw=0.85, alpha=0.75)
    ax1.axhline(2.795, color=st.OI["blue"], ls=":", lw=0.85, alpha=0.75)
    for i, (v_no, v_nn) in enumerate(zip(no, nn)):
        if v_no is not None:
            ax1.scatter(i - 0.13, v_no, color=st.OI["vermilion"], s=40, zorder=4,
                        label=r"$d(\mathrm{N5}\cdots\mathrm{O7})$" if i == 0 else None)
        if v_nn is not None:
            ax1.scatter(i + 0.13, v_nn, color=st.OI["blue"], marker="s", s=36, zorder=4,
                        label=r"$d(\mathrm{N4}\cdots\mathrm{N6})$" if i == 0 else None)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=6.2, rotation=32, ha="right", rotation_mode="anchor")
    ax1.set_ylabel("Donor–acceptor distance (Å)")
    ax1.set_ylim(2.50, 2.91)
    ax1.legend(loc="upper right", fontsize=6.6, framealpha=0.92)
    ax1.set_title(r"$\mathbf{(a)}$ Heavy-atom H-bond separations", loc="left", fontsize=7.8, pad=6)

    # Panel (b): BzH+/Bz interplanar angle
    vals = [a if a is not None else 0.0 for a in ang]
    cols = [st.OI["black"] if i == 0 else (st.OI["green"] if (a is not None and a < 12.0) else st.OI["orange"])
            for i, a in enumerate(ang)]
    ax2.bar(x, vals, width=0.56, color=cols, edgecolor="#222222", lw=0.5, zorder=3)
    ax2.axhline(5.96, color=st.OI["black"], ls="--", lw=0.85, zorder=2)
    for i, a in enumerate(ang):
        if a is not None:
            ax2.text(i, a + 1.8, f"{a:.1f}°", ha="center", va="bottom", fontsize=6.3)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=6.2, rotation=32, ha="right", rotation_mode="anchor")
    ax2.set_ylabel(r"BzH$^+$/Bz interplanar angle (°)")
    ax2.set_ylim(0, 92)
    ax2.set_title(r"$\mathbf{(b)}$ Ring coplanarity retained in the crystal models", loc="left", fontsize=7.8, pad=6)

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
    print(f"[Fig 5] Generated {', '.join(str(p) for p in paths)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
