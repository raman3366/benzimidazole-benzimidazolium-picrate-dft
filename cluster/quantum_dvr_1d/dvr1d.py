#!/usr/bin/env python3
"""1D Colbert-Miller Discrete Variable Representation (DVR) solver for N-H proton motion.

Computes vibrationally averaged bond lengths <r>_0, zero-point RMS amplitudes, and
anharmonic fundamentals nu_{0->1} from 1D proton potential energy curves (e.g., C7a rigid
N-H scans in BTP).

Reference:
    D. T. Colbert and W. H. Miller, J. Chem. Phys. 96, 1982-1991 (1992).

Units:
    Input distances in Angstrom, energies in Hartree.
    Internal calculation in atomic units (Bohr, Hartree, electron mass m_e = 1).

Usage:
    python calcs/dvr/dvr1d.py --selftest
    python calcs/dvr/dvr1d.py scan.json [--mass proton|nh|both] [--npts 301] [--out dvr.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Sequence

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator, make_interp_spline
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

# CODATA 2018 / IUPAC atomic constants
BOHR_PER_ANGSTROM = 1.0 / 0.529177210903
ANGSTROM_PER_BOHR = 0.529177210903
HARTREE_TO_CM1 = 219474.63136320
HARTREE_TO_KCAL = 627.5094740631
AMU_TO_ME = 1822.888486209

# Standard isotopic masses (1H and 14N, atomic masses in Da)
MASS_H_AMU = 1.00782503223
MASS_N_AMU = 14.00307400443
MASS_NH_REDUCED_AMU = (MASS_H_AMU * MASS_N_AMU) / (MASS_H_AMU + MASS_N_AMU)


def colbert_miller_kinetic(n_pts: int, dr_bohr: float, mass_me: float) -> np.ndarray:
    """Colbert-Miller (1992) infinite-line uniform-grid DVR kinetic energy matrix (Hartree)."""
    idx = np.arange(n_pts, dtype=np.int64)
    diff = idx[:, None] - idx[None, :]
    T = np.zeros((n_pts, n_pts), dtype=np.float64)
    off = diff != 0
    d_off = diff[off].astype(np.float64)
    sign = np.where((diff[off] % 2) == 0, 1.0, -1.0)
    T[off] = sign * 2.0 / (d_off * d_off)
    np.fill_diagonal(T, (math.pi ** 2) / 3.0)
    T *= 1.0 / (2.0 * mass_me * dr_bohr * dr_bohr)
    return T


def solve_dvr_1d(
    r_ang: Sequence[float],
    e_ha: Sequence[float],
    mass_amu: float = MASS_H_AMU,
    n_grid: int = 301,
    interpolator: str = "quintic",
    n_states: int = 4,
    r_min_ang: float | None = None,
    r_max_ang: float | None = None,
) -> dict:
    """Solve the 1D nuclear Schrodinger equation on a scanned potential energy curve.

    Parameters
    ----------
    r_ang : sequence of float
        Scanned proton coordinate values in Angstrom (at least 5 points, strictly monotonic).
    e_ha : sequence of float
        Electronic energies in Hartree corresponding to r_ang.
    mass_amu : float
        Effective nuclear mass in amu (MASS_H_AMU for rigid-frame scan; MASS_NH_REDUCED_AMU
        for two-body N-H reduced mass).
    n_grid : int
        Number of uniform DVR grid points across [r_min, r_max].
    interpolator : {'quintic', 'cubic', 'pchip'}
        Spline interpolation scheme. 'quintic' (degree-5 B-spline, falls back to cubic if <6 pts)
        gives smooth, accurate second derivatives for harmonic curvature; 'cubic' is standard
        not-a-knot cubic spline; 'pchip' is shape-preserving.
    n_states : int
        Number of lowest vibrational eigenstates to report.
    """
    r_in = np.asarray(r_ang, dtype=np.float64)
    e_in = np.asarray(e_ha, dtype=np.float64)
    if r_in.ndim != 1 or e_in.ndim != 1 or len(r_in) != len(e_in):
        raise ValueError("r_ang and e_ha must be 1D arrays of equal length")
    if len(r_in) < 5:
        raise ValueError("Need at least 5 scan points for reliable spline + DVR")

    order = np.argsort(r_in)
    r_in = r_in[order]
    e_in = e_in[order]
    if np.any(np.diff(r_in) <= 0.0):
        raise ValueError("r_ang contains duplicate coordinates")

    e_ref = float(np.min(e_in))
    v_in = e_in - e_ref

    eff_interp = interpolator
    if interpolator == "quintic":
        if len(r_in) >= 6:
            spline = make_interp_spline(r_in, v_in, k=5)
        else:
            eff_interp = "cubic"
            spline = CubicSpline(r_in, v_in, bc_type="not-a-knot")
    elif interpolator == "cubic":
        spline = CubicSpline(r_in, v_in, bc_type="not-a-knot")
    elif interpolator == "pchip":
        spline = PchipInterpolator(r_in, v_in)
    else:
        raise ValueError(f"Unknown interpolator: {interpolator!r}")

    lo = float(r_in[0]) if r_min_ang is None else float(r_min_ang)
    hi = float(r_in[-1]) if r_max_ang is None else float(r_max_ang)
    if lo < r_in[0] - 1e-12 or hi > r_in[-1] + 1e-12:
        raise ValueError("DVR grid bounds must lie within scanned r_ang range (no extrapolation)")

    # Equilibrium minimum of the interpolated potential
    min_idx = int(np.argmin(v_in))
    b_lo = r_in[max(0, min_idx - 1)]
    b_hi = r_in[min(len(r_in) - 1, min_idx + 1)]
    opt = minimize_scalar(lambda x: float(spline(x)), bounds=(b_lo, b_hi), method="bounded")
    r_eq_ang = float(opt.x)
    v_min_ha = float(opt.fun)

    # Harmonic curvature at r_eq (in Ha/Bohr^2)
    d2v_dang2 = float(spline.derivative(2)(r_eq_ang))
    k_au = d2v_dang2 * (ANGSTROM_PER_BOHR ** 2)
    mass_me = mass_amu * AMU_TO_ME
    omega_harm_cm1 = (
        math.sqrt(k_au / mass_me) * HARTREE_TO_CM1 if k_au > 0.0 else float("nan")
    )

    # Build DVR grid and Hamiltonian
    r_grid_ang = np.linspace(lo, hi, n_grid, dtype=np.float64)
    r_grid_bohr = r_grid_ang * BOHR_PER_ANGSTROM
    dr_bohr = float(r_grid_bohr[1] - r_grid_bohr[0])

    v_grid = np.asarray(spline(r_grid_ang), dtype=np.float64) - v_min_ha
    T = colbert_miller_kinetic(n_grid, dr_bohr, mass_me)
    H = T + np.diag(v_grid)

    evals, evecs = eigh(H, subset_by_index=[0, min(n_states, n_grid) - 1])

    states = []
    for v in range(len(evals)):
        psi = evecs[:, v]
        prob = psi * psi  # already normalized: sum(prob) == 1
        r_mean = float(np.sum(prob * r_grid_ang))
        r2_mean = float(np.sum(prob * r_grid_ang * r_grid_ang))
        r_rms = math.sqrt(max(0.0, r2_mean - r_mean * r_mean))
        r_mode = float(r_grid_ang[int(np.argmax(prob))])
        edge_prob = float(prob[0] + prob[-1])
        states.append(
            {
                "v": v,
                "E_rel_Ha": float(evals[v]),
                "E_rel_cm1": float(evals[v] * HARTREE_TO_CM1),
                "E_abs_Ha": float(e_ref + v_min_ha + evals[v]),
                "r_mean_A": r_mean,
                "r_rms_A": r_rms,
                "r_mode_A": r_mode,
                "edge_prob": edge_prob,
            }
        )

    nu01_cm1 = float((evals[1] - evals[0]) * HARTREE_TO_CM1) if len(evals) > 1 else None
    nu02_cm1 = float((evals[2] - evals[0]) * HARTREE_TO_CM1) if len(evals) > 2 else None
    zpe_cm1 = float(evals[0] * HARTREE_TO_CM1)
    anharm_shift_cm1 = (
        float(nu01_cm1 - omega_harm_cm1)
        if (nu01_cm1 is not None and not math.isnan(omega_harm_cm1))
        else None
    )

    warnings = []
    if states[0]["edge_prob"] > 1e-6:
        warnings.append(
            f"v=0 boundary probability {states[0]['edge_prob']:.2e} > 1e-6; scan window may be too narrow"
        )
    if len(states) > 1 and states[1]["edge_prob"] > 1e-4:
        warnings.append(
            f"v=1 boundary probability {states[1]['edge_prob']:.2e} > 1e-4; scan window may clip v=1"
        )

    return {
        "method": "Colbert-Miller 1D DVR",
        "interpolator": eff_interp,
        "n_scan_points": int(len(r_in)),
        "n_grid": int(n_grid),
        "r_window_A": [lo, hi],
        "mass_amu": float(mass_amu),
        "r_eq_A": r_eq_ang,
        "V_min_Ha": float(e_ref + v_min_ha),
        "omega_harm_cm1": omega_harm_cm1 if not math.isnan(omega_harm_cm1) else None,
        "zpe_cm1": zpe_cm1,
        "nu_0_1_cm1": nu01_cm1,
        "nu_0_2_cm1": nu02_cm1,
        "anharmonic_shift_cm1": anharm_shift_cm1,
        "r_mean_v0_A": states[0]["r_mean_A"],
        "r_rms_v0_A": states[0]["r_rms_A"],
        "zpe_elongation_A": float(states[0]["r_mean_A"] - r_eq_ang),
        "r_mean_v1_A": states[1]["r_mean_A"] if len(states) > 1 else None,
        "states": states,
        "warnings": warnings,
    }


def run_selftest() -> bool:
    """Validate Colbert-Miller 1D DVR against the exact analytical Morse oscillator."""
    # Representative N-H Morse potential: De = 0.175 Ha (~110 kcal/mol),
    # a = 1.15 Bohr^-1, r_e = 1.05 A, mass = m_H (rigid scan) and mu_NH (two-body)
    De_ha = 0.175
    a_bohr_inv = 1.15
    re_ang = 1.05
    re_bohr = re_ang * BOHR_PER_ANGSTROM

    all_ok = True
    for label, mass_amu in (("proton_rigid", MASS_H_AMU), ("nh_reduced", MASS_NH_REDUCED_AMU)):
        m_me = mass_amu * AMU_TO_ME
        # Exact analytical Morse parameters (atomic units, hbar = 1):
        # omega_e = a * sqrt(2 * De / m),  omega_e * x_e = a^2 / (2 * m)
        we_au = a_bohr_inv * math.sqrt(2.0 * De_ha / m_me)
        wexe_au = (a_bohr_inv ** 2) / (2.0 * m_me)
        exact_E_cm1 = [
            (we_au * (v + 0.5) - wexe_au * (v + 0.5) ** 2) * HARTREE_TO_CM1
            for v in range(3)
        ]
        exact_nu01 = exact_E_cm1[1] - exact_E_cm1[0]
        exact_nu02 = exact_E_cm1[2] - exact_E_cm1[0]
        exact_we = we_au * HARTREE_TO_CM1

        # Test 1: dense sampling (direct accuracy of DVR matrix)
        r_dense = np.linspace(0.65, 1.85, 61)
        dr_b = (r_dense - re_ang) * BOHR_PER_ANGSTROM
        e_dense = -100.0 + De_ha * (1.0 - np.exp(-a_bohr_inv * dr_b)) ** 2
        res_dense = solve_dvr_1d(r_dense, e_dense, mass_amu=mass_amu, n_grid=301)

        err_e0 = abs(res_dense["states"][0]["E_rel_cm1"] - exact_E_cm1[0])
        err_nu01 = abs(res_dense["nu_0_1_cm1"] - exact_nu01)
        err_nu02 = abs(res_dense["nu_0_2_cm1"] - exact_nu02)
        err_we = abs(res_dense["omega_harm_cm1"] - exact_we)

        # Test 2: realistic 15-point scan grid (as in C7a: 0.80 to 1.50 A, 0.05 A step)
        r_scan = np.linspace(0.75, 1.55, 17)
        dr_s = (r_scan - re_ang) * BOHR_PER_ANGSTROM
        e_scan = -100.0 + De_ha * (1.0 - np.exp(-a_bohr_inv * dr_s)) ** 2
        res_scan = solve_dvr_1d(r_scan, e_scan, mass_amu=mass_amu, n_grid=301)
        err_scan_nu01 = abs(res_scan["nu_0_1_cm1"] - exact_nu01)
        err_scan_r0 = abs(res_scan["r_mean_v0_A"] - res_dense["r_mean_v0_A"])

        # Test 3: grid-size convergence (201 vs 401)
        res_401 = solve_dvr_1d(r_dense, e_dense, mass_amu=mass_amu, n_grid=401)
        grid_diff = abs(res_401["nu_0_1_cm1"] - res_dense["nu_0_1_cm1"])

        ok = (
            err_e0 < 0.05
            and err_nu01 < 0.05
            and err_nu02 < 0.1
            and err_we < 0.1
            and err_scan_nu01 < 2.0
            and err_scan_r0 < 1e-4
            and grid_diff < 1e-4
            and res_dense["zpe_elongation_A"] > 0.01  # Morse anharmonicity elongates <r>_0
            and len(res_dense["warnings"]) == 0
        )
        all_ok &= ok
        print(
            f"[{'PASS' if ok else 'FAIL'}] {label}: "
            f"exact nu01={exact_nu01:.2f} cm-1, DVR(61pt)={res_dense['nu_0_1_cm1']:.2f} "
            f"(err={err_nu01:.4f}), DVR(17pt)={res_scan['nu_0_1_cm1']:.2f} "
            f"(err={err_scan_nu01:.3f}), <r>_0={res_dense['r_mean_v0_A']:.5f} A "
            f"(+{(res_dense['zpe_elongation_A']):.5f} A), rms={res_dense['r_rms_v0_A']:.4f} A, "
            f"grid_diff={grid_diff:.2e}"
        )

    print(f"Morse DVR selftest: {'PASSED' if all_ok else 'FAILED'}")
    return all_ok


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input_json", nargs="?", help="JSON file with {'r_A': [...], 'E_Ha': [...]}")
    ap.add_argument("--selftest", action="store_true", help="Run analytical Morse oscillator validation")
    ap.add_argument("--mass", choices=("proton", "nh", "both"), default="both",
                    help="Nuclear mass model (default: both proton rigid-frame and N-H reduced)")
    ap.add_argument("--npts", type=int, default=301, help="DVR grid size (default: 301)")
    ap.add_argument("--interp", choices=("quintic", "cubic", "pchip"), default="quintic")
    ap.add_argument("--out", help="Optional output JSON path")
    args = ap.parse_args(argv)

    if args.selftest:
        return 0 if run_selftest() else 1
    if not args.input_json:
        ap.error("Provide input_json or --selftest")

    data = json.loads(Path(args.input_json).read_text())
    r_ang = data.get("r_A") or data.get("r_ang")
    e_ha = data.get("E_Ha") or data.get("e_ha")
    if r_ang is None or e_ha is None:
        raise SystemExit("Input JSON must contain 'r_A' and 'E_Ha' lists")

    out: dict = {"source": str(args.input_json)}
    if args.mass in ("proton", "both"):
        out["proton_rigid"] = solve_dvr_1d(r_ang, e_ha, mass_amu=MASS_H_AMU, n_grid=args.npts, interpolator=args.interp)
    if args.mass in ("nh", "both"):
        out["nh_reduced"] = solve_dvr_1d(r_ang, e_ha, mass_amu=MASS_NH_REDUCED_AMU, n_grid=args.npts, interpolator=args.interp)

    txt = json.dumps(out, indent=2, allow_nan=False) + "\n"
    if args.out:
        Path(args.out).write_text(txt)
    else:
        print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
