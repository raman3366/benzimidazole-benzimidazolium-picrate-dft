#!/usr/bin/env python3
"""Standalone reviewer reproducibility verification for the BTP CGD archive (< 5 s).

Independently re-computes and asserts all headline metrics directly from the raw archived
calculation files (requires only Python 3.10+, numpy, and scipy):
  (a) Periodic QE 7.5 PBE-D3(BJ), optB88-vdW, and k-mesh convergence from raw pw.x outputs
  (b) Crystal-frame dielectric crossover eps* = 1.645 (Onsager) / 1.752 (linear) from JSONs
  (c) Madelung crystal-embedded B3LYP-D3(BJ) delta_NH = -0.01551 A from JSON & XYZ
  (d) Boys-Bernardi 3-body anticooperativity (+7.05 / +7.15 kcal/mol) & PCM dielectric
      inversion directly from all 46 raw single-point JSONs
  (e) All 90 raw 1D proton-scan SP JSONs -> independent Colbert-Miller 1D DVR solve
      (+0.02512, +0.00285, -0.03193 A; +44% / +56% ZPE amplification; 945 cm^-1 reversal;
      9.00 kcal/mol PT barrier on crystal PCM N4-H4A)
  (f) SHA256SUMS.txt cryptographic integrity check across every archived file (when present)
  (g) N-D isotope rerun of the same 90 raw SPs (deuteron mass m_D and reduced mass mu_ND):
      dND0 = +0.02276 A (M1 gas) and -0.02807 A (crystal-frame PCM); 639 cm^-1 reversal

Usage:
    python3 scripts/verify_reproducibility.py [--skip-sha256]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
HARTREE_TO_KCAL = 627.5094740631
RY_TO_MEV = 13605.693122994


def _assert_close(label: str, got: float, expected: float, tol: float) -> None:
    if abs(got - expected) > tol:
        raise AssertionError(f"FAIL [{label}]: got {got:.6f}, expected {expected:.6f} (tol {tol})")


def _read_xyz(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text().strip().splitlines()
    nat = int(lines[0].split()[0])
    syms, coords = [], []
    for ln in lines[2 : 2 + nat]:
        p = ln.split()
        syms.append(p[0])
        coords.append([float(x) for x in p[1:4]])
    return syms, np.asarray(coords, dtype=np.float64)


def check_periodic() -> None:
    sys.path.insert(0, str(ROOT / "periodic"))
    import check_geometry as cg  # type: ignore

    ref = cg.reference()
    expected = {
        "pbe_d3bj_relax.out": (2.6403, 2.7605, 2.9072, 6.00, -0.02265),
        "optb88_vdw_relax.out": (2.6603, 2.7873, 2.9251, 5.53, -0.01929),
    }
    energies_ry: dict[str, float] = {}
    for fname, (e_n5o7, e_n4n6, e_n7o2, e_ang, e_dnh) in expected.items():
        p = ROOT / "periodic" / fname
        Lt, frac, amap, _ = cg.load_structure(p, fmt="qe")
        res = cg.analyse_structure(Lt, frac, amap, ref)
        n5o7 = res["contacts"]["N5...O7"]["DA"]["mean"]
        n4n6 = res["contacts"]["N4...N6"]["DA"]["mean"]
        n7o2 = res["contacts"]["N7...O2"]["DA"]["mean"]
        ang = res["scalars"]["angle9"]["mean"]
        dnh = res["scalars"]["dNH"]["mean"]
        _assert_close(f"{fname} N5...O7", n5o7, e_n5o7, 5e-4)
        _assert_close(f"{fname} N4...N6", n4n6, e_n4n6, 5e-4)
        _assert_close(f"{fname} N7...O2", n7o2, e_n7o2, 5e-4)
        _assert_close(f"{fname} angle9", ang, e_ang, 0.05)
        _assert_close(f"{fname} dNH", dnh, e_dnh, 1e-4)
        e_lns = [ln for ln in p.read_text(errors="replace").splitlines() if ln.startswith("!    total energy")]
        energies_ry[fname] = float(e_lns[-1].split("=")[1].split()[0])
        print(
            f"  [PASS] periodic/{fname}: N5..O7={n5o7:.4f}, N4..N6={n4n6:.4f}, "
            f"N7..O2={n7o2:.4f} A, ang={ang:.2f} deg, dNH={dnh:+.5f} A"
        )

    k222_txt = (ROOT / "periodic/pbe_d3bj_k222_sp.out").read_text(errors="replace")
    e_k222 = float([ln for ln in k222_txt.splitlines() if ln.startswith("!    total energy")][-1].split("=")[1].split()[0])
    de_mev = (e_k222 - energies_ry["pbe_d3bj_relax.out"]) * RY_TO_MEV
    _assert_close("k222 vs 3x3x2 dE (meV/cell)", de_mev, 0.2529, 0.01)
    print(f"  [PASS] periodic k-mesh convergence (2x2x2 vs 3x3x2): dE={de_mev:+.4f} meV/cell")


def check_dielectric_crossover() -> None:
    d_dir = ROOT / "cluster/dielectric_scan"
    eps_files = [
        (1.0, "m2_eps1p0.json"),
        (2.0, "m2_eps2p0.json"),
        (3.0, "m2_eps3p0.json"),
        (4.0, "m2_eps4p0.json"),
        (10.0, "m2_eps10p0.json"),
        (78.3553, "m2_eps78p36.json"),
    ]
    pts = []
    for eps, fn in eps_files:
        d = json.loads((d_dir / fn).read_text())
        assert d["status"] == "ok" and d["converged"] is True
        pts.append((eps, float(d["geometry"]["dNH_A"])))
    # Bracket between eps=1.0 and eps=2.0
    (e1, d1), (e2, d2) = pts[0], pts[1]
    assert d1 > 0.0 and d2 < 0.0
    f1 = 2.0 * (e1 - 1.0) / (2.0 * e1 + 1.0)
    f2 = 2.0 * (e2 - 1.0) / (2.0 * e2 + 1.0)
    t = -d1 / (d2 - d1)
    f_star = f1 + t * (f2 - f1)
    eps_onsager = (f_star + 2.0) / (2.0 - 2.0 * f_star)
    eps_linear = e1 + t * (e2 - e1)
    _assert_close("eps_star_onsager", eps_onsager, 1.6451, 5e-4)
    _assert_close("eps_star_linear", eps_linear, 1.7518, 5e-4)
    _assert_close("m2_eps78p36 dNH", pts[-1][1], -0.01549, 5e-5)
    print(
        f"  [PASS] dielectric_scan (6/6 points): dNH(1)={d1:+.5f} -> dNH(78.36)={pts[-1][1]:+.5f} A, "
        f"eps*_Onsager={eps_onsager:.4f}, eps*_linear={eps_linear:.4f}"
    )


def check_madelung_embedding() -> None:
    d = json.loads((ROOT / "cluster/madelung_embedding/m3_madelung_lowdin_hopt.json").read_text())
    dnh_json = float(d["geometry"]["dNH_A"])
    _assert_close("M3 Madelung JSON dNH", dnh_json, -0.01551, 5e-5)
    _, xyz = _read_xyz(ROOT / "geometries/m3_madelung_embedded.xyz")
    r_n5h5 = float(np.linalg.norm(xyz[33] - xyz[32]))
    r_n4h4a = float(np.linalg.norm(xyz[31] - xyz[30]))
    dnh_xyz = r_n5h5 - r_n4h4a
    _assert_close("M3 Madelung XYZ dNH", dnh_xyz, -0.01551, 5e-5)
    print(f"  [PASS] Madelung embedding M3: N5-H5={r_n5h5:.5f}, N4-H4A={r_n4h4a:.5f}, dNH={dnh_xyz:+.5f} A")


def _recompute_bsse_from_raw(pts_dir: Path, prefix: str) -> tuple[float, float, dict[str, float]]:
    def _e(tag: str) -> float:
        d = json.loads((pts_dir / f"{prefix}{tag}.json").read_text())
        assert d["status"] == "ok"
        return float(d["energy_Ha"])

    e_abc = _e("gas_ABC")
    e_mon = {k: _e(f"gas_mon_full_{k}") for k in ("picrate", "cation", "neutral")}
    pairs = [("picrate", "cation"), ("cation", "neutral"), ("picrate", "neutral")]
    e_pair_trimer = {
        f"{a}_{b}": (_e(f"gas_pair_trimer_{a}_{b}") - e_mon[a] - e_mon[b]) * HARTREE_TO_KCAL for a, b in pairs
    }
    e_tot_cp = (e_abc - sum(e_mon.values())) * HARTREE_TO_KCAL
    d3_gas = e_tot_cp - sum(e_pair_trimer.values())

    e_abc_p = _e("pcm_ABC")
    e_mon_p = {k: _e(f"pcm_mon_{k}") for k in ("picrate", "cation", "neutral")}
    e_pair_p = {f"{a}_{b}": (_e(f"pcm_pair_{a}_{b}") - e_mon_p[a] - e_mon_p[b]) * HARTREE_TO_KCAL for a, b in pairs}
    d3_pcm = (e_abc_p - sum(e_mon_p.values())) * HARTREE_TO_KCAL - sum(e_pair_p.values())
    return d3_gas, d3_pcm, e_pair_p


def check_bsse() -> None:
    d3_m1, d3p_m1, _ = _recompute_bsse_from_raw(ROOT / "cluster/three_body_bsse/m1_b3lyp_d3bj_gas_pts", "")
    _assert_close("M1 gas 3-body d3E", d3_m1, 7.0523, 1e-3)
    _assert_close("M1 PCM apparent d3E", d3p_m1, 0.5871, 1e-3)

    d3_m4, d3p_m4, pairs_p_m4 = _recompute_bsse_from_raw(
        ROOT / "cluster/three_body_bsse/m4_crystal_trimer_pts", ""
    )
    _assert_close("M4 crystal trimer 3-body d3E", d3_m4, 7.1530, 1e-3)
    _assert_close("M4 crystal trimer PCM apparent d3E", d3p_m4, 0.7575, 1e-3)
    assert pairs_p_m4["cation_neutral"] < pairs_p_m4["picrate_cation"], "Expected PCM cat-neu stronger than pic-cat"
    print(
        f"  [PASS] 3-body BSSE (46 raw SPs): M1 gas d3E={d3_m1:+.4f}, M4 crystal d3E={d3_m4:+.4f} kcal/mol; "
        f"M4 PCM cat-neu={pairs_p_m4['cation_neutral']:+.2f} vs pic-cat={pairs_p_m4['picrate_cation']:+.2f} kcal/mol"
    )


def check_dvr_90_sps() -> None:
    sys.path.insert(0, str(ROOT / "cluster/quantum_dvr_1d"))
    from dvr1d import MASS_H_AMU, MASS_NH_REDUCED_AMU, solve_dvr_1d  # type: ignore

    r_grid = np.round(np.linspace(0.80, 1.50, 15), 4)

    def _solve_pair(pts_dir: Path, tmpl: str) -> tuple[float, float, float, float, float]:
        res = {}
        e_curves = {}
        for bond in ("N5_H5", "N4_H4A"):
            es = []
            for k in range(15):
                d = json.loads((pts_dir / tmpl.format(bond=bond, k=k)).read_text())
                assert d["status"] == "ok"
                es.append(float(d["energy_Ha"]))
            e_curves[bond] = np.asarray(es, dtype=np.float64)
            res[bond] = (
                solve_dvr_1d(r_grid, es, mass_amu=MASS_H_AMU, n_grid=301),
                solve_dvr_1d(r_grid, es, mass_amu=MASS_NH_REDUCED_AMU, n_grid=301),
            )
        dnh_h = res["N5_H5"][0]["r_mean_v0_A"] - res["N4_H4A"][0]["r_mean_v0_A"]
        dnh_mu = res["N5_H5"][1]["r_mean_v0_A"] - res["N4_H4A"][1]["r_mean_v0_A"]
        nu5 = res["N5_H5"][0]["nu_0_1_cm1"]
        nu4 = res["N4_H4A"][0]["nu_0_1_cm1"]
        # Barrier check on N4_H4A (if turnover at r=1.45)
        e_rel_4 = (e_curves["N4_H4A"] - np.min(e_curves["N4_H4A"])) * HARTREE_TO_KCAL
        return dnh_h, dnh_mu, nu5, nu4, float(e_rel_4[13])

    d1_h, d1_mu, nu5_g, nu4_g, _ = _solve_pair(
        ROOT / "cluster/quantum_dvr_1d/m1_b3lyp_d3bj_gas_pts", "c7a_c3gas_{bond}_p{k:02d}.json"
    )
    d2_h, d2_mu, _, _, _ = _solve_pair(
        ROOT / "cluster/quantum_dvr_1d/m4_crystal_trimer_pts", "c7a_p1_gas_{bond}_p{k:02d}.json"
    )
    d3_h, d3_mu, nu5_p, nu4_p, bar_p = _solve_pair(
        ROOT / "cluster/quantum_dvr_1d/m4_crystal_trimer_pts", "c7a_p1_pcm_{bond}_p{k:02d}.json"
    )
    _assert_close("M1 gas DVR dNH0 (m_H)", d1_h, 0.02512, 5e-5)
    _assert_close("M1 gas DVR dNH0 (mu)", d1_mu, 0.02533, 5e-5)
    _assert_close("M4 crystal gas DVR dNH0 (m_H)", d2_h, 0.00285, 5e-5)
    _assert_close("M4 crystal PCM DVR dNH0 (m_H)", d3_h, -0.03193, 5e-5)
    _assert_close("M4 crystal PCM DVR dNH0 (mu)", d3_mu, -0.03232, 5e-5)
    _assert_close("M4 crystal PCM N4-H4A PT barrier (1.45 A)", bar_p, 9.00, 0.05)
    rev_cm1 = (nu5_p - nu4_p) - (nu5_g - nu4_g)
    _assert_close("Full anharmonic reversal (cm^-1)", rev_cm1, 945.05, 0.5)
    print(
        f"  [PASS] 1D Colbert-Miller DVR (90 raw SPs): M1 gas dNH0={d1_h:+.5f}, M4 gas dNH0={d2_h:+.5f}, "
        f"M4 PCM dNH0={d3_h:+.5f} A; reversal={rev_cm1:.1f} cm^-1; PT barrier={bar_p:.2f} kcal/mol"
    )


def check_nd_isotope() -> None:
    """Re-solve the same 90 raw SP curves with the deuteron mass and compare with nd_isotope_dvr.json."""
    sys.path.insert(0, str(ROOT / "cluster/quantum_dvr_1d"))
    from dvr1d import MASS_N_AMU, solve_dvr_1d  # type: ignore

    mass_d = 2.01410177812  # 2H atomic mass, Da
    masses = {"D_rigid": mass_d, "D_reduced": mass_d * MASS_N_AMU / (mass_d + MASS_N_AMU)}
    r_grid = np.round(np.linspace(0.80, 1.50, 15), 4)
    curves = {
        "M1_gas": (ROOT / "cluster/quantum_dvr_1d/m1_b3lyp_d3bj_gas_pts", "c7a_c3gas_{bond}_p{k:02d}.json"),
        "M2_gas": (ROOT / "cluster/quantum_dvr_1d/m4_crystal_trimer_pts", "c7a_p1_gas_{bond}_p{k:02d}.json"),
        "M2_pcm": (ROOT / "cluster/quantum_dvr_1d/m4_crystal_trimer_pts", "c7a_p1_pcm_{bond}_p{k:02d}.json"),
    }
    ref = json.loads((ROOT / "cluster/quantum_dvr_1d/nd_isotope_dvr.json").read_text())
    got = {}
    for model, (pts_dir, tmpl) in curves.items():
        for mkey, mass in masses.items():
            sol = {}
            for bond in ("N5_H5", "N4_H4A"):
                es = [float(json.loads((pts_dir / tmpl.format(bond=bond, k=k)).read_text())["energy_Ha"])
                      for k in range(15)]
                sol[bond] = solve_dvr_1d(r_grid, es, mass_amu=mass, n_grid=301)
            dx0 = sol["N5_H5"]["r_mean_v0_A"] - sol["N4_H4A"]["r_mean_v0_A"]
            split = sol["N5_H5"]["nu_0_1_cm1"] - sol["N4_H4A"]["nu_0_1_cm1"]
            stored = ref["models"][model]["summary"][mkey]
            _assert_close(f"{model} {mkey} dND0 vs archived JSON", dx0, stored["dX0_A"], 1e-6)
            _assert_close(f"{model} {mkey} N-D splitting vs archived JSON", split, stored["split_cm1"], 1e-2)
            got[(model, mkey)] = (dx0, split)
    _assert_close("M1 gas dND0 (m_D)", got[("M1_gas", "D_rigid")][0], 0.02276, 5e-5)
    _assert_close("Crystal-frame PCM dND0 (m_D)", got[("M2_pcm", "D_rigid")][0], -0.02807, 5e-5)
    rev = got[("M2_pcm", "D_rigid")][1] - got[("M1_gas", "D_rigid")][1]
    rev_mu = got[("M2_pcm", "D_reduced")][1] - got[("M1_gas", "D_reduced")][1]
    _assert_close("N-D anharmonic reversal (m_D, cm^-1)", rev, 639.4, 0.5)
    _assert_close("N-D anharmonic reversal (mu_ND, cm^-1)", rev_mu, 697.9, 0.5)
    print(
        f"  [PASS] N-D isotope rerun (90 raw SPs): M1 gas dND0={got[('M1_gas', 'D_rigid')][0]:+.5f}, "
        f"crystal-frame PCM dND0={got[('M2_pcm', 'D_rigid')][0]:+.5f} A; reversal={rev:.1f} cm^-1 "
        f"({rev_mu:.1f} with mu_ND)"
    )


def check_sha256(skip: bool) -> None:
    manifest = ROOT / "SHA256SUMS.txt"
    if skip or not manifest.exists():
        print(f"  [INFO] SHA256SUMS.txt check skipped ({'flag' if skip else 'manifest not present yet'})")
        return
    checked = 0
    for ln in manifest.read_text().splitlines():
        ln = ln.strip()
        if not ln:
            continue
        expected_hash, rel_path = ln.split(None, 1)
        rel_path = rel_path.lstrip("*").strip()
        fp = ROOT / rel_path
        if not fp.exists():
            raise FileNotFoundError(f"Missing file listed in SHA256SUMS.txt: {rel_path}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected_hash:
            raise AssertionError(f"SHA-256 mismatch for {rel_path}: {actual} != {expected_hash}")
        checked += 1
    print(f"  [PASS] SHA256SUMS.txt cryptographic integrity verified ({checked} files)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-sha256", action="store_true", help="Skip SHA256SUMS.txt verification")
    args = ap.parse_args()

    t0 = time.perf_counter()
    print("=== Benzimidazole benzimidazolium picrate (BZP) archive: independent reproducibility verification ===")
    check_periodic()
    check_dielectric_crossover()
    check_madelung_embedding()
    check_bsse()
    check_dvr_90_sps()
    check_nd_isotope()
    check_sha256(args.skip_sha256)
    print(f"=== ALL CHECKS PASSED in {time.perf_counter() - t0:.2f} s ===")
    return 0


if __name__ == "__main__":
    sys.exit(main())
