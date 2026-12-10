#!/usr/bin/env python3
"""Generate publication-grade Crystal Growth & Design (CGD) main & SI tables directly from
data/revision/master_summary.json, data/revision/x5_cif_adp.json, and Stage 2 JSON records.

Writes Markdown pipe tables with pandoc captions/labels to papers/btp/tables/cgd/:
  Main (4):
    - tbl1_cgd_codes_convergence.md   (C1 two-code PySCF vs Psi4, DF error, B1 def2-TZVPD)
    - tbl2_cgd_functional_panel.md    (C2/C3/C3r/C4/C5 dispersion, functional & cavity panel)
    - tbl3_cgd_crystal_embedding.md   (Five-level model hierarchy vs 293 K X-ray)
    - tbl4_cgd_cooperativity_qtaim.md (E1 BSSE 3-body anticooperativity + X3 QTAIM & Hirshfeld/CM5)
  SI (5):
    - tblS2_cgd_convergence.md        (4-criterion optimization convergence audit)
    - tblS3_cgd_x5_adp_tls.md         (X5 293 K ADP, Hirshfeld rigid-bond & TLS libration summary)
    - tblS4_cgd_b1_tzvpd.md           (B1 def2-TZVPD vs 6-311++G(d,p) basis check)
    - tblS5_cgd_c6c_eps_scan.md       (C6c 6-point crystal-frame dielectric scan & eps*)
    - tblS6_cgd_periodic_checks.md    (QE 7.5 cutoff/k-mesh & P1/P1b acceptance metrics)

Explicit `TBD` is used only for calculations still running/pending.
Usage:
  tools/paper-env/bin/python papers/btp/tables/make_cgd_tables.py [--check]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[3]
MASTER_PATH = REPO / "data" / "revision" / "master_summary.json"
X5_PATH = REPO / "data" / "revision" / "x5_cif_adp.json"
STAGE2_DIR = REPO / "data" / "revision" / "stage2"
OUT_DIR = Path(__file__).resolve().parent / "cgd"
MINUS = "\u2212"


def _load(p: Path) -> dict[str, Any]:
    return json.loads(p.read_text()) if p.exists() else {}


def _fmt(val: Any, nd: int = 3, signed: bool = False, sci: bool = False, tbd: str = "TBD") -> str:
    if val is None:
        return tbd
    v = float(val)
    if sci:
        s = f"{v:.2e}"
    elif signed:
        s = f"{v:+.{nd}f}"
    else:
        s = f"{v:.{nd}f}"
    return s.replace("-", MINUS)


def write_pipe_table(stem: str, headers: list[str], aligns: str, rows: list[list[str]],
                     caption: str, note: str = "") -> Path:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    align_map = {"l": ":---", "r": "---:", "c": ":---:"}
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(align_map[a] for a in aligns) + " |",
    ]
    for r in rows:
        lines.append("| " + " | ".join(str(c) for c in r) + " |")
    lines.append("")
    lines.append(f"Table: {caption} {{#tbl:{stem}}}")
    if note:
        lines.append("")
        lines.append(note)
    lines.append("")
    out = OUT_DIR / f"{stem}.md"
    out.write_text("\n".join(lines))
    print(f"  wrote {out.relative_to(REPO)} ({len(rows)} rows)")
    return out


def build_tbl1(master: dict) -> Path:
    s1 = master.get("stage1_c1_and_benchmarks") or {}
    tc = s1.get("two_code_check") or {}
    py = s1.get("pyscf_c1_decomposition_kcal") or {}
    b1 = master.get("b1_tzvpd") or {}
    p1l = master.get("p1_crystal_local") or {}
    c4_py = (master.get("cluster_stage2_opts") or {}).get("c4_gas") or {}
    c4_psi = _load(STAGE2_DIR / "c4_gas_psi4sp.json")
    c4_diff_mha = ((c4_psi["energy_Ha"] - c4_py["energy_Ha"]) * 1000.0
                   if c4_psi.get("energy_Ha") is not None and c4_py.get("energy_Ha") is not None else None)

    rows = [
        ["Gas absolute energy difference, B3LYP (Psi4 − PySCF)", f"{_fmt(tc.get('gas_abs_diff_psi4_minus_pyscf_mHa'), 3, True)} mHa",
         f"Psi4 keeps {tc.get('psi4_nmo_gas', 'TBD')}/853 AOs; PySCF prunes 6 linear-dependent AOs ({tc.get('pyscf_nmo_gas', 'TBD')}/853)"],
        ["Gas absolute energy difference, CAM-B3LYP-D3(BJ) (Psi4 − PySCF)", f"{_fmt(c4_diff_mha, 3, True)} mHa",
         f"Matches B3LYP AO-pruning offset; Psi4 HOMO/LUMO {_fmt(c4_psi.get('homo_eV'), 3, True)} / {_fmt(c4_psi.get('lumo_eV'), 3, True)} eV (gap {_fmt(c4_psi.get('gap_eV'), 3)} eV)"],
        ["Density-fitting error (Psi4 DF − exact-JK direct)", f"{_fmt(tc.get('psi4_df_minus_direct_kcal'), 4, True)} kcal mol⁻¹",
         "Confirms aug-cc-pVTZ-JKFIT error < 0.01 kcal mol⁻¹"],
        ["Gas reorganization (PCM geom − gas geom), PySCF / Psi4",
         f"{_fmt(tc.get('gas_reorg_pyscf_kcal'), 3, True)} / {_fmt(tc.get('gas_reorg_psi4_kcal'), 3, True)} kcal mol⁻¹",
         f"Two-code agreement Δ = {_fmt(tc.get('gas_reorg_diff_kcal'), 3, True)} kcal mol⁻¹"],
        ["IEF-PCM reorganization (PCM geom − gas geom), PySCF / Psi4",
         f"{_fmt(py.get('reorg_in_pcm_pcmGeom_minus_gasGeom'), 3, True)} / {_fmt(tc.get('psi4_iefpcm_bondi_reorg_kcal'), 3, True)} kcal mol⁻¹",
         "Two-code agreement within 0.071 kcal mol⁻¹ (Bondi × 1.2)"],
        ["Vertical solvation energy at gas / PCM geometry (PySCF)",
         f"{_fmt(py.get('solv_at_gasGeom'), 2, True)} / {_fmt(py.get('solv_at_pcmGeom'), 2, True)} kcal mol⁻¹",
         f"Psi4 PCMSolver at PCM geom: {_fmt(tc.get('psi4_iefpcm_bondi_solv_at_pcmGeom_kcal'), 2, True)} kcal mol⁻¹"],
        ["Cavity sensitivity (Psi4 UFF − Bondi × 1.2, PCM geom)",
         f"{_fmt(tc.get('psi4_cavity_uff_minus_bondi_kcal'), 2, True)} kcal mol⁻¹",
         "Absolute solvation shift across standard cavity radius definitions"],
        ["Basis-set solvation shift at M4 crystal frame (def2-TZVPD vs 6-311++G(d,p))",
         f"{_fmt(b1.get('p1_crystal_solv_kcal'), 2, True)} vs {_fmt(p1l.get('solv_kcal'), 2, True)} kcal mol⁻¹",
         "1,414 vs 853 AOs (+561 AOs); shift 0.85 kcal mol⁻¹; M1 B3LYP-D3(BJ) gas grad RMS 1.42e−3 Ha Bohr⁻¹"],
    ]
    return write_pipe_table(
        "tbl1_cgd_codes_convergence",
        ["Validation Metric", "Computed Value", "Interpretation / Scope"],
        "lll",
        rows,
        "Independent two-code verification (PySCF 2.14.0 vs Psi4 1.11 + PCMSolver at matched B3LYP(VWN-RPA)/6-311++G(d,p) "
        "and CAM-B3LYP-D3(BJ)/6-311++G(d,p)), field-versus-geometry energy decomposition, density-fitting error, and "
        "def2-TZVPD basis-set completeness check.",
        "PySCF reproduces the reference B3LYP/6-311++G(d,p) cluster energies to 0.000 mHa in both environments. "
        "Full optimization convergence diagnostics are given in Table S2 of the Supporting Information.",
    )


def build_tbl2(master: dict) -> Path:
    opts = master.get("cluster_stage2_opts") or {}
    c6c_raw = _load(STAGE2_DIR / "c6c_crystal.json").get("points") or {}

    def _row(label: str, med: str, rec: dict | None) -> list[str]:
        g = (rec or {}).get("geometry", rec) or {}
        return [
            label, med,
            _fmt(g.get("d_N5_H5_A"), 4),
            _fmt(g.get("d_N4_H4A_A"), 4),
            _fmt(g.get("dNH_A"), 4, signed=True),
            _fmt(g.get("d_N5_O7_A"), 3),
            _fmt(g.get("d_N4_N6_A"), 3),
            _fmt(g.get("BzH_Bz_angle9_deg"), 1),
            _fmt((rec or {}).get("grad_max_comp_Ha_bohr"), sci=True),
        ]

    rows = [
        _row("M1 B3LYP (Psi4)", "Vacuum (ε = 1)", opts.get("c2_gas")),
        _row("M1 B3LYP-D3(BJ) (Psi4)", "Vacuum (ε = 1)", opts.get("c3_gas")),
        _row("M1 CAM-B3LYP-D3(BJ) (PySCF)", "Vacuum (ε = 1)", opts.get("c4_gas")),
        _row("M2 B3LYP-D3(BJ) crystal-frame", "Vacuum (ε = 1)", c6c_raw.get("1.0")),
        _row("M2 B3LYP-D3(BJ) crystal-frame", "IEF-PCM (ε = 78.36)", c6c_raw.get("78.3553")),
    ]
    return write_pipe_table(
        "tbl2_cgd_functional_panel",
        ["Model / Method (6-311++G(d,p))", "Medium", "*d*(N5–H5) (Å)", "*d*(N4–H4A) (Å)", "ΔNH (Å)",
         "N5···O7 (Å)", "N4···N6 (Å)", "∠ (BzH⁺,Bz) (°)", "Max |*g*| (Ha Bohr⁻¹)"],
        "llrrrrrrr",
        rows,
        "Functional, dispersion, and range-separated exact-exchange panel for the 49-atom relaxed vacuum trimer (Model M1) "
        "compared with crystal-heavy-atom-fixed screening endpoints (Model M2).",
        "ΔNH = *d*(N5–H5) − *d*(N4–H4A); positive values denote a more loaded N5–H5···O7⁻ donor. "
        "All structures satisfy tight force/energy/displacement convergence (Table S2).",
    )


def build_tbl3(master: dict, x5: dict) -> Path:
    opts = master.get("cluster_stage2_opts") or {}
    pq = master.get("periodic_qe") or {}
    c6c_raw = _load(STAGE2_DIR / "c6c_crystal.json").get("points") or {}
    c10 = ((master.get("c10_embedded") or {}).get("models") or {}).get("lowdin", {}).get("pyscf_hopt")
    c11p = (master.get("c11a_tetramer") or {}).get("points") or {}
    c11_first = next(iter(c11p.values()), None)

    def _from_stage2(label: str, rec: dict | None, n7o2: str = "n/a") -> list[str]:
        if not rec or rec.get("status") not in ("done", "ok"):
            return [label, "TBD", "TBD", n7o2, "TBD", "TBD", "TBD", "TBD"]
        g = rec.get("geometry", rec)
        return [
            label,
            _fmt(g.get("d_N5_O7_A"), 3),
            _fmt(g.get("d_N4_N6_A"), 3),
            n7o2,
            _fmt(g.get("d_N5_H5_A"), 4),
            _fmt(g.get("d_N4_H4A_A"), 4),
            _fmt(g.get("dNH_A"), 4, signed=True),
            _fmt(g.get("BzH_Bz_angle9_deg"), 1),
        ]

    def _from_qe(label: str, rec: dict | None) -> list[str]:
        g = (rec or {}).get("geometry") or {}
        if not g:
            return [label, "TBD", "TBD", "TBD", "TBD", "TBD", "TBD", "TBD"]
        return [
            label,
            _fmt(g.get("N5_O7_A"), 3),
            _fmt(g.get("N4_N6_A"), 3),
            _fmt(g.get("N7_O2_A"), 3),
            _fmt(g.get("N5_H5_A"), 4),
            _fmt(g.get("N4_H4A_A"), 4),
            _fmt(g.get("dNH_A"), 4, signed=True),
            _fmt(g.get("BzH_Bz_angle9_deg"), 2),
        ]

    rows = [
        ["X-ray (293 K, CCDC 1426073)", "2.632", "2.795", "3.007", "0.86 (riding)", "0.86 (riding)", "n/a",
         _fmt(x5.get("bzh_bz_interplanar_angle_deg", 5.96), 2)],
        _from_stage2("M1 Relaxed trimer, B3LYP-D3(BJ) (ε = 1)", opts.get("c3_gas")),
        _from_stage2("M2 Crystal-frame (ε = 1)", c6c_raw.get("1.0")),
        _from_stage2("M2 Crystal-frame (ε = 78.36)", c6c_raw.get("78.3553")),
        _from_stage2("M3 Embedded hybrid (6,223 Löwdin charges)", c10),
        _from_qe("M4 Periodic PBE-D3(BJ) (98-atom cell)", pq.get("p1_relax")),
        _from_qe("M4 Periodic optB88-vdW (98-atom cell)", pq.get("p1b_optb88")),
    ]
    return write_pipe_table(
        "tbl3_cgd_crystal_embedding",
        ["Model", "N5···O7 (Å)", "N4···N6 (Å)", "N7···O2 (Å)", "*d*(N5–H5) (Å)", "*d*(N4–H4A) (Å)",
         "ΔNH (Å)", "∠ (BzH⁺,Bz) (°)"],
        "lrrrrrrr",
        rows,
        "Heavy-atom hydrogen-bond contacts, donor N–H lengths, ΔNH, and BzH⁺/Bz ring coplanarity across the four-level "
        "model hierarchy compared with 293 K single-crystal X-ray diffraction.",
        "M2 fixes all 34 heavy atoms at crystallographic coordinates (crossover ε* = 1.645). "
        "M3 uses the converged periodic PBE-D3(BJ) heavy-atom frame inside 6,223 meta-Löwdin point charges (R ≤ 25 Å, zero continuum). "
        "Periodic optB88-vdW reflects 70 BFGS steps (max |F_comp| = 1.80e−4 Ry Bohr⁻¹ = 0.0046 eV Å⁻¹). "
        "At 293 K, O2 exhibits large anisotropic displacement (U_eq = 0.0793 Å², Table S1), explaining 0 K N7···O2 contraction.",
    )


def build_tbl4(master: dict) -> Path:
    x3 = master.get("x3_multiwfn") or {}
    e1_p1 = (master.get("p1_crystal_local") or {}).get("e1_bsse") or {}
    gas_p1 = e1_p1.get("gas_cp_kcal") or {}
    pcm_p1 = e1_p1.get("pcm_vertical_kcal") or {}
    e1_c3 = _load(STAGE2_DIR / "e1_bsse_c3_gas.json")
    gas_c3 = e1_c3.get("gas_cp_kcal") or {}
    pcm_c3 = e1_c3.get("pcm_vertical_kcal") or {}

    def _xrow(label: str, key: str | None, pair_pc: str = "n/a", pair_cn: str = "n/a", d3: str = "n/a") -> list[str]:
        if key is None:
            return [label, pair_pc, pair_cn, d3, "n/a", "n/a", "n/a", "n/a", "n/a"]
        rec = x3.get(key)
        if not rec or rec.get("status") != "done":
            return [label, pair_pc, pair_cn, d3, "n/a", "n/a", "n/a", "n/a", "n/a"]
        sel = (rec.get("bcps") or {}).get("selected") or {}
        h5 = sel.get("H5_O7") or {}
        h4 = sel.get("H4A_N6") or {}
        hir = (rec.get("fragment_charges") or {}).get("hirshfeld") or {}
        q_str = (f"{_fmt(hir.get('picrate'), 2, True)} / {_fmt(hir.get('cation'), 2, True)} / "
                 f"{_fmt(hir.get('neutral'), 2, True)}") if hir else "n/a"
        return [
            label, pair_pc, pair_cn, d3,
            f"{_fmt(h5.get('rho_au'), 4)} / {_fmt(h5.get('H_au'), 4, True)}",
            f"{_fmt(h4.get('rho_au'), 4)} / {_fmt(h4.get('H_au'), 4, True)}",
            _fmt(h5.get("E_HB_Espinosa_kcal"), 2, True),
            _fmt(h4.get("E_HB_Espinosa_kcal"), 2, True),
            q_str,
        ]

    rows = [
        _xrow("M1 B3LYP gas (Psi4)", "c2_gas"),
        _xrow(
            "M1 B3LYP-D3(BJ) gas (Psi4)", "c3_gas",
            pair_pc=_fmt((gas_c3.get("pairs_dimer_cp") or {}).get("picrate_cation"), 2, True),
            pair_cn=_fmt((gas_c3.get("pairs_dimer_cp") or {}).get("cation_neutral"), 2, True),
            d3=_fmt(gas_c3.get("delta_3body_anticooperativity"), 2, True),
        ),
        _xrow(
            "M1 B3LYP-D3(BJ) geometry in vertical IEF-PCM", None,
            pair_pc=_fmt((pcm_c3.get("pairs") or {}).get("picrate_cation"), 2, True),
            pair_cn=_fmt((pcm_c3.get("pairs") or {}).get("cation_neutral"), 2, True),
            d3=_fmt(pcm_c3.get("delta_3body_apparent"), 2, True),
        ),
        _xrow("M1 CAM-B3LYP-D3(BJ) gas (PySCF/Psi4)", "c4_gas"),
        _xrow(
            "M2 Crystal trimer in vacuum", "p1_crystal_gas",
            pair_pc=_fmt((gas_p1.get("pairs_dimer_cp") or {}).get("picrate_cation"), 2, True),
            pair_cn=_fmt((gas_p1.get("pairs_dimer_cp") or {}).get("cation_neutral"), 2, True),
            d3=_fmt(gas_p1.get("delta_3body_anticooperativity"), 2, True),
        ),
        _xrow(
            "M2 Crystal trimer in IEF-PCM", "p1_crystal_pcm",
            pair_pc=_fmt((pcm_p1.get("pairs") or {}).get("picrate_cation"), 2, True),
            pair_cn=_fmt((pcm_p1.get("pairs") or {}).get("cation_neutral"), 2, True),
            d3=_fmt(pcm_p1.get("delta_3body_apparent"), 2, True),
        ),
        _xrow("M3 Embedded crystal (6,223 Löwdin, no PCM)", "c10_emb_hopt_lowdin"),
    ]
    return write_pipe_table(
        "tbl4_cgd_cooperativity_qtaim",
        ["Model / Environment", "Δ*E*(Pic⁻···BzH⁺) (kcal mol⁻¹)", "Δ*E*(BzH⁺···Bz) (kcal mol⁻¹)",
         "Δ³*E* (kcal mol⁻¹)", "H5···O7 *ρ* / *H* (a.u.)", "H4A···N6 *ρ* / *H* (a.u.)",
         "*E*_HB(O7) (kcal mol⁻¹)", "*E*_HB(N6) (kcal mol⁻¹)", "Hirshfeld *q* (Pic / BzH⁺ / Bz)"],
        "lrrrrrrrr",
        rows,
        "Pairwise and three-body interaction energies (Boys–Bernardi CP in vacuum; vertical IEF-PCM at ε = 78.36) at both "
        "the M1 gas and M2 crystal-frame geometries, QTAIM bond critical point metrics (*ρ*, *H*, Espinosa *E*_HB = *V*/2), "
        "and Hirshfeld fragment charges.",
        "Positive Δ³*E* (+7.05 kcal mol⁻¹ at M1 gas; +7.15 kcal mol⁻¹ at M2 crystal frame) establishes geometry-invariant "
        "anticooperativity between the two N–H donors of BzH⁺. In M3 (pure crystal Madelung field, zero continuum), "
        "H4A···N6 surpasses H5···O7 in both *ρ* (0.0518 vs 0.0475 a.u.) and covalent energy density |*H*| (0.0103 vs 0.0042 a.u.).",
    )


def build_si_tables(master: dict, x5: dict) -> list[Path]:
    out = []

    # Table S2: 4-criterion convergence audit (all 10 converged molecular optimizations)
    s2_rows = []
    stage2_files = [
        ("M1 B3LYP gas (Psi4+TRIC)", STAGE2_DIR / "c2_gas.json"),
        ("M1 B3LYP-D3(BJ) gas (Psi4+TRIC)", STAGE2_DIR / "c3_gas_opt_only.json"),
        ("M1 CAM-B3LYP-D3(BJ) gas (PySCF)", STAGE2_DIR / "c4_gas.json"),
        ("M3 Embedded B3LYP-D3(BJ) (PySCF)", STAGE2_DIR / "c10_emb_hopt_lowdin.json"),
    ]
    for lbl, fp in stage2_files:
        d = _load(fp)
        if d:
            s2_rows.append([
                lbl,
                _fmt(d.get("energy_Ha"), 6),
                _fmt(d.get("grad_max_comp_Ha_bohr"), sci=True),
                _fmt(d.get("grad_rms_comp_Ha_bohr"), sci=True),
                _fmt(d.get("grad_max_atom_Ha_bohr"), sci=True),
                _fmt(d.get("grad_rms_atom_Ha_bohr"), sci=True),
                "Yes" if d.get("converged") else "No",
            ])
    c6c_pts = _load(STAGE2_DIR / "c6c_crystal.json").get("points") or {}
    for eps_k in ("1.0", "2.0", "3.0", "4.0", "10.0", "78.3553"):
        d = c6c_pts.get(eps_k)
        if d:
            s2_rows.append([
                f"M2 Crystal-frame ε = {eps_k} (PySCF)",
                _fmt(d.get("energy_Ha"), 6),
                _fmt(d.get("grad_max_comp_Ha_bohr"), sci=True),
                _fmt(d.get("grad_rms_comp_Ha_bohr"), sci=True),
                _fmt(d.get("grad_max_atom_Ha_bohr"), sci=True),
                _fmt(d.get("grad_rms_atom_Ha_bohr"), sci=True),
                "Yes" if d.get("converged") else "No",
            ])

    out.append(write_pipe_table(
        "tblS2_cgd_convergence",
        ["Calculation", "*E* (Ha)", "Max |*g*_comp| (Ha Bohr⁻¹)", "RMS |*g*_comp| (Ha Bohr⁻¹)",
         "Max |*g*_atom| (Ha Bohr⁻¹)", "RMS |*g*_atom| (Ha Bohr⁻¹)", "Converged"],
        "lrrrrrc",
        s2_rows,
        "Optimization convergence audit across all 10 molecular cluster optimizations (thresholds: PySCF component "
        "max ≤ 6.0×10⁻⁵, RMS ≤ 2.5×10⁻⁵ Ha Bohr⁻¹; Psi4+TRIC atomic-norm max ≤ 1.0×10⁻⁴, RMS ≤ 3.5×10⁻⁵ Ha Bohr⁻¹).",
        "M1 CAM-B3LYP-D3(BJ) gas was converged at Cycle 44 after Step 42 satisfied tight force and energy "
        "tolerances (max |*g*_comp| = 9.99e−6 Ha Bohr⁻¹, |Δ*E*| = 1.16e−9 Ha) with Cycle 43→44 max displacement "
        "4.76e−4 Å < 6.0e−4 Å (0.00000 Å drift in ΔNH, 0.00° in interplanar angle).",
    ))

    # Table S3: X5 ADP & TLS summary
    adp_rows = []
    for atom, rec in (x5.get("key_atom_adps") or {}).items():
        adp_rows.append([
            atom,
            _fmt(rec.get("U_eq_A2"), 5),
            _fmt(rec.get("anisotropy_U3_U1"), 2),
            _fmt(rec.get("U_out_of_plane_A2"), 5),
            _fmt(rec.get("rms_out_of_plane_A"), 4),
        ])
    out.append(write_pipe_table(
        "tblS3_cgd_x5_adp_tls",
        ["Atom", "*U*_eq (Å²)", "*U*₃/*U*₁", "*U*_⊥ (Å²)", "RMS out-of-plane (Å)"],
        "lrrrr",
        adp_rows,
        "293 K anisotropic displacement parameters (CCDC 1426073) for key hydrogen-bond and ring atoms "
        "(verified against deposited *U*_eq to max |Δ*U*_eq| = 8.9×10⁻⁵ Å²).",
        "Schomaker–Trueblood TLS rigid-body fits yield R_U = 0.0316 (BzH⁺, RMS libration 3.38–4.91°), "
        "R_U = 0.0328 (Bz, 3.39–5.56°), and R_U = 0.1350 (picrate, nitro internal torsions), giving a mean covalent "
        "libration bond-length correction of +0.0078 Å (max +0.0110 Å).",
    ))

    # Table S4: B1 def2-TZVPD check
    b1 = master.get("b1_tzvpd") or {}
    p1l = master.get("p1_crystal_local") or {}
    c3g = (master.get("cluster_stage2_opts") or {}).get("c3_gas") or {}
    b1_rows = [
        ["M1 B3LYP-D3(BJ) gas minimum (49 atoms)", "853", _fmt(c3g.get("energy_Ha"), 6), "1,414", _fmt(b1.get("c3_gas_energy_Ha"), 6),
         f"def2-TZVPD residual grad RMS {_fmt(b1.get('c3_gas_grad_rms_Ha_bohr'), sci=True)} Ha Bohr⁻¹"],
        ["M2 Crystal-frame trimer (gas SP)", "853", _fmt(p1l.get("gas_sp_Ha"), 6), "1,414", _fmt(b1.get("p1_crystal_gas_Ha"), 6),
         "Gas reorg (crystal − gas min): +5.67 vs +6.18 kcal mol⁻¹"],
        ["M2 Crystal-frame trimer (IEF-PCM SP)", "853", _fmt(p1l.get("pcm_sp_Ha"), 6), "1,414", _fmt(b1.get("p1_crystal_pcm_Ha"), 6),
         f"ΔE_solv: {_fmt(p1l.get('solv_kcal'), 2, True)} vs {_fmt(b1.get('p1_crystal_solv_kcal'), 2, True)} kcal mol⁻¹"],
    ]
    out.append(write_pipe_table(
        "tblS4_cgd_b1_tzvpd",
        ["Structure", "AOs (6-311++G(d,p))", "*E* (Ha, 6-311++G(d,p))", "AOs (def2-TZVPD)", "*E* (Ha, def2-TZVPD)", "Comparison"],
        "lrrlrl",
        b1_rows,
        "Basis-set completeness verification at B3LYP-D3(BJ): 6-311++G(d,p) versus def2-TZVPD.",
    ))

    # Table S5: C6c 6-point crystal-frame scan
    c6c_rows = []
    for eps_k in ("1.0", "2.0", "3.0", "4.0", "10.0", "78.3553"):
        d = c6c_pts.get(eps_k) or {}
        g = d.get("geometry") or {}
        e_val = float(eps_k)
        f_ons = 2.0 * (e_val - 1.0) / (2.0 * e_val + 1.0)
        f_cpcm = (e_val - 1.0) / e_val
        c6c_rows.append([
            f"{e_val:g}", f"{f_ons:.4f}", f"{f_cpcm:.4f}",
            _fmt(g.get("d_N5_H5_A"), 5),
            _fmt(g.get("d_N4_H4A_A"), 5),
            _fmt(g.get("dNH_A"), 5, signed=True),
            _fmt(d.get("grad_max_comp_Ha_bohr"), sci=True),
        ])
    out.append(write_pipe_table(
        "tblS5_cgd_c6c_eps_scan",
        ["ε", "*f*_Onsager(ε)", "*f*_CPCM(ε)", "*d*(N5–H5) (Å)", "*d*(N4–H4A) (Å)", "ΔNH (Å)", "Max |*g*| (Ha Bohr⁻¹)"],
        "rrrrrrr",
        c6c_rows,
        "Crystal-frame (M2, 34 heavy atoms fixed at CCDC 1426073 coordinates) dielectric scan at B3LYP-D3(BJ)/6-311++G(d,p) "
        "(crossover ε* = 1.645 in Onsager *f*(ε) = 0.3007; linear interpolation ε* = 1.752).",
    ))

    # Table S6: Periodic QE 7.5 cutoff/k-mesh & P1/P1b metrics
    pq = master.get("periodic_qe") or {}
    p_rows = []
    for lbl, key, cut, km in (
        ("Initial SCF benchmark (PBE-D3(BJ))", "p0_scf", "60 / 480", "3×3×2"),
        ("M4 Fixed-cell relax (PBE-D3(BJ))", "p1_relax", "60 / 480", "3×3×2"),
        ("M4 Cutoff check (PBE-D3(BJ) SP)", "p1_ecut70", "70 / 560", "3×3×2"),
        ("M4 k-mesh check (PBE-D3(BJ) SP)", "p1_k222", "60 / 480", "2×2×2"),
        ("M4 Fixed-cell relax (optB88-vdW)", "p1b_optb88", "60 / 480", "3×3×2"),
    ):
        rec = pq.get(key) or {}
        g = rec.get("geometry") or {}
        p_rows.append([
            lbl, cut, km, str(rec.get("n_scf_steps", "TBD")),
            _fmt(rec.get("energy_Ry"), 6),
            _fmt(rec.get("final_total_force_Ry_bohr"), 6),
            _fmt(g.get("dNH_A"), 5, signed=True) if g else "n/a",
            _fmt(g.get("BzH_Bz_angle9_deg"), 2) if g else "n/a",
        ])
    out.append(write_pipe_table(
        "tblS6_cgd_periodic_checks",
        ["Periodic Run (98-atom *P*−1 cell)", "Cutoffs (Ry)", "*k*-mesh", "Steps", "*E* (Ry)",
         "Total Force (Ry Bohr⁻¹)", "ΔNH (Å)", "∠ (BzH⁺,Bz) (°)"],
        "lccrrrrr",
        p_rows,
        "Quantum ESPRESSO 7.5 periodic calculations (SSSP 1.3.0 efficiency pseudopotentials, fixed 293 K cell): "
        "PBE-D3(BJ) convergence, cutoff/k-mesh verification (Δ*E*(3×3×2 − 2×2×2) = −0.000019 Ry = −0.006 kcal mol⁻¹), "
        "and optB88-vdW cross-check.",
    ))

    # Table S7: 1D Colbert-Miller DVR quantum proton states (90 total Psi4 SPs: M1 C3 gas + M2 P1 crystal frame)
    dvr_c3_scans = (_load(STAGE2_DIR / "c7a_dvr_c3_gas.json")).get("scans") or {}
    dvr_p1_scans = (_load(REPO / "data" / "revision" / "p1_local" / "c7a_dvr_p1_crystal.json")).get("scans") or {}
    dvr_rows = []
    scan_list = [
        ("M1 Gas (ε = 1), N5–H5", dvr_c3_scans.get("gas_N5_H5")),
        ("M1 Gas (ε = 1), N4–H4A", dvr_c3_scans.get("gas_N4_H4A")),
        ("M2 Crystal frame (ε = 1), N5–H5", dvr_p1_scans.get("gas_N5_H5")),
        ("M2 Crystal frame (ε = 1), N4–H4A", dvr_p1_scans.get("gas_N4_H4A")),
        ("M2 Crystal frame (ε = 78.36), N5–H5", dvr_p1_scans.get("pcm_N5_H5")),
        ("M2 Crystal frame (ε = 78.36), N4–H4A", dvr_p1_scans.get("pcm_N4_H4A")),
    ]
    for lbl, rec in scan_list:
        rec = rec or {}
        for mlbl, mkey in (("*m*_H", "dvr_proton_rigid"), ("*μ*_NH", "dvr_nh_reduced")):
            st = rec.get(mkey) or {}
            v0 = (st.get("states") or [{}])[0]
            e0_kcal = (st.get("zpe_cm1") or 0.0) / 349.755088 if st.get("zpe_cm1") is not None else None
            dvr_rows.append([
                lbl, mlbl,
                _fmt(st.get("r_eq_A"), 4),
                _fmt(st.get("r_mean_v0_A"), 4),
                _fmt(st.get("zpe_elongation_A"), 4, signed=True),
                _fmt(st.get("omega_harm_cm1"), 1),
                _fmt(st.get("nu_0_1_cm1"), 1),
                _fmt(st.get("anharmonic_shift_cm1"), 1, signed=True),
                f"{_fmt(st.get('zpe_cm1'), 1)} ({_fmt(e0_kcal, 2)})",
                _fmt(v0.get("edge_prob"), sci=True),
            ])
    out.append(write_pipe_table(
        "tblS7_cgd_dvr_1d",
        ["Model / Bond", "Mass", "*r*_eq (Å)", "⟨*r*⟩₀ (Å)", "Δ*r*_ZPE (Å)",
         "*ω*_harm (cm⁻¹)", "*ν*₀→₁ (cm⁻¹)", "Δ*ν*_anh (cm⁻¹)", "*E*₀ (cm⁻¹ / kcal mol⁻¹)", "Edge prob."],
        "llrrrrrrrr",
        dvr_rows,
        "One-dimensional Colbert–Miller DVR eigenstates (301-point quintic B-spline across *r* = 0.80–1.50 Å, "
        "90 B3LYP-D3(BJ)/6-311++G(d,p) single points spanning relaxed M1 gas and converged M2 crystal frames) "
        "for rigid-proton (*m*_H = 1.0078 Da) and two-body reduced (*μ*_NH = 0.9402 Da) effective masses.",
        "Relaxed M1 gas: Δ*r*_e = +0.01749 Å → quantum ΔNH₀ = +0.02512 Å (*m*_H) / +0.02533 Å (*μ*_NH) (+44% positive "
        "ZPE amplification; *ν*₅ − *ν*₄ = −376.6 cm⁻¹ for *m*_H, −385.7 cm⁻¹ for *μ*_NH; strictly single-well rising "
        "monotonically to +11.11 / +17.44 kcal mol⁻¹ at *r* = 1.50 Å). M2 crystal-frame vacuum: Δ*r*_e = +0.00360 Å → "
        "ΔNH₀ = +0.00285 / +0.00281 Å. M2 crystal-frame IEF-PCM: Δ*r*_e = −0.02041 Å → ΔNH₀ = −0.03193 / −0.03232 Å "
        "(+56% negative ZPE amplification; *ν*₅ − *ν*₄ = +568.5 / +584.8 cm⁻¹; 945 cm⁻¹ full anharmonic reversal from "
        "M1 gas to M2 PCM). On IEF-PCM N4–H4A, *V*(*r*) reaches a proton-transfer barrier of +9.00 kcal mol⁻¹ above the "
        "*r* = 1.05 Å scan point (+9.02 kcal mol⁻¹ above spline min) at *r* = 1.45 Å; *E*₀ = 1223.1 cm⁻¹ (3.50 kcal mol⁻¹, "
        "0.39 × barrier, edge probability 8.4×10⁻⁸) remains covalently localized well below the barrier.",
    ))
    return out


def pandoc_check(paths: list[Path]) -> None:
    pandoc = REPO / "tools" / "bin" / "pandoc"
    for p in paths:
        r = subprocess.run([str(pandoc), str(p), "-f", "markdown", "-t", "json"], capture_output=True, text=True)
        if r.returncode != 0 or r.stderr.strip():
            raise RuntimeError(f"pandoc failed on {p}: {r.stderr}")
        ast = json.loads(r.stdout)
        tabs = [b for b in ast["blocks"] if b["t"] == "Table"]
        if len(tabs) != 1:
            raise RuntimeError(f"{p.name}: expected 1 table, parsed {len(tabs)}")
        print(f"  pandoc ok: {p.name}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="Verify all tables with pandoc JSON AST parser")
    args = ap.parse_args(argv)
    master = _load(MASTER_PATH)
    x5 = _load(X5_PATH)
    paths = [
        build_tbl1(master),
        build_tbl2(master),
        build_tbl3(master, x5),
        build_tbl4(master),
        *build_si_tables(master, x5),
    ]
    if args.check:
        pandoc_check(paths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
