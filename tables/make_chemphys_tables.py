#!/usr/bin/env python3
"""Tables added for the Chemical Physics version (15 Dec 2026).

1. Reads data/revision/nd_isotope/c7a_dvr_nd_isotope.json (written by calcs/dvr/run_nd_isotope.py) and writes
   papers/btp/tables/chemphys/tblS8_nd_isotope.md: the N-D isotope rerun of the six 1D DVR potentials (twelve N-D
   solutions). It also reads data/revision/nd_isotope/c7a_dvr_window_test.json (calcs/dvr/run_window_test.py) and
   writes tblS9_window_test.md, the scan-window test. Every number is read from the JSONs; nothing is typed by hand.
2. Copies the CGD tables (tables/cgd/*.md, left untouched as the CGD record) to tables/chemphys/ with presentation
   fixes only: escaped |g| bars that split pipe-table headers (Tables 4, S2, S4 of the CGD build), real subscripts for
   the literal underscores (E_HB, U_eq, g_comp, ...), "Supporting Information" -> "Supplementary material",
   BTP -> BZP, "_cgd_" dropped from the table IDs, and two header cells shortened so they wrap (the basis moves to the
   caption of Table 4). The generic rules change no number; the script checks that they leave every digit of every
   file as it was. The explicit CELL_FIXES (review A-AUD, 15 Dec 2026) correct a few cells and notes: Delta r_e of M1
   rounded to +0.01750 A (was truncated to +0.01749), N4...N6 of periodic PBE-D3(BJ) rounded from 2.76052 to 2.761
   A (was 2.760, a double rounding), the M2 label of the basis check, P-1 written as P1-bar, and the window caveat.

Usage: python3 papers/btp/tables/make_chemphys_tables.py
"""
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
SRC = REPO / 'data/revision/nd_isotope/c7a_dvr_nd_isotope.json'
OUT = REPO / 'papers/btp/tables/chemphys/tblS8_nd_isotope.md'
CGD_DIR = REPO / 'papers/btp/tables/cgd'
CP_DIR = REPO / 'papers/btp/tables/chemphys'
HARTREE_CM1 = 219474.63136320
KCAL_PER_CM1 = 1.0 / 349.7550882318032   # cm-1 -> kcal mol-1 (CODATA 2018)

MODELS = [('M1_gas', 'M1 Gas (ε = 1)'), ('M2_gas', 'M2-P Periodic frame (ε = 1)'), ('M2_pcm', 'M2-P Periodic frame (ε = 78.36)')]
DONORS = [('N5_H5', 'N5–D5'), ('N4_H4A', 'N4–D4A')]
MASSES = [('D_rigid', '*m*~D~'), ('D_reduced', '*μ*~ND~')]


def sgn(x, nd):
    return ('+' if x >= 0 else '−') + f'{abs(x):.{nd}f}'


def main():
    d = json.loads(SRC.read_text())
    rows = ['| Model / Bond | Mass | *r*~eq~ (Å) | ⟨*r*⟩₀ (Å) | Δ*r*~ZPE~ (Å) | *ω*~harm~ (cm⁻¹) | *ν*₀→₁ (cm⁻¹) | '
            'Δ*ν*~anh~ (cm⁻¹) | *E*₀ (cm⁻¹ / kcal mol⁻¹) | *ν*~H~/*ν*~D~ |',
            '| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for mkey, mlab in MODELS:
        m = d['models'][mkey]
        for dkey, dlab in DONORS:
            for skey, slab in MASSES:
                r = m['donors'][dkey][skey]
                h = m['donors'][dkey]['H_' + skey.split('_')[1]]
                if r['warnings']:
                    raise SystemExit(f'DVR warning in {mkey} {dkey} {skey}: {r["warnings"]}')
                rows.append(f"| {mlab}, {dlab} | {slab} | {r['r_eq_A']:.4f} | {r['r_mean_v0_A']:.4f} | "
                            f"{sgn(r['zpe_elongation_A'], 4)} | {r['omega_harm_cm1']:.1f} | {r['nu_0_1_cm1']:.1f} | "
                            f"{sgn(r['anharmonic_shift_cm1'], 1)} | {r['zpe_cm1']:.1f} ({r['zpe_cm1'] * KCAL_PER_CM1:.2f}) | "
                            f"{h['nu_0_1_cm1'] / r['nu_0_1_cm1']:.3f} |")
    s = {k: d['models'][k]['summary'] for k, _ in MODELS}
    cap = ('Table: N–D isotope rerun of the six one-dimensional Colbert–Miller DVR potentials of Table S5 (twelve N–D '
           'solutions; identical Born–Oppenheimer potentials, 301-point quintic B-spline grids and scan windows) for the rigid-frame deuteron '
           f"mass (*m*~D~ = {d['masses_amu']['D_rigid']:.4f} Da) and the two-body reduced mass "
           f"(*μ*~ND~ = {d['masses_amu']['D_reduced']:.4f} Da). *ν*~H~/*ν*~D~ compares *ν*₀→₁ with the N–H value for the "
           'same mass model. {#tbl:tblS8_nd_isotope}')
    lines = []
    for k, lab in (('M1_gas', 'Relaxed M1 gas'), ('M2_gas', 'M2-P vacuum'), ('M2_pcm', 'M2-P IEF-PCM')):
        h, dd = s[k]['H_rigid'], s[k]['D_rigid']
        hr, dr = s[k]['H_reduced'], s[k]['D_reduced']
        lines.append(f"{lab}: Δ*r*~e~ = {sgn(h['dXe_A'], 5)} Å → ΔND₀ = {sgn(dd['dX0_A'], 5)} Å (*m*~D~) / "
                     f"{sgn(dr['dX0_A'], 5)} Å (*μ*~ND~), against ΔNH₀ = {sgn(h['dX0_A'], 5)} / {sgn(hr['dX0_A'], 5)} Å; "
                     f"*ν*₅ − *ν*₄ = {sgn(dd['split_cm1'], 1)} / {sgn(dr['split_cm1'], 1)} cm⁻¹ (N–H: "
                     f"{sgn(h['split_cm1'], 1)} / {sgn(hr['split_cm1'], 1)} cm⁻¹).")
    rev_d = s['M2_pcm']['D_rigid']['split_cm1'] - s['M1_gas']['D_rigid']['split_cm1']
    rev_dr = s['M2_pcm']['D_reduced']['split_cm1'] - s['M1_gas']['D_reduced']['split_cm1']
    rev_h = s['M2_pcm']['H_rigid']['split_cm1'] - s['M1_gas']['H_rigid']['split_cm1']
    rev_hr = s['M2_pcm']['H_reduced']['split_cm1'] - s['M1_gas']['H_reduced']['split_cm1']
    lines.append(f"Change of the stretching splitting from relaxed M1 gas to M2-P IEF-PCM: {rev_d:.0f} cm⁻¹ (*m*~D~) / "
                 f"{rev_dr:.0f} cm⁻¹ (*μ*~ND~), against {rev_h:.0f} / {rev_hr:.0f} cm⁻¹ for N–H (*m*~H~ / *μ*~NH~). "
                 "The two ends are different models (relaxed vacuum trimer and screened periodic crystal frame), so only the "
                 "M2-P values describe a measurable crystal; the anharmonic wavenumbers are window-limited "
                 "(Table S8), the N–D values much less so than the N–H values.")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text('\n'.join(rows) + '\n\n' + cap + '\n\n' + ' '.join(lines) + '\n')
    print(f'wrote {OUT.relative_to(REPO)} ({len(rows) - 2} rows)')


WIN_SRC = REPO / 'data/revision/nd_isotope/c7a_dvr_window_test.json'
WIN_OUT = REPO / 'papers/btp/tables/chemphys/tblS9_window_test.md'


def window_table():
    d = json.loads(WIN_SRC.read_text())
    keys = [f'{x:.2f}' for x in d['r_max_A']]
    mlab = {'H_rigid': '*m*~H~', 'D_rigid': '*m*~D~'}
    rows = ['| Model | Mass | *r*~max~ (Å) | ΔNH₀ or ΔND₀ (Å) | *ν*₀→₁(N5) (cm⁻¹) | *ν*₀→₁(N4) (cm⁻¹) | '
            '*ν*₅ − *ν*₄ (cm⁻¹) | ZPE amplification (%) |',
            '| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for mkey, lab in MODELS:
        for mk in ('H_rigid', 'D_rigid'):
            for k in keys:
                r = d['models'][mkey]['summary'][k][mk]
                amp = sgn(r['amplification_pct'], 1) if abs(r['dXe_A']) > 0.005 else 'n/a'
                rows.append(f"| {lab} | {mlab[mk]} | {k} | {sgn(r['dX0_A'], 5)} | {r['nu5_cm1']:.1f} | "
                            f"{r['nu4_cm1']:.1f} | {sgn(r['split_cm1'], 1)} | {amp} |")
    cap = ('Table: Scan-window test of the one-dimensional DVR: the six stored potentials re-solved with the outer end of '
           'the DVR window at *r*~max~ = 1.50 Å (as in Tables S5 and S7), 1.45 Å and 1.40 Å, all other settings unchanged '
           '(rigid-frame masses; the reduced-mass results are in the archive and behave alike, except that the small M1 '
           'isotope reduction of |ΔNH₀| changes sign at 1.40 Å). ZPE amplification is '
           'ΔNH₀/Δ*r*~e~ − 1, given where |Δ*r*~e~| > 0.005 Å. {#tbl:tblS9_window_test}')
    pcm4 = d['models']['M2_pcm']['donors']['N4_H4A']
    m1 = d['models']['M1_gas']['donors']['N5_H5']
    mx = d['max_change_150_to_145']
    der = d['derived']

    def amp(mk):
        return ' / '.join(sgn(d['models'][mk]['summary'][k]['H_rigid']['amplification_pct'], 1) + '%' for k in keys)

    def iso(mk, kind):   # reduction of |ΔNH0| on deuteration, in %, at each window
        out = []
        for k in keys:
            h = abs(d['models'][mk]['summary'][k]['H_' + kind]['dX0_A'])
            dd = abs(d['models'][mk]['summary'][k]['D_' + kind]['dX0_A'])
            out.append(f'{100 * (h - dd) / h:.1f}%'.replace('-', '−'))
        return ' / '.join(out)

    d140_D = max(abs(d['models'][m]['donors'][b]['solutions']['1.40']['D_rigid']['nu_0_1_cm1']
                     - d['models'][m]['donors'][b]['solutions']['1.50']['D_rigid']['nu_0_1_cm1'])
                 for m in d['models'] for b in d['models'][m]['donors'])
    note = (f"Energies are given above the minimum of the interpolated potential. Only the M2-P IEF-PCM N4–H4A scan turns over inside the window (maximum {pcm4['scan_top_above_vmin_kcal']:.2f} kcal mol⁻¹ at "
            f"*r* = {pcm4['scan_top_r_A']:.2f} Å, {pcm4['scan_last_above_vmin_kcal']:.2f} kcal mol⁻¹ at 1.50 Å); its *v* = 1 level "
            f"({pcm4['solutions']['1.50']['H_rigid']['E_v1_kcal']:.2f} kcal mol⁻¹ for *m*~H~) lies above that maximum, so its "
            "fundamental is held by the end of the grid and is an upper estimate. The scans are rigid and one-dimensional, so a second minimum beyond *r* = 1.50 Å is not excluded. The M1 N5–H5 *v* = 1 level "
            f"({m1['solutions']['1.50']['H_rigid']['E_v1_kcal']:.2f} kcal mol⁻¹) lies {m1['scan_top_above_vmin_kcal'] - m1['solutions']['1.50']['H_rigid']['E_v1_kcal']:.2f} kcal mol⁻¹ below its scan end ({m1['scan_top_above_vmin_kcal']:.2f} kcal mol⁻¹). "
            f"From *r*~max~ = 1.50 to 1.45 Å, ⟨*r*⟩₀ changes by at most {mx['H_rigid']['max_d_r0_A']:.4f} Å "
            f"({mx['H_reduced']['max_d_r0_A']:.4f} Å with *μ*~NH~) and ΔNH₀ by at most {mx['H_rigid']['max_d_dX0_A']:.4f} Å "
            f"({mx['H_reduced']['max_d_dX0_A']:.4f} Å with *μ*~NH~), whereas *ν*₀→₁ changes by up to "
            f"{mx['H_rigid']['max_d_nu01_cm1']:.0f} cm⁻¹ (N–H, *m*~H~; {mx['H_reduced']['max_d_nu01_cm1']:.0f} cm⁻¹ with *μ*~NH~) "
            f"and {mx['D_rigid']['max_d_nu01_cm1']:.0f} cm⁻¹ (N–D, *m*~D~; {mx['D_reduced']['max_d_nu01_cm1']:.0f} cm⁻¹ with "
            f"*μ*~ND~); from 1.50 to 1.40 Å the N–D fundamentals change by up to {d140_D:.0f} cm⁻¹ (*m*~D~). The change of "
            f"the N–H splitting from relaxed M1 gas to M2-P IEF-PCM is {der['1.50']['H_rigid']['split_change_M1gas_to_M2pcm_cm1']:.0f} / "
            f"{der['1.45']['H_rigid']['split_change_M1gas_to_M2pcm_cm1']:.0f} / "
            f"{der['1.40']['H_rigid']['split_change_M1gas_to_M2pcm_cm1']:.0f} cm⁻¹ for *r*~max~ = 1.50 / 1.45 / 1.40 Å "
            f"(screening on the fixed frame alone: {der['1.50']['H_rigid']['split_change_M2gas_to_M2pcm_cm1']:.0f} / "
            f"{der['1.45']['H_rigid']['split_change_M2gas_to_M2pcm_cm1']:.0f} / "
            f"{der['1.40']['H_rigid']['split_change_M2gas_to_M2pcm_cm1']:.0f} cm⁻¹). The ZPE amplification of Δ*r*~e~ is "
            f"{amp('M1_gas')} (M1 gas) and {amp('M2_pcm')} (M2-P IEF-PCM) for *r*~max~ = 1.50 / 1.45 / 1.40 Å. Deuteration "
            f"reduces |ΔNH₀| by {iso('M2_pcm', 'rigid')} (M2-P IEF-PCM) and {iso('M1_gas', 'rigid')} (M1 gas) at "
            f"1.50 / 1.45 / 1.40 Å; with reduced masses, {iso('M2_pcm', 'reduced')} and {iso('M1_gas', 'reduced')}. These "
            "ratios of small differences are window-limited estimates. The signs of ΔNH₀, ΔND₀ and of every splitting are "
            "the same at all three windows.")
    WIN_OUT.write_text('\n'.join(rows) + '\n\n' + cap + '\n\n' + note + '\n')
    print(f'wrote {WIN_OUT.relative_to(REPO)} ({len(rows) - 2} rows)')


# (4/4) A-CP: counterpoise-corrected IEF-PCM pair energies (own-cavity scheme) replace the uncorrected
# IEF-PCM pair energies in Table 6; read from the A-CP summaries so the table follows the data.
ACP = {m: json.loads((REPO / f'data/revision/acp/{m}/acp2_pcm_counterpoise.json').read_text())['pairs']
       for m in ('m1', 'm2p')}


def _kc(v):
    return f'{v:+.2f}'.replace('-', '\u2212')


def acp_fixes():
    m1, m2 = ACP['m1'], ACP['m2p']
    return [
        ('| M1 B3LYP-D3(BJ) geometry in vertical IEF-PCM | −12.80 | −11.30 | +0.59 |',
         f"| M1 B3LYP-D3(BJ) geometry in vertical IEF-PCM | {_kc(m1['picrate_cation']['pcm_cp_kcal'])} | "
         f"{_kc(m1['cation_neutral']['pcm_cp_kcal'])} | +0.59 |"),
        ('| M2-P periodic-frame trimer in IEF-PCM | −12.19 | −12.57 | +0.76 |',
         f"| M2-P periodic-frame trimer in IEF-PCM | {_kc(m2['picrate_cation']['pcm_cp_kcal'])} | "
         f"{_kc(m2['cation_neutral']['pcm_cp_kcal'])} | +0.76 |"),
        ('(Boys–Bernardi CP in vacuum; vertical IEF-PCM at ε = 78.36)',
         '(Boys–Bernardi counterpoise-corrected in vacuum and in vertical IEF-PCM at ε = 78.36, the latter with each '
         'monomer in its own cavity; the IEF-PCM Δ³*E* is an apparent value, not counterpoise-corrected)'),
        ('while the Espinosa energies of the two contacts are nearly equal.',
         'while the Espinosa energies of the two contacts are nearly equal. Before counterpoise correction the IEF-PCM '
         f"pair energies are {_kc(m1['picrate_cation']['pcm_raw_kcal'])} and {_kc(m1['cation_neutral']['pcm_raw_kcal'])} "
         f"kcal mol⁻¹ (M1) and {_kc(m2['picrate_cation']['pcm_raw_kcal'])} and "
         f"{_kc(m2['cation_neutral']['pcm_raw_kcal'])} kcal mol⁻¹ (M2-P); Section S7 of the Supporting Information "
         'gives the counterpoise scheme. With Bondi radii × 1.3 or UFF radii instead of Bondi × 1.2, Pic⁻⋯BzH⁺ is again the '
         'more strongly bound pair at M2-P, and with Bondi × 1.1 BzH⁺⋯Bz is narrowly ahead at M1 as well (by 0.14 kcal mol⁻¹), before '
         'counterpoise correction (Section S7).'),
    ]


# Exact text replacements for single cells (file -> [(old, new)]); applied before the generic rules.
CELL_FIXES = {
    'tbl2_cgd_functional_panel.md': [
        ('| Model / Method (6-311++G(d,p)) |', '| Model / Method |'),
        ('| M2 B3LYP-D3(BJ) crystal-frame | Vacuum (ε = 1) |', '| M2-X B3LYP-D3(BJ) X-ray frame | Vacuum (ε = 1) |'),
        ('| M2 B3LYP-D3(BJ) crystal-frame | IEF-PCM (ε = 78.36) |', '| M2-X B3LYP-D3(BJ) X-ray frame | IEF-PCM (ε = 78.36) |'),
        ('compared with crystal-heavy-atom-fixed screening endpoints (Model M2). {#tbl:',
         'compared with the screening endpoints of the X-ray-frame trimer (Model M2-X: 34 heavy atoms fixed at the '
         'CCDC 1426073 positions, 15 H relaxed); all at the 6-311++G(d,p) basis. {#tbl:')],
    'tbl4_cgd_cooperativity_qtaim.md': [
        ('| Δ*E*(Pic⁻···BzH⁺) (kcal mol⁻¹) | Δ*E*(BzH⁺···Bz) (kcal mol⁻¹) |',
         '| Δ*E* (Pic⁻···BzH⁺) (kcal mol⁻¹) | Δ*E* (BzH⁺···Bz) (kcal mol⁻¹) |'),
        ('| M3 Embedded crystal (6,223 Löwdin, no PCM) |', '| M3 Embedded crystal (6,223 meta-Löwdin, no PCM) |'),
        ('| M2 Crystal trimer in vacuum |', '| M2-P periodic-frame trimer in vacuum |'),
        ('| M2 Crystal trimer in IEF-PCM |', '| M2-P periodic-frame trimer in IEF-PCM |'),
        ('at both the M1 gas and M2 crystal-frame geometries,', 'at both the M1 gas and M2-P periodic-frame geometries,'),
        ('Positive Δ³*E* (+7.05 kcal mol⁻¹ at M1 gas; +7.15 kcal mol⁻¹ at M2 crystal frame) establishes geometry-invariant '
         'anticooperativity between the two N–H donors of BzH⁺. In M3 (pure crystal Madelung field, zero continuum), '
         'H4A···N6 surpasses H5···O7 in both *ρ* (0.0518 vs 0.0475 a.u.) and covalent energy density |*H*| '
         '(0.0103 vs 0.0042 a.u.).',
         'Positive Δ³*E* (+7.05 kcal mol⁻¹ at M1 gas; +7.15 kcal mol⁻¹ at M2-P) shows nearly the same anticooperativity '
         'between the two N–H donors of BzH⁺ at the two geometries tested. At the M2-P geometry, H4A···N6 already '
         'exceeds H5···O7 in *ρ* and |*H*| in vacuum, and IEF-PCM changes these values by ≤ 0.0006 a.u.; in M3 '
         '(protons relaxed in the crystal point-charge field, zero continuum) the same ordering holds (*ρ* 0.0518 vs '
         '0.0475 a.u.; |*H*| 0.0103 vs 0.0042 a.u.), while the Espinosa energies of the two contacts are nearly equal.')],
    'tbl1_cgd_codes_convergence.md': [
        ('| Gas reorganization (PCM geom − gas geom), PySCF / Psi4 |',
         '| Gas reorganization (continuum-relaxed − gas geometry), PySCF / Psi4 |'),
        ('| IEF-PCM reorganization (PCM geom − gas geom), PySCF / Psi4 |',
         '| IEF-PCM reorganization (continuum-relaxed − gas geometry), PySCF / Psi4 |'),
        ('| Vertical solvation energy at gas / PCM geometry (PySCF) |',
         '| Vertical solvation energy at gas / continuum-relaxed geometry (PySCF) |'),
        ('Psi4 PCMSolver at PCM geom:', 'Psi4 PCMSolver at continuum-relaxed geometry:'),
        ('| Cavity sensitivity (Psi4 UFF − Bondi × 1.2, PCM geom) |',
         '| Cavity sensitivity (Psi4 UFF − Bondi × 1.2, continuum-relaxed geometry) |'),
        ('| Basis-set solvation shift at M4 crystal frame (def2-TZVPD vs 6-311++G(d,p)) |',
         '| Basis-set solvation shift at the M2-P periodic-frame trimer (def2-TZVPD vs 6-311++G(d,p) single points) |'),
        ('shift 0.85 kcal mol⁻¹; M1 B3LYP-D3(BJ) gas grad RMS 1.42e−3 Ha Bohr⁻¹ |',
         'shift 0.85 kcal mol⁻¹; def2-TZVPD gradient at the 6-311++G(d,p) M1 B3LYP-D3(BJ) minimum: RMS 1.42e−3, max '
         '4.5e−3 Ha Bohr⁻¹ (geometry not re-optimized) |'),
        ('field-versus-geometry energy decomposition, density-fitting error, and def2-TZVPD basis-set completeness check.',
         'field-versus-geometry energy decomposition, density-fitting error, and def2-TZVPD basis-set sensitivity check.'),
        ('PySCF reproduces the reference B3LYP/6-311++G(d,p) cluster energies to 0.000 mHa in both environments.',
         'The gas and continuum-relaxed geometries are the reference B3LYP/6-311++G(d,p) trimers optimized with PySCF in '
         'vacuum (a minimum) and in IEF-PCM (ε = 78.36; accepted at an RMS/max gradient of 1.2e−4 / 2.6e−4 Ha Bohr⁻¹, '
         'one soft torsional mode at 8.4i cm⁻¹); PySCF reproduces their reference energies to 0.000 mHa.'),
        ('Full optimization convergence diagnostics are given in Table S2 of the Supporting Information.',
         'Convergence diagnostics of the 10 production optimizations (not of these two reference structures) are given '
         'in Table S2 of the Supporting Information.'),
        ('Matches B3LYP AO-pruning offset;', 'Same AO-pruning origin as the B3LYP offset (−0.227 mHa);')],
    'tbl3_cgd_crystal_embedding.md': [
        ('| M3 Embedded hybrid (6,223 Löwdin charges) |', '| M3 Embedded hybrid (6,223 meta-Löwdin charges) |'),
        ('| M2 Crystal-frame (ε = 1) |', '| M2-X X-ray frame (ε = 1) |'),
        ('| M2 Crystal-frame (ε = 78.36) |', '| M2-X X-ray frame (ε = 78.36) |'),
        ('| M4 Periodic PBE-D3(BJ) (98-atom cell) | 2.640 | 2.760 |', '| M4 Periodic PBE-D3(BJ) (98-atom cell) | 2.640 | 2.761 |'),
        ('M2 fixes all 34 heavy atoms at crystallographic coordinates (crossover ε* = 1.645).',
         'M2-X fixes all 34 heavy atoms at crystallographic coordinates and relaxes the 15 H atoms (crossover ε* = 1.645).'),
        ('M3 uses the converged periodic PBE-D3(BJ) heavy-atom frame inside',
         'M3 uses the converged periodic PBE-D3(BJ) heavy-atom frame (so its contacts and ring angle are those of M4 '
         'PBE-D3(BJ)) inside'),
        ('Periodic optB88-vdW reflects 70 BFGS steps (max |F_comp| = 1.80e−4 Ry Bohr⁻¹ = 0.0046 eV Å⁻¹).',
         'The periodic optB88-vdW relaxation stopped at its wall-time limit after 70 force evaluations, short of the '
         '1.0e−4 Ry Bohr⁻¹ criterion (final max |*F*~comp~| = 1.80e−4 Ry Bohr⁻¹ = 0.0046 eV Å⁻¹; ΔNH within 0.0002 Å over '
         'the last six steps).'),
        ('At 293 K, O2 exhibits large anisotropic displacement (U_eq = 0.0793 Å², Table S1), explaining 0 K N7···O2 '
         'contraction.',
         'At 293 K, O2 exhibits large anisotropic displacement (*U*~eq~ = 0.0793 Å², Table S1), consistent with a soft '
         'N7···O2 contact; thermal-motion corrections lengthen rather than shorten the X-ray distance.')],
    'tblS2_cgd_convergence.md': [
        ('| M2 Crystal-frame ε = 1.0 (PySCF) |', '| M2-X X-ray frame ε = 1.0 (PySCF) |'),
        ('| M2 Crystal-frame ε = 2.0 (PySCF) |', '| M2-X X-ray frame ε = 2.0 (PySCF) |'),
        ('| M2 Crystal-frame ε = 3.0 (PySCF) |', '| M2-X X-ray frame ε = 3.0 (PySCF) |'),
        ('| M2 Crystal-frame ε = 4.0 (PySCF) |', '| M2-X X-ray frame ε = 4.0 (PySCF) |'),
        ('| M2 Crystal-frame ε = 10.0 (PySCF) |', '| M2-X X-ray frame ε = 10.0 (PySCF) |'),
        ('| M2 Crystal-frame ε = 78.3553 (PySCF) |', '| M2-X X-ray frame ε = 78.3553 (PySCF) |'),
        ('across all 10 molecular cluster optimizations (thresholds:',
         'across all 10 production molecular cluster optimizations (thresholds:')],
    'tblS4_cgd_b1_tzvpd.md': [
        ('| M1 B3LYP-D3(BJ) gas minimum (49 atoms) |', '| M1 B3LYP-D3(BJ) gas minimum (6-311++G(d,p); 49 atoms) |'),
        ('def2-TZVPD residual grad RMS 1.42e−03 Ha Bohr⁻¹ |',
         'def2-TZVPD gradient at this geometry: RMS 1.42e−03, max 4.5e−03 Ha Bohr⁻¹ (not re-optimized) |'),
        ('| M2 Crystal-frame trimer (gas SP) |', '| M2-P periodic-frame trimer (gas SP) |'),
        ('| M2 Crystal-frame trimer (IEF-PCM SP) |', '| M2-P periodic-frame trimer (IEF-PCM SP) |'),
        ('Table: Basis-set completeness verification at B3LYP-D3(BJ): 6-311++G(d,p) versus def2-TZVPD.',
         'Table: Basis-set sensitivity check at B3LYP-D3(BJ): 6-311++G(d,p) versus def2-TZVPD single points at fixed '
         'geometries.')],
    'tblS5_cgd_c6c_eps_scan.md': [
        ('Table: Crystal-frame (M2, 34 heavy atoms fixed at CCDC 1426073 coordinates) dielectric scan',
         'Table: X-ray-frame (M2-X, 34 heavy atoms fixed at CCDC 1426073 coordinates, 15 H relaxed) dielectric scan')],
    'tblS6_cgd_periodic_checks.md': [
        ('| Periodic Run (98-atom *P*−1 cell) | Cutoffs (Ry) | *k*-mesh | Steps |',
         '| Periodic Run (98-atom *P*1̄ cell) | Cutoffs (Ry) | *k*-mesh | Force evaluations |'),
        ('| M4 Fixed-cell relax (PBE-D3(BJ)) |', '| M4 Fixed-cell relax (PBE-D3(BJ), restart) |'),
        ('| M4 Fixed-cell relax (optB88-vdW) |', '| M4 Fixed-cell relax (optB88-vdW, stopped) |'),
        ('and optB88-vdW cross-check. {#tbl:',
         'and optB88-vdW cross-check. The PBE-D3(BJ) relaxation is a restart from BFGS step 40 of an earlier run and '
         'converged after 81 SCF cycles and 80 BFGS steps; the optB88-vdW relaxation, started from the PBE-D3(BJ) '
         'geometry, stopped at its wall-time limit after 70 force evaluations (maximum force component 1.80e−4 Ry '
         'Bohr⁻¹, above the 1.0e−4 criterion); at 70/560 Ry the largest force component on the 60/480 Ry geometry is '
         '4.6e−4 Ry Bohr⁻¹. {#tbl:')],
    'tblS7_cgd_dvr_1d.md': [
        ('| M2 Crystal frame (ε = 1), N5–H5 |', '| M2-P Periodic frame (ε = 1), N5–H5 |', 2),
        ('| M2 Crystal frame (ε = 1), N4–H4A |', '| M2-P Periodic frame (ε = 1), N4–H4A |', 2),
        ('| M2 Crystal frame (ε = 78.36), N5–H5 |', '| M2-P Periodic frame (ε = 78.36), N5–H5 |', 2),
        ('| M2 Crystal frame (ε = 78.36), N4–H4A |', '| M2-P Periodic frame (ε = 78.36), N4–H4A |', 2),
        ('spanning relaxed M1 gas and converged M2 crystal frames)', 'spanning relaxed M1 gas and the periodic-frame M2-P trimer)'),
        ('Relaxed M1 gas: Δ*r*_e = +0.01749 Å', 'Relaxed M1 gas: Δ*r*_e = +0.01750 Å'),
        ('strictly single-well rising monotonically to +11.11 / +17.44 kcal mol⁻¹ at *r* = 1.50 Å)',
         'both rigid potentials rise monotonically to +11.11 / +17.44 kcal mol⁻¹ at *r* = 1.50 Å, with no second minimum '
         'inside the scanned window)'),
        ('M2 crystal-frame vacuum:', 'M2-P vacuum:'),
        ('M2 crystal-frame IEF-PCM:', 'M2-P IEF-PCM:'),
        ('945 cm⁻¹ full anharmonic reversal from M1 gas to M2 PCM)',
         'the splitting changes by 945 cm⁻¹ from M1 gas to M2-P PCM; anharmonic wavenumbers and the ZPE amplifications '
         'are window-limited, Table S8)'),
        ('*V*(*r*) reaches a proton-transfer barrier of +9.00 kcal mol⁻¹',
         '*V*(*r*) reaches a maximum of the rigid scan of +9.00 kcal mol⁻¹'),
        ('0.39 × barrier,', '0.39 × scan maximum,'),
        ('remains covalently localized well below the barrier.',
         'remains covalently localized well below the scan maximum, but its *v* = 1 level (9.46 kcal mol⁻¹) lies above '
         'the top of the scanned potential, so *ν*₀→₁ of this bond is an upper estimate (Table S8). Edge probabilities '
         'test the ground states only, because the grid ends act as hard walls.')],
}
GENERIC = [
    (re.compile(r'(?<!\\)\|(\*g\*(?:_[a-z]+)?)(?<!\\)\|'), r'\\|\1\\|'),   # |*g*| -> \|*g*\|
    (re.compile(r'(\*[^*\s|]{1,2}\*)_([A-Za-z]+)'), r'\1~\2~'),                    # *E*_HB -> *E*~HB~
    (re.compile(r'ΔE_solv'), 'Δ*E*~solv~'),
    (re.compile(r'(?<![*\w])F_comp'), '*F*~comp~'),
    (re.compile(r'(?<![*\w])U_eq'), '*U*~eq~'),
    (re.compile(r'(?<![*\w])R_U(?![\w])'), '*R*~U~'),
    (re.compile(r'Supporting Information'), 'Supplementary material'),
    (re.compile(r'\bBTP\b'), 'BZP'),
    (re.compile(r'(\{#tbl:tbl\w*?)_cgd_'), r'\1_'),
]


def pipes(line):
    return len(re.findall(r'(?<!\\)\|', line))


def copy_cgd_tables():
    for src in sorted(CGD_DIR.glob('*.md')):
        t = src.read_text()
        for fix in CELL_FIXES.get(src.name, []) + (acp_fixes() if src.name == 'tbl4_cgd_cooperativity_qtaim.md' else []):
            old, new, n = (fix + (1,))[:3]
            assert t.count(old) == n, (src.name, old, t.count(old))
            t = t.replace(old, new)
        digits = re.findall(r'\d', t)        # explicit cell fixes above are the only edits allowed to move digits
        for rx, rep in GENERIC:
            t = rx.sub(rep, t)
        if re.findall(r'\d', t) != digits:
            raise SystemExit(f'digits changed in {src.name}')
        lines = t.split('\n')
        for i in range(len(lines) - 1):
            if lines[i].startswith('|') and re.match(r'^\|\s*:?-{3,}', lines[i + 1]):
                j, n = i, pipes(lines[i + 1])
                while j < len(lines) and lines[j].startswith('|'):
                    if pipes(lines[j]) != n:
                        raise SystemExit(f'{src.name} line {j + 1}: {pipes(lines[j])} cell bars, separator has {n}')
                    j += 1
        left = [m for m in re.findall(r'[^\s|(]*[A-Za-z*]_[A-Za-z]+', t) if not m.startswith(('{#tbl:', '#tbl:', 'tbl:'))]
        if left:
            raise SystemExit(f'{src.name}: literal underscores left: {left}')
        (CP_DIR / src.name).write_text(t)
        print(f'copied tables/cgd/{src.name} -> tables/chemphys/{src.name}')


if __name__ == '__main__':
    CP_DIR.mkdir(parents=True, exist_ok=True)
    copy_cgd_tables()
    main()
    window_table()
