#!/usr/bin/env python3
"""Tables added for the Chemical Physics version (15 Dec 2026).

1. Reads data/revision/nd_isotope/c7a_dvr_nd_isotope.json (written by calcs/dvr/run_nd_isotope.py) and writes
   papers/btp/tables/chemphys/tblS8_nd_isotope.md: the N-D isotope rerun of the twelve 1D DVR curves. Every number is
   read from the JSON; nothing is typed by hand.
2. Copies the CGD tables (tables/cgd/*.md, left untouched as the CGD record) to tables/chemphys/ with presentation
   fixes only: escaped |g| bars that split pipe-table headers (Tables 4, S2, S4 of the CGD build), real subscripts for
   the literal underscores (E_HB, U_eq, g_comp, ...), "Supporting Information" -> "Supplementary material",
   BTP -> BZP, and two header cells shortened so they wrap (the basis moves to the caption of Table 4). No number is
   changed; the script checks that the generic rules leave every digit of every file as it was.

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

MODELS = [('M1_gas', 'M1 Gas (ε = 1)'), ('M2_gas', 'M2 Crystal frame (ε = 1)'), ('M2_pcm', 'M2 Crystal frame (ε = 78.36)')]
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
    cap = ('Table: N–D isotope rerun of the twelve one-dimensional Colbert–Miller DVR curves of Table S5 (identical '
           'Born–Oppenheimer potentials, 301-point quintic B-spline grids and scan windows) for the rigid-frame deuteron '
           f"mass (*m*~D~ = {d['masses_amu']['D_rigid']:.4f} Da) and the two-body reduced mass "
           f"(*μ*~ND~ = {d['masses_amu']['D_reduced']:.4f} Da). *ν*~H~/*ν*~D~ compares *ν*₀→₁ with the N–H value for the "
           'same mass model. {#tbl:tblS8_nd_isotope}')
    lines = []
    for k, lab in (('M1_gas', 'Relaxed M1 gas'), ('M2_gas', 'M2 crystal-frame vacuum'), ('M2_pcm', 'M2 crystal-frame IEF-PCM')):
        h, dd = s[k]['H_rigid'], s[k]['D_rigid']
        hr, dr = s[k]['H_reduced'], s[k]['D_reduced']
        lines.append(f"{lab}: Δ*r*~e~ = {sgn(h['dXe_A'], 5)} Å → ΔND₀ = {sgn(dd['dX0_A'], 5)} Å (*m*~D~) / "
                     f"{sgn(dr['dX0_A'], 5)} Å (*μ*~ND~), against ΔNH₀ = {sgn(h['dX0_A'], 5)} / {sgn(hr['dX0_A'], 5)} Å; "
                     f"*ν*₅ − *ν*₄ = {sgn(dd['split_cm1'], 1)} / {sgn(dr['split_cm1'], 1)} cm⁻¹ (N–H: "
                     f"{sgn(h['split_cm1'], 1)} / {sgn(hr['split_cm1'], 1)} cm⁻¹).")
    rev_d = s['M2_pcm']['D_rigid']['split_cm1'] - s['M1_gas']['D_rigid']['split_cm1']
    rev_dr = s['M2_pcm']['D_reduced']['split_cm1'] - s['M1_gas']['D_reduced']['split_cm1']
    rev_h = s['M2_pcm']['H_rigid']['split_cm1'] - s['M1_gas']['H_rigid']['split_cm1']
    lines.append(f"Vacuum-to-screened reversal of the stretching splitting: {rev_d:.0f} cm⁻¹ (*m*~D~) / {rev_dr:.0f} cm⁻¹ "
                 f"(*μ*~ND~), against {rev_h:.0f} cm⁻¹ for N–H (*m*~H~).")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text('\n'.join(rows) + '\n\n' + cap + '\n\n' + ' '.join(lines) + '\n')
    print(f'wrote {OUT.relative_to(REPO)} ({len(rows) - 2} rows)')


# Exact text replacements for single cells (file -> [(old, new)]); applied before the generic rules.
CELL_FIXES = {
    'tbl2_cgd_functional_panel.md': [
        ('| Model / Method (6-311++G(d,p)) |', '| Model / Method |'),
        ('(Model M2). {#tbl:', '(Model M2); all at the 6-311++G(d,p) basis. {#tbl:')],
    'tbl4_cgd_cooperativity_qtaim.md': [
        ('| Δ*E*(Pic⁻···BzH⁺) (kcal mol⁻¹) | Δ*E*(BzH⁺···Bz) (kcal mol⁻¹) |',
         '| Δ*E* (Pic⁻···BzH⁺) (kcal mol⁻¹) | Δ*E* (BzH⁺···Bz) (kcal mol⁻¹) |')],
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
]


def pipes(line):
    return len(re.findall(r'(?<!\\)\|', line))


def copy_cgd_tables():
    for src in sorted(CGD_DIR.glob('*.md')):
        t = src.read_text()
        for old, new in CELL_FIXES.get(src.name, []):
            assert old in t, (src.name, old)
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
