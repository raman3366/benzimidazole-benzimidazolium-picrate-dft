| Validation Metric | Computed Value | Interpretation / Scope |
| :--- | :--- | :--- |
| Gas absolute energy difference, B3LYP (Psi4 − PySCF) | −0.227 mHa | Psi4 keeps 853/853 AOs; PySCF prunes 6 linear-dependent AOs (847/853) |
| Gas absolute energy difference, CAM-B3LYP-D3(BJ) (Psi4 − PySCF) | −0.242 mHa | Matches B3LYP AO-pruning offset; Psi4 HOMO/LUMO −7.751 / −1.404 eV (gap 6.347 eV) |
| Density-fitting error (Psi4 DF − exact-JK direct) | −0.0086 kcal mol⁻¹ | Confirms aug-cc-pVTZ-JKFIT error < 0.01 kcal mol⁻¹ |
| Gas reorganization (PCM geom − gas geom), PySCF / Psi4 | +3.169 / +3.131 kcal mol⁻¹ | Two-code agreement Δ = −0.038 kcal mol⁻¹ |
| IEF-PCM reorganization (PCM geom − gas geom), PySCF / Psi4 | −1.522 / −1.451 kcal mol⁻¹ | Two-code agreement within 0.071 kcal mol⁻¹ (Bondi × 1.2) |
| Vertical solvation energy at gas / PCM geometry (PySCF) | −27.91 / −32.60 kcal mol⁻¹ | Psi4 PCMSolver at PCM geom: −30.28 kcal mol⁻¹ |
| Cavity sensitivity (Psi4 UFF − Bondi × 1.2, PCM geom) | +9.77 kcal mol⁻¹ | Absolute solvation shift across standard cavity radius definitions |
| Basis-set solvation shift at M4 crystal frame (def2-TZVPD vs 6-311++G(d,p)) | −30.18 vs −29.33 kcal mol⁻¹ | 1,414 vs 853 AOs (+561 AOs); shift 0.85 kcal mol⁻¹; M1 B3LYP-D3(BJ) gas grad RMS 1.42e−3 Ha Bohr⁻¹ |

Table: Independent two-code verification (PySCF 2.14.0 vs Psi4 1.11 + PCMSolver at matched B3LYP(VWN-RPA)/6-311++G(d,p) and CAM-B3LYP-D3(BJ)/6-311++G(d,p)), field-versus-geometry energy decomposition, density-fitting error, and def2-TZVPD basis-set completeness check. {#tbl:tbl1_cgd_codes_convergence}

PySCF reproduces the reference B3LYP/6-311++G(d,p) cluster energies to 0.000 mHa in both environments. Full optimization convergence diagnostics are given in Table S2 of the Supporting Information.
