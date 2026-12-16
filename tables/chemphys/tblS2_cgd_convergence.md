| Calculation | *E* (Ha) | Max \|*g*~comp~\| (Ha Bohr⁻¹) | RMS \|*g*~comp~\| (Ha Bohr⁻¹) | Max \|*g*~atom~\| (Ha Bohr⁻¹) | RMS \|*g*~atom~\| (Ha Bohr⁻¹) | Converged |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| M1 B3LYP gas (Psi4+TRIC) | −1681.208960 | 7.07e−05 | 1.88e−05 | 8.40e−05 | 3.26e−05 | Yes |
| M1 B3LYP-D3(BJ) gas (Psi4+TRIC) | −1681.316279 | 4.55e−05 | 1.43e−05 | 6.81e−05 | 2.48e−05 | Yes |
| M1 CAM-B3LYP-D3(BJ) gas (PySCF) | −1680.507253 | 9.99e−06 | 1.61e−06 | 1.10e−05 | 2.79e−06 | Yes |
| M3 Embedded B3LYP-D3(BJ) (PySCF) | −1681.402720 | 3.13e−05 | 6.21e−06 | 3.68e−05 | 1.08e−05 | Yes |
| M2-X X-ray frame ε = 1.0 (PySCF) | −1681.302342 | 3.86e−05 | 1.09e−05 | 4.66e−05 | 1.89e−05 | Yes |
| M2-X X-ray frame ε = 2.0 (PySCF) | −1681.322071 | 1.12e−05 | 3.54e−06 | 1.39e−05 | 6.13e−06 | Yes |
| M2-X X-ray frame ε = 3.0 (PySCF) | −1681.330462 | 6.17e−06 | 1.64e−06 | 6.79e−06 | 2.85e−06 | Yes |
| M2-X X-ray frame ε = 4.0 (PySCF) | −1681.335182 | 3.81e−06 | 9.47e−07 | 4.17e−06 | 1.64e−06 | Yes |
| M2-X X-ray frame ε = 10.0 (PySCF) | −1681.344883 | 9.00e−06 | 2.21e−06 | 9.50e−06 | 3.83e−06 | Yes |
| M2-X X-ray frame ε = 78.3553 (PySCF) | −1681.351494 | 7.90e−06 | 1.86e−06 | 8.50e−06 | 3.23e−06 | Yes |

Table: Optimization convergence audit across all 10 production molecular cluster optimizations (thresholds: PySCF component max ≤ 6.0×10⁻⁵, RMS ≤ 2.5×10⁻⁵ Ha Bohr⁻¹; Psi4+TRIC atomic-norm max ≤ 1.0×10⁻⁴, RMS ≤ 3.5×10⁻⁵ Ha Bohr⁻¹). {#tbl:tblS2_convergence}

M1 CAM-B3LYP-D3(BJ) gas was converged at Cycle 44 after Step 42 satisfied tight force and energy tolerances (max \|*g*~comp~\| = 9.99e−6 Ha Bohr⁻¹, |Δ*E*| = 1.16e−9 Ha) with Cycle 43→44 max displacement 4.76e−4 Å < 6.0e−4 Å (0.00000 Å drift in ΔNH, 0.00° in interplanar angle).
