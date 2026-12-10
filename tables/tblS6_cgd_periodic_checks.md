| Periodic Run (98-atom *P*−1 cell) | Cutoffs (Ry) | *k*-mesh | Steps | *E* (Ry) | Total Force (Ry Bohr⁻¹) | ΔNH (Å) | ∠ (BzH⁺,Bz) (°) |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| Initial SCF benchmark (PBE-D3(BJ)) | 60 / 480 | 3×3×2 | 1 | −1638.025882 | 0.357790 | n/a | n/a |
| M4 Fixed-cell relax (PBE-D3(BJ)) | 60 / 480 | 3×3×2 | 81 | −1638.095047 | 0.000480 | −0.02265 | 6.00 |
| M4 Cutoff check (PBE-D3(BJ) SP) | 70 / 560 | 3×3×2 | 1 | −1638.117361 | 0.002354 | n/a | n/a |
| M4 k-mesh check (PBE-D3(BJ) SP) | 60 / 480 | 2×2×2 | 1 | −1638.095028 | 0.000482 | n/a | n/a |
| M4 Fixed-cell relax (optB88-vdW) | 60 / 480 | 3×3×2 | 70 | −1650.736116 | 0.000902 | −0.01929 | 5.53 |

Table: Quantum ESPRESSO 7.5 periodic calculations (SSSP 1.3.0 efficiency pseudopotentials, fixed 293 K cell): PBE-D3(BJ) convergence, cutoff/k-mesh verification (Δ*E*(3×3×2 − 2×2×2) = −0.000019 Ry = −0.006 kcal mol⁻¹), and optB88-vdW cross-check. {#tbl:tblS6_cgd_periodic_checks}
