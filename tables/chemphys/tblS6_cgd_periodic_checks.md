| Periodic Run (98-atom *P*1̄ cell) | Cutoffs (Ry) | *k*-mesh | Force evaluations | *E* (Ry) | Total Force (Ry Bohr⁻¹) | ΔNH (Å) | ∠ (BzH⁺,Bz) (°) |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| Initial SCF benchmark (PBE-D3(BJ)) | 60 / 480 | 3×3×2 | 1 | −1638.025882 | 0.357790 | n/a | n/a |
| M4 Fixed-cell relax (PBE-D3(BJ), restart) | 60 / 480 | 3×3×2 | 81 | −1638.095047 | 0.000480 | −0.02265 | 6.00 |
| M4 Cutoff check (PBE-D3(BJ) SP) | 70 / 560 | 3×3×2 | 1 | −1638.117361 | 0.002354 | n/a | n/a |
| M4 k-mesh check (PBE-D3(BJ) SP) | 60 / 480 | 2×2×2 | 1 | −1638.095028 | 0.000482 | n/a | n/a |
| M4 Fixed-cell relax (optB88-vdW, stopped) | 60 / 480 | 3×3×2 | 70 | −1650.736116 | 0.000902 | −0.01929 | 5.53 |

Table: Quantum ESPRESSO 7.5 periodic calculations (SSSP 1.3.0 efficiency pseudopotentials, fixed 293 K cell): PBE-D3(BJ) convergence, cutoff/k-mesh verification (Δ*E*(3×3×2 − 2×2×2) = −0.000019 Ry = −0.006 kcal mol⁻¹), and optB88-vdW cross-check. The PBE-D3(BJ) relaxation is a restart from BFGS step 40 of an earlier run and converged after 81 SCF cycles and 80 BFGS steps; the optB88-vdW relaxation, started from the PBE-D3(BJ) geometry, stopped at its wall-time limit after 70 force evaluations (maximum force component 1.80e−4 Ry Bohr⁻¹, above the 1.0e−4 criterion); at 70/560 Ry the largest force component on the 60/480 Ry geometry is 4.6e−4 Ry Bohr⁻¹. {#tbl:tblS6_periodic_checks}
