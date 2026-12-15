# From Vacuum to Crystal: Electrostatic Screening and Competing N–H···O⁻ and N⁺–H···N Hydrogen Bonds in Benzimidazole Benzimidazolium Picrate — Computational Dataset

**Authors:** B. Sahaya Infant Lasalle,¹\* Anantha Raman Lakshmipathi,² Muthu Senthil Pandian,¹ D. Saravanakkumar,³ Venkatramanan Varaddharajan,⁴ and S. Selvarani⁵

1. Department of Physics, SSN Research Centre, Sri Sivasubramaniya Nadar College of Engineering, Kalavakkam 603110, Tamil Nadu, India (`sahayainfant@gmail.com`)
2. Centre of Excellence in Computational Discovery, Department of Mechanical Engineering, Rajalakshmi Institute of Technology, Chennai, Tamil Nadu, India - 600124 (`raman3366@gmail.com`; ORCID [0000-0003-3465-286X](https://orcid.org/0000-0003-3465-286X))
3. PG and Research Department of Physics, Thiagarajar College (Autonomous), Madurai 625009, Tamil Nadu, India
4. Department of Biotechnology, PSG College of Technology, Peelamedu, Coimbatore, Tamil Nadu, India
5. PG and Research Department of Zoology, Thiagarajar College (Autonomous), Madurai 625009, Tamil Nadu, India

\*Corresponding author.

---

## Overview

This repository archives the complete computational inputs, converged geometries, raw single-point energies, topological/charge analyses, periodic plane-wave outputs, tables, 600-dpi figures, and reproducibility scripts for our study of intra-cation hydrogen-bond donor competition in crystalline **benzimidazole benzimidazolium picrate** (BZP; C₂₀H₁₅N₇O₇; triclinic *P*1̄, *Z* = 2; CCDC 1426073).

**Naming.** The article abbreviates the compound as **BZP**, the abbreviation used in the experimental reports. File names, code and comments in this archive keep the earlier working label `BTP`; both refer to the same compound. Files named `m4_crystal_trimer_*` hold the 49-atom trimer in the heavy-atom frame of the periodic PBE-D3(BJ) relaxation, which the article treats as Model M2 (crystal-frame trimer, periodic heavy-atom positions) for the 1D DVR, BSSE and basis checks.

Key headline results independently verifiable directly from the archived raw data:

- **Vacuum vs. screened donor reversal:** ΔNH = *d*(N5–H5) − *d*(N4–H4A) flips from `+0.0175` to `+0.0209 Å` in vacuum (B3LYP, B3LYP-D3(BJ), CAM-B3LYP-D3(BJ)) to `−0.0155 Å` in the screened crystallographic frame (`ε = 78.36`), crossing donor balance continuously at **`ε* = 1.65`** (`ε*_Onsager = 1.645`, `ε*_linear = 1.752`).
- **Quantum 1D Colbert–Miller DVR amplification:** Zero-point proton anharmonicity symmetrically amplifies both limits (`+44%` in vacuum: `ΔNH₀ = +0.0251 Å`; `+56%` in the screened crystal frame: `ΔNH₀ = −0.0319 Å`, bound ground state `E₀ = 3.50 kcal mol⁻¹` below a `9.00 kcal mol⁻¹` proton-transfer barrier), driving a **`945 cm⁻¹`** anharmonic stretching reversal (`−377` to `+568 cm⁻¹`).
- **Explicit crystal lattice models:** Periodic plane-wave DFT relaxations restore ~`6.0°` ring coplanarity with **`ΔNH = −0.02265 Å`** (PBE-D3(BJ)) and **`−0.01929 Å`** (optB88-vdW), refined to **`−0.01551 Å`** in a zero-continuum 6,223-charge Madelung-embedded hybrid cluster with inverted QTAIM bond-critical-point covalency.
- **N–D isotope prediction (v1.1.0):** Re-solving the same 90 single-point proton curves with the deuteron mass shrinks the zero-point asymmetry to `ΔND₀ = +0.0228 Å` (vacuum) and `−0.0281 Å` (screened crystal frame), against `+0.0251` and `−0.0319 Å` for N–H, and contracts the stretching reversal from `945` to `639 cm⁻¹` (`698 cm⁻¹` with the N–D reduced mass).
- **Three-body anticooperativity:** Boys–Bernardi counterpoise decomposition yields geometry-invariant gas-phase anticooperativity (`Δ³E = +7.05` and `+7.15 kcal mol⁻¹`), quenched by ~90% under dielectric screening (`+0.59` and `+0.76 kcal mol⁻¹`).

---

## Quick-Start Verification (< 5 s)

Any reviewer or reader with Python 3.9+, `numpy`, and `scipy` can independently re-verify every headline numerical result directly from the raw archived files and confirm full `SHA256SUMS.txt` integrity:

```bash
python3 scripts/verify_reproducibility.py
```

---

## Repository Structure

| Folder | Contents |
|---|---|
| `geometries/` | Converged Cartesian coordinates (`.xyz`) for the reconstructed X-ray heavy-atom trimer, vacuum functional panel (`M1`), crystal-frame dielectric scan (`M2`, `ε = 1–78.36`), 6,223-charge Madelung-embedded hybrid (`M3`), and periodic crystal models (`M4`: PBE-D3(BJ) & optB88-vdW) |
| `periodic/` | Quantum ESPRESSO 7.5 inputs & converged outputs (`pbe_d3bj_relax`, `optb88_vdw_relax`, `pbe_d3bj_ecut70_sp`, `pbe_d3bj_k222_sp`), atom-index map (`btp_cell_atoms.json`), and standalone geometry validator (`check_geometry.py`) |
| `cluster/` | Two-code PySCF/Psi4 cross-checks (`two_code_crosscheck/`), `def2-TZVPD` basis check (`basis_def2_tzvpd/`), vacuum functional panel (`gas_functionals/`), 6-point crystal-frame dielectric scan (`dielectric_scan/`), 6,223-charge Madelung embedding (`madelung_embedding/`), Boys–Bernardi 3-body BSSE decompositions with all 46 raw single-point JSONs (`three_body_bsse/`), and 1D Colbert–Miller DVR analyses with all 90 raw proton-scan single-point JSONs and the N–D isotope rerun (`quantum_dvr_1d/`, `nd_isotope_dvr.json`) |
| `topology_and_adp/` | Multiwfn QTAIM BCP, Hirshfeld, CM5, Bader, and NCI JSON outputs for all 8 electronic states (`qtaim_charges/`), `run_x3.py`, and 293 K crystallographic ADP/TLS analysis (`adp_tls_293K.json`, `cif_adp_check.py`) |
| `tables/` | Aggregated master summary (`master_summary.json`), all 10 publication markdown tables (main Tables 1–4 and SI Tables S2–S7), and programmatic generator (`make_cgd_tables.py`); `chemphys/`: the tables of the revised article (same numbers, corrected header and subscript formatting, and Supplementary Table S7 for the N–D rerun) with their generator (`make_chemphys_tables.py`) |
| `figures/` | Publication 600-dpi figures (`fig1`–`fig7` and TOC graphic in PNG and PDF), the graphical abstract of the revised article (`fig_graphical_abstract_chemphys`), and plotting scripts (`scripts_cgd/`, `scripts_chemphys/`) |
| `scripts/` | Standalone end-to-end verification suite (`verify_reproducibility.py`) |
| `structure/` | CCDC 1426073 citation, SHA-256 verification checksum of the deposited CIF (not redistributed), and symmetry-image assembly table |
| `SHA256SUMS.txt` | Cryptographic SHA-256 manifest for every file in the archive |

---

## Software Versions

- **Cluster & embedded DFT:** PySCF 2.14.0 (`pyscf-dispersion`, `geomeTRIC 1.1.1`), Psi4 1.11 (`PCMSolver 1.2.3`, `dftd3-python`)
- **Periodic plane-wave DFT:** Quantum ESPRESSO 7.5 (`pw.x`) with SSSP Efficiency v1.3.0 pseudopotentials (PBE-D3(BJ) and `vdw-df-obk8`)
- **Electron-density topology & charges:** Multiwfn 3.8 (no-GUI build, 2026.12.3)

---

## Crystal Structure Provenance (No CIF Redistributed)

All calculations originate from the published 293 K crystal structure of Jagadesan et al., *J. Cryst. Growth* **2016**, *436*, 40–45 ([doi:10.1016/j.jcrysgro.2015.11.013](https://doi.org/10.1016/j.jcrysgro.2015.11.013)), deposited at the Cambridge Crystallographic Data Centre as **CCDC 1426073** ([doi:10.5517/cc1jvycp](https://doi.org/10.5517/cc1jvycp)). In accordance with CCDC redistribution terms, the `.cif` file is not included here; download it free of charge from https://www.ccdc.cam.ac.uk/structures/ and verify its SHA-256 checksum against `structure/README.md`.

---

## Licences & Citation

- **Code** (`scripts/`, `tables/make_cgd_tables.py`, `tables/make_chemphys_tables.py`, `figures/scripts_cgd/`, `figures/scripts_chemphys/`, `periodic/check_geometry.py`, `topology_and_adp/*.py`, `cluster/**/*.py`): MIT License (`LICENSE`).
- **Data and documentation**: Creative Commons Attribution 4.0 International (`LICENSE-DATA`).
- Material derived from CCDC 1426073 remains subject to CCDC terms.
- Please cite this dataset as specified in `CITATION.cff`.

---

## Version History

- **v1.1.0** (December 2026): N–D isotope rerun of the twelve 1D DVR curves (`cluster/quantum_dvr_1d/nd_isotope_dvr.json`), recomputed independently from the archived single points by the new check (g) in `scripts/verify_reproducibility.py`; the revised article's tables (`tables/chemphys/`) and graphical abstract; the BZP abbreviation. No v1.0.0 data file was changed.
- **v1.0.0** (10 December 2026): first public release ([doi:10.5281/zenodo.25077088](https://doi.org/10.5281/zenodo.25077088)).
