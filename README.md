# From Vacuum to Crystal: Electrostatic Screening and Competing N–H···O⁻ and N⁺–H···N Hydrogen Bonds in Benzimidazole Benzimidazolium Picrate — Computational Dataset

**Authors:** B. Sahaya Infant Lasalle,¹\* Anantha Raman Lakshmipathi,² Muthu Senthil Pandian,¹ D. Saravanakkumar,³ Venkatramanan Varaddharajan,⁴ and S. Selvarani⁵

1. Department of Physics, SSN Research Centre, Sri Sivasubramaniya Nadar College of Engineering, Kalavakkam 603110, Tamil Nadu, India (`sahayainfant@gmail.com`)
2. Centre of Excellence in Computational Discovery, Department of Mechanical Engineering, Rajalakshmi Institute of Technology, Chennai, Tamil Nadu, India - 600124 (`raman3366@gmail.com`; ORCID [0000-0003-3465-286X](https://orcid.org/0000-0003-3465-286X))
3. PG and Research Department of Physics, Thiagarajar College (Autonomous), Madurai 625009, Tamil Nadu, India
4. Department of Biotechnology, PSG College of Technology, Peelamedu, Coimbatore 641004, Tamil Nadu, India
5. PG and Research Department of Zoology, Thiagarajar College (Autonomous), Madurai 625009, Tamil Nadu, India

\*Corresponding author.

---

## Overview

This repository archives the complete computational inputs, optimized geometries, raw single-point energies, topological/charge analyses, periodic plane-wave outputs, tables, 600-dpi figures, and reproducibility scripts for our study of intra-cation hydrogen-bond donor competition in crystalline **benzimidazole benzimidazolium picrate** (BZP; C₂₀H₁₅N₇O₇; triclinic *P*1̄, *Z* = 2; CCDC 1426073).

**Naming.** The article abbreviates the compound as **BZP**, the abbreviation used in the experimental reports. File names, code and comments in this archive keep the earlier working label `BTP`; both refer to the same compound. Files named `m4_crystal_trimer_*`, `geometries/m4_pbe_d3bj_trimer.xyz` and `cluster/basis_def2_tzvpd/b1_p1_crystal_*` hold the 49-atom trimer cut from the periodic PBE-D3(BJ) relaxation with all atoms as relaxed (single points only); this is Model M2-P of the article (periodic frame), used for the 1D DVR, BSSE, basis and QTAIM checks. The dielectric scan uses Model M2-X (X-ray frame: 34 heavy atoms fixed at the CCDC 1426073 positions, 15 H atoms relaxed).

Key headline results independently verifiable directly from the archived raw data:

- **Vacuum vs. screened donor reversal:** ΔNH = *d*(N5–H5) − *d*(N4–H4A) is `+0.0175` to `+0.0209 Å` in the relaxed vacuum trimers (B3LYP, B3LYP-D3(BJ), CAM-B3LYP-D3(BJ)); on the fixed crystallographic frame, continuum screening takes it from `+0.0092 Å` (`ε = 1`) to `−0.0155 Å` (`ε = 78.36`), crossing donor balance at **`ε* ≈ 1.65`** (`ε*_Onsager = 1.645`, `ε*_linear = 1.752`; interpolated between the `ε = 1` and `2` scan points).
- **Quantum 1D Colbert–Miller DVR amplification:** With proton scans to `1.50 Å`, zero-point averaging amplifies both limits (`+44%` in vacuum: `Δr_e = +0.0175 → ΔNH₀ = +0.0251 Å`; `+56%` in the screened periodic frame, `M2-P`: `Δr_e = −0.0204 → ΔNH₀ = −0.0319 Å`, bound ground state `E₀ = 3.50 kcal mol⁻¹` below the maximum of the rigid scan (`9.00 kcal mol⁻¹` above the `r = 1.05 Å` point, `9.02` above the potential minimum); no second minimum within the scanned window), and the anharmonic N–H stretching splitting changes sign (`−377` to `+568 cm⁻¹`). A scan-window test (`window_test_dvr.json`, v1.1.0) shows that the ground-state positions are converged to about `0.001 Å`, whereas the anharmonic fundamentals move by up to `100 cm⁻¹` (`115 cm⁻¹` with the reduced mass) when the outer DVR edge is moved from `1.50` to `1.45 Å`; every sign holds, and the amplifications (`+28%` and `+39%` with a `1.40 Å` edge) and isotope reductions are window-limited estimates.
- **Explicit crystal lattice models:** Periodic plane-wave DFT relaxations retain ~`6.0°` ring coplanarity with **`ΔNH = −0.02265 Å`** (PBE-D3(BJ), converged) and **`−0.01929 Å`** (optB88-vdW, stopped at the wall-time limit before the force criterion was met), and a zero-continuum 6,223-charge Madelung-embedded hybrid cluster gives **`−0.01551 Å`**.
- **N–D isotope prediction (v1.1.0):** Re-solving the same 90 single-point proton curves with the deuteron mass shrinks the zero-point asymmetry to `ΔND₀ = +0.0228 Å` (vacuum) and `−0.0281 Å` (screened periodic frame, `M2-P`), against `+0.0251` and `−0.0319 Å` for N–H: N4–D4A is predicted to remain longer than N5–D5 in the crystal, and the `M2-P` stretching splitting keeps its sign (`+378` against `+568 cm⁻¹`).
- **Three-body anticooperativity:** Boys–Bernardi counterpoise decomposition yields nearly the same gas-phase anticooperativity at the two geometries tested (`Δ³E = +7.05` and `+7.15 kcal mol⁻¹`), quenched by ~90% under dielectric screening (`+0.59` and `+0.76 kcal mol⁻¹`, apparent values). With counterpoise-corrected IEF-PCM pair energies (v1.1.0; each monomer kept in its own cavity, partner as ghost basis functions), with Bondi radii × 1.2, `BzH⁺⋯Bz` (`−12.07`) is slightly more strongly bound than `Pic⁻⋯BzH⁺` (`−11.28 kcal mol⁻¹`) at the periodic frame `M2-P`, whereas `Pic⁻⋯BzH⁺` stays ahead at the relaxed vacuum geometry `M1` (`−11.75` against `−10.75 kcal mol⁻¹`). The `M2-P` margin depends on the cavity radii (v1.1.0, `three_body_bsse/pcm_cavity_radii/`): before counterpoise correction, `E(BzH⁺⋯Bz) − E(Pic⁻⋯BzH⁺)` is `−1.27`, `−0.34`, `+1.04` and `+2.31 kcal mol⁻¹` with Bondi radii × 1.1, × 1.2 and × 1.3 (explicit spheres) and UFF radii × 1.2 (implicit mode; archived Bondi × 1.2 in the same mode: `−0.39`), so the screened pair energies of the two donor contacts are nearly equal and their order is set by the cavity; at `M1` too the order depends on the cavity (with Bondi radii × 1.1 `BzH⁺⋯Bz` is narrowly ahead there as well), and with every cavity the `M2-P` geometry shifts the balance toward `BzH⁺⋯Bz`.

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
| `geometries/` | Cartesian coordinates (`.xyz`) for the reconstructed X-ray heavy-atom trimer, vacuum functional panel (`M1`), X-ray-frame dielectric scan (`M2-X`, `ε = 1–78.36`), 6,223-charge Madelung-embedded hybrid (`M3`), and periodic crystal models (`M4`: PBE-D3(BJ), converged; optB88-vdW, final coordinates of the stopped run) |
| `periodic/` | Quantum ESPRESSO 7.5 inputs and outputs (`pbe_d3bj_relax`, converged; `optb88_vdw_relax`, stopped at the wall-time limit after 70 force evaluations with a maximum force component of `1.80 × 10⁻⁴ Ry Bohr⁻¹`, above the `1.0 × 10⁻⁴` criterion; `pbe_d3bj_ecut70_sp`, `pbe_d3bj_k222_sp`), atom-index map (`btp_cell_atoms.json`), and standalone geometry validator (`check_geometry.py`) |
| `cluster/` | Two-code PySCF/Psi4 cross-checks (`two_code_crosscheck/`), `def2-TZVPD` basis check (`basis_def2_tzvpd/`), vacuum functional panel (`gas_functionals/`), 6-point X-ray-frame (`M2-X`) dielectric scan (`dielectric_scan/`), 6,223-charge Madelung embedding (`madelung_embedding/`), Boys–Bernardi 3-body BSSE decompositions with all 46 raw single-point JSONs (`three_body_bsse/`) and the counterpoise-corrected IEF-PCM pair energies with their 34 single points and script (`three_body_bsse/counterpoise_pcm/`, v1.1.0; `discarded_paircavity_v1/` holds the discarded first attempt, with the partner's ghost atoms inside the default cavity, which Supplementary Section S7 quotes), and a cavity-radius test of the screened pair energies with its 32 single points and script (`three_body_bsse/pcm_cavity_radii/`, v1.1.0), and 1D Colbert–Miller DVR analyses with all 90 raw proton-scan single-point JSONs, the N–D isotope rerun and the scan-window test (`quantum_dvr_1d/`, `nd_isotope_dvr.json`, `window_test_dvr.json`) |
| `topology_and_adp/` | Multiwfn QTAIM BCP, Hirshfeld, CM5, Bader, and NCI JSON outputs for all 8 electronic states (`qtaim_charges/`), `run_x3.py`, and 293 K crystallographic ADP/TLS analysis (`adp_tls_293K.json`, `cif_adp_check.py`) |
| `tables/` | Aggregated master summary (`master_summary.json`), all 10 publication markdown tables (numbered as in v1.0.0), and programmatic generator (`make_cgd_tables.py`); `chemphys/`: the tables of the revised article (corrected header and subscript formatting; the same numbers except Table 6, whose IEF-PCM pair energies are counterpoise-corrected (`cluster/three_body_bsse/counterpoise_pcm/`; the uncorrected v1.0.0 values are given in its note), and two rounding corrections (Table 5: N4···N6 of M4 PBE-D3(BJ) 2.761 Å, was 2.760; Table S5 note: Δr_e of M1 +0.01750 Å, was +0.01749); Supplementary Table S7 for the N–D rerun and Table S8 for the scan-window test) with their generator (`make_chemphys_tables.py`) |
| `figures/` | Publication 600-dpi figures (`fig1`–`fig7` and TOC graphic in PNG and PDF), the graphical abstract of the revised article (`fig_graphical_abstract_chemphys`), and plotting scripts (`scripts_cgd/`, `scripts_chemphys/`) |
| `scripts/` | Standalone end-to-end verification suite (`verify_reproducibility.py`) |
| `structure/` | CCDC 1426073 citation, SHA-256 verification checksum of the deposited CIF (not redistributed), and symmetry-image assembly table |
| `SHA256SUMS.txt` | Cryptographic SHA-256 manifest for every file in the archive |

**Article numbering of `tables/chemphys/`:** Table 3 = `tbl1_cgd_codes_convergence.md`; Table 4 = `tbl2_cgd_functional_panel.md`; Table 5 = `tbl3_cgd_crystal_embedding.md`; Table 6 = `tbl4_cgd_cooperativity_qtaim.md`; Table S1 = `tblS3_cgd_x5_adp_tls.md`; S2 = `tblS2_cgd_convergence.md`; S3 = `tblS4_cgd_b1_tzvpd.md`; S4 = `tblS5_cgd_c6c_eps_scan.md`; S5 = `tblS7_cgd_dvr_1d.md`; S6 = `tblS6_cgd_periodic_checks.md`; S7 = `tblS8_nd_isotope.md`; S8 = `tblS9_window_test.md`. Tables 1–2 appear only in the article text. The files directly in `tables/` keep the v1.0.0 numbering.

The table and figure generators (`tables/*.py`, `figures/scripts_*/`) keep the input paths of the working project (`data/revision/...`, `papers/btp/...`) and are archived as a record of how the tables and figures were made; the standalone entry point is `scripts/verify_reproducibility.py`. The counterpoise summaries read as `data/revision/acp/m1/acp2_pcm_counterpoise.json` and `data/revision/acp/m2p/acp2_pcm_counterpoise.json` are archived as `cluster/three_body_bsse/counterpoise_pcm/m1_b3lyp_d3bj_gas_acp.json` and `m4_crystal_trimer_acp.json`.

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

- **v1.1.0** (16 December 2026): N–D isotope rerun of the six 1D DVR potentials (`cluster/quantum_dvr_1d/nd_isotope_dvr.json`) and a scan-window test of the same potentials (`window_test_dvr.json`), both recomputed independently from the archived single points by the new checks (g) and (h) in `scripts/verify_reproducibility.py`; counterpoise-corrected IEF-PCM pair energies at `M1` and `M2-P` (`cluster/three_body_bsse/counterpoise_pcm/`; each monomer in its own cavity, with and without the partner's basis functions; recomputed by the new check (i)); a cavity-radius test of the screened pair energies of the two hydrogen-bonded pairs (`cluster/three_body_bsse/pcm_cavity_radii/`; Bondi radii × 1.1 and × 1.3 and UFF radii; recomputed by the new check (j)); the revised article's tables (`tables/chemphys/`; Table 6 with the counterpoise-corrected IEF-PCM pair energies, and two rounding corrections in Table 5 and the Table S5 note) and graphical abstract; Fig. 1 relabelled (model tags removed from the X-ray motif; O3 label moved clear of the callout), Fig. 5(b) retitled, Figs. 2–4, 6 and 7 relabelled with the model names of the revised article (`M2-X`, X-ray frame; `M2-P`, periodic frame), Fig. 6(a) with the counterpoise-corrected IEF-PCM pair energies and Fig. 6(b) with the `M2-P` vacuum bar, and Fig. 7 with the third published FTIR band (3226 cm⁻¹) and its inset moved clear of the data; the BZP abbreviation; this README states that the optB88-vdW relaxation stopped before convergence. No v1.0.0 raw-data or result file was changed.
- **v1.0.0** (10 December 2026): first public release ([doi:10.5281/zenodo.25077088](https://doi.org/10.5281/zenodo.25077088)).
