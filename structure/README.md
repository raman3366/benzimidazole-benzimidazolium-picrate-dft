# Crystal Structure and Hydrogen-Bonded Cluster Specification

- **Compound:** Benzimidazole benzimidazolium picrate (BZP in the article; working label `BTP` in file names), C₂₀H₁₅N₇O₇, triclinic *P*1̄, *Z* = 2, 293 K.
- **Source:** Jagadesan, A.; Peramaiyan, G.; Srinivasan, T.; Mohan Kumar, R.; Arjunan, S. *J. Cryst. Growth* **2016**, *436*, 40–45 ([doi:10.1016/j.jcrysgro.2015.11.013](https://doi.org/10.1016/j.jcrysgro.2015.11.013)); deposition **CCDC 1426073** ([doi:10.5517/cc1jvycp](https://doi.org/10.5517/cc1jvycp)).
- **CIF redistribution:** The deposited `.cif` file is not redistributed here. Download it directly from the CCDC (https://www.ccdc.cam.ac.uk/structures/) and verify it against the SHA-256 checksum of the copy used in this study:

```text
c2eafa5fc2674743fb3ce4a08041b690588676ab5a4ece4bde44ba3f3aa53f61  BTP.cif
```

## Hydrogen-Bonded Formula Unit (49 Atoms)

Neither primary hydrogen bond of the benzimidazolium cation (`BzH⁺`) lies inside the crystallographic asymmetric unit (`N4···N6 = 8.447 Å`, `N5···O7 = 7.952 Å` in the raw asymmetric unit). The 49-atom hydrogen-bonded formula unit is reconstructed from three symmetry images:

| Moiety | Symmetry operation (CIF code) |
|---|---|
| Picrate anion (`Pic⁻`) | `x, y, z` (`1_555`) |
| Benzimidazolium cation (`BzH⁺`) | `x, y − 1, z` (`1_545`) |
| Neutral benzimidazole (`Bz`) | `1 − x, −y, −z` (`2_655`) |

This motif preserves both competing cation hydrogen bonds: `N5–H5···O7⁻` (`N5···O7 = 2.632 Å`, bifurcated with ortho-nitro `O3` at `2.898 Å`) and `N4–H4A···N6` (`N4···N6 = 2.795 Å`), with an interplanar `BzH⁺`/`Bz` ring angle of `5.96°`. The reconstructed starting geometry is archived in `geometries/btp_cluster_xray_heavy.xyz`, the full 98-atom unit-cell atom map in `periodic/btp_cell_atoms.json`, and all file checksums in `SHA256SUMS.txt`.
