# Crystal structure and cluster specification

- Structure: benzimidazole benzimidazolium picrate, C₂₀H₁₅N₇O₇, triclinic P-1, Z = 2, 293 K.
- Source: Jagadesan, Peramaiyan, Srinivasan, Mohan Kumar and Arjunan, *J. Cryst. Growth* 436 (2016) 40–45,
  doi:10.1016/j.jcrysgro.2015.11.013; deposition CCDC 1426073, doi:10.5517/cc1jvycp.
- The CIF is not included. Download it from the CCDC, then check it against the copy the calculations used:

  ```
  sha256  c2eafa5fc2674743fb3ce4a08041b690588676ab5a4ece4bde44ba3f3aa53f61  BTP.cif
  ```

## Hydrogen-bonded cluster (49 atoms)

No two moieties of the asymmetric unit are hydrogen-bonded, so the cluster is assembled from symmetry images:

| Moiety | Symmetry operation (CIF code) |
|---|---|
| picrate anion | x, y, z (1_555) |
| benzimidazolium cation | x, y − 1, z (1_545) |
| neutral benzimidazole | 1 − x, −y, −z (2_655) |

It keeps the two bonds the cation donates: N5–H5···O7 to the picrate phenolate oxygen and N4–H4A···N6 to the neutral
benzimidazole. The atom order, labels and the builder script will be added here, together with the checksum of the
generated starting geometry.
