# Benzimidazole benzimidazolium picrate: DFT data on its N–H···O and N–H···N hydrogen bonds

Data and scripts for a computational study of the hydrogen bonds that the benzimidazolium cation donates in
benzimidazole benzimidazolium picrate (BTP; C₂₀H₁₅N₇O₇; CCDC 1426073): N–H···O to the picrate anion and N–H···N to the
neutral benzimidazole. The calculations combine a hydrogen-bonded cluster cut from the crystal, continuum screening,
and periodic and embedded models of the crystal.

> **Status: in preparation.** The repository is being filled as the calculations finish. Nothing here is final until
> release v1.0.0, which will carry the Zenodo DOI cited in the paper.

## Contents (planned layout)

| Folder | Contents |
|---|---|
| `structure/` | Citation of the deposited crystal structure, its checksum, and the specification of the hydrogen-bonded cluster (symmetry operation per moiety, atom labels and order) |
| `cases/` | One JSON file per calculation, with every setting the run used |
| `calculations/<case>/` | Geometries, optimisation histories, frequencies and Hessians, wavefunctions (Molden, compressed), analysis outputs, run records |
| `crosscheck/` | Program and functional cross-checks of the key structures |
| `periodic/` | Periodic DFT inputs and outputs for the crystal, and the generator that builds them from the CIF |
| `tables/`, `figures/` | Data behind every table and figure of the paper; figures are rendered by script from these files |
| `scripts/` | Cluster builder, analysis, tables and figures, and `reproduce.sh` |
| `docs/` | Protocol, data dictionary (units, atom indexing, labels) and provenance |

## The crystal structure

The structure was determined by Jagadesan et al., *J. Cryst. Growth* 436 (2016) 40–45,
[doi:10.1016/j.jcrysgro.2015.11.013](https://doi.org/10.1016/j.jcrysgro.2015.11.013), and deposited as CCDC 1426073
([doi:10.5517/cc1jvycp](https://doi.org/10.5517/cc1jvycp)). The CIF is not redistributed here. Obtain it free of charge
from the CCDC (https://www.ccdc.cam.ac.uk/structures/), then let the scripts build every model from it. `structure/`
gives the checksum of the CIF the calculations used.

## Licences

- Code in `scripts/`: MIT License (`LICENSE`).
- Data and documentation: Creative Commons Attribution 4.0 International (`LICENSE-DATA`).
- Material derived from the CCDC deposition is not covered by these licences.

## How to cite

Cite the dataset as given in `CITATION.cff`. The DOI will be added at release.

## Contact

Anantha Raman Lakshmipathi, Rajalakshmi Institute of Technology, Chennai, India (raman3366@gmail.com;
ORCID [0000-0003-3465-286X](https://orcid.org/0000-0003-3465-286X)).
