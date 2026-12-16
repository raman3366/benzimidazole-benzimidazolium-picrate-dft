#!/usr/bin/env python3
"""Counterpoise correction of the vertical IEF-PCM pair energies (M2-P and M1 trimers), own-cavity scheme.

The archived BSSE runs give Boys-Bernardi counterpoise-corrected pair energies in vacuum, but their
vertical IEF-PCM pair energies use monomers in their own basis.  A first attempt
(run_acp_pcm_counterpoise.py) placed the partner as ghost atoms in the PCM monomer runs; PCMSolver
then builds cavity spheres on the ghost atoms too, so each monomer was solvated inside the cavity of
the whole pair and the energy change mixed basis-set superposition with desolvation.  That variant was
discarded; its record is archived as discarded_paircavity_v1/ next to this script in the dataset.

This script keeps each monomer in its own cavity and adds only the partner's basis functions:

    E_int,CP(PCM) = E_int(PCM) + delta_A + delta_B,
    delta_k       = E_k(own basis, cavity of k) - E_k(pair basis, partner as ghost atoms, cavity of k)

Both energies in delta_k use the same explicit GePol cavity (Mode = Explicit): spheres on the atoms of
monomer k only, at the bohr coordinates Psi4 passes to PCMSolver, with the Bondi radii x 1.2 of the
original runs.  E_int(PCM) is the archived vertical IEF-PCM pair energy (implicit cavities).

Gates (all must pass before a result is written):
  G1  two archived points are re-run and reproduce the stored energies to 2e-6 Ha
      (pcm_mon_cation, implicit cavity; gas_mon_dim_cation_in_cation_neutral);
  G2  the explicit cavity of every monomer has the intended sphere set (centres at the bohr coordinates
      Psi4 passes to PCMSolver, Bondi radii x 1.2; to 1e-8 bohr, read from the GePol log), and for the
      cation this set equals that of the implicit-mode cavity of the G1 re-run of the archived point;
  G3  the own-basis and pair-basis runs of each monomer use an identical tessellation (same number of
      finite elements and the same SHA-256 of the GePol tessera list).

Tessellation check (reported, not a gate): an explicit-cavity run is tessellated differently from the
implicit-mode run of the same spheres (different GePol tessera lists).  The pair interaction energies are therefore also recomputed entirely with
explicit cavities (pair spheres for the pair, monomer spheres for the monomers); the difference from the
archived values measures the tessellation sensitivity of the IEF-PCM interaction energies.

Settings as in the archived runs: Psi4 1.11, DF-B3LYP-D3(BJ)/6-311++G(d,p) (pure d), aug-cc-pVTZ-JKFIT,
(99,590) grid, IEF-PCM water (eps 78.3553), GePol, Bondi radii x 1.2, 0.3 A^2 tesserae, probe 1.385 A.
No geometry is changed.  Fragment order in both trimer files: picrate 0-17, cation 18-33, neutral 34-48.

Usage: python run_acp2_pcm_counterpoise.py --xyz TRIMER.xyz --pts-archive DIR --out OUT [--threads 4]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import time
from pathlib import Path

HARTREE_TO_KCAL = 627.5094740631
TOANG_2010 = 0.52917721092  # PCMSolver CODATA 2010 bohr radius in Angstrom (its input unit conversion)
EPS = 78.3553
BONDI = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52}
IDX = {"picrate": list(range(0, 18)), "cation": list(range(18, 34)), "neutral": list(range(34, 49))}
CHG = {"picrate": -1, "cation": +1, "neutral": 0}
PAIRS = [("picrate", "cation"), ("cation", "neutral"), ("picrate", "neutral")]


def pcmsolver_block(eps: float, spheres: list[str] | None = None) -> str:
    eps_dyn = min(1.776889, eps)
    if spheres is None:
        cav = "    Scaling = True\n    RadiiSet = Bondi\n    Mode = Implicit\n"
    else:
        cav = "    Scaling = False\n    Mode = Explicit\n    Spheres = [" + ", ".join(spheres) + "]\n"
    return f"""
Units = Angstrom
Medium {{
    SolverType = IEFPCM
    Solvent = Explicit
    ProbeRadius = 1.385
    Green<inside> {{
        Type = Vacuum
    }}
    Green<outside> {{
        Type = UniformDielectric
        Eps = {eps:.6f}
        EpsDyn = {eps_dyn:.6f}
    }}
}}
Cavity {{
    Type = GePol
    Area = 0.300
{cav}}}
"""


def read_xyz(p: Path):
    lines = p.read_text().split("\n")
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        xyz.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, xyz


def gepol_log(pid: int) -> tuple[list[list[float]], list[str]]:
    """Return (spheres [x, y, z, r] in bohr, tessera lines) from GePol's PEDRA.OUT__pid."""
    lines = Path(f"PEDRA.OUT__{pid}").read_text().splitlines()
    i0 = next(i for i, l in enumerate(lines) if l.startswith("Sphere") and "Radius" in l)
    sph = []
    for l in lines[i0 + 1:]:
        p = l.split()
        if len(p) != 5:
            break
        sph.append([float(v) for v in p[1:]])
    t0 = next(i for i, l in enumerate(lines) if l.startswith("Tess. #"))
    tess = []
    for l in lines[t0 + 2:]:
        if len(l.split()) != 5:
            break
        tess.append(l.strip())
    return sph, tess


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xyz", type=Path, required=True)
    ap.add_argument("--pts-archive", type=Path, required=True, help="archived *_pts directory of the same model")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mem-gb", type=int, default=4)
    a = ap.parse_args()

    import psi4

    syms, xyz = read_xyz(a.xyz)
    assert len(syms) == 49
    pts = a.out / "pts"
    pts.mkdir(parents=True, exist_ok=True)
    arch = {p.stem: float(json.loads(p.read_text())["energy_Ha"]) for p in a.pts_archive.glob("*.json")}

    def block(k: str, ghost: bool = False) -> str:
        lines = [f"{CHG[k]} 1"] if not ghost else ["0 1"]
        for i in IDX[k]:
            el = f"@{syms[i]}" if ghost else syms[i]
            x, y, z = xyz[i]
            lines.append(f"  {el:3s} {x:16.10f} {y:16.10f} {z:16.10f}")
        return "\n".join(lines)

    def molecule(blocks: list[str]):
        mol = psi4.geometry("\n--\n".join(blocks) + "\nunits angstrom\nsymmetry c1\nno_reorient\nno_com\n")
        mol.update_geometry()
        return mol

    def spheres_for(frags: list[str]) -> tuple[list[str], list[list[float]]]:
        """Explicit spheres on the real atoms of frags, at the exact bohr centres Psi4 hands to PCMSolver."""
        psi4.core.clean()
        mol = molecule([block(k) for k in frags])
        g = mol.geometry().np
        out, ref = [], []
        j = 0
        for k in frags:
            for i in IDX[k]:
                r = BONDI[syms[i]] * 1.2
                out += [repr(float(g[j][0] * TOANG_2010)), repr(float(g[j][1] * TOANG_2010)),
                        repr(float(g[j][2] * TOANG_2010)), repr(r)]
                ref.append([float(g[j][0]), float(g[j][1]), float(g[j][2]), r / TOANG_2010])
                j += 1
        return out, ref

    def sp(tag: str, blocks: list[str], pcm: str | None) -> dict:
        f = pts / f"{tag}.json"
        if f.exists():
            return json.loads(f.read_text())
        psi4.core.clean()
        psi4.core.clean_options()
        psi4.set_memory(f"{a.mem_gb} GB")
        psi4.set_num_threads(a.threads)
        outp = pts / f"{tag}.psi4.out"
        psi4.core.set_output_file(str(outp), False)
        mol = molecule(blocks)
        opts = {
            "basis": "6-311++g(d,p)", "puream": True, "scf_type": "df", "df_basis_scf": "aug-cc-pvtz-jkfit",
            "dft_radial_points": 99, "dft_spherical_points": 590, "s_tolerance": 1e-8,
            "e_convergence": 1e-9, "d_convergence": 1e-8, "maxiter": 150, "pcm": pcm is not None,
        }
        if pcm is not None:
            opts["pcm_scf_type"] = "total"
        psi4.set_options(opts)
        if pcm is not None:
            psi4.pcm_helper(pcm)
        t0 = time.perf_counter()
        e = float(psi4.energy("b3lyp-d3bj", molecule=mol))
        rec = {"status": "ok", "energy_Ha": e, "wall_s": round(time.perf_counter() - t0, 2)}
        if pcm is not None:
            txt = outp.read_text(errors="replace")
            m = re.search(r"Number of spheres\s*=\s*(\d+)", txt)
            m2 = re.search(r"Number of finite elements\s*=\s*(\d+)\s*\((\d+) pruned\)", txt)
            sph, tess = gepol_log(os.getpid())
            rec.update({
                "cavity_spheres": int(m.group(1)) if m else None,
                "finite_elements": int(m2.group(1)) if m2 else None,
                "pruned": int(m2.group(2)) if m2 else None,
                "gepol_spheres_bohr": sph,
                "gepol_tesserae": len(tess),
                "gepol_tesserae_sha256": hashlib.sha256("\n".join(tess).encode()).hexdigest(),
            })
        f.write_text(json.dumps(rec, indent=1))
        psi4.core.clean()
        print(f"[A-CP2] {tag}: E = {e:.9f} Ha ({rec['wall_s']} s) {rec.get('finite_elements', '')}", flush=True)
        return rec

    # G1: reproduce two archived points
    g1 = {}
    for tag, blocks, pcm in (
        ("g1_pcm_mon_cation", [block("cation")], pcmsolver_block(EPS)),
        ("gate_gas_mon_dim_cation_in_cation_neutral", [block("cation"), block("neutral", True)], None),
    ):
        e = sp(tag, blocks, pcm)["energy_Ha"]
        ref = arch[tag.replace("gate_", "").replace("g1_", "")]
        g1[tag] = {"new": e, "archived": ref, "diff_Ha": e - ref}
        if abs(e - ref) > 2e-6:
            (a.out / "FAILED_ACP2").write_text(json.dumps(g1, indent=1))
            raise SystemExit(f"G1 failed: {tag}")
    implicit_sph = json.loads((pts / "g1_pcm_mon_cation.json").read_text())["gepol_spheres_bohr"]

    # gas monomers in their own basis (vacuum BSSE of every pair)
    e_gas_own = {k: sp(f"gas_mon_own_{k}", [block(k)], None)["energy_Ha"] for k in IDX}

    # explicit-cavity monomers: own basis and pair basis, same cavity
    sph = {k: spheres_for([k]) for k in IDX}
    g2 = {}
    # G2 for the cation against the implicit-mode cavity of the G1 run
    d = max(abs(u - v) for s1, s2 in zip(implicit_sph, sph["cation"][1]) for u, v in zip(s1, s2))
    g2["cation_vs_implicit_max_abs_bohr"] = d
    if len(implicit_sph) != len(sph["cation"][1]) or d > 1e-8:
        (a.out / "FAILED_ACP2").write_text(json.dumps({"G2": g2}, indent=1))
        raise SystemExit("G2 failed")
    own = {k: sp(f"pcmx_mon_own_{k}", [block(k)], pcmsolver_block(EPS, sph[k][0])) for k in IDX}
    for k, r in own.items():
        d = max(abs(u - v) for s1, s2 in zip(r["gepol_spheres_bohr"], sph[k][1]) for u, v in zip(s1, s2))
        g2[f"{k}_explicit_spheres_max_abs_bohr"] = d
        if len(r["gepol_spheres_bohr"]) != len(IDX[k]) or d > 1e-8:
            (a.out / "FAILED_ACP2").write_text(json.dumps({"G2": g2}, indent=1))
            raise SystemExit(f"G2 failed: {k}")
    ghost, g3 = {}, {}
    for x, y in PAIRS:
        for k, g in ((x, y), (y, x)):
            blocks = [block(k), block(g, True)] if k == x else [block(g, True), block(k)]
            r = sp(f"pcmx_mon_ghost_{k}_in_{x}_{y}", blocks, pcmsolver_block(EPS, sph[k][0]))
            same = (r["gepol_tesserae_sha256"] == own[k]["gepol_tesserae_sha256"]
                    and r["finite_elements"] == own[k]["finite_elements"] and r["cavity_spheres"] == len(IDX[k]))
            g3[f"{k}_in_{x}_{y}"] = {"identical_tessellation": same, "finite_elements": r["finite_elements"]}
            if not same:
                (a.out / "FAILED_ACP2").write_text(json.dumps({"G3": g3}, indent=1))
                raise SystemExit(f"G3 failed: {k} in {x}_{y}")
            ghost[(k, x, y)] = r["energy_Ha"]

    # tessellation check: pair interaction energies with explicit cavities throughout
    pairx = {}
    for x, y in PAIRS:
        pairx[(x, y)] = sp(f"pcmx_pair_{x}_{y}", [block(x), block(y)], pcmsolver_block(EPS, spheres_for([x, y])[0]))

    res = {"scheme": "E_int,CP(PCM) = E_int(PCM, archived) + delta_A + delta_B; delta_k = E_k(own basis) - "
                     "E_k(pair basis), both in the explicit cavity of monomer k",
           "gates": {"G1_archived_points": g1, "G2_sphere_sets": g2, "G3_identical_tessellation": g3},
           "pairs": {}}
    for x, y in PAIRS:
        key = f"{x}_{y}"
        e_ab_g, e_ab_p = arch[f"gas_pair_{key}"], arch[f"pcm_pair_{key}"]
        gas_raw = (e_ab_g - e_gas_own[x] - e_gas_own[y]) * HARTREE_TO_KCAL
        gas_cp = (e_ab_g - arch[f"gas_mon_dim_{x}_in_{key}"] - arch[f"gas_mon_dim_{y}_in_{key}"]) * HARTREE_TO_KCAL
        pcm_raw = (e_ab_p - arch[f"pcm_mon_{x}"] - arch[f"pcm_mon_{y}"]) * HARTREE_TO_KCAL
        dx = (own[x]["energy_Ha"] - ghost[(x, x, y)]) * HARTREE_TO_KCAL
        dy = (own[y]["energy_Ha"] - ghost[(y, x, y)]) * HARTREE_TO_KCAL
        pcmx_raw = (pairx[(x, y)]["energy_Ha"] - own[x]["energy_Ha"] - own[y]["energy_Ha"]) * HARTREE_TO_KCAL
        res["pairs"][key] = {
            "gas_raw_kcal": round(gas_raw, 4), "gas_cp_kcal": round(gas_cp, 4), "gas_bsse_kcal": round(gas_cp - gas_raw, 4),
            "pcm_raw_kcal": round(pcm_raw, 4), "pcm_delta_A_kcal": round(dx, 4), "pcm_delta_B_kcal": round(dy, 4),
            "pcm_bsse_kcal": round(dx + dy, 4), "pcm_cp_kcal": round(pcm_raw + dx + dy, 4),
            "pcmx_raw_kcal": round(pcmx_raw, 4), "pcmx_cp_kcal": round(pcmx_raw + dx + dy, 4),
            "tessellation_effect_kcal": round(pcmx_raw - pcm_raw, 4),
        }
    pc, cn = res["pairs"]["picrate_cation"], res["pairs"]["cation_neutral"]
    res["ordering"] = {
        "note": "gap = E(BzH+...Bz) - E(Pic-...BzH+); negative = BzH+...Bz more strongly bound",
        "pcm_raw_gap_kcal": round(cn["pcm_raw_kcal"] - pc["pcm_raw_kcal"], 4),
        "pcm_cp_gap_kcal": round(cn["pcm_cp_kcal"] - pc["pcm_cp_kcal"], 4),
        "pcmx_raw_gap_kcal": round(cn["pcmx_raw_kcal"] - pc["pcmx_raw_kcal"], 4),
        "pcmx_cp_gap_kcal": round(cn["pcmx_cp_kcal"] - pc["pcmx_cp_kcal"], 4),
        "gas_cp_gap_kcal": round(cn["gas_cp_kcal"] - pc["gas_cp_kcal"], 4),
    }
    res["monomer_frame_effect_Ha"] = {k: own[k]["energy_Ha"] - arch[f"pcm_mon_{k}"] for k in IDX}
    (a.out / "acp2_pcm_counterpoise.json").write_text(json.dumps(res, indent=1))
    (a.out / "DONE_ACP2").write_text("ok\n")
    print("[A-CP2] DONE " + json.dumps(res["ordering"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
