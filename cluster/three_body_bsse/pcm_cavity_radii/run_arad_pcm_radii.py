#!/usr/bin/env python3
"""Cavity-radius sensitivity of the screened pair ordering (vertical IEF-PCM, M2-P and M1 trimers).

The vertical IEF-PCM pair energies of the two hydrogen-bonded pairs (Pic- ... BzH+ and BzH+ ... Bz) are
recomputed with three other cavities, at fixed geometry and with every other setting unchanged:

    bondi_x1.1  Bondi radii x 1.1 (explicit GePol spheres on the real atoms)
    bondi_x1.3  Bondi radii x 1.3 (explicit GePol spheres on the real atoms)
    uff_x1.2    UFF radii x 1.2 (PCMSolver RadiiSet = UFF, Scaling = True, implicit mode)

    E_int(PCM) = E(pair, pair cavity) - E(A, cavity of A) - E(B, cavity of B), monomers in their own basis.

Each variant is compared with the reference of the same cavity mode from the counterpoise check
(run_acp2_pcm_counterpoise.py, acp2_pcm_counterpoise.json): the explicit-cavity Bondi x 1.2 values
(pcmx_raw) for the two scaled Bondi sets and the archived implicit-mode Bondi x 1.2 values (pcm_raw) for
UFF.  Counterpoise corrections are not recomputed here; the ordering gap
gap = E(BzH+ ... Bz) - E(Pic- ... BzH+) is reported before counterpoise correction.

Gates:
  R1  the explicit Bondi x 1.2 cation monomer of the counterpoise check (pcmx_mon_own_cation) is re-run
      and reproduces the stored energy to 2e-6 Ha;
  R2  every explicit cavity contains exactly the requested spheres (centres and radii to 1e-8 bohr, read
      from the GePol log); for UFF the sphere radii read from the GePol log are recorded.

Settings as in the archived runs: Psi4 1.11, DF-B3LYP-D3(BJ)/6-311++G(d,p) (pure d), aug-cc-pVTZ-JKFIT,
(99,590) grid, IEF-PCM water (eps 78.3553), GePol, 0.3 A^2 tesserae, probe 1.385 A.  No geometry is
changed.  Fragment order in both trimer files: picrate 0-17, cation 18-33, neutral 34-48.

Usage: python run_arad_pcm_radii.py --xyz TRIMER.xyz --acp-dir DIR --out OUT [--variants ...] [--threads 4]
  (DIR is the output directory of run_acp2_pcm_counterpoise.py for the same model)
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
TOANG_2010 = 0.52917721092  # PCMSolver CODATA 2010 bohr radius in Angstrom
EPS = 78.3553
BONDI = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52}
IDX = {"picrate": list(range(0, 18)), "cation": list(range(18, 34)), "neutral": list(range(34, 49))}
CHG = {"picrate": -1, "cation": +1, "neutral": 0}
PAIRS = [("picrate", "cation"), ("cation", "neutral")]
VARIANTS = {"bondi_x1.1": 1.1, "bondi_x1.3": 1.3, "uff_x1.2": None}


def pcmsolver_block(eps: float, spheres: list[str] | None = None, radii_set: str = "Bondi") -> str:
    eps_dyn = min(1.776889, eps)
    if spheres is None:
        cav = f"    Scaling = True\n    RadiiSet = {radii_set}\n    Mode = Implicit\n"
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
    ap.add_argument("--acp-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--variants", nargs="+", default=list(VARIANTS), choices=list(VARIANTS))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mem-gb", type=int, default=4)
    a = ap.parse_args()

    import psi4

    syms, xyz = read_xyz(a.xyz)
    assert len(syms) == 49
    pts = a.out / "pts"
    pts.mkdir(parents=True, exist_ok=True)
    acp = json.loads((a.acp_dir / "acp2_pcm_counterpoise.json").read_text())
    acp_own_cation = json.loads((a.acp_dir / "pts" / "pcmx_mon_own_cation.json").read_text())["energy_Ha"]

    def block(k: str) -> str:
        lines = [f"{CHG[k]} 1"]
        for i in IDX[k]:
            x, y, z = xyz[i]
            lines.append(f"  {syms[i]:3s} {x:16.10f} {y:16.10f} {z:16.10f}")
        return "\n".join(lines)

    def molecule(blocks: list[str]):
        mol = psi4.geometry("\n--\n".join(blocks) + "\nunits angstrom\nsymmetry c1\nno_reorient\nno_com\n")
        mol.update_geometry()
        return mol

    def spheres_for(frags: list[str], scale: float) -> tuple[list[str], list[list[float]]]:
        psi4.core.clean()
        mol = molecule([block(k) for k in frags])
        g = mol.geometry().np
        out, ref = [], []
        j = 0
        for k in frags:
            for i in IDX[k]:
                r = BONDI[syms[i]] * scale
                out += [repr(float(g[j][0] * TOANG_2010)), repr(float(g[j][1] * TOANG_2010)),
                        repr(float(g[j][2] * TOANG_2010)), repr(r)]
                ref.append([float(g[j][0]), float(g[j][1]), float(g[j][2]), r / TOANG_2010])
                j += 1
        return out, ref

    def sp(tag: str, frags: list[str], pcm: str) -> dict:
        f = pts / f"{tag}.json"
        if f.exists():
            return json.loads(f.read_text())
        psi4.core.clean()
        psi4.core.clean_options()
        psi4.set_memory(f"{a.mem_gb} GB")
        psi4.set_num_threads(a.threads)
        outp = pts / f"{tag}.psi4.out"
        psi4.core.set_output_file(str(outp), False)
        mol = molecule([block(k) for k in frags])
        psi4.set_options({
            "basis": "6-311++g(d,p)", "puream": True, "scf_type": "df", "df_basis_scf": "aug-cc-pvtz-jkfit",
            "dft_radial_points": 99, "dft_spherical_points": 590, "s_tolerance": 1e-8,
            "e_convergence": 1e-9, "d_convergence": 1e-8, "maxiter": 150, "pcm": True, "pcm_scf_type": "total",
        })
        psi4.pcm_helper(pcm)
        t0 = time.perf_counter()
        e = float(psi4.energy("b3lyp-d3bj", molecule=mol))
        rec = {"status": "ok", "energy_Ha": e, "wall_s": round(time.perf_counter() - t0, 2)}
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
        print(f"[A-RAD] {tag}: E = {e:.9f} Ha ({rec['wall_s']} s) {rec.get('finite_elements', '')}", flush=True)
        return rec

    def fail(what: str, info: dict) -> None:
        (a.out / "FAILED_ARAD").write_text(json.dumps(info, indent=1))
        raise SystemExit(f"gate failed: {what}")

    # R1: reproduce the explicit Bondi x 1.2 cation monomer of the counterpoise check
    r1 = sp("r1_pcmx_mon_own_cation_x1.2", ["cation"], pcmsolver_block(EPS, spheres_for(["cation"], 1.2)[0]))
    gates = {"R1": {"new": r1["energy_Ha"], "acp": acp_own_cation, "diff_Ha": r1["energy_Ha"] - acp_own_cation},
             "R2": {}}
    if abs(gates["R1"]["diff_Ha"]) > 2e-6:
        fail("R1", gates)

    res = {"note": "gap = E(BzH+...Bz) - E(Pic-...BzH+), before counterpoise correction; negative = BzH+...Bz "
                   "more strongly bound",
           "gates": gates, "reference_bondi_x1.2": {
               "explicit": {"picrate_cation_kcal": acp["pairs"]["picrate_cation"]["pcmx_raw_kcal"],
                            "cation_neutral_kcal": acp["pairs"]["cation_neutral"]["pcmx_raw_kcal"],
                            "gap_kcal": acp["ordering"]["pcmx_raw_gap_kcal"]},
               "implicit": {"picrate_cation_kcal": acp["pairs"]["picrate_cation"]["pcm_raw_kcal"],
                            "cation_neutral_kcal": acp["pairs"]["cation_neutral"]["pcm_raw_kcal"],
                            "gap_kcal": acp["ordering"]["pcm_raw_gap_kcal"]},
               "cp_gap_kcal": acp["ordering"]["pcm_cp_gap_kcal"]},
           "variants": {}}
    for v in a.variants:
        scale = VARIANTS[v]
        e = {}
        for frags in (["picrate"], ["cation"], ["neutral"], ["picrate", "cation"], ["cation", "neutral"]):
            tag = f"{v}_{'_'.join(frags)}"
            if scale is None:
                r = sp(tag, frags, pcmsolver_block(EPS, None, "UFF"))
                gates["R2"][tag] = {"radii_bohr": sorted({round(s[3], 6) for s in r["gepol_spheres_bohr"]})}
            else:
                spheres, ref = spheres_for(frags, scale)
                r = sp(tag, frags, pcmsolver_block(EPS, spheres))
                d = max(abs(u - w) for s1, s2 in zip(r["gepol_spheres_bohr"], ref) for u, w in zip(s1, s2))
                gates["R2"][tag] = {"max_abs_bohr": d, "spheres": len(r["gepol_spheres_bohr"])}
                if len(r["gepol_spheres_bohr"]) != len(ref) or d > 1e-8:
                    fail(f"R2 {tag}", gates)
            e["_".join(frags)] = r["energy_Ha"]
        pc = (e["picrate_cation"] - e["picrate"] - e["cation"]) * HARTREE_TO_KCAL
        cn = (e["cation_neutral"] - e["cation"] - e["neutral"]) * HARTREE_TO_KCAL
        ref = res["reference_bondi_x1.2"]["implicit" if scale is None else "explicit"]
        res["variants"][v] = {
            "mode": "implicit" if scale is None else "explicit",
            "picrate_cation_kcal": round(pc, 4), "cation_neutral_kcal": round(cn, 4),
            "gap_kcal": round(cn - pc, 4),
            "change_vs_bondi_x1.2_kcal": {"picrate_cation": round(pc - ref["picrate_cation_kcal"], 4),
                                          "cation_neutral": round(cn - ref["cation_neutral_kcal"], 4),
                                          "gap": round(cn - pc - ref["gap_kcal"], 4)},
        }
        (a.out / "arad_pcm_radii.json").write_text(json.dumps(res, indent=1))
        print(f"[A-RAD] {v}: " + json.dumps(res["variants"][v]), flush=True)
    (a.out / "DONE_ARAD").write_text("ok\n")
    print("[A-RAD] DONE", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
