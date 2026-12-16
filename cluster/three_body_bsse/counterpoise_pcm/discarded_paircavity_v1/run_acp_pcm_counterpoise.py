#!/usr/bin/env python3
"""Counterpoise check of the vertical IEF-PCM pair energies (M2-P and M1 trimers).

The archived BSSE run (calcs/psi4/run_p1_crystal_analysis.py, `e1_bsse_p1_crystal`) gives
Boys-Bernardi counterpoise-corrected pair energies in vacuum, but its vertical IEF-PCM pair
energies use monomers in their own basis (no ghost atoms).  This script adds, with exactly the
same settings (Psi4 1.11, DF-B3LYP-D3(BJ)/6-311++G(d,p), aug-cc-pVTZ-JKFIT, (99,590) grid,
IEF-PCM water, GePol Bondi x1.2, 0.3 A^2 tesserae):

  gate : two archived points re-run (pcm_mon_cation, gas_mon_dim_cation_in_cation_neutral);
         they must reproduce the stored energies to 2e-6 Ha before anything else is used;
  (a)  : gas monomers in their own basis  -> uncorrected vacuum pair energies and the vacuum BSSE
         of every pair (E_int,CP - E_int,raw);
  (b)  : IEF-PCM monomers in the dimer basis (ghost atoms) -> directly counterpoise-corrected
         IEF-PCM pair energies.  The number of cavity spheres is read from the Psi4 output, so the
         cavity convention for ghost atoms is recorded.

No geometry is changed; all points are single points on geometries/m4_pbe_d3bj_trimer.xyz
(49 atoms; Model M2-P; archived points in cluster/three_body_bsse/m4_crystal_trimer_pts) or on
geometries/m1_b3lyp_d3bj_gas.xyz (Model M1; archived points in m1_b3lyp_d3bj_gas_pts). In both
files the fragment order is picrate 0-17, cation 18-33, neutral 34-48.

Usage: python run_acp_pcm_counterpoise.py --xyz m4_pbe_d3bj_trimer.xyz --pts-archive DIR --out OUT --threads 4 --mem-gb 4
"""
from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

HARTREE_TO_KCAL = 627.5094740631
IDX = {"picrate": list(range(0, 18)), "cation": list(range(18, 34)), "neutral": list(range(34, 49))}
CHG = {"picrate": -1, "cation": +1, "neutral": 0}
PAIRS = [("picrate", "cation"), ("cation", "neutral"), ("picrate", "neutral")]
EPS = 78.3553


def pcmsolver_block(eps: float, radii_set: str = "Bondi", scaling: bool = True, area: float = 0.3) -> str:
    eps_dyn = min(1.776889, eps)  # identical to calcs/psi4/stage2_suite.py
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
    Area = {area:.3f}
    Scaling = {"True" if scaling else "False"}
    RadiiSet = {radii_set}
    Mode = Implicit
}}
"""


def read_xyz(p: Path):
    lines = p.read_text().split("\n")
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        s, x, y, z = ln.split()[:4]
        syms.append(s)
        xyz.append((float(x), float(y), float(z)))
    return syms, xyz


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xyz", type=Path, required=True)
    ap.add_argument("--pts-archive", type=Path, required=True, help="archived *_pts directory of the same model")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mem-gb", type=int, default=4)
    a = ap.parse_args()

    import psi4

    syms, coords = read_xyz(a.xyz)
    assert len(syms) == 49
    pts = a.out / "pts"
    pts.mkdir(parents=True, exist_ok=True)
    arch = {p.stem: json.loads(p.read_text())["energy_Ha"] for p in a.pts_archive.glob("*.json")}

    def block(k: str, ghost: bool = False) -> str:
        lines = [f"{0 if ghost else CHG[k]} 1"]
        for i in IDX[k]:
            el = f"@{syms[i]}" if ghost else syms[i]
            x, y, z = coords[i]
            lines.append(f"  {el:3s} {x:16.10f} {y:16.10f} {z:16.10f}")
        return "\n".join(lines)

    def sp(tag: str, blocks: list[str], eps: float | None) -> dict:
        f = pts / f"{tag}.json"
        if f.exists():
            return json.loads(f.read_text())
        psi4.core.clean()
        psi4.core.clean_options()
        psi4.set_memory(f"{a.mem_gb} GB")
        psi4.set_num_threads(a.threads)
        outp = pts / f"{tag}.psi4.out"
        psi4.core.set_output_file(str(outp), False)
        mol = psi4.geometry("\n--\n".join(blocks) + "\nunits angstrom\nsymmetry c1\nno_reorient\nno_com\n")
        opts = {
            "basis": "6-311++g(d,p)", "puream": True, "scf_type": "df", "df_basis_scf": "aug-cc-pvtz-jkfit",
            "dft_radial_points": 99, "dft_spherical_points": 590, "s_tolerance": 1e-8,
            "e_convergence": 1e-9, "d_convergence": 1e-8, "maxiter": 150, "pcm": eps is not None,
        }
        if eps is not None:
            opts["pcm_scf_type"] = "total"
        psi4.set_options(opts)
        if eps is not None:
            psi4.pcm_helper(pcmsolver_block(eps))
        t0 = time.perf_counter()
        e = float(psi4.energy("b3lyp-d3bj", molecule=mol))
        rec = {"status": "ok", "energy_Ha": e, "wall_s": round(time.perf_counter() - t0, 2)}
        if eps is not None:
            txt = outp.read_text(errors="replace")
            m = re.search(r"Number of spheres\s*[=:]\s*(\d+)", txt)
            m2 = re.search(r"Number of finite elements\s*[=:]\s*(\d+)", txt)
            rec["cavity_spheres"] = int(m.group(1)) if m else None
            rec["cavity_elements"] = int(m2.group(1)) if m2 else None
        f.write_text(json.dumps(rec, indent=1))
        psi4.core.clean()
        print(f"[A-CP] {tag}: E = {e:.9f} Ha ({rec['wall_s']} s) {rec.get('cavity_spheres', '')}", flush=True)
        return rec

    # gate: reproduce two archived points
    gate = {}
    for tag, blocks, eps in [
        ("pcm_mon_cation", [block("cation")], EPS),
        ("gas_mon_dim_cation_in_cation_neutral", [block("cation"), block("neutral", True)], None),
    ]:
        r = sp("gate_" + tag, blocks, eps)
        gate[tag] = {"new": r["energy_Ha"], "archived": arch[tag], "diff_Ha": r["energy_Ha"] - arch[tag]}
        if abs(gate[tag]["diff_Ha"]) > 2e-6:
            (a.out / "FAILED").write_text(json.dumps(gate, indent=1))
            raise SystemExit(f"[A-CP] gate failed: {gate[tag]}")
    print(f"[A-CP] gate passed: {json.dumps(gate)}", flush=True)

    # (a) gas monomers in their own basis
    e_own = {k: sp(f"gas_mon_own_{k}", [block(k)], None)["energy_Ha"] for k in IDX}
    # (b) IEF-PCM monomers in the dimer basis; also the full-cavity check of spheres
    e_pcm_dim, spheres = {}, {}
    for x, y in PAIRS:
        for k, g in ((x, y), (y, x)):
            blocks = [block(k), block(g, True)] if k == x else [block(g, True), block(k)]
            r = sp(f"pcm_mon_dim_{k}_in_{x}_{y}", blocks, EPS)
            e_pcm_dim[(k, x, y)] = r["energy_Ha"]
            spheres[f"{k}_in_{x}_{y}"] = r.get("cavity_spheres")

    res = {"pairs": {}, "gate": gate, "cavity_spheres_pcm_ghost": spheres}
    for x, y in PAIRS:
        key = f"{x}_{y}"
        e_ab_g = arch[f"gas_pair_{x}_{y}"]
        raw_g = (e_ab_g - e_own[x] - e_own[y]) * HARTREE_TO_KCAL
        cp_g = (e_ab_g - arch[f"gas_mon_dim_{x}_in_{x}_{y}"] - arch[f"gas_mon_dim_{y}_in_{x}_{y}"]) * HARTREE_TO_KCAL
        e_ab_p = arch[f"pcm_pair_{x}_{y}"]
        raw_p = (e_ab_p - arch[f"pcm_mon_{x}"] - arch[f"pcm_mon_{y}"]) * HARTREE_TO_KCAL
        cp_p = (e_ab_p - e_pcm_dim[(x, x, y)] - e_pcm_dim[(y, x, y)]) * HARTREE_TO_KCAL
        res["pairs"][key] = {
            "gas_raw_kcal": round(raw_g, 4), "gas_cp_kcal": round(cp_g, 4), "gas_bsse_kcal": round(cp_g - raw_g, 4),
            "pcm_raw_kcal": round(raw_p, 4), "pcm_cp_kcal": round(cp_p, 4), "pcm_bsse_kcal": round(cp_p - raw_p, 4),
            "pcm_raw_plus_gas_bsse_kcal": round(raw_p + (cp_g - raw_g), 4),
        }
    pc, cn = res["pairs"]["picrate_cation"], res["pairs"]["cation_neutral"]
    res["ordering"] = {
        "pcm_raw_gap_kcal (cat-neu minus pic-cat)": round(cn["pcm_raw_kcal"] - pc["pcm_raw_kcal"], 4),
        "pcm_cp_gap_kcal": round(cn["pcm_cp_kcal"] - pc["pcm_cp_kcal"], 4),
        "pcm_raw_plus_gas_bsse_gap_kcal": round(cn["pcm_raw_plus_gas_bsse_kcal"] - pc["pcm_raw_plus_gas_bsse_kcal"], 4),
        "note": "negative gap = BzH+...Bz more strongly bound than Pic-...BzH+",
    }
    (a.out / "acp_pcm_counterpoise.json").write_text(json.dumps(res, indent=1))
    (a.out / "DONE").write_text("ok\n")
    print("[A-CP] DONE " + json.dumps(res["ordering"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
