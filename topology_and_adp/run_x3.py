#!/usr/bin/env python3
"""Batch X3 Multiwfn_noGUI runner for BTP (QTAIM BCPs, Hirshfeld, CM5, QTAIM Bader, NCI).

Designed to run on x86_64 hosts with Multiwfn_noGUI installed (e.g., an x86_64 workstation at
`/data/tools/multiwfn/Multiwfn_noGUI`). Runs each analysis in an isolated scratch directory
with `RLIMIT_STACK=unlimited` (required for 853-bf BTP wavefunctions) and emits strictly
valid JSON (`allow_nan=False`).

Menu sequences empirically verified against Multiwfn 2026.12.3 (7 Dec 2026):
  - QTAIM BCPs : 2 -> 2 -> 3 -> 8 -> 7 -> -1 -> -10 -> q   (writes CPprop.txt)
  - Hirshfeld  : 7 -> 1 -> 1 -> n -> 0 -> q
  - CM5        : 7 -> 16 -> 1 -> n -> 0 -> q
  - QTAIM Bader: 17 -> 1 -> 1 -> <grid> -> 7 -> <mode> -> 1 -> -10 -> q
  - NCI / RDG  : 20 -> 1 -> 3 -> 2 -> 3 -> 0 -> 0 -> q     (writes output.txt)

Usage:
    python calcs/multiwfn/run_x3.py --selftest
    python calcs/multiwfn/run_x3.py --wfn c3_gas.molden --out c3_gas_x3.json \
        --mwfn-bin /data/tools/multiwfn/Multiwfn_noGUI --threads 4
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Sequence

import numpy as np

HARTREE_TO_KCAL = 627.5094740631
ATOMIC_Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "S": 16, "Cl": 17}

# Standard 0-based atom indices for 49-atom BTP cluster (and 67-atom C11a tetramer)
FRAGMENTS_49 = {
    "picrate": list(range(0, 18)),
    "cation": list(range(18, 34)),
    "neutral": list(range(34, 49)),
}
FRAGMENTS_67 = {
    **FRAGMENTS_49,
    "picrate_2": list(range(49, 67)),
}

TARGET_BONDS_49 = {
    "N5_H5": (32, 33),
    "H5_O7": (33, 17),
    "N4_H4A": (30, 31),
    "H4A_N6": (31, 46),
}
TARGET_BONDS_67 = {
    **TARGET_BONDS_49,
    "N7_H7": (47, 48),
    "H7_O2": (48, 61),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _unlimit_stack() -> None:
    try:
        resource.setrlimit(resource.RLIMIT_STACK, (resource.RLIM_INFINITY, resource.RLIM_INFINITY))
    except (ValueError, OSError):
        _, hard = resource.getrlimit(resource.RLIMIT_STACK)
        resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))


def run_mwfn(
    mwfn_bin: Path,
    mwfn_home: Path,
    wfn_path: Path,
    commands: Sequence[str],
    work_dir: Path,
    threads: int,
    timeout: int = 3600,
) -> tuple[int, str, float]:
    env = dict(
        os.environ,
        Multiwfnpath=str(mwfn_home),
        OMP_STACKSIZE="200M",
        KMP_STACKSIZE="200M",
    )
    cmd_str = "\n".join(commands) + "\n"
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(mwfn_bin), str(wfn_path.resolve()), "-nt", str(threads), "-silent"],
        input=cmd_str,
        text=True,
        capture_output=True,
        cwd=work_dir,
        env=env,
        timeout=timeout,
        preexec_fn=_unlimit_stack,
    )
    wall_s = time.perf_counter() - t0
    return proc.returncode, (proc.stdout or "") + "\n" + (proc.stderr or ""), wall_s


# --------------------------------------------------------------------------- Parsers
def parse_cpprop_txt(txt: str, target_bonds: dict[str, tuple[int, int]]) -> dict[str, Any]:
    """Parse Multiwfn CPprop.txt and extract (3,-1) BCP properties for target atom pairs."""
    blocks = re.split(r"-{8,}\s+CP\s+(\d+),\s+Type\s+\(([^)]+)\)\s+-{8,}", txt)
    all_bcps: dict[tuple[int, int], dict[str, Any]] = {}

    # blocks = [preamble, cp_id, cp_type, body, cp_id, cp_type, body, ...]
    for i in range(1, len(blocks) - 2, 3):
        cp_id = int(blocks[i])
        cp_type = blocks[i + 1].strip()
        body = blocks[i + 2]
        if cp_type != "3,-1":
            continue
        m_conn = re.search(r"Connected atoms:\s*(\d+)\([^)]*\)\s*--\s*(\d+)\([^)]*\)", body)
        if not m_conn:
            continue
        a1 = int(m_conn.group(1)) - 1
        a2 = int(m_conn.group(2)) - 1
        pair = (min(a1, a2), max(a1, a2))

        def _grab(pattern: str) -> float | None:
            m = re.search(pattern, body)
            return float(m.group(1)) if m else None

        rho = _grab(r"Density of all electrons:\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        G = _grab(r"Lagrangian kinetic energy G\(r\):\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        V = _grab(r"Potential energy density V\(r\):\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        H = _grab(r"Energy density E\(r\) or H\(r\):\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        lap = _grab(r"Laplacian of electron density:\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        ellip = _grab(r"Ellipticity of electron density:\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        elf = _grab(r"Electron localization function \(ELF\):\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")
        sl2r = _grab(r"Sign\(lambda2\)\*rho:\s*([+-]?\d+\.\d+(?:[Ee][+-]?\d+)?)")

        m_pos = re.search(
            r"Position \(Angstrom\):\s*([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)", body
        )
        pos_A = [float(m_pos.group(k)) for k in (1, 2, 3)] if m_pos else None

        neg_G_over_V = (-G / V) if (G is not None and V is not None and abs(V) > 1e-12) else None
        e_hb_espinosa = (0.5 * V * HARTREE_TO_KCAL) if V is not None else None

        all_bcps[pair] = {
            "cp_index": cp_id,
            "atoms_0based": [a1, a2],
            "pos_A": pos_A,
            "rho_au": rho,
            "laplacian_au": lap,
            "G_au": G,
            "V_au": V,
            "H_au": H,
            "neg_G_over_V": round(neg_G_over_V, 5) if neg_G_over_V is not None else None,
            "E_HB_Espinosa_kcal": round(e_hb_espinosa, 3) if e_hb_espinosa is not None else None,
            "ellipticity": ellip,
            "ELF": elf,
            "sign_l2_rho_au": sl2r,
        }

    selected = {}
    for name, (u, v) in target_bonds.items():
        key = (min(u, v), max(u, v))
        selected[name] = all_bcps.get(key)
    return {"n_total_bcps": len(all_bcps), "selected": selected}


def parse_final_atomic_charges(txt: str) -> list[dict[str, Any]]:
    """Parse Multiwfn 'Final atomic charges:' table (Hirshfeld / CM5)."""
    m = re.search(r"Final atomic charges:\s*\n(.*?)(?:\n\s*\n|\n\s*Calculation took|\Z)", txt, re.S)
    if not m:
        raise ValueError("Could not locate 'Final atomic charges:' block in Multiwfn output")
    rows = []
    for ln in m.group(1).splitlines():
        g = re.match(r"\s*Atom\s+(\d+)\(\s*([A-Za-z]+)\s*\):\s*([+-]?\d+\.\d+)", ln)
        if g:
            rows.append({"atom_0based": int(g.group(1)) - 1, "el": g.group(2), "q": float(g.group(3))})
    if not rows:
        raise ValueError("Parsed 0 atomic charges from Multiwfn output")
    return rows


def parse_bader_charges(txt: str) -> dict[str, Any]:
    """Parse Multiwfn normalized QTAIM Bader atomic charges and volumes."""
    m_sum = re.search(r"Sum of above integrals:\s*([+-]?\d+\.\d+)", txt)
    m_norm = re.search(r"Normalization factor of the integral of electron density is\s*([+-]?\d+\.\d+)", txt)
    m_blk = re.search(
        r"The atomic charges after normalization and atomic volumes:\s*\n(.*?)(?:\n\s*\n|\n\s*Sum of|\n\s*====|\Z)",
        txt,
        re.S,
    )
    if not m_blk:
        raise ValueError("Could not locate 'The atomic charges after normalization and atomic volumes:' block")
    rows = []
    for ln in m_blk.group(1).splitlines():
        g = re.match(
            r"\s*(\d+)\s*\(\s*([A-Za-z]+)\s*\)\s+Charge:\s*([+-]?\d+\.\d+)\s+Volume:\s*([+-]?\d+\.\d+)",
            ln,
        )
        if g:
            rows.append(
                {
                    "atom_0based": int(g.group(1)) - 1,
                    "el": g.group(2),
                    "q": float(g.group(3)),
                    "vol_rho001_bohr3": float(g.group(4)),
                }
            )
    if not rows:
        raise ValueError("Parsed 0 Bader atomic charges from Multiwfn output")
    sum_int = float(m_sum.group(1)) if m_sum else None
    total_z = sum(ATOMIC_Z[r["el"]] for r in rows)
    m_qnet = re.search(r"Net charge:\s*([+-]?\d+\.\d+)", txt)
    net_charge = round(float(m_qnet.group(1))) if m_qnet else round(sum(r["q"] for r in rows))
    expected_e = total_z - net_charge
    return {
        "n_atoms": len(rows),
        "net_charge": int(net_charge),
        "expected_electrons": int(expected_e),
        "sum_electrons": sum_int,
        "normalization_factor": float(m_norm.group(1)) if m_norm else None,
        "electron_count_error": round(sum_int - expected_e, 5) if sum_int is not None else None,
        "atoms": rows,
    }


def sum_fragment_charges(atom_rows: Sequence[dict[str, Any]], frags: dict[str, list[int]]) -> dict[str, float]:
    by_idx = {r["atom_0based"]: float(r["q"]) for r in atom_rows}
    out = {fname: round(sum(by_idx[i] for i in idxs if i in by_idx), 5) for fname, idxs in frags.items()}
    out["total"] = round(sum(by_idx.values()), 5)
    return out


def parse_nci_scatter(scatter_path: Path, bcp_selected: dict[str, Any] | None = None) -> dict[str, Any]:
    """Summarize attractive H-bond RDG spikes from Multiwfn NCI output.txt (x y z sign(l2)*rho RDG)."""
    dat = np.loadtxt(scatter_path, usecols=(0, 1, 2, 3, 4))
    coords_A = dat[:, :3]
    x = dat[:, 3]  # sign(lambda2)*rho
    y = dat[:, 4]  # RDG

    # Global binned attractive H-bond spikes (matches dft/mwfn.py binning)
    bins = np.arange(-0.20, 0.0501, 0.001)
    idx = np.digitize(x, bins)
    cand = []
    for b in range(1, len(bins)):
        sel = idx == b
        if int(sel.sum()) > 20 and float(y[sel].min()) < 0.30:
            cand.append(((bins[b - 1] + bins[b]) / 2.0, float(y[sel].min()), int(sel.sum())))
    merged = []
    for c, m, n in cand:
        if merged and abs(c - merged[-1][3]) < 0.0015:
            best = min([merged[-1][:3], (c, m, n)], key=lambda r: r[1])
            merged[-1] = (*best, c)
        else:
            merged.append((c, m, n, c))
    spikes = [
        {
            "sign_l2_rho_au": round(r[0], 4),
            "min_RDG": round(r[1], 4),
            "n_points": int(r[2]),
            "type": "attractive_hbond" if r[0] < -0.015 else ("vdw" if r[0] < 0.01 else "steric"),
        }
        for r in merged
    ]

    # Local spike near each H-bond BCP position (unambiguous bond assignment!)
    local_hbonds: dict[str, Any] = {}
    if bcp_selected:
        for bname in ("H5_O7", "H4A_N6", "H7_O2"):
            bcp = bcp_selected.get(bname)
            if bcp and bcp.get("pos_A"):
                p = np.asarray(bcp["pos_A"], dtype=np.float64)
                d = np.linalg.norm(coords_A - p, axis=1)
                mask = (d < 0.8) & (x < -0.01) & (y < 0.5)
                if int(mask.sum()) > 0:
                    k_min = int(np.argmin(y[mask]))
                    local_hbonds[bname] = {
                        "sign_l2_rho_au": round(float(x[mask][k_min]), 5),
                        "min_RDG": round(float(y[mask][k_min]), 4),
                        "n_local_pts": int(mask.sum()),
                    }
    return {
        "n_grid_points": int(len(x)),
        "attractive_spikes": [s for s in spikes if s["type"] == "attractive_hbond"],
        "all_spikes": spikes,
        "local_hbond_spikes": local_hbonds,
    }


# --------------------------------------------------------------------------- Main Runner
def analyze_wavefunction(
    wfn_path: Path,
    mwfn_bin: Path,
    mwfn_home: Path,
    threads: int,
    bader_grid: int = 2,
    bader_mode: int = 3,
    skip_bader: bool = False,
    skip_nci: bool = False,
) -> dict[str, Any]:
    wfn_path = wfn_path.resolve()
    if not wfn_path.exists():
        raise FileNotFoundError(wfn_path)

    with tempfile.TemporaryDirectory(prefix="mwfn_x3_") as td:
        work = Path(td)

        # 1. QTAIM BCPs
        rc_bcp, out_bcp, t_bcp = run_mwfn(
            mwfn_bin, mwfn_home, wfn_path, ["2", "2", "3", "8", "7", "-1", "-10", "q"], work, threads
        )
        cp_file = work / "CPprop.txt"
        if not cp_file.exists() or cp_file.stat().st_size == 0:
            raise RuntimeError(f"QTAIM BCP failed (rc={rc_bcp}); CPprop.txt missing")

        # Detect atom count (49 vs 67)
        m_nat = re.search(r"Total atoms:\s*(\d+)", out_bcp)
        nat = int(m_nat.group(1)) if m_nat else 49
        frags = FRAGMENTS_67 if nat == 67 else FRAGMENTS_49
        bonds = TARGET_BONDS_67 if nat == 67 else TARGET_BONDS_49
        m_ver = re.search(r"Multiwfn\s+--.*?Version\s+([^\n,]+)", out_bcp)
        mwfn_ver = m_ver.group(1).strip() if m_ver else "unknown"

        bcps = parse_cpprop_txt(cp_file.read_text(errors="replace"), bonds)

        # 2. Hirshfeld charges
        _, out_h, t_h = run_mwfn(mwfn_bin, mwfn_home, wfn_path, ["7", "1", "1", "n", "0", "q"], work, threads)
        hirsh_atoms = parse_final_atomic_charges(out_h)

        # 3. CM5 charges
        _, out_cm5, t_cm5 = run_mwfn(mwfn_bin, mwfn_home, wfn_path, ["7", "16", "1", "n", "0", "q"], work, threads)
        cm5_atoms = parse_final_atomic_charges(out_cm5)

        frag_charges: dict[str, Any] = {
            "hirshfeld": sum_fragment_charges(hirsh_atoms, frags),
            "cm5": sum_fragment_charges(cm5_atoms, frags),
        }
        atomic_charges: dict[str, Any] = {
            "hirshfeld": hirsh_atoms,
            "cm5": cm5_atoms,
        }
        timings = {"bcp_s": round(t_bcp, 1), "hirshfeld_s": round(t_h, 1), "cm5_s": round(t_cm5, 1)}

        # 4. QTAIM Bader charges
        bader_meta = None
        if not skip_bader:
            _, out_bad, t_bad = run_mwfn(
                mwfn_bin,
                mwfn_home,
                wfn_path,
                ["17", "1", "1", str(bader_grid), "7", str(bader_mode), "1", "-10", "q"],
                work,
                threads,
            )
            bad = parse_bader_charges(out_bad)
            frag_charges["qtaim_bader"] = sum_fragment_charges(bad["atoms"], frags)
            atomic_charges["qtaim_bader"] = bad["atoms"]
            bader_meta = {
                "grid_option": bader_grid,
                "mode_option": bader_mode,
                "sum_electrons": bad["sum_electrons"],
                "electron_count_error": bad["electron_count_error"],
            }
            timings["bader_s"] = round(t_bad, 1)

        # 5. NCI / RDG spikes
        nci_res = None
        if not skip_nci:
            for f in ("output.txt", "func1.cub", "func2.cub"):
                (work / f).unlink(missing_ok=True)
            rc_nci, _, t_nci = run_mwfn(
                mwfn_bin, mwfn_home, wfn_path, ["20", "1", "3", "2", "3", "0", "0", "q"], work, threads
            )
            scat = work / "output.txt"
            if not scat.exists() or scat.stat().st_size == 0:
                raise RuntimeError(f"NCI failed (rc={rc_nci}); output.txt missing")
            nci_res = parse_nci_scatter(scat, bcps["selected"])
            timings["nci_s"] = round(t_nci, 1)

        return {
            "status": "ok",
            "wfn_file": str(wfn_path),
            "wfn_sha256": sha256_file(wfn_path),
            "natoms": nat,
            "multiwfn_version": mwfn_ver,
            "multiwfn_sha256": sha256_file(mwfn_bin),
            "bcps": bcps,
            "fragment_charges": frag_charges,
            "bader_meta": bader_meta,
            "nci_hbond_spikes": nci_res,
            "atomic_charges": atomic_charges,
            "timings_s": timings,
        }


def run_selftest() -> bool:
    """Validate CPprop, Hirshfeld/CM5, Bader, and fragment-charge parsers on fixture strings."""
    cp_sample = """
 ----------------   CP    77,     Type (3,-1)   ----------------
 Connected atoms:    34(H )   --    18(O )
 Position (Bohr):       1.000   2.000   3.000
 Position (Angstrom):   0.529177   1.058354   1.587532
 Density of all electrons:  0.6540000000E-01
 Lagrangian kinetic energy G(r):  0.5500000000E-01
 Potential energy density V(r): -0.6840000000E-01
 Energy density E(r) or H(r): -0.1340000000E-01
 Laplacian of electron density:  0.1664000000E+00
 Electron localization function (ELF):  0.2500000000E+00
 Sign(lambda2)*rho: -0.6540000000E-01
 Ellipticity of electron density:    0.042100
"""
    bcps = parse_cpprop_txt(cp_sample, TARGET_BONDS_49)
    h5o7 = bcps["selected"]["H5_O7"]
    ok_bcp = (
        h5o7 is not None
        and abs(h5o7["rho_au"] - 0.0654) < 1e-6
        and abs(h5o7["H_au"] - (-0.0134)) < 1e-6
        and abs(h5o7["neg_G_over_V"] - (0.055 / 0.0684)) < 1e-4
        and abs(h5o7["ellipticity"] - 0.0421) < 1e-6
    )

    chg_sample = " Final atomic charges:\n" + "\n".join(
        f" Atom {i+1:4d}(C ): {(-1.0/18 if i<18 else (1.0/16 if i<34 else 0.0)):14.8f}"
        for i in range(49)
    ) + "\n Calculation took up 1 seconds\n"
    atoms = parse_final_atomic_charges(chg_sample)
    fsum = sum_fragment_charges(atoms, FRAGMENTS_49)
    ok_chg = abs(fsum["picrate"] + 1.0) < 1e-4 and abs(fsum["cation"] - 1.0) < 1e-4 and abs(fsum["total"]) < 1e-4

    bad_sample = (
        " Sum of above integrals:        7.00000000\n"
        " Normalization factor of the integral of electron density is    1.000000\n"
        " The atomic charges after normalization and atomic volumes:\n"
        "      1 (C )    Charge:   -0.120000     Volume:    70.000 Bohr^3\n"
        "      2 (H )    Charge:    0.120000     Volume:    30.000 Bohr^3\n"
    )
    bad = parse_bader_charges(bad_sample)
    ok_bad = bad["n_atoms"] == 2 and abs(bad["atoms"][0]["q"] + 0.12) < 1e-5 and abs(bad["electron_count_error"]) < 1e-5

    ok = ok_bcp and ok_chg and ok_bad
    print(f"[{'PASS' if ok_bcp else 'FAIL'}] CPprop parser: {h5o7}")
    print(f"[{'PASS' if ok_chg else 'FAIL'}] Charge parser: {fsum}")
    print(f"[{'PASS' if ok_bad else 'FAIL'}] Bader parser: err={bad['electron_count_error']}")
    print(f"run_x3 selftest: {'PASSED' if ok else 'FAILED'}")
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--wfn", type=Path, help="Input .molden or .fchk wavefunction file")
    ap.add_argument("--out", type=Path, help="Output JSON file")
    ap.add_argument("--mwfn-bin", type=Path, default=Path("/data/tools/multiwfn/Multiwfn_noGUI"))
    ap.add_argument("--mwfn-home", type=Path, default=None, help="Defaults to parent of --mwfn-bin")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--bader-grid", type=int, default=2, choices=(1, 2, 3), help="1=low, 2=medium (default), 3=high")
    ap.add_argument("--bader-mode", type=int, default=3, choices=(1, 2, 3), help="1=basic, 2=exact, 3=approx refine (default)")
    ap.add_argument("--skip-bader", action="store_true")
    ap.add_argument("--skip-nci", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return 0 if run_selftest() else 1
    if not args.wfn or not args.out:
        ap.error("Provide --wfn and --out, or --selftest")

    mwfn_home = args.mwfn_home or args.mwfn_bin.parent
    res = analyze_wavefunction(
        args.wfn,
        args.mwfn_bin,
        mwfn_home,
        args.threads,
        bader_grid=args.bader_grid,
        bader_mode=args.bader_mode,
        skip_bader=args.skip_bader,
        skip_nci=args.skip_nci,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_suffix(args.out.suffix + ".tmp")
    tmp.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    tmp.replace(args.out)
    print(f"[X3 DONE] {args.wfn.name} -> {args.out} | frags={res['fragment_charges']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
