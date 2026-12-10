#!/usr/bin/env python3
"""P1 acceptance test for a relaxed BTP crystal structure (plan section 4.3 row 12, section 4.5).

    tools/paper-env/bin/python calcs/periodic/check_geometry.py <structure> [--json out.json] [--strict]
    tools/paper-env/bin/python calcs/periodic/check_geometry.py               # X-ray and start geometry only
    tools/paper-env/bin/python calcs/periodic/check_geometry.py --selftest

<structure> is one of
  * a pw.x output (relax or vc-relax: the final coordinates, or the last step if it has not converged) or input;
  * an XYZ file (the last frame is used, e.g. CP2K's BTP-P2B-pos-1.xyz) with the cell taken from --cell-from
    (a CP2K input or .restart file) or, by default, from the atom map (fixed-cell runs).
98 atoms are read with inputs/structure/btp_cell_atoms.json, 392 atoms with inputs/structure/btp_2x2x1_atoms.json.

How the atoms are found. Each atom's CIF label, symmetry operation and molecule come from the atom map (pw.x and CP2K
keep the input order; if the element sequence differs, the atoms are matched to the start geometry by position, per
element). Each hydrogen bond is defined once, on the X-ray structure: for the donor of the asymmetric unit the
acceptor image (operation and lattice translation) with the shortest D...A and a D-H...A angle above 110 degrees.
In the relaxed structure every donor instance (2 in the cell, 8 in the 2x2x1 supercell) gets its acceptor at the
same fractional offset, rotated by the donor's own operation; the atom found there must carry the acceptor label and
the expected operation, or the check reports an identification failure. N-H lengths use the H of the donor's own
molecule, so a transferred proton shows up as a long N-H rather than being silently re-assigned.

Reported (P1 acceptance, plan 4.3): N5...O7, N4...N6 and N7...O2 against the X-ray values (criterion +-0.05 A); the
BzH+/Bz interplanar angle (least-squares planes of the nine ring atoms of each, the paper's definition) against 6.0
degrees (criterion +-5 degrees); the ring C-N lengths and C-N-C angles of both rings against the X-ray; N5-H5, N4-H4A
and dNH = d(N5-H5) - d(N4-H4A). The exit status is 0 unless --strict is given and a criterion fails.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

import re as _re

BOHR_A = 0.529177210903
_IMAGES = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
_ATPOS = _re.compile(r"^ATOMIC_POSITIONS\s*[({]?\s*(\w+)?\s*[)}]?", _re.I)
_CELLP = _re.compile(r"^CELL_PARAMETERS\s*[({]?\s*(\w+)?\s*(?:=\s*([-\d.Ee+]+))?\s*[)}]?", _re.I)


def _min_image(v, L):
    v = np.asarray(v, float)
    f = v @ np.linalg.inv(L)
    f = f - np.round(f)
    cand = (f[..., None, :] + _IMAGES) @ L
    d = np.linalg.norm(cand, axis=-1)
    idx = np.argmin(d, axis=-1)
    return np.take_along_axis(cand, idx[..., None, None], axis=-2)[..., 0, :]


def _read_block(lines, i, n):
    syms, xyz = [], []
    for ln in lines[i + 1 : i + 1 + n]:
        p = ln.split()
        syms.append(_re.sub(r"\d+$", "", p[0]))
        xyz.append([float(x) for x in p[1:4]])
    return syms, np.array(xyz)


def _read_qe(path, nat=None):
    lines = Path(path).read_text(errors="replace").splitlines()
    alat = None
    header_cell = None
    for i, ln in enumerate(lines):
        m = _re.search(r"lattice parameter \(alat\)\s*=\s*([-\d.]+)\s*a\.u\.", ln)
        if m and alat is None:
            alat = float(m.group(1)) * BOHR_A
        if "crystal axes: (cart. coord. in units of alat)" in ln and header_cell is None:
            header_cell = (
                np.array([[float(x) for x in _re.findall(r"[-\d.]+", lines[i + k])[-3:]] for k in (1, 2, 3)]) * alat
            )
        m = _re.search(r"number of atoms/cell\s*=\s*(\d+)", ln)
        if m and nat is None:
            nat = int(m.group(1))
        m = _re.search(r"\bnat\s*=\s*(\d+)", ln, _re.I)
        if m and nat is None:
            nat = int(m.group(1))
    if nat is None:
        raise ValueError(f"{path}: cannot find the number of atoms")
    final = any("Begin final coordinates" in ln for ln in lines)
    start = max((i for i, ln in enumerate(lines) if "Begin final coordinates" in ln), default=0)
    cells, posb = [], []
    for i in range(len(lines)):
        s = lines[i].strip()
        if _CELLP.match(s):
            m = _CELLP.match(s)
            unit = (m.group(1) or "alat").lower()
            v = np.array([[float(x) for x in lines[i + k].split()[:3]] for k in (1, 2, 3)])
            if unit == "angstrom":
                cells.append((i, v))
            elif unit == "bohr":
                cells.append((i, v * BOHR_A))
            else:
                a = float(m.group(2)) * BOHR_A if m.group(2) else alat
                cells.append((i, v * a))
        elif _ATPOS.match(s):
            unit = (_ATPOS.match(s).group(1) or "alat").lower()
            posb.append((i, unit) + _read_block(lines, i, nat))
    if not posb:
        raise ValueError(f"{path}: no ATOMIC_POSITIONS block")
    if final:
        posb = [p for p in posb if p[0] > start] or posb
    i_pos, unit, syms, xyz = posb[-1]
    cprev = [c for c in cells if c[0] < i_pos]
    L = cprev[-1][1] if cprev else header_cell
    if L is None:
        raise ValueError(f"{path}: no cell found")
    if unit == "crystal":
        frac = xyz
    elif unit == "angstrom":
        frac = xyz @ np.linalg.inv(L)
    elif unit == "bohr":
        frac = (xyz * BOHR_A) @ np.linalg.inv(L)
    else:
        frac = (xyz * alat) @ np.linalg.inv(L)
    nsteps = sum(1 for ln in lines if ln.lstrip().startswith("!    total energy"))
    return dict(L=L, syms=syms, frac=frac, final=final, nsteps=nsteps, source=str(path), unit=unit)


class _StandaloneMP:
    min_image = staticmethod(_min_image)
    read_qe = staticmethod(_read_qe)


mp = _StandaloneMP()

MAPS = {98: HERE / "btp_cell_atoms.json"}
CONTACTS = (  # name, donor, H, acceptor, value quoted in the plan (None: taken from the CIF), in acceptance test
    ("N5...O7", "N5", "H5", "O7", 2.632, True),
    ("N4...N6", "N4", "H4A", "N6", 2.795, True),
    ("N7...O2", "N7", "H7", "O2", None, True),
    ("N7...O1", "N7", "H7", "O1", None, False),
)
CATION, NEUTRAL = "benzimidazolium", "benzimidazole"
PLANE9 = {CATION: ("C7", "C8", "C9", "C10", "C11", "C12", "C13", "N4", "N5"),
          NEUTRAL: ("C14", "C15", "C16", "C17", "C18", "C19", "C20", "N6", "N7")}
PLANE5 = {CATION: ("C7", "C12", "N4", "C13", "N5"), NEUTRAL: ("C14", "C19", "N6", "C20", "N7")}
RING_CN = {CATION: (("C13", "N4"), ("C13", "N5"), ("C12", "N4"), ("C7", "N5")),
           NEUTRAL: (("C20", "N6"), ("C20", "N7"), ("C14", "N6"), ("C19", "N7"))}
RING_CNC = {CATION: (("C13", "N4", "C12"), ("C13", "N5", "C7")), NEUTRAL: (("C20", "N6", "C14"), ("C20", "N7", "C19"))}
ANGLE_TARGET, ANGLE_TOL, DA_TOL = 6.0, 5.0, 0.05
CN_NOTE, CNC_NOTE = 0.02, 1.5            # deviations worth a note (not formal criteria)
PUBLISHED_DNH = {"gas (PySCF B3LYP)": 0.0187, "IEF-PCM water (PySCF B3LYP)": -0.0218}


# --------------------------------------------------------------------------------------------- atom map and ops
def load_map(nat, path=None):
    p = Path(path) if path else MAPS.get(nat)
    if p is None or not p.exists():
        raise SystemExit(f"no atom map for {nat} atoms (run make_periodic.py first)")
    m = json.loads(p.read_text())
    m["path"] = str(p)
    return m


def op_matrices():
    # Space group P-1 (No. 2): identity (op 1) and inversion (op 2)
    return {1: np.eye(3), 2: -np.eye(3)}


def _find(amap, label, mol):
    for a in amap["atoms"]:
        if a["label"] == label and a["mol"] == mol:
            return a["i"]
    raise KeyError(f"{label} not found in molecule {mol}")


# ------------------------------------------------------------------------------------------- reference contacts
def define_contacts():
    """Acceptor image of each contact, found on the X-ray cell (riding H): fractional offset d0 and operation."""
    amap = load_map(98)
    L = np.array(amap["cell_angstrom"])
    fx = np.array([a["frac_xray"] for a in amap["atoms"]])
    lab = [a["label"] for a in amap["atoms"]]
    ops = [a["op"] for a in amap["atoms"]]
    mols = [a["mol"] for a in amap["atoms"]]
    trans = np.array([[i, j, k] for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)], float)
    defs = []
    for name, D, H, A, quoted, crit in CONTACTS:
        iD = next(a["i"] for a in amap["atoms"] if a["label"] == D and a["op"] == 1)
        iH = _find(amap, H, mols[iD])
        best = None
        for j in (a["i"] for a in amap["atoms"] if a["label"] == A):
            for n in trans:
                f = fx[j] + n
                dDA = np.linalg.norm((f - fx[iD]) @ L)
                vh1, vh2 = (fx[iD] - fx[iH]) @ L, (f - fx[iH]) @ L
                ang = np.degrees(np.arccos(vh1 @ vh2 / np.linalg.norm(vh1) / np.linalg.norm(vh2)))
                if ang > 110 and (best is None or dDA < best[0]):
                    best = (dDA, j, n, f - fx[iD], ang)
        dDA, j, n, d0, ang = best
        defs.append(dict(name=name, D=D, H=H, A=A, quoted=quoted, criterion=crit, d0=d0.tolist(), acc_op=ops[j],
                         acc_translation=[int(x) for x in n], xray_DA=round(float(dDA), 4)))
    return defs


def reference():
    defs = define_contacts()
    amap = load_map(98)
    L = np.array(amap["cell_angstrom"])
    xray = analyse_structure(L, np.array([a["frac_xray"] for a in amap["atoms"]]), amap, dict(contacts=defs))
    for d in defs:
        if d["quoted"] is not None and abs(d["xray_DA"] - d["quoted"]) > 0.0015:
            raise SystemExit(f"{d['name']}: CIF gives {d['xray_DA']} A, the plan quotes {d['quoted']} A")
    return dict(contacts=defs, xray=xray)


# ------------------------------------------------------------------------------------------------------ analysis
def _unwrap(cart, idx, L):
    r0 = cart[idx[0]]
    return np.array([r0 + mp.min_image(cart[i] - r0, L) for i in idx])


def _normal(X):
    return np.linalg.svd(X - X.mean(axis=0))[2][2]


def _plane_angle(X1, X2):
    return float(np.degrees(np.arccos(min(1.0, abs(_normal(X1) @ _normal(X2))))))


def _stats(vals):
    v = np.array(vals, float)
    return dict(mean=float(v.mean()), min=float(v.min()), max=float(v.max()), n=len(v))


def analyse_structure(Lt, frac, amap, ref):
    """All acceptance quantities for one structure. Lt: lattice of the structure (rows, A); frac: (N, 3)."""
    Lt = np.asarray(Lt, float)
    cart = np.asarray(frac, float) @ Lt
    reps = np.array(amap.get("reps", [1, 1, 1]), float)
    Lu = Lt / reps[:, None]
    atoms = amap["atoms"]
    lab = [a["label"] for a in atoms]
    ops = [a["op"] for a in atoms]
    mols = [a["mol"] for a in atoms]
    Rop = op_matrices()
    out = dict(contacts={}, identification_ok=True, pairs=[])

    def dist(i, j):
        return float(np.linalg.norm(mp.min_image(cart[j] - cart[i], Lt)))

    def angle(i, j, k):
        v1, v2 = mp.min_image(cart[i] - cart[j], Lt), mp.min_image(cart[k] - cart[j], Lt)
        return float(np.degrees(np.arccos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1))))

    pair_of = {}
    for d in ref["contacts"]:
        recs = []
        cands = [a["i"] for a in atoms if a["label"] == d["A"]]
        for iD in (a["i"] for a in atoms if a["label"] == d["D"]):
            Rk = Rop[ops[iD]]
            expected = cart[iD] + (Rk @ np.array(d["d0"])) @ Lu
            dev = [np.linalg.norm(mp.min_image(cart[j] - expected, Lt)) for j in cands]
            j = cands[int(np.argmin(dev))]
            R_exp = Rk @ Rop[d["acc_op"]]
            op_exp = next(k for k, R in Rop.items() if np.allclose(R, R_exp))
            ok = bool(ops[j] == op_exp and min(dev) < 0.6)
            out["identification_ok"] &= ok
            iH = _find(amap, d["H"], mols[iD])
            recs.append(dict(donor=iD, acceptor=j, offset_from_expected_A=round(float(min(dev)), 4), op_ok=ok,
                             DA=dist(iD, j), DH=dist(iD, iH), HA=dist(iH, j), DHA=angle(iD, iH, j)))
            if d["D"] == "N4":
                pair_of[mols[iD]] = mols[j]
        out["contacts"][d["name"]] = dict(instances=recs, DA=_stats([r["DA"] for r in recs]),
                                          DH=_stats([r["DH"] for r in recs]), HA=_stats([r["HA"] for r in recs]),
                                          DHA=_stats([r["DHA"] for r in recs]))
    q = {k: [] for k in ("angle9", "angle5", "dNH", "N5H5", "N4H4A", "amidinium", "outer")}
    cn = {f"{f}:{a}-{b}": [] for f in RING_CN for a, b in RING_CN[f]}
    cnc = {f"{f}:{a}-{b}-{c}": [] for f in RING_CNC for a, b, c in RING_CNC[f]}
    for mc, mn in sorted(pair_of.items()):
        if atoms[_find(amap, "N4", mc)]["frag"] != CATION or atoms[_find(amap, "N6", mn)]["frag"] != NEUTRAL:
            out["identification_ok"] = False
            continue
        idx = {f: {lb: _find(amap, lb, m) for lb in PLANE9[f] + ("H5", "H4A") if
                   (lb not in ("H5", "H4A") or f == CATION)} for f, m in ((CATION, mc), (NEUTRAL, mn))}
        X9 = {f: _unwrap(cart, [idx[f][lb] for lb in PLANE9[f]], Lt) for f in idx}
        X5 = {f: _unwrap(cart, [idx[f][lb] for lb in PLANE5[f]], Lt) for f in idx}
        q["angle9"].append(_plane_angle(X9[CATION], X9[NEUTRAL]))
        q["angle5"].append(_plane_angle(X5[CATION], X5[NEUTRAL]))
        c = idx[CATION]
        n5h5, n4h4 = dist(c["N5"], c["H5"]), dist(c["N4"], c["H4A"])
        q["N5H5"].append(n5h5)
        q["N4H4A"].append(n4h4)
        q["dNH"].append(n5h5 - n4h4)
        q["amidinium"].append(dist(c["C13"], c["N4"]) - dist(c["C13"], c["N5"]))
        q["outer"].append(dist(c["C12"], c["N4"]) - dist(c["C7"], c["N5"]))
        for f in RING_CN:
            for a, b in RING_CN[f]:
                cn[f"{f}:{a}-{b}"].append(dist(idx[f][a], idx[f][b]))
            for a, b, cc in RING_CNC[f]:
                cnc[f"{f}:{a}-{b}-{cc}"].append(angle(idx[f][a], idx[f][b], idx[f][cc]))
        out["pairs"].append(dict(cation_mol=mc, neutral_mol=mn))
    out["scalars"] = {k: _stats(v) for k, v in q.items() if v}
    out["ring_CN"] = {k: _stats(v) for k, v in cn.items() if v}
    out["ring_CNC"] = {k: _stats(v) for k, v in cnc.items() if v}
    out["proton_transfer_suspected"] = bool(
        any(r["DH"] > 1.25 or r["HA"] < r["DH"] for c in out["contacts"].values() for r in c["instances"]))
    return out


# --------------------------------------------------------------------------------------------------- verdict/report
def verdict(res, ref):
    x = ref["xray"]
    rows = []

    def fmt(s):
        return f"{s['mean']:.4f}" + (f" [{s['min']:.4f}, {s['max']:.4f}]" if s["n"] > 1 and s["max"] - s["min"] > 5e-5
                                    else "")

    for d in ref["contacts"]:
        s, xr = res["contacts"][d["name"]]["DA"], x["contacts"][d["name"]]["DA"]["mean"]
        dev = max(abs(s["min"] - xr), abs(s["max"] - xr))
        rows.append((f"{d['name']} (A)", fmt(s), f"{xr:.4f}", f"{s['mean'] - xr:+.4f}",
                     f"+-{DA_TOL}" if d["criterion"] else "info",
                     ("PASS" if dev <= DA_TOL else "FAIL") if d["criterion"] else ""))
    a9 = res["scalars"]["angle9"]
    dev = max(abs(a9["min"] - ANGLE_TARGET), abs(a9["max"] - ANGLE_TARGET))
    rows.append(("BzH+/Bz angle, 9-atom planes (deg)", fmt(a9), f"{ANGLE_TARGET:.1f} (CIF "
                 f"{x['scalars']['angle9']['mean']:.2f})", f"{a9['mean'] - ANGLE_TARGET:+.2f}", f"+-{ANGLE_TOL}",
                 "PASS" if dev <= ANGLE_TOL else "FAIL"))
    a5 = res["scalars"]["angle5"]
    rows.append(("BzH+/Bz angle, imidazole rings (deg)", fmt(a5), f"{x['scalars']['angle5']['mean']:.2f}",
                 f"{a5['mean'] - x['scalars']['angle5']['mean']:+.2f}", "info", ""))
    for k, s in res["ring_CN"].items():
        xr = x["ring_CN"][k]["mean"]
        rows.append((f"{k.split(':')[0][:10]} {k.split(':')[1]} (A)", fmt(s), f"{xr:.4f}", f"{s['mean'] - xr:+.4f}",
                     "compare", "note" if abs(s["mean"] - xr) > CN_NOTE else ""))
    for k, s in res["ring_CNC"].items():
        xr = x["ring_CNC"][k]["mean"]
        rows.append((f"{k.split(':')[0][:10]} {k.split(':')[1]} (deg)", fmt(s), f"{xr:.2f}", f"{s['mean'] - xr:+.2f}",
                     "compare", "note" if abs(s["mean"] - xr) > CNC_NOTE else ""))
    for k, nm in (("amidinium", "d(C13-N4) - d(C13-N5) (A)"), ("outer", "d(C12-N4) - d(C7-N5) (A)")):
        s, xr = res["scalars"][k], x["scalars"][k]["mean"]
        rows.append((nm, fmt(s), f"{xr:+.4f}", f"{s['mean'] - xr:+.4f}", "compare", ""))
    for k, nm in (("N5H5", "N5-H5 (A)"), ("N4H4A", "N4-H4A (A)"), ("dNH", "dNH = d(N5-H5) - d(N4-H4A) (A)")):
        rows.append((nm, fmt(res["scalars"][k]), "riding H", "", "result", ""))
    for name, d in res["contacts"].items():
        rows.append((f"{name}: H...A (A), D-H...A (deg)", f"{d['HA']['mean']:.4f}, {d['DHA']['mean']:.1f}",
                     f"{x['contacts'][name]['HA']['mean']:.4f}, {x['contacts'][name]['DHA']['mean']:.1f}", "", "info", ""))
    crit_fail = [r[0] for r in rows if r[5] == "FAIL"]
    passed = bool(res["identification_ok"] and not crit_fail and not res["proton_transfer_suspected"])
    return rows, crit_fail, passed


def format_report(res, ref, title=""):
    rows, fails, passed = verdict(res, ref)
    w = [max(len(str(r[i])) for r in rows + [("quantity", "value", "X-ray", "delta", "criterion", "")]) for i in range(6)]
    out = [f"== {title}" if title else "==",
           f"atoms identified by label and symmetry: {'OK' if res['identification_ok'] else 'FAILED'}; "
           f"cation/neutral pairs: {len(res['pairs'])}; proton transfer suspected: {res['proton_transfer_suspected']}"]
    hdr = ("quantity", "value", "X-ray", "delta", "criterion", "")
    for r in [hdr] + rows:
        out.append("  " + "  ".join(str(v).ljust(w[i]) for i, v in enumerate(r)).rstrip())
    out.append(f"  published cluster dNH for context: " + ", ".join(f"{k} {v:+.4f} A" for k, v in PUBLISHED_DNH.items()))
    out.append(f"P1 acceptance (D...A within +-{DA_TOL} A, angle within +-{ANGLE_TOL} deg of {ANGLE_TARGET}): "
               + ("PASS" if passed else "FAIL" + (f" ({', '.join(fails)})" if fails else "")))
    return "\n".join(out)


# ------------------------------------------------------------------------------------------------------- readers
def read_xyz_last(path):
    lines = Path(path).read_text().splitlines()
    frames, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        block = lines[i + 2:i + 2 + n]
        frames.append(([b.split()[0] for b in block], np.array([[float(x) for x in b.split()[1:4]] for b in block])))
        i += 2 + n
    return frames[-1]


def read_cp2k_cell(path):
    vec = {}
    for ln in Path(path).read_text().splitlines():
        p = ln.split()
        if len(p) >= 4 and p[0].upper() in ("A", "B", "C"):
            try:
                vec[p[0].upper()] = [float(x) for x in p[-3:]]
            except ValueError:
                pass
    if len(vec) != 3:
        raise SystemExit(f"{path}: no A/B/C cell vectors found")
    return np.array([vec["A"], vec["B"], vec["C"]])


def match_by_position(syms, frac, amap, Lt):
    """Permutation that puts the structure's atoms in map order (Hungarian assignment per element)."""
    from scipy.optimize import linear_sum_assignment
    ref = np.array([a["frac_start"] for a in amap["atoms"]])
    perm = np.full(len(ref), -1)
    for el in set(syms):
        im = [a["i"] for a in amap["atoms"] if a["el"] == el]
        it = [k for k, s in enumerate(syms) if s == el]
        if len(im) != len(it):
            raise SystemExit(f"element {el}: {len(it)} atoms in the structure, {len(im)} in the map")
        C = np.linalg.norm(mp.min_image((frac[it][None, :, :] - ref[im][:, None, :]) @ Lt, Lt), axis=-1)
        r, c = linear_sum_assignment(C)
        for a, b in zip(r, c):
            perm[im[a]] = it[b]
        if C[r, c].max() > 1.0:
            print(f"warning: element {el}: largest displacement from the start geometry {C[r, c].max():.2f} A")
    return perm


def load_structure(path, fmt="auto", cell_from=None, map_path=None, match=False):
    path = Path(path)
    if fmt == "auto":
        fmt = "xyz" if path.suffix.lower() == ".xyz" else "qe"
    if fmt == "qe":
        r = mp.read_qe(path)
        syms, Lt, frac, info = r["syms"], r["L"], r["frac"], dict(final=r["final"], scf_steps=r["nsteps"])
    else:
        syms, cart = read_xyz_last(path)
        amap0 = load_map(len(syms), map_path)
        Lt = read_cp2k_cell(cell_from) if cell_from else np.array(amap0["cell_angstrom"])
        frac, info = cart @ np.linalg.inv(Lt), dict(final=None, cell="from " + (str(cell_from) if cell_from else
                                                                                   "the atom map (fixed cell)"))
    amap = load_map(len(syms), map_path)
    Lmap = np.array(amap["cell_angstrom"])
    if fmt == "qe" and np.max(np.abs(Lt - Lmap)) < 2e-4:
        Lt = Lmap                      # fixed-cell run: the printed cell only has 4-6 decimals
    if match or [a["el"] for a in amap["atoms"]] != syms:
        perm = match_by_position(syms, frac, amap, Lt)
        frac, syms = frac[perm], [syms[k] for k in perm]
        info["reordered_by_position"] = True
    info["cell_A"] = Lt.round(6).tolist()
    return Lt, frac, amap, info


# ------------------------------------------------------------------------------------------------------ selftest
def selftest(ref):
    """The checker must give the same answer however the structure is wrapped, replicated, ordered or strained."""
    amap = load_map(98)
    L = np.array(amap["cell_angstrom"])
    f0 = np.array([a["frac_start"] for a in amap["atoms"]])
    base = analyse_structure(L, f0, amap, ref)
    key = lambda r: (r["contacts"]["N5...O7"]["DA"]["mean"], r["contacts"]["N4...N6"]["DA"]["mean"],
                     r["contacts"]["N7...O2"]["DA"]["mean"], r["scalars"]["angle9"]["mean"], r["scalars"]["dNH"]["mean"])
    lines, ok = [], True

    def report(name, r, expect, tol=1e-6):
        nonlocal ok
        got = key(r)
        good = r["identification_ok"] and all(abs(g - e) < tol for g, e in zip(got, expect))
        ok &= good
        lines.append(f"  {'ok  ' if good else 'FAIL'} {name}: N5...O7 {got[0]:.4f}, N4...N6 {got[1]:.4f}, "
                     f"N7...O2 {got[2]:.4f}, angle {got[3]:.2f}, dNH {got[4]:+.4f}, pairs {len(r['pairs'])}")

    report("start geometry", base, key(base))
    report("wrapped into [0,1) (molecules cut by the cell)", analyse_structure(L, f0 % 1.0, amap, ref), key(base))
    shift = f0 + np.array([1, -2, 3])
    report("whole crystal translated by (1,-2,3)", analyse_structure(L, shift, amap, ref), key(base))
    sm = load_map(392)
    Ls = np.array(sm["cell_angstrom"])
    fs = np.array([a["frac_start"] for a in sm["atoms"]])
    report("2x2x1 supercell, 8 donor instances", analyse_structure(Ls, fs, sm, ref), key(base))
    rng = np.random.default_rng(1)
    order = rng.permutation(98)
    syms = [amap["atoms"][k]["el"] for k in order]
    perm = match_by_position(syms, (f0[order] + 0.003 * rng.standard_normal((98, 3))) % 1.0, amap, L)
    report("shuffled order, 0.003 noise, matched by position", analyse_structure(
        L, ((f0[order] + 0.0) % 1.0)[perm], amap, ref), key(base))
    # move H5 out by 0.05 A along N5->H5 in both cations: dNH must become +0.05
    f1 = f0.copy()
    for a in amap["atoms"]:
        if a["label"] == "H5":
            n5 = _find(amap, "N5", a["mol"])
            v = mp.min_image((f0[a["i"]] - f0[n5]) @ L, L)
            f1[a["i"]] = f0[a["i"]] + (0.05 * v / np.linalg.norm(v)) @ np.linalg.inv(L)
    r = analyse_structure(L, f1, amap, ref)
    exp = list(key(base))
    exp[4] = 0.05
    report("H5 moved +0.05 A along N5-H5", r, exp)
    # isotropic 3 % cell contraction (vc-relax-like): the D...A distances scale by 0.97
    r = analyse_structure(0.97 * L, f0, amap, ref)
    e = key(base)
    report("cell scaled by 0.97 (fractional coordinates kept)", r, (0.97 * e[0], 0.97 * e[1], 0.97 * e[2], e[3],
                                                                     0.97 * 1.009 - 0.97 * 1.009), tol=1e-6)
    return ok, "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", nargs="?", help="pw.x output/input or XYZ file")
    ap.add_argument("--format", choices=("auto", "qe", "xyz"), default="auto")
    ap.add_argument("--cell-from", help="CP2K input or .restart file with the cell (XYZ structures)")
    ap.add_argument("--map", help="atom map JSON (default: by atom count)")
    ap.add_argument("--match-positions", action="store_true", help="ignore the file order; match atoms by position")
    ap.add_argument("--json", help="write every number to this JSON file")
    ap.add_argument("--strict", action="store_true", help="exit 1 if the acceptance test fails")
    ap.add_argument("--selftest", action="store_true", help="run the invariance tests and exit")
    args = ap.parse_args(argv)
    ref = reference()
    defs = ", ".join(f"{d['name']} -> op {d['acc_op']} t {d['acc_translation']} ({d['xray_DA']:.4f} A)"
                     for d in ref["contacts"])
    print(f"contacts defined on the X-ray cell (acceptor relative to the asymmetric-unit donor): {defs}")
    if args.selftest:
        ok, txt = selftest(ref)
        print("selftest:\n" + txt + f"\nselftest {'PASSED' if ok else 'FAILED'}")
        return 0 if ok else 1
    if not args.structure:
        print(format_report(ref["xray"], ref, "X-ray (CIF, riding H) against itself"))
        return 0
    Lt, frac, amap, info = load_structure(args.structure, args.format, args.cell_from, args.map, args.match_positions)
    res = analyse_structure(Lt, frac, amap, ref)
    title = f"{args.structure} ({len(frac)} atoms; " + ", ".join(f"{k}={v}" for k, v in info.items() if k != "cell_A") + ")"
    print(format_report(res, ref, title))
    rows, fails, passed = verdict(res, ref)
    if args.json:
        Path(args.json).write_text(json.dumps(dict(structure=str(args.structure), info=info, result=res,
                                                   reference=ref, rows=rows, passed=passed), indent=1, default=float))
    return 1 if (args.strict and not passed) else 0


if __name__ == "__main__":
    sys.exit(main())
