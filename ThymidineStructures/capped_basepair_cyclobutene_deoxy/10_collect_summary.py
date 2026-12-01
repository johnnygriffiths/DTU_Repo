#!/usr/bin/env python3
"""Collect every result for the capped A-T base pairs (thymidine control and cyclobutene-deoxy analogue), at both
optimised geometries (B3LYP-D3BJ and MP2), into one place, with analogue - control differences.

Usage (from capped_basepair_cyclobutene_deoxy/):
    python3 10_collect_summary.py          # writes ThymidineStructures/summary/summary.md and summary.csv

Run steps 4 and 7 in each optfreq folder first; this script reads what they produced:
    <geom>/*results.csv, <geom>/bp_results.xyz         from 4_extract_optfreq.py
    <geom>/*_nbo_hbonds.csv                            from 7_optfreq_extract_nbo.py
    alpha1, alpha2, d(H...H)                           computed with the functions in 8_angles_dist.py, using the
                                                       glycosidic atoms given per system in SYSTEMS below
    <geom>/mp2_cp/*.log                                Gaussian MP2/6-311++G(2df,pd) counterpoise=2 single point
plus a few numbers read straight from the opt/freq log (EUMP2, E2, ZPE, lowest frequency).
From the opt/freq log it also reads the last NBO summary (occupancy, energy of LP and BD* orbitals), the NPA charges
and the point group, for the analyses of Brovarets', Yurenko & Hovorun (2015), doi 10.1080/07391102.2014.968623:
glycosidic deviation from A.T WC against their tolerance window, geometric H-bond criteria (their Table 2), NBO
parameters (their Table 7), base-pair planarity. Inserts basepair_analysis.md (hand-written discussion) after the title.

The counterpoise columns are filled in only for logs that finished normally, so rerun this script after the
MP2-geometry counterpoise jobs have finished (copy the logs into <geom>/mp2_cp/).

Counterpoise=2 log: the five sub-calculations are, in order,
    1 complex AB in the AB basis, 2 fragment 1 in the AB basis, 3 fragment 2 in the AB basis,
    4 fragment 1 in its own basis, 5 fragment 2 in its own basis.
From the SCF (HF) and EUMP2 energies of each, the CP-corrected interaction energy is
    dE_CP = E(AB) - E(A in AB basis) - E(B in AB basis)
at both HF and MP2 level; the correlation contribution is dE_corr = dE_CP(MP2) - dE_CP(HF).
"""
import csv
import glob
import importlib.util
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                       # ThymidineStructures/
H2K = 627.509474

# Glycosidic atoms (1-based) were checked from the bond graph of both optimised geometries of each system:
#   N9 = adenine N in the imidazole ring bonded to C8 and C4; N1 = pyrimidine N bonded to C2(=O) and C6.
SYSTEMS = [
    {"key": "control", "label": "Control (thymidine)", "dir": "capped_basepair_thymidine_control",
     "N9": 13, "H9": 30, "N1": 1, "H1": 6},
    {"key": "analogue", "label": "Analogue (cyclobutene-deoxy)", "dir": "capped_basepair_cyclobutene_deoxy",
     "N9": 13, "H9": 16, "N1": 17, "H1": 38},
]
GEOMS = [
    {"key": "dft", "label": "B3LYP-D3BJ geometry", "sub": "optfreq",
     "level": "opt=tight freq B3LYP-D3(BJ)/6-31G(d,p)"},
    {"key": "mp2", "label": "MP2 geometry", "sub": "MP2/optfreq", "level": "opt=tight freq MP2/6-31G(d,p)"},
]
# Brovarets', Yurenko & Hovorun (2015), doi 10.1080/07391102.2014.968623: reference ranges used in the report
BONDI_HA = {"O": 2.720, "N": 2.750}                 # sum of Bondi vdW radii H + acceptor, Å
GLY_WINDOW = {"dft": {"alpha1": (-0.7, 1.6), "alpha2": (-2.9, 2.5), "HH": (-0.122, 0.111)},
              "mp2": {"alpha1": (-0.9, 1.5), "alpha2": (-2.4, 3.2), "HH": (-0.119, 0.116)}}
CHO_RANGE = {  # Table 2 (DFT / MP2) and Table 7 (DFT) for CH···O H-bonds in the modified-base pairs
    "D...A": {"dft": (3.117, 3.888), "mp2": (3.140, 3.818)}, "H...A": {"dft": (2.281, 3.198), "mp2": (2.332, 3.081)},
    "angle": {"dft": (122.2, 139.9), "mp2": (123.9, 142.0)}, "E2": (0.09, 3.34), "occ_LP": (1.827, 1.977),
    "e_LP": (-0.687, -0.236), "occ_BD*": (0.015, 0.026), "e_BD*": (0.475, 0.512), "qD": (0.034, 0.491),
    "qH": (0.235, 0.268), "qA": (-0.668, -0.583)}
# Same quantities, same methods, for natural nucleobase pairs: Brovarets', Yurenko & Hovorun (2014; online 2013),
# doi 10.1080/07391102.2013.799439, Table 2 (DFT / MP2), Table 7 (DFT) and Table 8. Table 7 is printed sideways and
# its minus signs are lost in text extraction; signs are restored from the text and the averages (e_LP and q(O)
# negative, q(C) negative for some bonds). As printed, the q(O) average (-0.577) lies outside its min-max range.
CHO_RANGE_2013 = {
    "D...A": {"dft": (3.068, 3.830), "mp2": (3.072, 3.761)}, "H...A": {"dft": (2.186, 3.030), "mp2": (2.193, 2.943)},
    "angle": {"dft": (116.2, 177.6), "mp2": (117.3, 177.6)}, "E2": (0.25, 6.84), "occ_LP": (1.836, 1.976),
    "e_LP": (-0.804, -0.206), "occ_BD*": (0.017, 0.030), "e_BD*": (0.373, 0.526), "qD": (-0.402, 0.287),
    "qH": (0.154, 0.301), "qA": (-0.659, -0.610)}
# 2015 Table 7 prints the LP-energy maximum as ".236"; an LP orbital energy must be negative and the printed average is
# -0.435, so the minus sign was lost in extraction: -0.236 is used.
RANGE_DP = {"D...A": 3, "H...A": 3, "angle": 1, "E2": 2, "occ_LP": 3, "e_LP": 3, "occ_BD*": 3, "e_BD*": 3,
            "qD": 3, "qH": 3, "qA": 3}


def fr(key, lohi):
    nd = RANGE_DP[key]
    return f"{lohi[0]:.{nd}f} to {lohi[1]:.{nd}f}"


CHO = "A C2–H···O2 T (weak)"

# H-bonds of the Watson-Crick A-T pair, identified by element types (atom numbers differ between systems)
HBOND_NAMES = {"N-H...N": "T N3–H···N1 A", "N-H...O": "A N6–H···O4 T", "CH...A (weak)": "A C2–H···O2 T (weak)"}

# 8_angles_dist.py starts with a digit, so load it by path; only its geometry helpers are used
_spec = importlib.util.spec_from_file_location("angles", os.path.join(HERE, "optfreq", "8_angles_dist.py"))
angles = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(angles)


def fnum(s):
    return float(s.replace("D", "E"))


def one(pattern, what):
    files = sorted(glob.glob(pattern))
    if len(files) != 1:
        raise SystemExit(f"Expected one {what} matching {os.path.relpath(pattern, ROOT)}, found {len(files)}")
    return files[0]


def read_optfreq_log(folder):
    path = one(os.path.join(folder, "*.log"), "opt/freq log")
    text = open(path, errors="replace").read()
    out = {"log": os.path.relpath(path, ROOT)}
    scf = re.findall(r"SCF Done:\s+E\((\S+)\)\s+=\s+(-?\d+\.\d+)", text)
    out["scf_method"], out["E_scf"] = scf[-1][0], float(scf[-1][1])
    mp2 = re.findall(r"E2 =\s+(\S+) EUMP2 =\s+(\S+)", text)
    out["E2"], out["EUMP2"] = (fnum(mp2[-1][0]), fnum(mp2[-1][1])) if mp2 else (None, None)
    out["ZPE"] = float(re.findall(r"Zero-point correction=\s+(-?\d+\.\d+)", text)[-1])
    out["E_ZPE"] = float(re.findall(r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)", text)[-1])
    out["G"] = float(re.findall(r"Sum of electronic and thermal Free Energies=\s+(-?\d+\.\d+)", text)[-1])
    freqs = [float(x) for line in re.findall(r"Frequencies --(.*)", text) for x in line.split()]
    out["nimag"] = sum(1 for f in freqs if f < 0)
    out["lowest_freq"] = min(freqs)
    out["normal"] = text.count("Normal termination")
    return out


def read_cp_log(folder):
    logs = sorted(glob.glob(os.path.join(folder, "mp2_cp", "*.log")))
    if not logs:
        return {"status": "no log yet"}
    if len(logs) > 1:
        return {"status": f"{len(logs)} logs in mp2_cp/, expected 1"}
    text = open(logs[0], errors="replace").read()
    rel = os.path.relpath(logs[0], ROOT)
    if "Normal termination" not in text:
        return {"status": "running / not finished", "log": rel}
    hf = [float(x) for x in re.findall(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)", text)]
    emp2 = [fnum(b) for _, b in re.findall(r"E2 =\s+(\S+) EUMP2 =\s+(\S+)", text)]
    e2 = [fnum(a) for a, _ in re.findall(r"E2 =\s+(\S+) EUMP2 =\s+(\S+)", text)]
    if len(hf) != 5 or len(emp2) != 5:
        return {"status": f"unexpected number of sub-calculations (HF {len(hf)}, MP2 {len(emp2)})", "log": rel}
    out = {"status": "done", "log": rel}
    out["E_HF_AB"], out["E2_AB"], out["EUMP2_AB"] = hf[0], e2[0], emp2[0]
    out["dE_MP2_raw"] = (emp2[0] - emp2[3] - emp2[4]) * H2K
    out["dE_MP2_CP"] = (emp2[0] - emp2[1] - emp2[2]) * H2K
    out["BSSE_MP2"] = out["dE_MP2_CP"] - out["dE_MP2_raw"]
    out["dE_HF_raw"] = (hf[0] - hf[3] - hf[4]) * H2K
    out["dE_HF_CP"] = (hf[0] - hf[1] - hf[2]) * H2K
    out["dE_corr_CP"] = out["dE_MP2_CP"] - out["dE_HF_CP"]
    out["corr_frac_pct"] = 100.0 * out["dE_corr_CP"] / out["dE_MP2_CP"]
    g = re.search(r"complexation energy =\s+(-?\d+\.\d+) kcal/mole \(corrected\)", text)
    out["gaussian_dE_CP"] = float(g.group(1)) if g else None
    return out


def read_results_csv(folder):
    with open(one(os.path.join(folder, "*results.csv"), "results csv (4_extract_optfreq.py)")) as f:
        return next(csv.DictReader(f))


def read_hbonds(folder):
    with open(one(os.path.join(folder, "*_nbo_hbonds.csv"), "*_nbo_hbonds.csv (7_optfreq_extract_nbo.py)")) as f:
        rows = list(csv.DictReader(f))
    out = {}
    for r in rows:
        name = HBOND_NAMES.get(r["type"], r["type"])
        if name in out:
            raise SystemExit(f"{folder}: two H-bonds of type {r['type']}; extend HBOND_NAMES to tell them apart")
        r["atoms"] = f"{r['donor_atom']}–{r['hydrogen']}···{r['acceptor_atom']}"
        out[name] = r
    return out


NBO_RE = re.compile(r"^\s*\d+\.\s+(BD\*|BD|LP|CR|RY\*|RY|LV|3C\*|3C)\s*\(\s*(\d+)\)\s*([A-Z][a-z]?)\s*(\d+)"
                    r"(?:\s*-\s*([A-Z][a-z]?)\s*(\d+))?\s+(\d+\.\d+)\s+(-?\d+\.\d+)")


def read_nbo(folder):
    """Last NBO summary (occupancy, energy of each NBO) and last NPA charge table of the opt/freq log."""
    text = open(one(os.path.join(folder, "*.log"), "opt/freq log"), errors="replace").read()
    block = text.split("Natural Bond Orbitals (Summary):")[-1]
    orb = {}
    for line in block.splitlines():
        if "Leave Link" in line:
            break
        m = NBO_RE.match(line)
        if m:
            typ, k, e1, i1, e2, i2, occ, en = m.groups()
            lab = f"{e1}{i1}" + (f"-{e2}{i2}" if e2 else "")
            orb[(typ, int(k), lab)] = (float(occ), float(en))
    npa = text.split("Summary of Natural Population Analysis:")[-1]
    q = {}
    for line in npa.splitlines()[6:]:
        f = line.split()
        if len(f) < 3 or not f[1].isdigit():
            break
        q[f"{f[0]}{f[1]}"] = float(f[2])
    point = re.findall(r"Full point group\s+(\S+)", text)
    return {"orb": orb, "q": q, "point_group": point[-1] if point else "?"}


def nbo_hbond(nbo, h):
    """Paper's Table 7 descriptors for one H-bond row of *_nbo_hbonds.csv."""
    don, hyd, acc = h["donor_atom"], h["hydrogen"], h["acceptor_atom"]
    contrib = [c.strip() for c in h["contributions"].split(";")]
    main = max(contrib, key=lambda c: float(c.split(":")[1]))           # e.g. "LP(2):9.98"
    k = int(re.search(r"LP\((\d+)\)", main).group(1))
    lp = nbo["orb"].get(("LP", k, acc), (None, None))
    bd = nbo["orb"].get(("BD*", 1, f"{don}-{hyd}")) or nbo["orb"].get(("BD*", 1, f"{hyd}-{don}"), (None, None))
    return {"E2": float(h["E2_total_kcal"]), "main_LP": f"LP({k})", "occ_LP": lp[0], "e_LP": lp[1],
            "occ_BD*": bd[0], "e_BD*": bd[1], "qD": nbo["q"].get(don), "qH": nbo["q"].get(hyd),
            "qA": nbo["q"].get(acc)}


def ring_plane_angle(folder):
    """Angle between the best-fit planes of the two base rings (purine 9-ring atoms; pyrimidine 6-ring with N1)."""
    _, atoms = angles.read_xyz(os.path.join(folder, "bp_results.xyz"))[0]
    sym = [a[0] for a in atoms]
    xyz = [a[1] for a in atoms]
    R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}
    n = len(atoms)
    adj = {i: [j for j in range(n) if j != i and sym[i] != "H" and sym[j] != "H"
               and angles.dist(xyz[i], xyz[j]) < R[sym[i]] + R[sym[j]] + 0.45] for i in range(n)}
    rings = set()

    def dfs(path, size):
        if len(path) == size:
            if path[0] in adj[path[-1]]:
                rings.add(frozenset(path))
            return
        for nb in adj[path[-1]]:
            if nb > path[0] and nb not in path:
                dfs(path + [nb], size)
    for st in range(n):
        if sym[st] != "H":
            for size in (5, 6):
                dfs([st], size)
    # group rings into the two molecules: fused rings share atoms
    groups = []
    for r in rings:
        if sum(sym[i] == "N" for i in r) == 0:
            continue                                     # carbocycles (cyclobutene side ring is 4, ignored anyway)
        for g in groups:
            if g & r:
                g |= r
                break
        else:
            groups.append(set(r))
    def normal(idx):
        pts = [xyz[i] for i in idx]
        c = [sum(p[k] for p in pts) / len(pts) for k in range(3)]
        best = None
        for i in range(len(pts)):                       # average of cross products around the ring (robust enough)
            a = [pts[i][k] - c[k] for k in range(3)]
            b = [pts[(i + 1) % len(pts)][k] - c[k] for k in range(3)]
            cr = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
            if best is None:
                best = cr
            else:
                sgn = 1 if sum(x * y for x, y in zip(cr, best)) >= 0 else -1
                best = [best[k] + sgn * cr[k] for k in range(3)]
        L = sum(x * x for x in best) ** 0.5
        return [x / L for x in best]
    if len(groups) != 2:
        return None
    n1, n2 = normal(sorted(groups[0])), normal(sorted(groups[1]))
    import math
    cosv = abs(sum(x * y for x, y in zip(n1, n2)))
    return math.degrees(math.acos(min(1.0, cosv)))


def glycosidic(folder, s):
    _, atoms = angles.read_xyz(os.path.join(folder, "bp_results.xyz"))[0]
    for i, e in ((s["N9"], "N"), (s["H9"], "H"), (s["N1"], "N"), (s["H1"], "H")):
        if atoms[i - 1][0] != e:
            raise SystemExit(f"{folder}: atom {i} is {atoms[i - 1][0]}, expected {e}")
    p = lambda i: atoms[i - 1][1]
    return {"alpha1": 180.0 - angles.angle(p(s["H9"]), p(s["N9"]), p(s["N1"])),
            "alpha2": 180.0 - angles.angle(p(s["H1"]), p(s["N1"]), p(s["N9"])),
            "HH": angles.dist(p(s["H9"]), p(s["H1"])),
            "N9N1": angles.dist(p(s["N9"]), p(s["N1"]))}


def collect():
    data = {}
    for s in SYSTEMS:
        for g in GEOMS:
            folder = os.path.join(ROOT, s["dir"], g["sub"])
            d = {"log": read_optfreq_log(folder), "res": read_results_csv(folder), "hb": read_hbonds(folder),
                 "gly": glycosidic(folder, s), "cp": read_cp_log(folder), "folder": os.path.relpath(folder, ROOT)}
            d["gly"]["dalpha"] = d["gly"]["alpha2"] - d["gly"]["alpha1"]
            d["nbo"] = read_nbo(folder)
            d["nbo_hb"] = {name: nbo_hbond(d["nbo"], h) for name, h in d["hb"].items()}
            d["plane"] = ring_plane_angle(folder)
            data[s["key"], g["key"]] = d
    return data


def fmt(v, nd=2):
    if v is None or v == "":
        return "–"
    if isinstance(v, str):
        return v
    return f"{v:.{nd}f}"


def main():
    data = collect()
    ctl, ana = SYSTEMS[0]["key"], SYSTEMS[1]["key"]
    L = []
    w = L.append

    # column layout: for each geometry, Control | Analogue | Δ (analogue − control)
    head = "| | " + " | ".join(f"{s['label'].split(' (')[0]}, {g['label'].replace(' geometry', '')}"
                               for g in GEOMS for s in SYSTEMS + [{"label": "Δ (A − C)"}]) + " |"
    sep = "|---" * (1 + 3 * len(GEOMS)) + "|"

    def row(name, get, nd=2, diff=True):
        cells = []
        for g in GEOMS:
            vc, va = get(data[ctl, g["key"]]), get(data[ana, g["key"]])
            dv = (va - vc) if diff and isinstance(vc, (int, float)) and isinstance(va, (int, float)) else None
            cells += [fmt(vc, nd), fmt(va, nd), fmt(dv, nd) if diff else ""]
        w(f"| {name} | " + " | ".join(cells) + " |")

    w("# Capped A–T base pairs: thymidine control vs cyclobutene-deoxy analogue\n")
    w("Generated by `10_collect_summary.py`. Δ = analogue − control.  ")
    for s in SYSTEMS:
        w(f"{s['label']}: glycosidic atoms N9 = N{s['N9']} (H{s['H9']}), N1 = N{s['N1']} (H{s['H1']}).  ")
    w("")
    analysis = os.path.join(HERE, "basepair_analysis.md")          # hand-written discussion, kept across reruns
    if os.path.exists(analysis):
        w(open(analysis).read().rstrip() + "\n")
        w("---\n\n# Data\n")

    w("## 1. Optimisation and frequencies\n")
    w(head + "\n" + sep)
    row("Normal terminations (opt + freq)", lambda d: d["log"]["normal"], 0, diff=False)
    row("Imaginary frequencies", lambda d: d["log"]["nimag"], 0, diff=False)
    row("Lowest frequency (cm⁻¹)", lambda d: d["log"]["lowest_freq"], 2, diff=False)
    row("E(SCF) (Eh)", lambda d: d["log"]["E_scf"], 6, diff=False)
    row("MP2 correlation energy E2 (Eh)", lambda d: d["log"]["E2"], 6, diff=False)
    row("E(MP2) (Eh)", lambda d: d["log"]["EUMP2"], 6, diff=False)
    row("ZPE (Eh)", lambda d: d["log"]["ZPE"], 6, diff=False)
    row("G, 298.15 K (Eh)", lambda d: d["log"]["G"], 6, diff=False)
    row("Dipole moment (D)", lambda d: float(d["res"]["dipole_D"]), 2)
    row("Point group", lambda d: d["nbo"]["point_group"], diff=False)
    row("Angle between base-ring planes (°)", lambda d: d["plane"], 1)
    w("\nTotal energies of the two systems are not comparable (different molecules); E(SCF) is B3LYP for the DFT "
      "geometry and the HF reference for the MP2 geometry. Compare interaction energies (section 2) instead.\n")

    w("## 2. MP2/6-311++G(2df,pd) counterpoise single point: interaction energies (kcal/mol)\n")
    w(head + "\n" + sep)
    row("Status", lambda d: d["cp"]["status"], diff=False)
    row("ΔE MP2, uncorrected", lambda d: d["cp"].get("dE_MP2_raw"))
    row("**ΔE MP2, CP-corrected**", lambda d: d["cp"].get("dE_MP2_CP"))
    row("BSSE (MP2)", lambda d: d["cp"].get("BSSE_MP2"))
    row("ΔE HF, uncorrected", lambda d: d["cp"].get("dE_HF_raw"))
    row("ΔE HF, CP-corrected", lambda d: d["cp"].get("dE_HF_CP"))
    row("**Correlation contribution ΔE(MP2) − ΔE(HF), CP**", lambda d: d["cp"].get("dE_corr_CP"))
    row("Correlation share of ΔE(MP2, CP) (%)", lambda d: d["cp"].get("corr_frac_pct"), 1)
    row("Correlation energy E2 of complex (Eh)", lambda d: d["cp"].get("E2_AB"), 6, diff=False)
    row("Check: Gaussian's printed ΔE (corrected)", lambda d: d["cp"].get("gaussian_dE_CP"), diff=False)
    w("\nΔE = E(AB) − E(A) − E(B); negative = bound. Positive Δ(A − C) = analogue binds more weakly. Brovarets′ "
      "et al. (2015) compute ΔE_int the same way (MP2/6-311++G(2df,pd), CP-corrected, at the DFT and MP2 geometries); "
      "for their pairs with CH···O H-bonds −ΔE_int = 7.85–25.33 (DFT geom.) / 8.38–23.05 (MP2 geom.) kcal/mol "
      "for pairs involving modified bases (2015, Table 8) and 4.56–44.04 / 5.56–44.42 kcal/mol for natural "
      "nucleobase pairs (2013, Table 8).\n")

    w("## 3. Hydrogen bonds (NBO E(2) and geometry)\n")
    for name in HBOND_NAMES.values():
        w(f"**{name}**  (control: {data[ctl, 'dft']['hb'][name]['atoms']}; "
          f"analogue: {data[ana, 'dft']['hb'][name]['atoms']})\n")
        w(head + "\n" + sep)
        row("H···A (Å)", lambda d, n=name: float(d["hb"][n]["H...A_A"]), 3)
        row("D···A (Å)", lambda d, n=name: float(d["hb"][n]["D...A_A"]), 3)
        row("D–H···A (°)", lambda d, n=name: float(d["hb"][n]["D-H...A_deg"]), 1)
        row("E(2) (kcal/mol)", lambda d, n=name: float(d["hb"][n]["E2_total_kcal"]), 2)
        w("")
    w("E(2) is an orbital-interaction measure, not a bond energy; use it for relative comparison only. MP2-geometry "
      "E(2) values use the SCF (HF) density (see section 6).\n")

    w("## 4. Glycosidic geometry\n")
    w(head + "\n" + sep)
    row("α₁ at adenine N9 (°)", lambda d: d["gly"]["alpha1"])
    row("α₂ at pyrimidine N1 (°)", lambda d: d["gly"]["alpha2"])
    row("α₂ − α₁ (°)", lambda d: d["gly"]["dalpha"])
    row("H···H glycosidic protons (Å)", lambda d: d["gly"]["HH"], 3)
    row("N9···N1 (Å)", lambda d: d["gly"]["N9N1"], 3)
    w("\nα = 180° − ∠H–N···N′ (acute angle between the glycosidic N–H and the N9···N1 line).\n")
    w("**Deviation from the canonical A·T WC pair (the control), with Brovarets′ et al. (2015) tolerance.** "
      "Pairs whose deviations stay inside these windows (DFT/MP2: α₁ −0.7÷1.6 / −0.9÷1.5°, α₂ −2.9÷2.5 / −2.4÷3.2°, "
      "H −0.122÷0.111 / −0.119÷0.116 Å) were judged to \"excellently accommodate within the DNA double helix\".\n")
    w("| | " + " | ".join(f"Δ (A − C), {g['label'].replace(' geometry', '')}" for g in GEOMS) + " |")
    w("|---" * (1 + len(GEOMS)) + "|")
    for key, name, nd in (("alpha1", "Δα₁ (°)", 2), ("alpha2", "Δα₂ (°)", 2), ("HH", "ΔH (Å)", 3)):
        cells = []
        for g in GEOMS:
            dv = data[ana, g["key"]]["gly"][key] - data[ctl, g["key"]]["gly"][key]
            lo, hi = GLY_WINDOW[g["key"]][key]
            cells.append(f"{dv:+.{nd}f} ({'inside' if lo <= dv <= hi else '**outside**'} {lo}÷{hi})")
        w(f"| {name} | " + " | ".join(cells) + " |")
    w("")

    w("## 5. Geometric criteria of the H-bonds (Brovarets′ et al. 2015, Table 2)\n")
    w("ΔdH···A = Σ r_vdW(H, A) − d(H···A) (Bondi: 2.720 Å for H···O, 2.750 Å for H···N); positive = closer than the "
      "vdW contact. The paper's criteria: H···A shorter than the vdW sum, an obtuse D–H···A angle. For the C2–H···O2 "
      "bond the CH···O ranges of both Brovarets′ papers are given in brackets (DFT / MP2): 2015 = pairs involving "
      "modified bases (Table 2), 2013 = natural nucleobase pairs (Table 2).\n")
    for name in HBOND_NAMES.values():
        acc_el = data[ctl, "dft"]["hb"][name]["acceptor_atom"][0]
        w(f"**{name}**\n")
        w(head + "\n" + sep)
        rng = lambda key: (f" [2015: {fr(key, CHO_RANGE[key]['dft'])} / {fr(key, CHO_RANGE[key]['mp2'])}; "
                           f"2013: {fr(key, CHO_RANGE_2013[key]['dft'])} / {fr(key, CHO_RANGE_2013[key]['mp2'])}]"
                           ) if name == CHO else ""
        row("d(D···A) (Å)" + rng("D...A"), lambda d, n=name: float(d["hb"][n]["D...A_A"]), 3)
        row("d(H···A) (Å)" + rng("H...A"), lambda d, n=name: float(d["hb"][n]["H...A_A"]), 3)
        row("∠D–H···A (°)" + rng("angle"), lambda d, n=name: float(d["hb"][n]["D-H...A_deg"]), 1)
        row("ΔdH···A (Å)", lambda d, n=name, e=acc_el: BONDI_HA[e] - float(d["hb"][n]["H...A_A"]), 3)
        row("vdW criterion met", lambda d, n=name, e=acc_el:
            "yes" if float(d["hb"][n]["H...A_A"]) < BONDI_HA[e] else "no", diff=False)
        w("")

    w("## 6. NBO parameters of the H-bonds (Brovarets′ et al. 2015, Table 7)\n")
    w("Donor–acceptor interaction LP(A) → σ*(D–H). E(2) summed over the acceptor's lone pairs; the LP columns refer "
      "to the lone pair with the largest E(2). Charges are NPA. The paper reports these at the DFT level; the MP2-"
      "geometry columns come from `pop=nbo` in the MP2 opt/freq job, which Gaussian evaluates with the SCF (HF) "
      "density unless `density=current` is given, so they are not MP2 values. For C2–H···O2 the CH···O ranges (DFT) "
      "of both Brovarets′ papers are given in brackets: 2015 = pairs involving modified bases (Table 7), 2013 = "
      "natural nucleobase pairs (Table 7). Minus signs lost in the PDF text were restored from the papers' text and "
      "averages (2015 LP-energy maximum −0.236; 2013 LP energies, q(C) minimum and q(O)); the 2013 q(O) average "
      "(−0.577) printed in the paper lies outside its own min–max range.\n")
    labels = [("E2", "E(2) (kcal/mol)", 2), ("occ_LP", "Occupancy of LP (e)", 4), ("e_LP", "Energy of LP (a.u.)", 4),
              ("occ_BD*", "Occupancy of σ*(D–H) (e)", 4), ("e_BD*", "Energy of σ*(D–H) (a.u.)", 4),
              ("qD", "q(D) (e)", 3), ("qH", "q(H) (e)", 3), ("qA", "q(A) (e)", 3)]
    for name in HBOND_NAMES.values():
        w(f"**{name}** (main lone pair: {data[ctl, 'dft']['nbo_hb'][name]['main_LP']})\n")
        w(head + "\n" + sep)
        for key, lab, nd in labels:
            extra = (f" [2015: {fr(key, CHO_RANGE[key])}; 2013: {fr(key, CHO_RANGE_2013[key])}]"
                     ) if name == CHO else ""
            row(lab + extra, lambda d, n=name, k=key: d["nbo_hb"][n][k], nd)
        w("")

    w("## 7. Analyses of Brovarets′ et al. (2015) not reproduced\n")
    w("These need calculations that have not been run:\n")
    w("- **QTAIM** (ρ, ∇²ρ and ellipticity at the (3,−1) BCP, delocalisation index, EML H-bond energy "
      "E = −0.5·V(r), and the contribution E_CH···O/|ΔE_int|): wavefunction files (`output=wfx`) and AIMAll.")
    w("- **Koch–Popelier criteria 4–8** (Δr, Δq, ΔE, ΔM, ΔV of the H and acceptor atoms): QTAIM of the pair "
      "and of the isolated monomers.")
    w("- **Change of the C–H bond length ΔdCH and vibrational shifts** Δν(CH) (stretch) and Δγ(CH) (out-of-plane), "
      "with intensities: opt/freq of the isolated (capped) monomers at the same levels.")
    w("- **Grunenberg compliance constants**: `opt freq` with compliance-constant output (e.g. the COMPLIANCE "
      "program on the Hessian).")
    w("- **Energy decomposition analysis** (ΔV_elstat, ΔE_Pauli, ΔE_oi, ΔE_disp): ADF, B3LYP-D3/TZP.")
    w("- **Relative energies of alternative pairings** (WC, rWC, H, rH, tautomers; their Table 1): only the WC pair "
      "was computed here.\n")

    w("## 8. Sources\n")
    for s in SYSTEMS:
        for g in GEOMS:
            d = data[s["key"], g["key"]]
            w(f"- {s['label']}, {g['label']}: `{d['log']['log']}`; CP: `{d['cp'].get('log', d['cp']['status'])}`")

    md = "\n".join(L) + "\n"
    OUT = os.path.join(ROOT, "summary")
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "summary.md"), "w") as f:
        f.write(md)

    # long-format CSV: one row per (system, geometry, quantity)
    with open(os.path.join(OUT, "summary.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["system", "geometry", "quantity", "value"])
        for s in SYSTEMS:
            for g in GEOMS:
                d = data[s["key"], g["key"]]
                items = [(k, d["log"][k]) for k in ("nimag", "lowest_freq", "E_scf", "E2", "EUMP2", "ZPE", "E_ZPE", "G")]
                items.append(("dipole_D", d["res"]["dipole_D"]))
                items += [(f"cp_{k}", v) for k, v in d["cp"].items() if k != "log"]
                items += list(d["gly"].items())
                items += [("point_group", d["nbo"]["point_group"]), ("base_plane_angle_deg", d["plane"])]
                for name, v in d["nbo_hb"].items():
                    items += [(f"{name} NBO {k}", x) for k, x in v.items()]
                for name, h in d["hb"].items():
                    for k, col in (("HA_A", "H...A_A"), ("DA_A", "D...A_A"), ("angle_deg", "D-H...A_deg"),
                                   ("E2_kcal", "E2_total_kcal")):
                        items.append((f"{name} {k}", h[col]))
                for k, v in items:
                    wr.writerow([s["label"], g["label"], k, "" if v is None else v])
    print(md)
    print(f"Wrote {os.path.relpath(OUT, ROOT)}/summary.md and summary.csv in {ROOT}")


if __name__ == "__main__":
    main()
