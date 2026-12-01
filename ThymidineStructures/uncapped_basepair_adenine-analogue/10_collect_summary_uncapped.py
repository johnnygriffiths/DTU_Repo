#!/usr/bin/env python3
"""Uncapped (full-nucleoside) A-T base pairs: thymidine control vs cyclobutene-deoxy analogue, each paired with
2'-deoxyadenosine. Same analyses as capped_basepair_cyclobutene_deoxy/10_collect_summary.py (Brovarets', Yurenko &
Hovorun 2015, doi 10.1080/07391102.2014.968623), adapted to what has been computed for the uncapped pairs:

    <sys>/optfreq/                 opt=tight freq B3LYP-D3(BJ)/6-31G(d,p) pop=nbo (steps 4 and 7 already run)
    <sys>/optfreq/dft_cp/*.log     B3LYP-D3(BJ)/6-311++G(2df,pd) counterpoise=2 single point
The analysis is DFT-only by design: MP2 optimisation and MP2 counterpoise are not feasible for the full nucleoside
pairs (system size), so the MP2/ and mp2_cp/ jobs were abandoned and are not read.

The glycosidic parameters use the sugar C1' atoms in place of the capping H atoms of the capped model.
The parsers are imported from the capped collector so both summaries are computed identically.

Usage (from uncapped_basepair_adenine-analogue/):
    python3 10_collect_summary_uncapped.py   # writes ThymidineStructures/summary/summary_uncapped.md and .csv
"""
import csv
import glob
import importlib.util
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
H2K = 627.509474

_spec = importlib.util.spec_from_file_location(
    "capped", os.path.join(ROOT, "capped_basepair_cyclobutene_deoxy", "10_collect_summary.py"))
cap = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cap)
angles = cap.angles

# 1-based atom numbers, checked against the bond graph in glycosidic() below:
#   N9 = adenine imidazole N bonded to the sugar C1'; N1 = pyrimidine N bonded to C2(=O), C6 and the sugar C1'.
SYSTEMS = [
    {"key": "control", "label": "Control (thymidine)", "dir": "uncapped_basepair_thymidine",
     "N9": 13, "C9": 10, "N1": 46, "C1": 45},
    {"key": "analogue", "label": "Analogue (cyclobutene-deoxy)", "dir": "uncapped_basepair_adenine-analogue",
     "N9": 13, "C9": 10, "N1": 46, "C1": 45},
]
COLS = [s["label"].split(" (")[0] for s in SYSTEMS] + ["Δ (A − C)"]


def read_cp(folder, sub, method):
    logs = sorted(glob.glob(os.path.join(folder, sub, "*.log")))
    if not logs:
        return {"status": "no log"}
    text = open(logs[0], errors="replace").read()
    rel = os.path.relpath(logs[0], ROOT)
    if "Normal termination" not in text:
        return {"status": "not finished", "log": rel}
    scf = [float(x) for x in re.findall(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)", text)]
    out = {"status": "done", "log": rel}
    if method == "mp2":
        e = [cap.fnum(b) for _, b in re.findall(r"E2 =\s+(\S+) EUMP2 =\s+(\S+)", text)]
        out["dE_HF_CP"] = (scf[0] - scf[1] - scf[2]) * H2K
    else:
        e = scf
    if len(e) != 5:
        return {"status": f"unexpected number of sub-calculations ({len(e)})", "log": rel}
    out["dE_raw"] = (e[0] - e[3] - e[4]) * H2K
    out["dE_CP"] = (e[0] - e[1] - e[2]) * H2K
    out["BSSE"] = out["dE_CP"] - out["dE_raw"]
    # monomer deformation is not included (fragments are frozen at the pair geometry), as in the paper
    g = re.search(r"complexation energy =\s+(-?\d+\.\d+) kcal/mole \(corrected\)", text)
    out["gaussian_dE_CP"] = float(g.group(1)) if g else None
    return out


def glycosidic(folder, s):
    _, atoms = angles.read_xyz(os.path.join(folder, "bp_results.xyz"))[0]
    p = lambda i: atoms[i - 1][1]
    for n, c in ((s["N9"], s["C9"]), (s["N1"], s["C1"])):
        if atoms[n - 1][0] != "N" or atoms[c - 1][0] != "C" or not 1.40 < angles.dist(p(n), p(c)) < 1.52:
            raise SystemExit(f"{folder}: atoms {n}/{c} are not a glycosidic N–C1' bond")
    N9, C9, N1, C1 = (p(s[k]) for k in ("N9", "C9", "N1", "C1"))
    return {
        # same definition as the capped summary, with C1' in place of the capping H
        "alpha1": 180.0 - angles.angle(C9, N9, N1),
        "alpha2": 180.0 - angles.angle(C1, N1, N9),
        "CC": angles.dist(C9, C1),
        "N9N1": angles.dist(N9, N1),
        # conventional (Olson et al. 2001) λ angles: ∠N–C1'···C1'
        "lambda1": angles.angle(N9, C9, C1),
        "lambda2": angles.angle(N1, C1, C9),
        # pyramidality: angle of the N–C1' bond out of the plane of N and its two ring neighbours
        "oop9": out_of_plane(atoms, s["N9"], s["C9"]),
        "oop1": out_of_plane(atoms, s["N1"], s["C1"]),
    }


def out_of_plane(atoms, n, c):
    p = lambda i: atoms[i - 1][1]
    ring = [i for i in range(1, len(atoms) + 1) if i not in (n, c) and atoms[i - 1][0] != "H"
            and angles.dist(p(i), p(n)) < 1.6]
    a, b = (([p(i)[k] - p(n)[k] for k in range(3)]) for i in ring[:2])
    nv = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    v = [p(c)[k] - p(n)[k] for k in range(3)]
    dot = abs(sum(x * y for x, y in zip(nv, v)))
    return math.degrees(math.asin(dot / (math.sqrt(sum(x * x for x in nv)) * math.sqrt(sum(x * x for x in v)))))


def collect():
    data = {}
    for s in SYSTEMS:
        folder = os.path.join(ROOT, s["dir"], "optfreq")
        d = {"log": cap.read_optfreq_log(folder), "res": cap.read_results_csv(folder), "hb": cap.read_hbonds(folder),
             "gly": glycosidic(folder, s), "nbo": cap.read_nbo(folder),
             "cp_dft": read_cp(folder, "dft_cp", "dft")}
        d["gly"]["dalpha"] = d["gly"]["alpha2"] - d["gly"]["alpha1"]
        d["nbo_hb"] = {n: cap.nbo_hbond(d["nbo"], h) for n, h in d["hb"].items()}
        d["plane"] = cap.ring_plane_angle(folder)
        data[s["key"]] = d
    return data


def read_capped_csv():
    """Capped DFT-geometry values from summary/summary.csv (written by the capped collector)."""
    out = {"control": {}, "analogue": {}}
    with open(os.path.join(ROOT, "summary", "summary.csv")) as f:
        for r in csv.DictReader(f):
            if r["geometry"] != "B3LYP-D3BJ geometry":
                continue
            key = "control" if r["system"].startswith("Control") else "analogue"
            try:
                out[key][r["quantity"]] = float(r["value"])
            except ValueError:
                out[key][r["quantity"]] = r["value"]
    return out


def main():
    data = collect()
    capped = read_capped_csv()
    C, A = data["control"], data["analogue"]
    L = []
    w = L.append
    fmt = cap.fmt
    head = "| | " + " | ".join(COLS) + " |\n|---|---|---|---|"

    def row(name, get, nd=2, diff=True):
        vc, va = get(C), get(A)
        dv = va - vc if diff and isinstance(vc, (int, float)) and isinstance(va, (int, float)) else None
        w(f"| {name} | {fmt(vc, nd)} | {fmt(va, nd)} | {fmt(dv, nd) if diff else ''} |")

    w("# Uncapped A–T base pairs (full nucleosides): thymidine control vs cyclobutene-deoxy analogue\n")
    w("Generated by `uncapped_basepair_adenine-analogue/10_collect_summary_uncapped.py`. Δ = analogue − control. "
      "Both pyrimidine nucleosides are paired with 2′-deoxyadenosine; B3LYP-D3(BJ)/6-31G(d,p) geometry only.  ")
    for s in SYSTEMS:
        w(f"{s['label']}: glycosidic bonds N9 = N{s['N9']}–C1′ = C{s['C9']}, N1 = N{s['N1']}–C1′ = C{s['C1']}.  ")
    w("")
    analysis = os.path.join(HERE, "basepair_analysis_uncapped.md")
    if os.path.exists(analysis):
        w(open(analysis).read().rstrip() + "\n")
        w("---\n\n# Data\n")

    w("## 1. Optimisation and frequencies\n")
    w(head)
    row("Normal terminations (opt + freq)", lambda d: d["log"]["normal"], 0, diff=False)
    row("Imaginary frequencies", lambda d: d["log"]["nimag"], 0, diff=False)
    row("Lowest frequency (cm⁻¹)", lambda d: d["log"]["lowest_freq"], 2, diff=False)
    row("E(B3LYP-D3BJ) (Eh)", lambda d: d["log"]["E_scf"], 6, diff=False)
    row("ZPE (Eh)", lambda d: d["log"]["ZPE"], 6, diff=False)
    row("G, 298.15 K (Eh)", lambda d: d["log"]["G"], 6, diff=False)
    row("Dipole moment (D)", lambda d: float(d["res"]["dipole_D"]), 2)
    row("Point group", lambda d: d["nbo"]["point_group"], diff=False)
    row("Angle between base-ring planes (°)", lambda d: d["plane"], 1)
    w("")

    w("## 2. Counterpoise interaction energies at the B3LYP-D3BJ geometry (kcal/mol)\n")
    w(head)
    row("B3LYP-D3BJ/6-311++G(2df,pd): status", lambda d: d["cp_dft"]["status"], diff=False)
    row("ΔE B3LYP-D3BJ, uncorrected", lambda d: d["cp_dft"].get("dE_raw"))
    row("**ΔE B3LYP-D3BJ, CP-corrected**", lambda d: d["cp_dft"].get("dE_CP"))
    row("BSSE", lambda d: d["cp_dft"].get("BSSE"))
    row("Check: Gaussian's printed ΔE (corrected)", lambda d: d["cp_dft"].get("gaussian_dE_CP"), diff=False)
    w("\nΔE = E(AB) − E(A) − E(B) with fragments frozen at the pair geometry; negative = bound. The paper's level "
      "is MP2/6-311++G(2df,pd); MP2 is not feasible for the uncapped pairs, so B3LYP-D3BJ in the same basis is "
      "used. The capped pairs were only computed at MP2, so the two levels are compared in section 7 "
      "through the analogue − control difference.\n")

    w("## 3. Hydrogen bonds (NBO E(2) and geometry)\n")
    for name in cap.HBOND_NAMES.values():
        w(f"**{name}**  (control: {C['hb'][name]['atoms']}; analogue: {A['hb'][name]['atoms']})\n")
        w(head)
        row("H···A (Å)", lambda d, n=name: float(d["hb"][n]["H...A_A"]), 3)
        row("D···A (Å)", lambda d, n=name: float(d["hb"][n]["D...A_A"]), 3)
        row("D–H···A (°)", lambda d, n=name: float(d["hb"][n]["D-H...A_deg"]), 1)
        row("E(2) (kcal/mol)", lambda d, n=name: float(d["hb"][n]["E2_total_kcal"]), 2)
        w("")

    w("## 4. Glycosidic geometry\n")
    w(head)
    row("α₁ at adenine N9 (°)", lambda d: d["gly"]["alpha1"])
    row("α₂ at pyrimidine N1 (°)", lambda d: d["gly"]["alpha2"])
    row("α₂ − α₁ (°)", lambda d: d["gly"]["dalpha"])
    row("C1′···C1′ (Å)", lambda d: d["gly"]["CC"], 3)
    row("N9···N1 (Å)", lambda d: d["gly"]["N9N1"], 3)
    row("λ₁ = ∠N9–C1′···C1′ (°)", lambda d: d["gly"]["lambda1"])
    row("λ₂ = ∠N1–C1′···C1′ (°)", lambda d: d["gly"]["lambda2"])
    row("N9–C1′ out of the N9 plane (°)", lambda d: d["gly"]["oop9"], 1)
    row("N1–C1′ out of the N1 plane (°)", lambda d: d["gly"]["oop1"], 1)
    w("\nα = 180° − ∠C1′–N···N′ (the capped summary's definition, with C1′ in place of the capping H). λ is the "
      "conventional angle between the glycosidic bond and the C1′···C1′ line.\n")
    w("**Deviation from the control pair, with the Brovarets′ et al. (2015) DFT tolerance** (defined for the "
      "H-capped model, H···H instead of C1′···C1′, so applied here by analogy):\n")
    w("| | Δ (A − C) | Paper's DFT window |\n|---|---|---|")
    for key, name, nd in (("alpha1", "Δα₁ (°)", 2), ("alpha2", "Δα₂ (°)", 2), ("lambda1", "Δλ₁ (°)", 2),
                          ("lambda2", "Δλ₂ (°)", 2), ("CC", "ΔC1′···C1′ (Å)", 3)):
        dv = A["gly"][key] - C["gly"][key]
        wk = {"lambda1": "alpha1", "lambda2": "alpha2", "CC": "HH"}.get(key, key)
        lo, hi = cap.GLY_WINDOW["dft"][wk]
        w(f"| {name} | {dv:+.{nd}f} | {lo}÷{hi}: {'inside' if lo <= dv <= hi else '**outside**'} |")
    w("")

    w("## 5. Geometric criteria of the H-bonds (Brovarets′ et al. 2015, Table 2)\n")
    w("ΔdH···A = Σ r_vdW(H, A) − d(H···A) (Bondi: 2.720 Å H···O, 2.750 Å H···N); positive = inside the vdW contact. "
      "For C2–H···O2 the DFT CH···O ranges of both papers are in brackets.\n")
    for name in cap.HBOND_NAMES.values():
        acc = C["hb"][name]["acceptor_atom"][0]
        rng = (lambda k: f" [2015: {cap.fr(k, cap.CHO_RANGE[k]['dft'])}; "
                         f"2013: {cap.fr(k, cap.CHO_RANGE_2013[k]['dft'])}]") if name == cap.CHO else (lambda k: "")
        w(f"**{name}**\n")
        w(head)
        row("d(D···A) (Å)" + rng("D...A"), lambda d, n=name: float(d["hb"][n]["D...A_A"]), 3)
        row("d(H···A) (Å)" + rng("H...A"), lambda d, n=name: float(d["hb"][n]["H...A_A"]), 3)
        row("∠D–H···A (°)" + rng("angle"), lambda d, n=name: float(d["hb"][n]["D-H...A_deg"]), 1)
        row("ΔdH···A (Å)", lambda d, n=name, e=acc: cap.BONDI_HA[e] - float(d["hb"][n]["H...A_A"]), 3)
        row("vdW criterion met", lambda d, n=name, e=acc:
            "yes" if float(d["hb"][n]["H...A_A"]) < cap.BONDI_HA[e] else "no", diff=False)
        w("")

    w("## 6. NBO parameters of the H-bonds (Brovarets′ et al. 2015, Table 7)\n")
    w("LP(A) → σ*(D–H); E(2) summed over the acceptor's lone pairs, LP columns for the lone pair with the largest "
      "E(2); NPA charges; B3LYP-D3BJ/6-31G(d,p). For C2–H···O2 the CH···O ranges of both papers are in brackets.\n")
    labels = [("E2", "E(2) (kcal/mol)", 2), ("occ_LP", "Occupancy of LP (e)", 4), ("e_LP", "Energy of LP (a.u.)", 4),
              ("occ_BD*", "Occupancy of σ*(D–H) (e)", 4), ("e_BD*", "Energy of σ*(D–H) (a.u.)", 4),
              ("qD", "q(D) (e)", 3), ("qH", "q(H) (e)", 3), ("qA", "q(A) (e)", 3)]
    for name in cap.HBOND_NAMES.values():
        w(f"**{name}** (main lone pair: {C['nbo_hb'][name]['main_LP']})\n")
        w(head)
        for key, lab, nd in labels:
            extra = (f" [2015: {cap.fr(key, cap.CHO_RANGE[key])}; 2013: {cap.fr(key, cap.CHO_RANGE_2013[key])}]"
                     if name == cap.CHO else "")
            row(lab + extra, lambda d, n=name, k=key: d["nbo_hb"][n][k], nd)
        w("")

    w("## 7. Uncapped vs capped (B3LYP-D3BJ geometries)\n")
    w("Capped values from `summary/summary.csv` (DFT-geometry values, as in `summary.md`). The capped interaction energy is "
      "MP2/6-311++G(2df,pd) CP; the uncapped one is B3LYP-D3BJ/6-311++G(2df,pd) CP.\n")
    w("| | Control, capped | Control, uncapped | Analogue, capped | Analogue, uncapped | Δ(A − C), capped | "
      "Δ(A − C), uncapped |\n|---|---|---|---|---|---|---|")

    def crow(name, qty, get_u, nd=3):
        cc, cu = capped["control"][qty], get_u(C)
        ac, au = capped["analogue"][qty], get_u(A)
        w(f"| {name} | {fmt(cc, nd)} | {fmt(cu, nd)} | {fmt(ac, nd)} | {fmt(au, nd)} | "
          f"{fmt(ac - cc, nd)} | {fmt(au - cu, nd)} |")
    capped["control"]["mdE"] = -capped["control"]["cp_dE_MP2_CP"]
    capped["analogue"]["mdE"] = -capped["analogue"]["cp_dE_MP2_CP"]
    crow("−ΔE_int, CP (kcal/mol)", "mdE", lambda d: -d["cp_dft"]["dE_CP"], 2)
    for name, short in zip(cap.HBOND_NAMES.values(), ("N3–H···N1", "N6–H···O4", "C2–H···O2")):
        crow(f"{short} H···A (Å)", f"{name} HA_A", lambda d, n=name: float(d["hb"][n]["H...A_A"]))
        crow(f"{short} E(2) (kcal/mol)", f"{name} E2_kcal", lambda d, n=name: float(d["hb"][n]["E2_total_kcal"]), 2)
    crow("σ*(C2–H) occupancy (e)", f"{cap.CHO} NBO occ_BD*", lambda d: d["nbo_hb"][cap.CHO]["occ_BD*"], 4)
    crow("α₁ (°)", "alpha1", lambda d: d["gly"]["alpha1"], 2)
    crow("α₂ (°)", "alpha2", lambda d: d["gly"]["alpha2"], 2)
    crow("N9···N1 (Å)", "N9N1", lambda d: d["gly"]["N9N1"], 3)
    crow("Base-plane angle (°)", "base_plane_angle_deg", lambda d: d["plane"], 1)
    crow("Dipole moment (D)", "dipole_D", lambda d: float(d["res"]["dipole_D"]), 2)
    w("")

    w("## 8. Not computed for the uncapped pairs\n")
    w("- Anything at MP2 (optimised geometries, MP2/6-311++G(2df,pd) counterpoise): not feasible for the full "
      "nucleoside pairs; the MP2-level results exist only for the capped model (`summary/summary.md`).")
    w("- Everything listed in section 7 of `summary/summary.md` (QTAIM, Koch–Popelier, vibrational shifts, "
      "compliance constants, EDA, alternative pairings).\n")

    w("## 9. Sources\n")
    for s in SYSTEMS:
        d = data[s["key"]]
        w(f"- {s['label']}: `{d['log']['log']}`; DFT CP: `{d['cp_dft'].get('log', d['cp_dft']['status'])}`")

    md = "\n".join(L) + "\n"
    out = os.path.join(ROOT, "summary")
    with open(os.path.join(out, "summary_uncapped.md"), "w") as f:
        f.write(md)
    with open(os.path.join(out, "summary_uncapped.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["system", "quantity", "value"])
        for s in SYSTEMS:
            d = data[s["key"]]
            items = [(k, d["log"][k]) for k in ("nimag", "lowest_freq", "E_scf", "ZPE", "E_ZPE", "G")]
            items.append(("dipole_D", d["res"]["dipole_D"]))
            items += [(f"cp_dft_{k}", v) for k, v in d["cp_dft"].items() if k != "log"]
            items += list(d["gly"].items())
            items += [("point_group", d["nbo"]["point_group"]), ("base_plane_angle_deg", d["plane"])]
            for name, v in d["nbo_hb"].items():
                items += [(f"{name} NBO {k}", x) for k, x in v.items()]
            for name, h in d["hb"].items():
                for k, col in (("HA_A", "H...A_A"), ("DA_A", "D...A_A"), ("angle_deg", "D-H...A_deg")):
                    items.append((f"{name} {k}", h[col]))
            for k, v in items:
                wr.writerow([s["label"], k, "" if v is None else v])
    print(md)


if __name__ == "__main__":
    main()
