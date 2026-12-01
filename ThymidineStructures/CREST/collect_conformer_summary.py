#!/usr/bin/env python3
"""Summary of the isolated-nucleoside conformational analysis (CREST -> DFT opt -> CREGEN -> opt=tight freq),
thymidine control vs cyclobutene-deoxy analogue, restricted to the analyses of Alcolea Palafox (2014),
J. Biomol. Struct. Dyn., doi 10.1080/07391102.2013.789402, section 3.2 (isolated state):

    3.2.1  conformer classes (syn / anti / high-anti), energy ranges, five most stable by E+ZPE and by G,
           global minimum, lowest anti, syn-anti energy difference, anti/syn counts in 0-2 and 0-4 kcal/mol
    3.2.2  distributions of the exocyclic torsions (chi, beta, gamma, delta, phi) over rotamer ranges
    3.2.4  ribose: N/S counts (all, four lowest, 0-2 and 2-4 kcal/mol), nu_max ranges per class
    3.2.5  intramolecular H-bonds (i) H6...O5', (ii) H5'...O4', (iii) H6...O4', (iv) O2...H1', (v) O2...H5'
    3.2.3  glycosidic bond: N1-C1', C1'-O4', C=O lengths, C6-N1-C1' / C2-N1-C1', N1-C1' deformation angle
    3.2.7  intramolecular distances O5'...O2, O5'...O4, O5'...O4'
    Concl. 3  stability criteria of the anti form (chi, beta, gamma, nu_max ranges); O2...H5' vs nu_max (3.2.5)
    Table 8 layout for the lowest anti conformers (from 6_anti_geometry_props.py)
Not reproduced: NBO charges (no pop=nbo in these jobs), base ring non-planarity from the six ring dihedrals (C6 is
sp3 in the analogue, so they are not comparable; the N1 geometry is reported instead), low-frequency vibrations, tautomerism, solid state and hydration.

Usage (from CREST/):
    python3 collect_conformer_summary.py      # writes ../summary/conformers_summary.md and conformers_summary.csv

Inserts CREST/conformers_analysis.md (hand-written discussion) after the title, if present.

Reads, for each system:
    <sys>/crest_conformers.xyz, <sys>/crest.out             CREST ensemble
    <sys>/gaussian/*_conf_*.com / .log                      DFT pre-optimisation
    <sys>/gaussian/optfreq/*_conf_*.log                     opt=tight freq (geometry for H-bonds and distances)
    <sys>/gaussian/optfreq/results.csv                      from 4_extract_optfreq.py
    <sys>/gaussian/optfreq/anti_3_confs_ezpe.csv            from 6_anti_geometry_props.py --by EZPE --top 3
and uses the atom identification in 4_extract_optfreq.py / 6_anti_geometry_props.py of each system.

Classes from chi = O4'-C1'-N1-C2 (paper: B syn 61.5..88.2, C anti -120.7..-142.9, A high-anti -155.9..-168.7 deg):
    syn        0 <= chi < 90
    anti       -150 <= chi <= -90
    high-anti  |chi| > 150
    other      -90 < chi < 0 and +90 < chi < +150   (outside the paper's classes; listed separately)
The paper's "anti forms" (anti/syn ratios) are anti + high-anti. Energy windows use E+ZPE, the paper's first criterion.
Rotamer ranges: g+ 0..120, t |x| >= 120, g- -120..0 deg.  N-type: P in 0..90 or 270..360 deg (full circle); S: 90..270.
"""
import csv
import glob
import importlib.util
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "summary")

SYSTEMS = [
    {"key": "control", "label": "Control (thymidine)", "dir": "control/thymidine_control"},
    {"key": "deoxy", "label": "Analogue (cyclobutene-deoxy)", "dir": "deoxy/thymidine_deoxy"},
]
HBONDS = [("(i) H6···O5′", "H6", "C6", "O5'"), ("(ii) H5′···O4′", "H5'", "O5'", "O4'"),
          ("(iii) H6···O4′", "H6", "C6", "O4'"), ("(iv) O2···H1′", "H1'", "C1'", "O2"),
          ("(v) O2···H5′", "H5'", "O5'", "O2")]
OO = [("O5′···O2", "O5'", "O2"), ("O5′···O4", "O5'", "O4"), ("O5′···O4′", "O5'", "O4'")]


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def count_xyz(path):
    lines = open(path).read().splitlines()
    n, i, k = int(lines[0]), 0, 0
    while i < len(lines) and lines[i].strip():
        k += 1
        i += n + 2
    return n, k


def log_status(com_glob):
    coms = sorted(glob.glob(com_glob))
    st = {"inputs": len(coms), "run": 0, "normal": 0, "failed": []}
    for c in coms:
        log = c[:-4] + ".log"
        if not os.path.exists(log):
            continue
        st["run"] += 1
        if "Normal termination" in open(log, errors="replace").read():
            st["normal"] += 1
        else:
            st["failed"].append(re.search(r"_(\d+)\.com$", c).group(1))
    return st


def chi_class(chi):
    if 0 <= chi < 90:
        return "syn"
    if abs(chi) > 150:
        return "high-anti"
    return "anti" if -150 <= chi <= -90 else "other"


def rotamer(x):
    return "t" if abs(x) >= 120 else ("g+" if x >= 0 else "g-")


def ns(P):
    return "S" if 90 <= P % 360 < 270 else "N"


def key_atoms(atoms, ex, an):
    """1-based labels not needed; returns 0-based indices of the atoms used in the paper's H-bond/distance lists."""
    ix = ex.find_sugar_atoms(atoms)
    adj = ex.build_graph(atoms)
    sym = [a[0] for a in atoms]
    C6 = an.base_c6(atoms, ix)
    C2 = ix["C2"]
    term_O = lambda c: next(n for n in adj[c] if sym[n] == "O" and len(adj[n]) == 1)
    N3 = next(n for n in adj[C2] if sym[n] == "N" and n != ix["N1"])
    C4 = next(n for n in adj[N3] if sym[n] == "C" and n != C2)
    h_on = lambda a: next(n for n in adj[a] if sym[n] == "H")
    return {"O5'": ix["X5'"], "H5'": ix["H5'"], "O4'": ix["O4'"], "C1'": ix["C1'"], "H1'": h_on(ix["C1'"]),
            "C6": C6, "H6": h_on(C6), "O2": term_O(C2), "O4": term_O(C4), "N1": ix["N1"], "C2": C2, "C4": C4}


def angle(a, b, c):
    u = [a[i] - b[i] for i in range(3)]
    v = [c[i] - b[i] for i in range(3)]
    return math.degrees(math.acos(sum(x * y for x, y in zip(u, v)) / (math.hypot(*u) * math.hypot(*v))))


def collect(s):
    base = os.path.join(HERE, s["dir"])
    of = os.path.join(base, "gaussian", "optfreq")
    ex = load(os.path.join(of, "4_extract_optfreq.py"), "ex_" + s["key"])
    an = load(os.path.join(of, "6_anti_geometry_props.py"), "an_" + s["key"])
    d = {}
    d["natoms"], d["crest_n"] = count_xyz(os.path.join(base, "crest_conformers.xyz"))
    out = open(os.path.join(base, "crest.out"), errors="replace").read()
    m = re.search(r"\$ crest (.*)", out)
    d["crest_cmd"] = m.group(1).strip() if m else "?"
    d["crest_ok"] = "CREST terminated normally" in out
    d["opt"] = log_status(os.path.join(base, "gaussian", "*_conf_*.com"))
    d["of"] = log_status(os.path.join(of, "*_conf_*.com"))

    rows = [r for r in csv.DictReader(open(os.path.join(of, "results.csv"))) if float(r["nimag"]) == 0]
    for r in rows:
        for k in ("dE_ZPE_kcal", "dG_kcal", "chi", "P", "tau_m", "beta", "gamma", "delta", "phi"):
            r[k] = float(r[k])
        r["cls"], r["NS"] = chi_class(r["chi"]), ns(r["P"])
        r["is_anti"] = r["cls"] in ("anti", "high-anti")
        atoms, _ = ex.parse_log(os.path.join(of, r["conformer"] + ".log"))[0]["atoms"], None
        k = key_atoms(atoms, ex, an)
        p = lambda a: atoms[k[a]][1:]
        r["hb"] = {name: (math.dist(p(h), p(acc)), angle(p(don), p(h), p(acc))) for name, h, don, acc in HBONDS}
        r["oo"] = {name: math.dist(p(a), p(b)) for name, a, b in OO}
        # glycosidic-bond geometry (paper §3.2.3): bond lengths, the two N1 angles, and the deformation angle
        # between the N1-C1' bond and the C2-N1-C6 plane (0 = in plane)
        r["bl"] = {"N1–C1′": math.dist(p("N1"), p("C1'")), "C1′–O4′": math.dist(p("C1'"), p("O4'")),
                   "C2=O2": math.dist(p("C2"), p("O2")), "C4=O4": math.dist(p("C4"), p("O4")),
                   "N1–C2": math.dist(p("N1"), p("C2")), "N1–C6": math.dist(p("N1"), p("C6"))}
        r["ang"] = {"C6–N1–C1′": angle(p("C6"), p("N1"), p("C1'")), "C2–N1–C1′": angle(p("C2"), p("N1"), p("C1'")),
                    "C2–N1–C6": angle(p("C2"), p("N1"), p("C6"))}
        u = [p("C2")[i] - p("N1")[i] for i in range(3)]
        v = [p("C6")[i] - p("N1")[i] for i in range(3)]
        nrm = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        b = [p("C1'")[i] - p("N1")[i] for i in range(3)]
        sin_t = abs(sum(x * y for x, y in zip(nrm, b))) / (math.hypot(*nrm) * math.hypot(*b))
        r["ang"]["N1–C1′ out of C2–N1–C6 plane"] = math.degrees(math.asin(min(1.0, sin_t)))
        r["ang"]["sum of angles at N1"] = sum(r["ang"][k] for k in ("C6–N1–C1′", "C2–N1–C1′", "C2–N1–C6"))
        # stability criteria for the anti form, paper's Conclusion 3
        r["crit"] = {"χ −120.7 → −142.9": -142.9 <= r["chi"] <= -120.7,
                     "β 156.4 → 177.3 (t)": 156.4 <= abs(r["beta"]) <= 180.0,
                     "γ 43.8 → 58.9 (g+)": 43.8 <= r["gamma"] <= 58.9,
                     "ν_max 31.5 → 39.1": 31.5 <= r["tau_m"] <= 39.1}
    rows.sort(key=lambda r: r["dE_ZPE_kcal"])
    d["rows"] = rows
    d["anti_cols"], d["anti_tab"] = read_anti_table(os.path.join(of, "anti_3_confs_ezpe.csv"))
    return d


def read_anti_table(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    return rows[0][1:], {r[0]: r[1:] for r in rows[1:]}


def short(r):
    return f"{r['conformer'].split('_conf_')[1]} ({r['cls']}, {r['pucker']})"


def rng(vals, nd=1):
    return f"{min(vals):.{nd}f} → {max(vals):.{nd}f}" if vals else "–"


def main():
    D = {s["key"]: collect(s) for s in SYSTEMS}
    keys = [s["key"] for s in SYSTEMS]
    L = []
    w = L.append

    def table(rows):
        w("| | " + " | ".join(s["label"] for s in SYSTEMS) + " |")
        w("|---" * (len(SYSTEMS) + 1) + "|")
        for name, f in rows:
            w(f"| {name} | " + " | ".join(str(f(D[k])) for k in keys) + " |")
        w("")

    w("# Isolated nucleosides: conformational analysis summary\n")
    w("Analyses as in Alcolea Palafox (2014), doi:10.1080/07391102.2013.789402, section 3.2. "
      "Generated by `CREST/collect_conformer_summary.py`.\n")
    analysis = os.path.join(HERE, "conformers_analysis.md")       # hand-written discussion, kept across reruns
    if os.path.exists(analysis):
        w(open(analysis).read().rstrip() + "\n")
        w("---\n\n# Data\n")

    w("## 1. Workflow and job status\n")
    table([
        ("Atoms", lambda d: d["natoms"]),
        ("CREST (GFN2-xTB)", lambda d: f"`{d['crest_cmd']}`" + ("" if d["crest_ok"] else " (not finished)")),
        ("CREST conformers (crest_conformers.xyz)", lambda d: d["crest_n"]),
        ("DFT opt B3LYP-D3BJ/6-31G(d,p): inputs / run / normal",
         lambda d: f"{d['opt']['inputs']} / {d['opt']['run']} / {d['opt']['normal']}"),
        ("DFT opt not finished (conformer no.)", lambda d: ", ".join(d["opt"]["failed"]) or "none"),
        ("CREGEN re-ranking, `--ewin 4`: kept for opt=tight freq", lambda d: d["of"]["inputs"]),
        ("opt=tight freq: normal / used (no imaginary freq.)", lambda d: f"{d['of']['normal']} / {len(d['rows'])}"),
    ])

    # ---------------------------------------------------------------- 3.2.1
    w("## 2. Conformers and energetics (paper §3.2.1)\n")
    cnt = lambda rows, c: sum(1 for r in rows if r["cls"] == c)
    win = lambda d, lo, hi: [r for r in d["rows"] if lo <= r["dE_ZPE_kcal"] <= hi]
    glob_e = lambda d: d["rows"][0]
    glob_g = lambda d: min(d["rows"], key=lambda r: r["dG_kcal"])
    anti_e = lambda d: min((r for r in d["rows"] if r["is_anti"]), key=lambda r: r["dE_ZPE_kcal"])
    anti_g = lambda d: min((r for r in d["rows"] if r["is_anti"]), key=lambda r: r["dG_kcal"])

    def ratio(rows):
        a, s_ = sum(r["is_anti"] for r in rows), cnt(rows, "syn")
        return f"{a} / {s_}" + (f" = {a / s_:.1f}" if s_ else "")

    table([
        ("Conformers: syn / anti / high-anti / other",
         lambda d: " / ".join(str(cnt(d["rows"], c)) for c in ("syn", "anti", "high-anti", "other"))),
        ("Range ΔE+ZPE (kcal/mol)", lambda d: rng([r["dE_ZPE_kcal"] for r in d["rows"]], 2)),
        ("Range ΔG (kcal/mol)", lambda d: rng([r["dG_kcal"] - glob_g(d)["dG_kcal"] for r in d["rows"]], 2)),
        ("Five most stable, E+ZPE", lambda d: " > ".join(short(r) for r in d["rows"][:5])),
        ("Five most stable, G",
         lambda d: " > ".join(short(r) for r in sorted(d["rows"], key=lambda r: r["dG_kcal"])[:5])),
        ("Global minimum, E+ZPE", lambda d: f"{short(glob_e(d))}, χ {glob_e(d)['chi']:.1f}°"),
        ("Global minimum, G", lambda d: short(glob_g(d))),
        ("Lowest anti, E+ZPE", lambda d: f"{short(anti_e(d))}, χ {anti_e(d)['chi']:.1f}°"),
        ("ΔE+ZPE lowest anti − global min. (kcal/mol)",
         lambda d: f"{anti_e(d)['dE_ZPE_kcal'] - glob_e(d)['dE_ZPE_kcal']:.2f}"),
        ("ΔG lowest anti (G) − global min. (G) (kcal/mol)",
         lambda d: f"{anti_g(d)['dG_kcal'] - glob_g(d)['dG_kcal']:.2f}"),
        ("anti forms / syn in 0–2 kcal/mol (E+ZPE)", lambda d: ratio(win(d, 0, 2))),
        ("anti forms / syn in 0–4 kcal/mol (E+ZPE)", lambda d: ratio(win(d, 0, 4))),
    ])
    w("anti forms = anti + high-anti, as in the paper's anti/syn ratios. Conformer numbers are the file numbers.\n")

    # ---------------------------------------------------------------- 3.2.2
    w("## 3. Exocyclic torsion angles: distribution (paper §3.2.2)\n")
    w("Number of conformers in each rotamer range, and the range of values (°).\n")

    def dist(ang):
        def f(d):
            parts = []
            for rot in ("g+", "t", "g-"):
                v = [r[ang] for r in d["rows"] if rotamer(r[ang]) == rot]
                if v:
                    parts.append(f"{rot}: {len(v)} ({rng(v)})")
            return "; ".join(parts)
        return f
    table([
        ("χ syn", lambda d: f"{cnt(d['rows'], 'syn')} ({rng([r['chi'] for r in d['rows'] if r['cls'] == 'syn'])})"),
        ("χ anti", lambda d: f"{cnt(d['rows'], 'anti')} ({rng([r['chi'] for r in d['rows'] if r['cls'] == 'anti'])})"),
        ("χ high-anti", lambda d: f"{cnt(d['rows'], 'high-anti')} "
                                  f"({rng([r['chi'] for r in d['rows'] if r['cls'] == 'high-anti'])})"),
        ("χ other (−90 to 0, +90 to +150)", lambda d: f"{cnt(d['rows'], 'other')} "
                                            f"({rng([r['chi'] for r in d['rows'] if r['cls'] == 'other'])})"),
        ("β (C4′–C5′–O5′–H5′)", dist("beta")),
        ("γ (C3′–C4′–C5′–O5′)", dist("gamma")),
        ("δ (C5′–C4′–C3′–O3′)", dist("delta")),
        ("φ (C2′–C3′–O3′–H3′)", dist("phi")),
    ])

    # ---------------------------------------------------------------- 3.2.4
    w("## 4. Ribose ring (paper §3.2.4)\n")
    nsc = lambda rows: f"{sum(r['NS'] == 'N' for r in rows)} / {sum(r['NS'] == 'S' for r in rows)}"
    table([
        ("N / S, all conformers", lambda d: nsc(d["rows"])),
        ("N / S, four lowest (E+ZPE)", lambda d: nsc(d["rows"][:4])),
        ("N / S, 0–2 kcal/mol", lambda d: nsc(win(d, 0, 2))),
        ("N / S, 2–4 kcal/mol", lambda d: nsc([r for r in d["rows"] if 2 < r["dE_ZPE_kcal"] <= 4])),
        ("N / S, anti forms", lambda d: nsc([r for r in d["rows"] if r["is_anti"]])),
        ("P range N-type (°, −90 to 90)", lambda d: rng([(r["P"] + 180) % 360 - 180 for r in d["rows"] if r["NS"] == "N"])),
        ("P range S-type (°)", lambda d: rng([r["P"] for r in d["rows"] if r["NS"] == "S"])),
        ("ν_max syn (°)", lambda d: rng([r["tau_m"] for r in d["rows"] if r["cls"] == "syn"])),
        ("ν_max anti (°)", lambda d: rng([r["tau_m"] for r in d["rows"] if r["cls"] == "anti"])),
        ("ν_max high-anti (°)", lambda d: rng([r["tau_m"] for r in d["rows"] if r["cls"] == "high-anti"])),
        ("ν_max four lowest (°)", lambda d: rng([r["tau_m"] for r in d["rows"][:4]])),
    ])

    # ---------------------------------------------------------------- 3.2.5 / 3.2.7
    def sel(d):
        syn = [r for r in d["rows"] if r["cls"] == "syn"][:1]
        anti = [r for r in d["rows"] if r["is_anti"]][:3]
        return syn + anti

    w("## 5. Intramolecular H-bonds (paper §3.2.5)\n")
    w("H···A distance (Å) and D–H···A angle (°) in the lowest syn and the three lowest anti conformers (E+ZPE). "
      "The paper's five contacts; long distances / small angles mean no H-bond.\n")
    for k in keys:
        conf = sel(D[k])
        w(f"**{[s['label'] for s in SYSTEMS if s['key'] == k][0]}**\n")
        w("| Contact | " + " | ".join(short(r) for r in conf) + " |")
        w("|---" * (len(conf) + 1) + "|")
        for name, *_ in HBONDS:
            w(f"| {name} | " + " | ".join(f"{r['hb'][name][0]:.3f} / {r['hb'][name][1]:.0f}°" for r in conf) + " |")
        w("")

    w("## 6. Intramolecular O···O distances (paper §3.2.7, Table 2)\n")
    for k in keys:
        conf = sel(D[k])
        w(f"**{[s['label'] for s in SYSTEMS if s['key'] == k][0]}** (Å)\n")
        w("| Distance | " + " | ".join(short(r) for r in conf) + " |")
        w("|---" * (len(conf) + 1) + "|")
        for name, *_ in OO:
            w(f"| {name} | " + " | ".join(f"{r['oo'][name]:.3f}" for r in conf) + " |")
        w("")

    # ---------------------------------------------------------------- Table 8
    w("## 7. Glycosidic bond and base geometry (paper §3.2.3, §3.2.9)\n")
    w("Lowest syn and three lowest anti conformers (E+ZPE). Lengths in Å, angles in °. The out-of-plane angle is the "
      "paper's deformation angle between the glycosidic N1–C1′ bond and the N1–C2–C6 plane; a sum of angles at N1 "
      "of 360° means planar N1.\n")
    for k in keys:
        conf = sel(D[k])
        w(f"**{[s['label'] for s in SYSTEMS if s['key'] == k][0]}**\n")
        w("| | " + " | ".join(short(r) for r in conf) + " |")
        w("|---" * (len(conf) + 1) + "|")
        for name in conf[0]["bl"]:
            w(f"| {name} | " + " | ".join(f"{r['bl'][name]:.3f}" for r in conf) + " |")
        for name in conf[0]["ang"]:
            w(f"| {name} | " + " | ".join(f"{r['ang'][name]:.1f}" for r in conf) + " |")
        w("")

    w("## 8. Paper's stability criteria for the anti form (Conclusion 3)\n")
    w("Number of anti conformers (χ −90° to −150°) meeting each criterion, and all four together.\n")
    crit_names = list(D[keys[0]]["rows"][0]["crit"].keys())
    antis = lambda d: [r for r in d["rows"] if r["cls"] == "anti"]
    table([(c, lambda d, c=c: f"{sum(r['crit'][c] for r in antis(d))} / {len(antis(d))}") for c in crit_names] + [
        ("**All four**", lambda d: f"{sum(all(r['crit'].values()) for r in antis(d))} / {len(antis(d))}"),
        ("Conformers meeting all four (ΔE+ZPE, kcal/mol)",
         lambda d: ", ".join(f"{r['conformer'].split('_conf_')[1]} ({r['dE_ZPE_kcal']:.2f}, {r['pucker']})"
                             for r in antis(d) if all(r["crit"].values())) or "none"),
        ("β trans among anti forms", lambda d: f"{sum(rotamer(r['beta']) == 't' for r in d['rows'] if r['is_anti'])}"
                                               f" / {sum(r['is_anti'] for r in d['rows'])}"),
    ])

    w("## 9. H-bond (v) O2···H5′ and puckering amplitude in syn conformers (paper §3.2.5)\n")
    w("The paper reports that a shorter O2···H5′ H-bond goes with a larger ν_max. Syn conformers with H-bond (v) "
      "(H···O < 2.5 Å):\n")

    def corr(d):
        pts = [(r["hb"]["(v) O2···H5′"][0], r["tau_m"]) for r in d["rows"]
               if r["cls"] == "syn" and r["hb"]["(v) O2···H5′"][0] < 2.5]
        if len(pts) < 3:
            return f"{len(pts)} conformers (too few)", "–"
        mx, my = sum(x for x, _ in pts) / len(pts), sum(y for _, y in pts) / len(pts)
        sxy = sum((x - mx) * (y - my) for x, y in pts)
        sxx, syy = sum((x - mx) ** 2 for x, _ in pts), sum((y - my) ** 2 for _, y in pts)
        rr = sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")
        return (f"{len(pts)}: O2···H5′ {rng([x for x, _ in pts], 3)} Å, ν_max {rng([y for _, y in pts])}°",
                f"{rr:.2f}")
    table([("Syn conformers with (v)", lambda d: corr(d)[0]),
           ("Pearson r (O2···H5′ vs ν_max); negative = shorter bond, larger ν_max", lambda d: corr(d)[1])])

    w("## 10. Lowest three anti conformers (E+ZPE): geometric parameters (paper's Table 8 layout)\n")
    params = list(D[keys[0]]["anti_tab"].keys())
    hdr = [f"{'C' if k == 'control' else 'A'}: {D[k]['anti_cols'][i]}" for i in range(3) for k in keys]
    w("| Parameter | " + " | ".join(hdr) + " |")
    w("|---" * (len(hdr) + 1) + "|")
    for p in params:
        w(f"| {p} | " + " | ".join(D[k]["anti_tab"].get(p, ["–"] * 3)[i] for i in range(3) for k in keys) + " |")
    w("\nC = control, A = analogue; columns paired by energy rank (1st, 2nd, 3rd lowest anti).\n")

    w("## 11. Lowest anti conformer: analogue − control\n")
    w("| Parameter | Control | Analogue | Δ (A − C) |\n|---|---|---|---|")
    for p in params:
        vc, va = D["control"]["anti_tab"][p][0], D["deoxy"]["anti_tab"].get(p, ["–"])[0]
        try:
            dv = f"{float(va) - float(vc):.1f}"
        except ValueError:
            dv = "–"
        w(f"| {p} | {vc} | {va} | {dv} |")
    w("")

    md = "\n".join(L) + "\n"
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "conformers_summary.md"), "w") as f:
        f.write(md)
    with open(os.path.join(OUT, "conformers_summary.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["system", "conformer", "class", "NS", "dEZPE_kcal", "dG_kcal", "chi", "beta", "gamma", "delta",
                     "phi", "P", "nu_max", "pucker"] + [h[0] for h in HBONDS] + [o[0] for o in OO]
                    + list(D[keys[0]]["rows"][0]["bl"]) + list(D[keys[0]]["rows"][0]["ang"]) + ["meets_all_anti_criteria"])
        for s in SYSTEMS:
            for r in D[s["key"]]["rows"]:
                wr.writerow([s["label"], r["conformer"], r["cls"], r["NS"], f"{r['dE_ZPE_kcal']:.4f}",
                             f"{r['dG_kcal']:.4f}"] + [f"{r[k]:.1f}" for k in ("chi", "beta", "gamma", "delta", "phi",
                                                                                 "P", "tau_m")]
                            + [r["pucker"]] + [f"{r['hb'][h[0]][0]:.3f}" for h in HBONDS]
                            + [f"{r['oo'][o[0]]:.3f}" for o in OO] + [f"{v:.3f}" for v in r["bl"].values()]
                            + [f"{v:.1f}" for v in r["ang"].values()]
                            + [r["cls"] == "anti" and all(r["crit"].values())])
    print(md)
    print(f"Wrote {os.path.relpath(OUT, os.path.dirname(HERE))}/conformers_summary.md and conformers_summary.csv")


if __name__ == "__main__":
    main()
