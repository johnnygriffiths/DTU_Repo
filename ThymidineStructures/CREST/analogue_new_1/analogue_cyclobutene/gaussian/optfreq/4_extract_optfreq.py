#!/usr/bin/env python3
"""Extract data from Gaussian 'opt freq' logs of nucleoside conformers.

Usage:
    python3 extract_optfreq.py optfreq                 # reads optfreq/*.log
    python3 extract_optfreq.py optfreq -o results      # writes results.csv and results.xyz

Outputs
    <out>.csv : one row per conformer (sorted by dG), with
                nimag, E (SCF, Eh), G (Eh), dE, dG, dE_ZPE (kcal/mol), Boltzmann population
                from dG, dipole moment (Debye), endocyclic torsions nu0-nu4, pseudorotation
                phase angle P, amplitude tau_m, sugar pucker, and exocyclic torsions chi,
                beta, gamma, delta, phi (degrees; Saenger notation)
    <out>.xyz : multi-structure xyz of the final geometries, sorted by G, comment line =
                G (Eh), name, dE, dG, P. Open it in Avogadro/VMD/Molden to flip through conformers.

Sugar atoms are found automatically from the bonding (furanose ring = 5-membered ring with one
O and four C; C1' is the ring carbon bonded to the base nitrogen). If that fails for a
derivative, fill in MANUAL below with 1-based atom numbers from the Gaussian input.
"""
import argparse
import csv
import glob
import math
import os
import re
import sys

HARTREE_TO_KCAL = 627.509474
KB = 0.0019872041                       # kcal/mol/K

# Optional manual override of atom numbers (1-based, as in the .com file), e.g.
# MANUAL = {"O4'": 12, "C1'": 8, "C2'": 9, "C3'": 10, "C4'": 11, "C5'": 20, "X5'": 21,
#           "X3'": 22, "N1": 3, "C2": 4, "H5'": 30, "H3'": 31}
# X5' = atom bonded to C5' (usually O5'), X3' = atom bonded to C3' (usually O3'),
# C2 = base C2 (the carbon between N1 and N3), used for chi. H5'/H3' = hydroxyl hydrogens on X5'/X3'.
MANUAL = {}

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
COV_RAD = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
           "P": 1.07, "S": 1.05, "Cl": 1.02, "Se": 1.20, "Br": 1.20, "I": 1.39}

SCF_RE = re.compile(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)")
ORIENT_RE = re.compile(r"^\s*Standard orientation:")
DIPOLE_RE = re.compile(r"Dipole moment \(field-independent basis, Debye\):\s*X=\s*\S+\s+Y=\s*\S+\s+Z=\s*\S+\s+Tot=\s*(\S+)")
PUCKER = ["C3'-endo", "C4'-exo", "O4'-endo", "C1'-exo", "C2'-endo",
          "C3'-exo", "C4'-endo", "O4'-exo", "C1'-endo", "C2'-exo"]


# ----------------------------------------------------------------------------- parsing
def last_float(pattern, text):
    m = re.findall(pattern, text)
    return float(m[-1]) if m else None


def parse_log(path):
    with open(path, errors="replace") as fh:
        text = fh.read()
    lines = text.splitlines()
    if "Normal termination" not in text:
        return None, "no Normal termination"
    if re.search(r"^ #.*\bopt", text, re.M | re.I) and "Optimization completed" not in text:
        return None, "no 'Optimization completed'"
    G = last_float(r"Sum of electronic and thermal Free Energies=\s+(-?\d+\.\d+)", text)
    if G is None:
        return None, "no thermochemistry (not a freq job?)"
    ezpe = last_float(r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)", text)
    scf = SCF_RE.findall(text)
    idx = [i for i, l in enumerate(lines) if ORIENT_RE.match(l)]
    if not scf or not idx:
        return None, "no SCF energy or geometry"
    atoms, i = [], idx[-1] + 5
    while i < len(lines) and not lines[i].lstrip().startswith("---"):
        f = lines[i].split()
        atoms.append((SYMBOLS[int(f[1])], float(f[3]), float(f[4]), float(f[5])))
        i += 1
    freqs = []
    for l in lines:
        if l.lstrip().startswith("Frequencies --"):
            freqs += [float(x) for x in l.split("--")[1].split()]
    dip = DIPOLE_RE.findall(text)
    temp = last_float(r"Temperature\s+(\d+\.\d+)\s+Kelvin", text) or 298.15
    return dict(E=float(scf[-1]), G=G, EZPE=ezpe, atoms=atoms, nimag=sum(f < 0 for f in freqs),
                nfreq=len(freqs), dipole=float(dip[-1]) if dip else None, T=temp), None


# ----------------------------------------------------------------------------- geometry
def sub(a, b): return [a[i] - b[i] for i in range(3)]
def dot(a, b): return sum(a[i] * b[i] for i in range(3))
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def dihedral(p0, p1, p2, p3):
    """IUPAC-signed torsion in degrees (positive = clockwise looking from p1 to p2)."""
    b0, b1, b2 = sub(p0, p1), sub(p2, p1), sub(p3, p2)
    n = math.sqrt(dot(b1, b1))
    b1 = [x / n for x in b1]
    v = [b0[i] - dot(b0, b1) * b1[i] for i in range(3)]
    w = [b2[i] - dot(b2, b1) * b1[i] for i in range(3)]
    return math.degrees(math.atan2(dot(cross(b1, v), w), dot(v, w)))


def build_graph(atoms):
    n = len(atoms)
    adj = {i: set() for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            si, sj = atoms[i][0], atoms[j][0]
            if si == "H" and sj == "H":
                continue
            d = math.dist(atoms[i][1:], atoms[j][1:])
            if d < COV_RAD.get(si, 1.2) + COV_RAD.get(sj, 1.2) + 0.45:
                adj[i].add(j)
                adj[j].add(i)
    return adj


def find_sugar_atoms(atoms):
    """Return dict of 0-based indices for O4', C1'..C5', X5', X3', N1, C2 (None where not found)."""
    sym = [a[0] for a in atoms]
    adj = build_graph(atoms)
    heavy = [i for i in range(len(atoms)) if sym[i] != "H"]
    rings = set()

    def dfs(path):
        if len(path) == 5:
            if path[0] in adj[path[-1]]:
                rings.add(frozenset(path))
            return
        for nb in adj[path[-1]]:
            if nb > path[0] and nb not in path and sym[nb] != "H":
                dfs(path + [nb])

    for s in heavy:
        dfs([s])
    cands = [r for r in rings if sorted(sym[i] for i in r) == ["C", "C", "C", "C", "O"]]
    if len(cands) != 1:
        raise ValueError(f"found {len(cands)} furanose-like rings (expected 1)")
    ring = cands[0]
    O4 = next(i for i in ring if sym[i] == "O")
    cO = [n for n in adj[O4] if n in ring]
    c1 = [c for c in cO if any(sym[n] == "N" and n not in ring for n in adj[c])]
    if len(c1) != 1:
        raise ValueError("could not identify C1' (ring carbon bonded to the base nitrogen)")
    C1 = c1[0]
    C4 = next(c for c in cO if c != C1)
    C2 = next(n for n in adj[C1] if n in ring and n != O4)
    C3 = next(n for n in adj[C4] if n in ring and n != O4)
    if C3 not in adj[C2]:
        raise ValueError("ring connectivity check failed (C2'-C3')")

    def exo_heavy(atom, exclude, prefer=None):
        c = [n for n in adj[atom] if n not in ring and n not in exclude and sym[n] != "H"]
        pref = [n for n in c if prefer and sym[n] == prefer]
        return (pref or c or [None])[0]

    C5 = exo_heavy(C4, set(), prefer="C")
    X5 = exo_heavy(C5, {C4}, prefer="O") if C5 is not None else None
    X3 = exo_heavy(C3, set(), prefer="O")
    h_on = lambda a: next((n for n in adj[a] if sym[n] == "H"), None) if a is not None else None
    N1 = next(n for n in adj[C1] if sym[n] == "N" and n not in ring)
    base_c2 = None
    for n in adj[N1]:
        if n != C1 and sym[n] == "C" and any(sym[m] == "O" and len(adj[m]) == 1 for m in adj[n]):
            base_c2 = n
    return {"O4'": O4, "C1'": C1, "C2'": C2, "C3'": C3, "C4'": C4, "C5'": C5,
            "X5'": X5, "X3'": X3, "N1": N1, "C2": base_c2, "H5'": h_on(X5), "H3'": h_on(X3)}


def torsions_and_P(atoms, ix):
    xyz = [a[1:] for a in atoms]
    t = lambda a, b, c, d: dihedral(xyz[ix[a]], xyz[ix[b]], xyz[ix[c]], xyz[ix[d]])
    out = {
        "nu0": t("C4'", "O4'", "C1'", "C2'"),
        "nu1": t("O4'", "C1'", "C2'", "C3'"),
        "nu2": t("C1'", "C2'", "C3'", "C4'"),
        "nu3": t("C2'", "C3'", "C4'", "O4'"),
        "nu4": t("C3'", "C4'", "O4'", "C1'"),
    }
    num = (out["nu4"] + out["nu1"]) - (out["nu3"] + out["nu0"])
    den = 2 * out["nu2"] * (math.sin(math.radians(36)) + math.sin(math.radians(72)))
    P = math.degrees(math.atan2(num, den)) % 360
    out["P"] = P
    out["tau_m"] = out["nu2"] / math.cos(math.radians(P)) if abs(math.cos(math.radians(P))) > 1e-6 else float("nan")
    out["pucker"] = PUCKER[int(P // 36) % 10]
    nan = float("nan")
    ok = lambda *ks: all(ix.get(k) is not None for k in ks)
    out["NS"] = "N" if (P < 90 or P >= 270) else "S"
    out["chi"] = t("O4'", "C1'", "N1", "C2") if ok("N1", "C2") else nan            # glycosylic
    out["beta"] = t("C4'", "C5'", "X5'", "H5'") if ok("C5'", "X5'", "H5'") else nan  # C4'-C5'-O5'-H5'
    out["gamma"] = t("C3'", "C4'", "C5'", "X5'") if ok("C5'", "X5'") else nan        # C3'-C4'-C5'-O5'
    out["delta"] = t("C5'", "C4'", "C3'", "X3'") if ok("C5'", "X3'") else nan        # C5'-C4'-C3'-O3'
    out["phi"] = t("C2'", "C3'", "X3'", "H3'") if ok("X3'", "H3'") else nan          # C2'-C3'-O3'-H3'
    return out


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logdir", nargs="?", default=".")
    ap.add_argument("-o", "--out", default="optfreq_results", help="output prefix (default optfreq_results)")
    args = ap.parse_args()

    logs = sorted(glob.glob(os.path.join(args.logdir, "*.log")))
    if not logs:
        sys.exit(f"No .log files in {args.logdir}")
    data, skipped = [], []
    for p in logs:
        name = os.path.splitext(os.path.basename(p))[0]
        d, why = parse_log(p)
        if d is None:
            skipped.append((name, why))
        else:
            d["name"] = name
            data.append(d)
    if not data:
        sys.exit("No usable logs found.")
    if len({len(d["atoms"]) for d in data}) != 1:
        sys.exit("Logs have different atom counts; are different molecules mixed in this folder?")

    data.sort(key=lambda d: d["G"])
    Emin, Gmin, Zmin = (min(d[k] for d in data if d[k] is not None) for k in ("E", "G", "EZPE"))
    ix = None
    try:
        ix = find_sugar_atoms(data[0]["atoms"])
    except (ValueError, StopIteration) as e:
        print(f"WARNING: automatic sugar-atom detection failed ({e}); torsions will be empty unless MANUAL is set.")
        ix = {}
    for k, v in MANUAL.items():
        ix[k] = v - 1
    need = ["O4'", "C1'", "C2'", "C3'", "C4'"]
    have_ring = all(ix.get(k) is not None for k in need)
    if have_ring:
        print("Atoms used (1-based):", ", ".join(f"{k}={v + 1}" for k, v in ix.items() if v is not None))
        missing = [k for k, v in ix.items() if v is None]
        if missing:
            print("  not found (columns left empty):", ", ".join(missing))

    kT = KB * data[0]["T"]
    for d in data:
        d["dE"] = (d["E"] - Emin) * HARTREE_TO_KCAL
        d["dG"] = (d["G"] - Gmin) * HARTREE_TO_KCAL
        d["dEZPE"] = (d["EZPE"] - Zmin) * HARTREE_TO_KCAL if d["EZPE"] is not None else float("nan")
        d["w"] = math.exp(-d["dG"] / kT)
        d.update(torsions_and_P(d["atoms"], ix) if have_ring else {})
    Z = sum(d["w"] for d in data)

    cols = ["conformer", "nimag", "E_Eh", "G_Eh", "dE_kcal", "dG_kcal", "dE_ZPE_kcal", "pop_G_pct",
            "dipole_D", "nu0", "nu1", "nu2", "nu3", "nu4", "P", "tau_m", "pucker", "NS", "chi", "beta", "gamma", "delta", "phi"]
    fmt = lambda v: "" if v is None else (f"{v:.4f}" if isinstance(v, float) else v)
    with open(args.out + ".csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for d in data:
            w.writerow([fmt(x) for x in [d["name"], d["nimag"], f"{d['E']:.8f}", f"{d['G']:.8f}", d["dE"], d["dG"],
                                          d["dEZPE"], 100 * d["w"] / Z, d["dipole"]]
                        + [d.get(k) for k in cols[9:]]])
    with open(args.out + ".xyz", "w") as f:
        for d in data:
            extra = f"  P={d['P']:.1f}" if "P" in d else ""
            f.write(f"{len(d['atoms'])}\n{d['G']:.10f}  {d['name']}  dE={d['dE']:.2f}  dG={d['dG']:.2f}{extra}\n")
            for s, x, y, z in d["atoms"]:
                f.write(f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n")

    print(f"\n{len(logs)} logs read: {len(data)} extracted, {len(skipped)} skipped")
    print(f"Wrote {args.out}.csv and {args.out}.xyz (sorted by G; lowest = {data[0]['name']})")
    print(f"Lowest-E conformer: {min(data, key=lambda d: d['E'])['name']}  |  lowest-G conformer: {data[0]['name']}")
    imag = [d["name"] for d in data if d["nimag"] > 0]
    if imag:
        print(f"\n{len(imag)} conformers have imaginary frequencies (re-optimise before using them): {', '.join(imag)}")
    print("\nCounts within windows:  window | dE | dG")
    for w_ in (1, 2, 3, 4, 5):
        print(f"  <= {w_} kcal/mol: {sum(d['dE'] <= w_ for d in data):3d} | {sum(d['dG'] <= w_ for d in data):3d}")
    if skipped:
        print("\nSkipped:")
        for n, why in skipped:
            print(f"  {n}: {why}")


if __name__ == "__main__":
    main()
