#!/usr/bin/env python3
"""Extract and analyse the NBO second-order perturbation table (E(2)) from Gaussian logs of a two-molecule
complex (e.g. a hydrogen-bonded base pair), and list the intermolecular hydrogen-bond interactions.

Usage:
    python3 extract_nbo.py pair.log
    python3 extract_nbo.py optfreq/*.log -o nbo_results       # several logs, files go to nbo_results/
    python3 extract_nbo.py pair.log --min 0.5                 # only keep rows with E(2) >= 0.5 kcal/mol

What it does
  1. Reads the LAST "SECOND ORDER PERTURBATION THEORY ANALYSIS" table in the log (donor NBO, acceptor NBO,
     E(2) in kcal/mol, E(j)-E(i) and F(i,j) in a.u.).
  2. Splits the final geometry into its two molecules from the bond graph (fragment 1 = molecule with atom 1)
     and keeps the rows whose donor and acceptor lie on different molecules.
  3. Finds the hydrogen-bond interactions: donor = lone pair LP on atom A, acceptor = BD*(D-H) on the other
     molecule. E(2) is summed over all lone pairs of A into the same D-H antibond, and the H...A distance,
     D...A distance and D-H...A angle are taken from the geometry.

Outputs (per log, named after the log file)
    <name>_nbo_hbonds.csv         one row per A <- H-D interaction
    <name>_nbo_intermolecular.csv every intermolecular E(2) row, sorted by E(2)

Notes
  * Gaussian prints only rows above a threshold (see the "Threshold for printing" line, echoed below), so sums
    are lower bounds and weak interactions can be missing.
  * E(2) is an orbital-interaction measure, not an H-bond energy and not a QTAIM bond-critical-point criterion.
  * The parser is written for the standard Gaussian NBO 3.1 layout. It reports how many table lines it could not
    read; if that number is not 0, check those lines against your log.
"""
import argparse
import csv
import math
import os
import re
import sys

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
COV_RAD = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
           "P": 1.07, "S": 1.05, "Cl": 1.02, "Se": 1.20, "Br": 1.20, "I": 1.39}

HEAD_RE = re.compile(r"SECOND ORDER PERTURBATION THEORY ANALYSIS", re.I)
THRESH_RE = re.compile(r"Threshold for printing:\s+([\d.]+)")
ROW_RE = re.compile(
    r"^\s*(\d+)\.\s+([A-Z0-9]{2}\*?)\s*\(\s*(\d+)\)\s*(.+?)\s*/\s*"
    r"(\d+)\.\s+([A-Z0-9]{2}\*?)\s*\(\s*(\d+)\)\s*(.+?)\s+"
    r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")
ATOM_RE = re.compile(r"([A-Z][a-z]?)\s*(\d+)")
CAND_RE = re.compile(r"^\s*\d+\.\s+[A-Z0-9]{2}\*?\s*\(")
SKIP_RE = re.compile(r"within unit|from unit|^\s*=+\s*$|Donor NBO|kcal/mol|E\(2\)|Threshold|^\s*$", re.I)
ORIENT_RE = re.compile(r"^\s*(Standard|Input) orientation:")


# ----------------------------------------------------------------------------- geometry
def read_geometry(lines):
    for kind in ("Standard", "Input"):
        idx = [i for i, l in enumerate(lines) if ORIENT_RE.match(l) and kind in l]
        if idx:
            atoms, i = [], idx[-1] + 5
            while i < len(lines) and not lines[i].lstrip().startswith("---"):
                f = lines[i].split()
                atoms.append((SYMBOLS[int(f[1])], float(f[3]), float(f[4]), float(f[5])))
                i += 1
            return atoms
    return None


def fragments(atoms):
    """Label each atom 1, 2, ... by connected component of the bond graph (ordered by lowest atom index)."""
    n = len(atoms)
    adj = {i: [] for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            si, sj = atoms[i][0], atoms[j][0]
            if si == "H" and sj == "H":
                continue
            if math.dist(atoms[i][1:], atoms[j][1:]) < COV_RAD.get(si, 1.2) + COV_RAD.get(sj, 1.2) + 0.45:
                adj[i].append(j)
                adj[j].append(i)
    label, comps = [0] * n, 0
    for s in range(n):
        if label[s]:
            continue
        comps += 1
        label[s] = comps
        stack = [s]
        while stack:
            a = stack.pop()
            for b in adj[a]:
                if not label[b]:
                    label[b] = comps
                    stack.append(b)
    return label, comps


def angle(a, b, c):
    """Angle a-b-c in degrees."""
    u = [a[i] - b[i] for i in range(3)]
    v = [c[i] - b[i] for i in range(3)]
    cosv = sum(u[i] * v[i] for i in range(3)) / (math.hypot(*u) * math.hypot(*v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))


# ----------------------------------------------------------------------------- NBO table
def read_e2_table(lines):
    heads = [i for i, l in enumerate(lines) if HEAD_RE.search(l)]
    if not heads:
        return None, None, 0
    start = heads[-1]
    thr = None
    for l in lines[start:start + 8]:
        m = THRESH_RE.search(l)
        if m:
            thr = float(m.group(1))
            break
    rows, unparsed = [], 0
    for l in lines[start + 1:]:
        m = ROW_RE.match(l)
        if m:
            rows.append(dict(
                dn=int(m.group(1)), dtype=m.group(2), dk=int(m.group(3)),
                datoms=[(e, int(n)) for e, n in ATOM_RE.findall(m.group(4))],
                an=int(m.group(5)), atype=m.group(6), ak=int(m.group(7)),
                aatoms=[(e, int(n)) for e, n in ATOM_RE.findall(m.group(8))],
                e2=float(m.group(9)), dE=float(m.group(10)), F=float(m.group(11))))
            continue
        if SKIP_RE.search(l):
            continue
        if CAND_RE.match(l) and "/" in l:
            unparsed += 1
            continue
        if rows:
            break                      # first unrelated line after the table: end of the block
    return rows, thr, unparsed


def orb_label(typ, k, atoms):
    return f"{typ}({k}) " + "-".join(f"{e}{n}" for e, n in atoms)


# ----------------------------------------------------------------------------- main
def process(path, outdir, min_e2):
    with open(path, errors="replace") as fh:
        lines = fh.read().splitlines()
    name = os.path.splitext(os.path.basename(path))[0]
    print(f"\n=== {path}")
    rows, thr, unparsed = read_e2_table(lines)
    if rows is None:
        print("  No NBO second-order table found. Was pop=nbo in the route, and did the job finish?")
        return
    if not rows:
        print("  The NBO heading was found but no rows could be read. Check the table layout in the log.")
        return
    atoms = read_geometry(lines)
    if atoms is None:
        print("  No geometry found in the log.")
        return
    frag, comps = fragments(atoms)
    if comps != 2:
        print(f"  Expected 2 molecules but the bond graph gives {comps}; cannot classify intermolecular rows.")
        return
    sizes = [frag.count(1), frag.count(2)]
    print(f"  Fragments: molecule 1 = {sizes[0]} atoms (contains atom 1), molecule 2 = {sizes[1]} atoms")
    print(f"  E(2) rows read: {len(rows)}; table lines not understood: {unparsed}; "
          f"printing threshold in the log: {thr if thr is not None else 'not found'} kcal/mol")

    bad = 0
    for r in rows:
        for e, n in r["datoms"] + r["aatoms"]:
            if n > len(atoms) or atoms[n - 1][0] != e:
                bad += 1
    if bad:
        print(f"  WARNING: {bad} atom labels in the table do not match the element of that atom number in the geometry.")

    inter = []
    for r in rows:
        df = {frag[n - 1] for _, n in r["datoms"] if n <= len(atoms)}
        af = {frag[n - 1] for _, n in r["aatoms"] if n <= len(atoms)}
        if len(df) == 1 and len(af) == 1 and df != af and r["e2"] >= min_e2:
            r["dfrag"], r["afrag"] = next(iter(df)), next(iter(af))
            inter.append(r)
    inter.sort(key=lambda r: -r["e2"])

    # hydrogen bonds: LP on atom A (one molecule) -> BD*(D-H) on the other molecule
    hb = {}
    for r in inter:
        if r["dtype"] == "LP" and r["atype"] == "BD*" and len(r["aatoms"]) == 2 and len(r["datoms"]) == 1:
            hs = [a for a in r["aatoms"] if a[0] == "H"]
            if len(hs) != 1:
                continue
            h = hs[0]
            d = next(a for a in r["aatoms"] if a is not h)
            key = (r["datoms"][0], d, h)
            ent = hb.setdefault(key, {"total": 0.0, "parts": []})
            ent["total"] += r["e2"]
            ent["parts"].append(f"LP({r['dk']}):{r['e2']:.2f}")
    hbrows = []
    for (a, d, h), ent in hb.items():
        pa, pd_, ph = atoms[a[1] - 1][1:], atoms[d[1] - 1][1:], atoms[h[1] - 1][1:]
        hbrows.append(dict(acceptor=f"{a[0]}{a[1]}", donor=f"{d[0]}{d[1]}", hydrogen=f"H{h[1]}",
                           bond_type="CH...A (weak)" if d[0] == "C" else f"{d[0]}-H...{a[0]}",
                           e2_total=ent["total"], parts="; ".join(ent["parts"]),
                           H_A=math.dist(ph, pa), D_A=math.dist(pd_, pa), angle=angle(pd_, ph, pa)))
    hbrows.sort(key=lambda r: -r["e2_total"])

    os.makedirs(outdir, exist_ok=True)
    f1 = os.path.join(outdir, f"{name}_nbo_hbonds.csv")
    f2 = os.path.join(outdir, f"{name}_nbo_intermolecular.csv")
    with open(f1, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["acceptor_atom", "donor_atom", "hydrogen", "type", "E2_total_kcal", "contributions",
                    "H...A_A", "D...A_A", "D-H...A_deg"])
        for r in hbrows:
            w.writerow([r["acceptor"], r["donor"], r["hydrogen"], r["bond_type"], f"{r['e2_total']:.2f}", r["parts"],
                        f"{r['H_A']:.3f}", f"{r['D_A']:.3f}", f"{r['angle']:.1f}"])
    with open(f2, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["donor_NBO", "acceptor_NBO", "E2_kcal", "Ej-Ei_au", "Fij_au", "donor_molecule", "acceptor_molecule"])
        for r in inter:
            w.writerow([orb_label(r["dtype"], r["dk"], r["datoms"]), orb_label(r["atype"], r["ak"], r["aatoms"]),
                        f"{r['e2']:.2f}", f"{r['dE']:.2f}", f"{r['F']:.3f}", r["dfrag"], r["afrag"]])

    print(f"  {len(inter)} intermolecular E(2) rows (>= {min_e2} kcal/mol)")
    if hbrows:
        print("\n  Hydrogen-bond interactions (lone pair -> N-H / O-H / C-H antibond on the other molecule):")
        print("  acceptor  <-  H-donor     E2 total   H...A    D...A   D-H...A   contributions")
        for r in hbrows:
            print(f"  {r['acceptor']:<8}  <-  {r['hydrogen']}-{r['donor']:<6}  {r['e2_total']:7.2f}   "
                  f"{r['H_A']:5.2f} A  {r['D_A']:5.2f} A  {r['angle']:6.1f}    {r['parts']}")
    else:
        print("  No LP -> BD*(X-H) rows between the two molecules (check the printing threshold above).")
    print(f"  Wrote {f1}\n  Wrote {f2}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logs", nargs="+", help="Gaussian .log file(s) from a pop=nbo job")
    ap.add_argument("-o", "--outdir", default=".", help="folder for the CSV files (default: current folder)")
    ap.add_argument("--min", type=float, default=0.0, dest="min_e2", help="minimum E(2) in kcal/mol to keep")
    args = ap.parse_args()
    for p in args.logs:
        if not os.path.isfile(p):
            print(f"\n=== {p}\n  not a file, skipped")
            continue
        process(p, args.outdir, args.min_e2)


if __name__ == "__main__":
    main()
