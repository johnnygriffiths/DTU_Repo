#!/usr/bin/env python3
"""Extract energies, dipole and final geometries from Gaussian 'opt freq' logs of any molecule or
complex (no sugar required), e.g. a bare-base A-T pair.

Usage:
    python3 extract_basepair.py optfreq                  # reads optfreq/*.log
    python3 extract_basepair.py optfreq -o bp_results    # writes bp_results.csv and bp_results.xyz

Outputs
    <out>.csv : one row per log (sorted by dG): nimag, E (SCF, Eh), G (Eh), dE, dG, dE_ZPE (kcal/mol),
                Boltzmann population from dG, dipole moment (Debye)
    <out>.xyz : final geometries, sorted by G (comment line: G in Eh, name, dE, dG)

For hydrogen-bond geometry use hbonds.py; for NBO values read the log directly.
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

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
SCF_RE = re.compile(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)")
ORIENT_RE = re.compile(r"^\s*Standard orientation:")
DIPOLE_RE = re.compile(r"Dipole moment \(field-independent basis, Debye\):\s*X=\s*\S+\s+Y=\s*\S+\s+Z=\s*\S+\s+Tot=\s*(\S+)")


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
    if re.search(r"counterpoise", text, re.I):
        return None, "counterpoise log (SCF energies are fragment/ghost-atom energies; not handled here)"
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
                dipole=float(dip[-1]) if dip else None, T=temp), None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logdir", nargs="?", default=".")
    ap.add_argument("-o", "--out", default="bp_results", help="output prefix (default bp_results)")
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
        sys.exit("No usable logs found.\n" + "\n".join(f"  {n}: {w}" for n, w in skipped))
    if len({len(d["atoms"]) for d in data}) != 1:
        sys.exit("Logs have different atom counts; are different molecules mixed in this folder?")

    data.sort(key=lambda d: d["G"])
    Emin, Gmin = min(d["E"] for d in data), min(d["G"] for d in data)
    Zmin = min((d["EZPE"] for d in data if d["EZPE"] is not None), default=None)
    kT = KB * data[0]["T"]
    for d in data:
        d["dE"] = (d["E"] - Emin) * HARTREE_TO_KCAL
        d["dG"] = (d["G"] - Gmin) * HARTREE_TO_KCAL
        d["dEZPE"] = (d["EZPE"] - Zmin) * HARTREE_TO_KCAL if d["EZPE"] is not None and Zmin is not None else float("nan")
        d["w"] = math.exp(-d["dG"] / kT)
    Z = sum(d["w"] for d in data)

    fmt = lambda v: "" if v is None else (f"{v:.4f}" if isinstance(v, float) else v)
    with open(args.out + ".csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["conformer", "nimag", "E_Eh", "G_Eh", "dE_kcal", "dG_kcal", "dE_ZPE_kcal", "pop_G_pct", "dipole_D"])
        for d in data:
            w.writerow([fmt(x) for x in [d["name"], d["nimag"], f"{d['E']:.8f}", f"{d['G']:.8f}", d["dE"], d["dG"],
                                          d["dEZPE"], 100 * d["w"] / Z, d["dipole"]]])
    with open(args.out + ".xyz", "w") as f:
        for d in data:
            f.write(f"{len(d['atoms'])}\n{d['G']:.10f}  {d['name']}  dE={d['dE']:.2f}  dG={d['dG']:.2f}\n")
            for s, x, y, z in d["atoms"]:
                f.write(f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n")

    print(f"{len(logs)} logs read: {len(data)} extracted, {len(skipped)} skipped")
    print(f"Wrote {args.out}.csv and {args.out}.xyz (sorted by G; lowest = {data[0]['name']})")
    imag = [d["name"] for d in data if d["nimag"] > 0]
    if imag:
        print(f"\n{len(imag)} with imaginary frequencies (not true minima): {', '.join(imag)}")
    if skipped:
        print("\nSkipped:")
        for n, why in skipped:
            print(f"  {n}: {why}")


if __name__ == "__main__":
    main()
