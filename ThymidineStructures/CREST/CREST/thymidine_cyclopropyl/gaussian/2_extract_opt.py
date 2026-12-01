#!/usr/bin/env python3
"""Collect optimised geometries + final SCF energies from Gaussian opt logs.

Writes one multi-structure xyz file, sorted by energy, with the SCF energy (Eh) as the
FIRST number on each comment line, so `crest --cregen` can read it.

Only logs that finished with "Normal termination" and (for opt jobs) "Optimization completed"
are used. Everything else is listed in the report and skipped.

Usage:
    python3 extract_opt.py stage1                     # reads stage1/*.log, writes stage1_opt.xyz
    python3 extract_opt.py stage1 -o stage1_opt.xyz
    python3 extract_opt.py stage1 --allow-unconverged # keep logs that terminated normally
                                                      # but lack "Optimization completed"
"""
import argparse
import glob
import os
import re
import sys

HARTREE_TO_KCAL = 627.509474

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()

SCF_RE = re.compile(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)")
ORIENT_RE = re.compile(r"^\s*(Standard|Input) orientation:")


def last_orientation(lines):
    """Return [(symbol, x, y, z), ...] for the last Standard (else Input) orientation block."""
    for kind in ("Standard", "Input"):
        idx = [i for i, l in enumerate(lines) if ORIENT_RE.match(l) and kind in l]
        if idx:
            i = idx[-1] + 5                       # skip the 4 header lines + first dashed line
            atoms = []
            while i < len(lines) and not lines[i].lstrip().startswith("---"):
                f = lines[i].split()
                atoms.append((SYMBOLS[int(f[1])], float(f[3]), float(f[4]), float(f[5])))
                i += 1
            return atoms
    return None


def parse_log(path, allow_unconverged):
    with open(path, errors="replace") as fh:
        lines = fh.read().splitlines()
    text = "\n".join(lines)
    if "Normal termination" not in text:
        return None, "no Normal termination"
    if not allow_unconverged and "Optimization completed" not in text:
        return None, "no 'Optimization completed' (not converged, or not an opt job)"
    energies = SCF_RE.findall(text)
    if not energies:
        return None, "no SCF energy found"
    atoms = last_orientation(lines)
    if not atoms:
        return None, "no orientation block found"
    return (float(energies[-1]), atoms), None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logdir", nargs="?", default=".", help="folder containing the .log files")
    ap.add_argument("-o", "--out", default=None, help="output xyz (default <logdir>_opt.xyz)")
    ap.add_argument("--allow-unconverged", action="store_true")
    args = ap.parse_args()

    logs = sorted(glob.glob(os.path.join(args.logdir, "*.log")))
    if not logs:
        sys.exit(f"No .log files in {args.logdir}")
    out = args.out or (os.path.normpath(args.logdir).replace(os.sep, "_").strip("._") or "ensemble") + "_opt.xyz"

    good, bad = [], []
    for path in logs:
        res, why = parse_log(path, args.allow_unconverged)
        name = os.path.splitext(os.path.basename(path))[0]
        if res is None:
            bad.append((name, why))
        else:
            good.append((res[0], name, res[1]))
    if not good:
        sys.exit("No usable logs found.")

    natoms = {len(a) for _, _, a in good}
    if len(natoms) != 1:
        sys.exit(f"Logs have different atom counts {natoms}; are different molecules mixed in this folder?")

    good.sort(key=lambda t: t[0])
    emin = good[0][0]
    with open(out, "w") as f:
        for e, name, atoms in good:
            f.write(f"{len(atoms)}\n{e:.10f}  {name}  dE={(e - emin) * HARTREE_TO_KCAL:.3f}kcal/mol\n")
            for s, x, y, z in atoms:
                f.write(f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n")

    print(f"{len(logs)} logs read: {len(good)} extracted, {len(bad)} skipped")
    print(f"Wrote {out} (sorted by energy; lowest = {good[0][1]})")
    for w in (1, 2, 3, 4, 5):
        print(f"  <= {w} kcal/mol: {sum((e - emin) * HARTREE_TO_KCAL <= w for e, _, _ in good)}")
    if bad:
        print("\nSkipped:")
        for name, why in bad:
            print(f"  {name}: {why}")


if __name__ == "__main__":
    main()
