#!/usr/bin/env python3
"""Write the final geometry of every Gaussian .log file in a folder as its own .xyz file.

Usage:
    python3 logs_to_xyz.py optfreq                  # optfreq/conf_000.log -> xyz/conf_000.xyz, ...
    python3 logs_to_xyz.py optfreq -o geoms         # choose the output folder
    python3 logs_to_xyz.py optfreq --multi all.xyz  # also write one multi-structure file (sorted by energy)
    python3 logs_to_xyz.py optfreq --all            # include logs that did not terminate normally

The geometry is the last "Standard orientation" block in the log (the last "Input orientation"
block if there is no Standard one, e.g. with nosymm), i.e. the final geometry of an optimisation.
The xyz comment line holds the last SCF energy in Eh followed by the conformer name.
"""
import argparse
import glob
import os
import re
import sys

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
SCF_RE = re.compile(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)")


def read_geometry(path, allow_unfinished):
    with open(path, errors="replace") as fh:
        lines = fh.read().splitlines()
    if not allow_unfinished and not any("Normal termination" in l for l in lines):
        return None, "no Normal termination"
    for kind in ("Standard", "Input"):
        idx = [i for i, l in enumerate(lines) if l.strip() == f"{kind} orientation:"]
        if idx:
            atoms, i = [], idx[-1] + 5          # skip the header lines and first dashed line
            while i < len(lines) and not lines[i].lstrip().startswith("---"):
                f = lines[i].split()
                atoms.append((SYMBOLS[int(f[1])], float(f[3]), float(f[4]), float(f[5])))
                i += 1
            scf = [float(m) for l in lines for m in SCF_RE.findall(l)]
            return (atoms, scf[-1] if scf else None), None
    return None, "no orientation block found"


def write_xyz(f, name, atoms, energy):
    f.write(f"{len(atoms)}\n{energy:.10f}  {name}\n" if energy is not None else f"{len(atoms)}\n{name}\n")
    for s, x, y, z in atoms:
        f.write(f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logdir", nargs="?", default=".", help="folder containing the .log files")
    ap.add_argument("-o", "--outdir", default="xyz", help="output folder for the individual xyz files")
    ap.add_argument("--multi", default=None, help="also write one multi-structure xyz file, sorted by energy")
    ap.add_argument("--all", action="store_true", help="also use logs without 'Normal termination'")
    args = ap.parse_args()

    logs = sorted(glob.glob(os.path.join(args.logdir, "*.log")))
    if not logs:
        sys.exit(f"No .log files in {args.logdir}")
    os.makedirs(args.outdir, exist_ok=True)

    done, skipped = [], []
    for p in logs:
        name = os.path.splitext(os.path.basename(p))[0]
        res, why = read_geometry(p, args.all)
        if res is None:
            skipped.append((name, why))
            continue
        atoms, energy = res
        with open(os.path.join(args.outdir, f"{name}.xyz"), "w") as f:
            write_xyz(f, name, atoms, energy)
        done.append((energy if energy is not None else 0.0, name, atoms))

    if args.multi and done:
        with open(args.multi, "w") as f:
            for energy, name, atoms in sorted(done, key=lambda t: t[0]):
                write_xyz(f, name, atoms, energy)

    print(f"{len(logs)} logs read: {len(done)} written to {args.outdir}/, {len(skipped)} skipped")
    if args.multi and done:
        print(f"Wrote {args.multi} (sorted by energy)")
    for name, why in skipped:
        print(f"  skipped {name}: {why}")


if __name__ == "__main__":
    main()
