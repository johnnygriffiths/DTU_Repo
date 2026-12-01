#!/usr/bin/env python3
"""Write Gaussian MP2 counterpoise single-point inputs for a two-molecule complex (e.g. an H-bonded base pair).

Usage:
    python3 make_mp2_inputs.py pair.xyz                 # reads every structure in pair.xyz
    python3 make_mp2_inputs.py pair.xyz --split 31      # first 31 atoms = fragment 1 (only if atoms are NOT interleaved)

For each structure it writes mp2_cp/<name>.com with route
    #p mp2/6-311++G(2df,pd) counterpoise=2
The counterpoise job already includes the full-system (uncorrected) energy, so no separate single point is written.
The geometry is used as is (take it from the opt=tight freq job). Charge and multiplicity are 0 1 for the pair and
for each fragment; change CHARGE below if your system is charged. No EmpiricalDispersion keyword: MP2 includes
dispersion itself.

Fragment 1 is the molecule containing atom 1. Fragments are found from the bond graph (H-bonds are too long
to count as bonds), and the label is written on every atom, so interleaved atom order is fine. The script stops
if it does not find exactly two pieces.
"""
import argparse
import math
import os
import sys

ROUTE = "mp2/6-311++G(2df,pd) counterpoise=2"
CHARGE = 0
MULT = 1
NPROC = 8          # match #BSUB -n in the submit script
MEM = "16GB"

COV_RAD = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
           "P": 1.07, "S": 1.05, "Cl": 1.02, "Se": 1.20, "Br": 1.20, "I": 1.39}


def read_xyz(path):
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    out, i = [], 0
    while i < len(lines):
        nat = int(lines[i].split()[0])
        atoms = []
        for l in lines[i + 2:i + 2 + nat]:
            s, x, y, z = l.split()[:4]
            atoms.append((s, float(x), float(y), float(z)))
        if len(atoms) != nat:
            sys.exit(f"Structure {len(out)} is truncated (expected {nat} atoms, got {len(atoms)}).")
        out.append(atoms)
        i += nat + 2
    return out


def fragment_of_each_atom(atoms):
    n = len(atoms)
    adj = {i: [] for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            si, sj = atoms[i][0], atoms[j][0]
            if si == "H" and sj == "H":
                continue
            d = math.dist(atoms[i][1:], atoms[j][1:])
            if d < COV_RAD.get(si, 1.2) + COV_RAD.get(sj, 1.2) + 0.45:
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xyz")
    ap.add_argument("--split", type=int, default=None, help="first N atoms form fragment 1 (skip auto-detection)")
    ap.add_argument("--prefix", default="sp_cp", help="file name prefix (default: xyz file name)")
    args = ap.parse_args()

    structs = read_xyz(args.xyz)
    prefix = args.prefix or os.path.splitext(os.path.basename(args.xyz))[0]
    os.makedirs("mp2_cp", exist_ok=True)
    width = max(3, len(str(len(structs) - 1)))

    for n, atoms in enumerate(structs):
        if args.split:
            frag = [1 if i < args.split else 2 for i in range(len(atoms))]
        else:
            frag, comps = fragment_of_each_atom(atoms)
            if comps != 2:
                sys.exit(f"Structure {n}: found {comps} fragments, expected 2. A very short H-bond may have merged "
                         "the molecules; use --split N to give the number of atoms in fragment 1.")
        if n == 0:
            n1 = sum(1 for f in frag if f == 1)
            print(f"Fragment 1: {n1} atoms, fragment 2: {len(atoms) - n1} atoms")
            if frag != sorted(frag):
                print("  Note: the atoms of the two fragments are interleaved in the file; labels are written per atom.")
        name = f"{prefix}"
        with open(os.path.join("mp2_cp", f"{name}.com"), "w") as f:
            f.write(f"%nprocshared={NPROC}\n%mem={MEM}\n")
            f.write(f"#p {ROUTE}\n\n{name} counterpoise\n\n")
            f.write(f"{CHARGE} {MULT} 0 1 0 1\n")
            for (s, x, y, z), fr in zip(atoms, frag):
                f.write(f" {s + f'(Fragment={fr})':<16} {x:14.8f} {y:14.8f} {z:14.8f}\n")
            f.write("\n")
    print(f"Wrote {len(structs)} input(s) to mp2_cp/  (route: #p {ROUTE})")


if __name__ == "__main__":
    main()
