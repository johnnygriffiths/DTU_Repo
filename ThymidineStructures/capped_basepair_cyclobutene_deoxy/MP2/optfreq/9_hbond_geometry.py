#!/usr/bin/env python3
"""List the intermolecular X-H...A contacts (X = C, N, O; A = N, O) of a two-molecule complex from an xyz file.

Usage:
    python3 hbond_geometry.py bp_optfreq_geometry.xyz
    python3 hbond_geometry.py bp_optfreq_geometry.xyz --max-HA 2.9      # H...A cut-off in angstrom (default 3.0)

For every contact it prints
    a) R(D...A) : distance between the donor atom (C, N or O) and the acceptor atom (N or O), in angstrom
    b) R(H...A) : distance between the hydrogen and the acceptor atom, in angstrom
    c) angle    : D-H...A angle (vertex at H), in degrees
Contacts are sorted by H...A. Only contacts between the two molecules are listed (the molecules are found from
the bond graph; H-bonds are too long to count as bonds). A contact is marked "<vdW" when H...A is shorter than
the sum of the van der Waals radii (2.72 A for H...O, 2.75 A for H...N).

The cut-off and the "<vdW" mark are only screening tools. They are not the paper's criteria for calling something
an H-bond; use the criteria the paper uses (for example QTAIM) for that.
"""
import argparse
import math
import sys

COV_RAD = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
           "P": 1.07, "S": 1.05, "Cl": 1.02, "Se": 1.20, "Br": 1.20, "I": 1.39}
VDW_HA = {"O": 2.72, "N": 2.75}


def read_xyz(path):
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    out, i = [], 0
    while i < len(lines):
        nat = int(lines[i].split()[0])
        atoms = [(l.split()[0], [float(v) for v in l.split()[1:4]]) for l in lines[i + 2:i + 2 + nat]]
        if len(atoms) != nat:
            sys.exit(f"Structure {len(out) + 1} is truncated (expected {nat} atoms, got {len(atoms)}).")
        out.append(atoms)
        i += nat + 2
    return out


def bonds_and_fragments(atoms):
    n = len(atoms)
    adj = {i: [] for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            si, sj = atoms[i][0], atoms[j][0]
            if si == "H" and sj == "H":
                continue
            if math.dist(atoms[i][1], atoms[j][1]) < COV_RAD.get(si, 1.2) + COV_RAD.get(sj, 1.2) + 0.45:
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
    return adj, label, comps


def angle(a, v, c):
    u = [a[k] - v[k] for k in range(3)]
    w = [c[k] - v[k] for k in range(3)]
    cosv = sum(x * y for x, y in zip(u, w)) / (math.hypot(*u) * math.hypot(*w))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xyz")
    ap.add_argument("--max-HA", type=float, default=3.0, help="largest H...A distance to list, in angstrom")
    args = ap.parse_args()

    for n, atoms in enumerate(read_xyz(args.xyz), 1):
        adj, frag, comps = bonds_and_fragments(atoms)
        if comps != 2:
            sys.exit(f"Structure {n}: found {comps} molecules, expected 2. A very short contact may have merged them.")
        rows = []
        for h, (sym, ph) in enumerate(atoms):
            if sym != "H":
                continue
            donors = [d for d in adj[h] if atoms[d][0] in ("C", "N", "O")]
            if len(donors) != 1:
                continue
            d = donors[0]
            for a, (sa, pa) in enumerate(atoms):
                if sa not in ("N", "O") or frag[a] == frag[h]:
                    continue
                r_ha = math.dist(ph, pa)
                if r_ha > args.max_HA:
                    continue
                rows.append((r_ha, d, h, a, math.dist(atoms[d][1], pa), angle(atoms[d][1], ph, pa)))
        rows.sort()
        print(f"Structure {n}: {len(rows)} contact(s) with H...A <= {args.max_HA} A")
        print(f"  {'contact':<24}{'type':<10}{'a) D...A (A)':>14}{'b) H...A (A)':>14}{'c) angle (deg)':>16}")
        for r_ha, d, h, a, r_da, ang in rows:
            dsym, asym = atoms[d][0], atoms[a][0]
            name = f"{dsym}{d + 1}-H{h + 1}...{asym}{a + 1}"
            mark = "  <vdW" if r_ha < VDW_HA[asym] else ""
            print(f"  {name:<24}{dsym + 'H...' + asym:<10}{r_da:>14.3f}{r_ha:>14.3f}{ang:>16.1f}{mark}")


if __name__ == "__main__":
    main()
