#!/usr/bin/env python3
"""Glycosidic-position geometry of an A-T base pair (capped bases) from an xyz file.

Usage:
    python3 8_angles_dist.py bp_optfreq_geometry.xyz                 # uses the default atom numbers below
    python3 8_angles_dist.py other_pair.xyz 13 16 17 38               # N9 H9 N1 H1 for a different molecule

Prints, for every structure in the file:
    alpha1 : 180 - angle H(N9) - N9 ... N1   (acute angle between the glycosidic N-H line and the N9...N1 line,
             at the purine glycosidic nitrogen)
    alpha2 : 180 - angle H(N1) - N1 ... N9   (same for the pyrimidine glycosidic nitrogen)
    d(H...H): distance between the two glycosidic hydrogens, in angstrom

The angles are given as acute values, like the paper's alpha values (all quoted below 75 degrees).
ASSUMPTION: this is my reading of "angle subtended at the glycosidic nitrogen". Check it against the scheme in
the paper and change the atoms in the calls below if the paper defines the angles differently.

Atom numbers are 1-based (atom 1 = first atom in the xyz file). Edit them below if your numbering differs.
"""
import math
import sys

N9, H9 = 13, 16     # adenine N9 (imidazole ring, bonded to C14=C8 and C24=C4) and its capping H
N1, H1 = 17, 38     # pyrimidine N1 (bonded to C25=C2(=O) and C2=C6) and its capping H


def read_xyz(path):
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    out, i = [], 0
    while i < len(lines):
        nat = int(lines[i].split()[0])
        comment = lines[i + 1].strip()
        atoms = [(l.split()[0], [float(v) for v in l.split()[1:4]]) for l in lines[i + 2:i + 2 + nat]]
        if len(atoms) != nat:
            sys.exit(f"Structure {len(out) + 1} is truncated (expected {nat} atoms, got {len(atoms)}).")
        out.append((comment, atoms))
        i += nat + 2
    return out


def dist(a, b):
    return math.dist(a, b)


def angle(a, v, c):
    """Angle a-v-c in degrees, vertex v."""
    u = [a[k] - v[k] for k in range(3)]
    w = [c[k] - v[k] for k in range(3)]
    cosv = sum(x * y for x, y in zip(u, w)) / (math.hypot(*u) * math.hypot(*w))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))


def main():
    global N9, H9, N1, H1
    if len(sys.argv) not in (2, 6):
        sys.exit("Usage: python3 8_angles_dist.py <file.xyz> [N9 H9 N1 H1]\n"
                 "  N9 H9 = purine glycosidic N and its capping H; N1 H1 = pyrimidine glycosidic N and its capping H\n"
                 "  (1-based atom numbers). Without them the defaults at the top of the script are used.")
    if len(sys.argv) == 6:
        N9, H9, N1, H1 = (int(v) for v in sys.argv[2:6])
    structs = read_xyz(sys.argv[1])
    needed = max(N9, H9, N1, H1)
    expect = {N9: "N", H9: "H", N1: "N", H1: "H"}
    print(f"{'structure':<12}{'alpha1 (deg)':>14}{'alpha2 (deg)':>14}{'d(H...H) (A)':>14}")
    for n, (comment, atoms) in enumerate(structs, 1):
        if len(atoms) < needed:
            sys.exit(f"Structure {n} has only {len(atoms)} atoms; atom {needed} does not exist.")
        bad = [f"atom {i} is {atoms[i - 1][0]}, expected {e}" for i, e in expect.items() if atoms[i - 1][0] != e]
        if bad:
            sys.exit("Element check failed, so the atom numbers at the top of the script are wrong for this file: "
                     + "; ".join(bad))
        p = lambda i: atoms[i - 1][1]
        # acute angle between the glycosidic N-H line and the N9...N1 line = 180 - (H-N...N' angle)
        a1 = 180.0 - angle(p(H9), p(N9), p(N1))
        a2 = 180.0 - angle(p(H1), p(N1), p(N9))
        print(f"{n:<12}{a1:>14.2f}{a2:>14.2f}"
              f"{dist(p(H9), p(H1)):>14.3f}")
    print(f"\nAtoms used (1-based): N9={N9}, H(N9)={H9}, N1={N1}, H(N1)={H1}")


if __name__ == "__main__":
    main()
