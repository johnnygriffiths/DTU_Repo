"""Potential energy distribution (PED) of the normal modes of cyanoacetylene (HC3N).

Usage
-----
    python ped.py Carbon/state1_2/C_ground_state.fcc
    python ped.py Nitrogen/N_ground_state.fcc

The input is an FCclasses state file (.fcc) containing the ground-state geometry (GEOM)
and Cartesian Hessian (HESS, lower triangle, Hartree/bohr^2). The geometry should be the
optimised one, in the same orientation as the Hessian.

What the PED is
---------------
In normal mode k the potential energy, written in internal coordinates q, is
    E = 1/2 sum_ij F_ij q_i q_j        (F = force constants in internal coordinates)
which for mode k equals its eigenvalue lambda_k = omega_k^2. The PED keeps the diagonal
terms, i.e. the share of the energy stored in each coordinate:
    PED_ik = F_ii * L_ik^2 / lambda_k * 100 %
with L_ik the change of coordinate i in mode k. Off-diagonal (coupling) terms are left
out, so each mode's raw sum is not exactly 100 %; it is printed as a check and then
normalised to 100 %. Raw sums close to 100 % mean coupling is small and the PED reliable.

Steps (each is marked in the code below)
-----
1. Read geometry and Hessian.
2. Normal modes: diagonalise the mass-weighted Hessian, drop translations/rotations.
3. Internal coordinates and the Wilson B matrix.
4. Modes in internal coordinates: L = B d.
5. Force constants in internal coordinates: F = A^T H A, A = M^-1 B^T (B M^-1 B^T)^-1.
6. PED, merging the two perpendicular components of each linear bend.

Mode numbering
--------------
Modes are numbered by increasing frequency, as in FCclasses (Assignments.dat labels).
eT numbers them by decreasing frequency; the eT number is printed alongside.
"""
import sys

import numpy as np

# --------------------------------------------------------------------------------------
# Settings
# --------------------------------------------------------------------------------------
BOHR_PER_ANGSTROM = 1 / 0.529177210903
AMU_TO_ME = 1822.888486                 # atomic mass unit in electron masses
HARTREE_TO_CM = 219474.6313             # converts omega in atomic units to cm-1
MASSES = {"H": 1.007825, "C": 12.0, "N": 14.003074}   # most abundant isotopes, amu

# Internal coordinates, by atom index in the .fcc file (order N, C, C, C, H).
# 3N - 5 = 10 coordinates for a linear molecule: 4 stretches + 3 linear bends,
# each bend with two perpendicular components (added together in the output).
STRETCHES = [("r(N≡C)", 0, 1), ("r(C–C)", 1, 2), ("r(C≡C)", 2, 3), ("r(C–H)", 3, 4)]
BENDS = [("β(N≡C–C)", 0, 1, 2), ("β(C–C≡C)", 1, 2, 3), ("β(C≡C–H)", 2, 3, 4)]

REPORT_MIN = 10.0                       # % : contributions listed in the summary


# --------------------------------------------------------------------------------------
# Step 1: read geometry and Hessian from the .fcc file
# --------------------------------------------------------------------------------------
def read_fcc(path):
    """Atom symbols, geometry (bohr) and full symmetric Hessian (Hartree/bohr^2)."""
    lines = open(path).read().splitlines()

    i = next(k for k, line in enumerate(lines) if line.startswith("GEOM"))
    natoms = int(lines[i + 1])
    # line i+2 is a comment line; the atoms follow
    atom_lines = [lines[i + 3 + a].split() for a in range(natoms)]
    atoms = [p[0] for p in atom_lines]
    xyz = np.array([[float(v) for v in p[1:4]] for p in atom_lines]) * BOHR_PER_ANGSTROM

    j = next(k for k, line in enumerate(lines) if line.startswith("HESS"))
    values = []
    for line in lines[j + 1:]:
        if not line.strip() or line[0].isalpha():          # next block starts
            break
        values += [float(v) for v in line.split()]
    n = 3 * natoms
    if len(values) != n * (n + 1) // 2:
        sys.exit(f"Expected {n * (n + 1) // 2} Hessian elements, found {len(values)}")
    hessian = np.zeros((n, n))
    hessian[np.tril_indices(n)] = values                    # lower triangle, row by row
    hessian = hessian + hessian.T - np.diag(np.diag(hessian))
    return atoms, xyz, hessian


# --------------------------------------------------------------------------------------
# Step 2: normal modes
# --------------------------------------------------------------------------------------
def normal_modes(atoms, xyz, hessian):
    """Eigenvalues (au), frequencies (cm-1) and Cartesian displacements of the vibrations."""
    masses = np.repeat([MASSES[a] for a in atoms], 3) * AMU_TO_ME     # one per x, y, z
    mass_weighted = hessian / np.sqrt(np.outer(masses, masses))
    eigenvalues, vectors = np.linalg.eigh(mass_weighted)

    # A linear molecule has 3 translations + 2 rotations with ~zero frequency.
    n_zero = 5 if is_linear(xyz) else 6
    order = np.argsort(eigenvalues)
    zero, keep = order[:n_zero], order[n_zero:]
    zero_cm = np.sign(eigenvalues[zero]) * np.sqrt(np.abs(eigenvalues[zero])) * HARTREE_TO_CM
    print(f"Dropped {n_zero} translations/rotations at {np.round(np.sort(zero_cm), 1)} cm-1 "
          "(should be close to 0)")

    eigenvalues = eigenvalues[keep]
    frequencies = np.sqrt(eigenvalues) * HARTREE_TO_CM
    displacements = vectors[:, keep] / np.sqrt(masses)[:, None]   # d_k = M^-1/2 L_k
    return eigenvalues, frequencies, displacements, masses


def is_linear(xyz, tol=1e-3):
    """True if all atoms lie on the line through the first and last atom (tol in bohr)."""
    axis = (xyz[-1] - xyz[0]) / np.linalg.norm(xyz[-1] - xyz[0])
    rel = xyz - xyz[0]
    off_axis = rel - np.outer(rel @ axis, axis)
    return np.abs(off_axis).max() < tol


# --------------------------------------------------------------------------------------
# Step 3: internal coordinates and the Wilson B matrix
# --------------------------------------------------------------------------------------
def b_matrix(xyz):
    """Rows: derivative of each internal coordinate with respect to the Cartesians."""
    n = xyz.size
    axis = (xyz[0] - xyz[-1]) / np.linalg.norm(xyz[0] - xyz[-1])
    # two unit vectors perpendicular to the molecular axis, for the bends
    helper = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    perp1 = np.cross(axis, helper)
    perp1 /= np.linalg.norm(perp1)
    perp2 = np.cross(axis, perp1)

    names, rows = [], []
    for name, a, b in STRETCHES:
        # bond length r_ab: moves +e for atom a, -e for atom b
        row = np.zeros(n)
        e = (xyz[a] - xyz[b]) / np.linalg.norm(xyz[a] - xyz[b])
        row[3 * a:3 * a + 3], row[3 * b:3 * b + 3] = e, -e
        names.append(name)
        rows.append(row)

    for name, a, b, c in BENDS:
        # linear bend a-b-c (b in the middle): sideways offset of b from the a-c line,
        # per unit length, i.e. the change of angle. Needs two perpendicular components;
        # a single bond angle is singular at 180 degrees.
        r_ab = np.linalg.norm(xyz[a] - xyz[b])
        r_bc = np.linalg.norm(xyz[b] - xyz[c])
        for perp, tag in ((perp1, "a"), (perp2, "b")):
            row = np.zeros(n)
            row[3 * a:3 * a + 3] = perp / r_ab
            row[3 * c:3 * c + 3] = perp / r_bc
            row[3 * b:3 * b + 3] = -perp * (1 / r_ab + 1 / r_bc)
            names.append(name + tag)
            rows.append(row)
    return names, np.array(rows)


# --------------------------------------------------------------------------------------
# Steps 4-6: PED
# --------------------------------------------------------------------------------------
def ped(hessian, masses, eigenvalues, displacements, names, B):
    """PED (%) per coordinate group and mode, before and after normalisation."""
    # Step 4: change of each internal coordinate in each mode
    L = B @ displacements

    # Step 5: Hessian in internal coordinates. A maps internal displacements back to
    # Cartesian ones without translating or rotating the molecule (B A = 1).
    m_inv = np.diag(1 / masses)
    A = m_inv @ B.T @ np.linalg.inv(B @ m_inv @ B.T)
    F = A.T @ hessian @ A

    # Step 6: diagonal energy contributions, in % of each mode's eigenvalue
    contributions = np.diag(F)[:, None] * L ** 2 / eigenvalues[None, :] * 100

    # add the two perpendicular components of each bend
    groups = [s[0] for s in STRETCHES] + [b[0] for b in BENDS]
    base = [nm.rstrip("ab") if nm.startswith("β") else nm for nm in names]
    grouped = np.array([contributions[[i for i, nm in enumerate(base) if nm == g]].sum(0)
                        for g in groups])
    raw_sum = grouped.sum(0)
    normalised = grouped / raw_sum * 100
    return groups, normalised, raw_sum, np.diag(F)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    atoms, xyz, hessian = read_fcc(sys.argv[1])
    eigenvalues, frequencies, displacements, masses = normal_modes(atoms, xyz, hessian)
    names, B = b_matrix(xyz)
    if B.shape[0] != len(frequencies):
        sys.exit(f"{B.shape[0]} internal coordinates for {len(frequencies)} modes: "
                 "they must be equal (no missing or redundant coordinates)")
    groups, P, raw_sum, f_diag = ped(hessian, masses, eigenvalues, displacements, names, B)

    nmodes = len(frequencies)
    print(f"\nPED (%), normalised per mode. Raw sum close to 100 % = little coupling.\n")
    print(f"{'FCC':>3} {'eT':>3} {'cm-1':>8}  " + " ".join(f"{g:>9}" for g in groups)
          + f"  {'raw sum':>7}")
    for k in range(nmodes):
        print(f"{k + 1:>3} {nmodes - k:>3} {frequencies[k]:8.1f}  "
              + " ".join(f"{x:9.0f}" for x in P[:, k]) + f"  {raw_sum[k]:7.0f}")

    print(f"\nContributions >= {REPORT_MIN:.0f} %:")
    for k in range(nmodes):
        parts = sorted(((P[g, k], groups[g]) for g in range(len(groups)) if P[g, k] >= REPORT_MIN),
                       reverse=True)
        print(f"  mode {k + 1:>2} ({frequencies[k]:6.0f} cm-1): "
              + ", ".join(f"{x:.0f}% {g}" for x, g in parts))

    print("\nDiagonal internal force constants (stretches Eh/bohr^2, bends Eh/rad^2):")
    print("  " + ", ".join(f"{nm} {f:.3f}" for nm, f in zip(names, f_diag)))


if __name__ == "__main__":
    main()
