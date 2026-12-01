"""Sample ground-state geometries from a harmonic Wigner distribution.

Reads the geometry and Hessian from an FCclasses state file (.fcc) and writes
the sampled geometries to a multi-frame xyz file (Angstrom).

Only positions are sampled (momenta are not needed for a nuclear ensemble
spectrum). Displacements are made along Cartesian normal modes.

Usage:
    python wigner_sample.py [state.fcc] [n_samples] [temperature_K] [seed]
"""
import sys

import numpy as np

BOHR = 0.529177210903          # Angstrom
AMU = 1822.888486              # electron masses
HARTREE_CM = 219474.6313632    # cm-1
KB = 3.166811563e-6            # Hartree / K
MASS = {"H": 1.00782503, "C": 12.0, "N": 14.00307401, "O": 15.99491462}


def read_fcc(path):
    lines = open(path).read().split("\n")
    ig = next(k for k, l in enumerate(lines) if l.startswith("GEOM"))
    nat = int(lines[ig + 1])
    symbols, xyz = [], []
    for l in lines[ig + 3: ig + 3 + nat]:
        s = l.split()
        symbols.append(s[0])
        xyz.append([float(v) for v in s[1:4]])
    ih = next(k for k, l in enumerate(lines) if l.startswith("HESS"))
    tri = np.array(" ".join(lines[ih + 1:]).split(), float)
    n = 3 * nat
    hess = np.zeros((n, n))
    hess[np.tril_indices(n)] = tri          # lower triangle, atomic units
    hess = hess + hess.T - np.diag(np.diag(hess))
    return symbols, np.array(xyz) / BOHR, hess


def is_linear(xyz):
    d = xyz - xyz.mean(0)
    return np.linalg.svd(d, compute_uv=False)[1] < 1e-6


def main():
    fcc = sys.argv[1] if len(sys.argv) > 1 else (
        "../Adiabatic/CCSD/Shift/Carbon/state1/C_ground_state.fcc")
    n_samples = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    temp = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0

    symbols, x0, hess = read_fcc(fcc)
    m = np.repeat([MASS[s] for s in symbols], 3) * AMU
    w2, modes = np.linalg.eigh(hess / np.sqrt(np.outer(m, m)))
    n_zero = 5 if is_linear(x0) else 6       # translations + rotations
    keep = np.argsort(w2)[n_zero:]
    w, modes = np.sqrt(w2[keep]), modes[:, keep]
    print("Frequencies (cm-1):", np.round(w * HARTREE_CM, 1))

    # Width of the position distribution of each mass-weighted normal mode
    sigma = np.sqrt(1.0 / (2.0 * w))
    if temp > 0:
        sigma /= np.sqrt(np.tanh(w / (2.0 * KB * temp)))

    rng = np.random.default_rng(seed)
    q = rng.normal(size=(n_samples, len(w))) * sigma
    geoms = (x0.reshape(-1) + (q @ modes.T) / np.sqrt(m)).reshape(n_samples, -1, 3)

    out = f"wigner_geoms_T{temp:g}K_n{n_samples}.xyz"
    with open(out, "w") as f:
        for k, g in enumerate(geoms * BOHR, 1):
            f.write(f"{len(symbols)}\nWigner sample {k} (T = {temp:g} K, seed {seed})\n")
            for s, r in zip(symbols, g):
                f.write(f"{s:2s} {r[0]:18.12f} {r[1]:18.12f} {r[2]:18.12f}\n")
    print(f"Wrote {n_samples} geometries to {out}")


if __name__ == "__main__":
    main()
