"""Write eT core-excitation (NEXAFS) inputs for every Wigner geometry.

One input per geometry and per edge, following the template of
CCSD/augpVDZ/{C,N}_NEXAFS_augpVDZ.inp (CVS-EOM-CCSD, dipole length).

Usage:
    python make_eT_inputs.py [geoms.xyz] [basis] [n_states] [output_dir]
"""
import os
import sys

TEMPLATE = """- do
  response

- memory
   available: 128

- method
   hf
   cc3

- solver cc es
   core excitation: {cores}
   singlet states: {n_states}

- cc response
   eom
   dipole length
   transition moments

- solver cholesky
   threshold: 1.0d-8

- geometry
units: angstrom
basis: {basis}
{geometry}
"""

# Core orbitals (energy ordered): 1 = N 1s, 2-4 = C 1s
EDGES = {"C": "{2,3,4}", "N": "{1}"}


def read_xyz_frames(path):
    lines = open(path).read().split("\n")
    frames, i = [], 0
    while i < len(lines) and lines[i].strip():
        nat = int(lines[i])
        frames.append("\n".join(l.rstrip() for l in lines[i + 2: i + 2 + nat]))
        i += nat + 2
    return frames


def main():
    xyz = sys.argv[1] if len(sys.argv) > 1 else "wigner_geoms_T0K_n100.xyz"
    basis = sys.argv[2] if len(sys.argv) > 2 else "aug-cc-pVDZ"
    n_states = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    out_root = sys.argv[4] if len(sys.argv) > 4 else "eT_inputs"

    frames = read_xyz_frames(xyz)
    for edge, cores in EDGES.items():
        outdir = os.path.join(out_root, edge)
        os.makedirs(outdir, exist_ok=True)
        for k, geometry in enumerate(frames, 1):
            name = os.path.join(outdir, f"{edge}_wigner_{k:03d}.inp")
            with open(name, "w") as f:
                f.write(TEMPLATE.format(cores=cores, n_states=n_states,
                                        basis=basis, geometry=geometry))
        print(f"Wrote {len(frames)} {edge}-edge inputs to {outdir}/")


if __name__ == "__main__":
    main()
