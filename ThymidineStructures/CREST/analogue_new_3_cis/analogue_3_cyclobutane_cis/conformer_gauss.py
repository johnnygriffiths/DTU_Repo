#!/usr/bin/env python3
"""Split a multi-structure xyz file (e.g. crest_ensemble.xyz) into Gaussian .com inputs.

Example:
    python3 xyz2gjf.py crest_ensemble.xyz -o stage1
    python3 xyz2gjf.py stage1_opt.xyz -r "opt freq wB97XD/6-311+G(d,p)" -o final --nproc 16 --mem 32GB
"""
import argparse
import os
import sys


def read_xyz(path):
    """Return a list of (comment, [(symbol, x, y, z), ...]) for each structure."""
    with open(path) as fh:
        lines = [l for l in fh.read().splitlines()]
    structs, i = [], 0
    while i < len(lines):
        if not lines[i].strip():          # skip stray blank lines
            i += 1
            continue
        nat = int(lines[i].split()[0])
        comment = lines[i + 1].strip()
        atoms = []
        for l in lines[i + 2:i + 2 + nat]:
            s, x, y, z = l.split()[:4]
            atoms.append((s, float(x), float(y), float(z)))
        if len(atoms) != nat:
            sys.exit(f"Structure {len(structs)} is truncated (expected {nat} atoms, got {len(atoms)}).")
        structs.append((comment, atoms))
        i += nat + 2
    return structs


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xyz", nargs="?", default="crest_ensemble.xyz", help="multi-structure xyz file")
    p.add_argument("-r", "--route", default="opt b3lyp/6-31G(d,p) EmpiricalDispersion=GD3BJ",
                   help="route section, without the leading '#p'")
    p.add_argument("-o", "--outdir", default="gaussian", help="output directory (created if needed)")
    p.add_argument("-p", "--prefix", default="conf", help="file name prefix")
    p.add_argument("-c", "--charge", type=int, default=0)
    p.add_argument("-m", "--mult", type=int, default=1)
    p.add_argument("--nproc", type=int, default=8, help="%%nprocshared (match your LSF -n)")
    p.add_argument("--mem", default="16GB", help="%%mem")
    p.add_argument("--ext", default="com", help="input file extension")
    p.add_argument("--max", type=int, default=None, help="only write the first N structures")
    args = p.parse_args()

    structs = read_xyz(args.xyz)
    if args.max:
        structs = structs[:args.max]
    os.makedirs(args.outdir, exist_ok=True)

    width = max(3, len(str(len(structs) - 1)))
    for n, (comment, atoms) in enumerate(structs):
        name = f"analogue3_cis_{args.prefix}_{n:0{width}d}"
        with open(os.path.join(args.outdir, f"{name}.{args.ext}"), "w") as f:
            f.write(f"%nprocshared={args.nproc}\n")
            f.write(f"%mem={args.mem}\n")
            f.write(f"%chk={name}.chk\n")
            f.write(f"#p {args.route}\n\n")
            f.write(f"{name}  {comment}\n\n")       # title line keeps the xtb energy for reference
            f.write(f"{args.charge} {args.mult}\n")
            for s, x, y, z in atoms:
                f.write(f" {s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n")
            f.write("\n")                           # Gaussian needs a blank line at the end

    print(f"Wrote {len(structs)} inputs ({args.prefix}_{0:0{width}d}.{args.ext} ... "
          f"{args.prefix}_{len(structs) - 1:0{width}d}.{args.ext}) to {args.outdir}/")


if __name__ == "__main__":
    main()
