#!/usr/bin/env python3
"""STAGE B (final): write one Gaussian "opt=tight freq" input per conformer.

Usage:  python3 make_optfreq_inputs.py opt_ensemble.xyz
Output: ./optfreq/conf_000.com, conf_001.com, ...
Edit the settings below if needed.
"""
import os
import sys

ROUTE  = "opt=tight freq b3lyp/6-31G(d,p) EmpiricalDispersion=GD3BJ"
NPROC  = 8          # must match #BSUB -n / -lc
MEM    = "16GB"
CHARGE = 0
MULT   = 1
OUTDIR = "optfreq"

src = sys.argv[1] if len(sys.argv) > 1 else "opt_ensemble.xyz"
lines = [l for l in open(src).read().splitlines() if l.strip()]
os.makedirs(OUTDIR, exist_ok=True)

i = n = 0
while i < len(lines):
    nat = int(lines[i].split()[0])
    comment = lines[i + 1].strip()
    name = f"analogue3_cis_conf_{n:03d}"
    with open(f"{OUTDIR}/{name}.com", "w") as f:
        f.write(f"%nprocshared={NPROC}\n%mem={MEM}\n%chk={name}.chk\n#p {ROUTE}\n\n")
        f.write(f"{name}  {comment}\n\n{CHARGE} {MULT}\n")
        for a in lines[i + 2:i + 2 + nat]:
            s, x, y, z = a.split()[:4]
            f.write(f" {s:<2} {float(x):14.8f} {float(y):14.8f} {float(z):14.8f}\n")
        f.write("\n")
    i += nat + 2
    n += 1
print(f"Wrote {n} inputs to {OUTDIR}/  (route: #p {ROUTE})")
