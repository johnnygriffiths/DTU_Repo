#!/usr/bin/env python3
"""Write opt=tight freq inputs ONLY for conformers that are new in a re-run of CREGEN.

Use after adding more stage-1 optimisations (e.g. deoxy_conf_203-311) and re-running

    python3 2_extract_opt.py . -o deoxy_opt_geometries.xyz
    crest deoxy_ref.xyz --cregen deoxy_opt_geometries.xyz --T 8 --ewin 4 > deoxy_cregen_dft.out

Unlike 3_optfreq.py, this never renumbers or overwrites what is already in optfreq/.
Each structure in the new CREGEN ensemble is matched by SCF energy to
  * the stage-1 log it came from (comment lines of deoxy_opt_geometries.xyz), and
  * an existing optfreq input (energy on line 6 of optfreq/deoxy_conf_NNN.com).
Ensemble members with no optfreq match get new inputs, numbered on from the highest
existing one (deoxy_conf_037, 038, ...). Their title line records the stage-1 name.

Usage:
    python3 3b_optfreq_new.py            # dry run: report only, writes nothing
    python3 3b_optfreq_new.py --write    # write optfreq/deoxy_conf_NNN.com,
                                         # optfreq/deoxy_optfreq_new.list, optfreq/bsub_new.tmp
Options: --ensemble crest_ensemble.xyz  --geoms deoxy_opt_geometries.xyz  --optfreq-dir optfreq
"""
import argparse
import glob
import os
import re
import sys

# Same settings as 3_optfreq.py
ROUTE  = "opt=tight freq b3lyp/6-31G(d,p) EmpiricalDispersion=GD3BJ"
NPROC  = 8
MEM    = "16GB"
CHARGE = 0
MULT   = 1
PREFIX = "deoxy_conf"

TOL = 1e-7            # Eh (~6e-5 kcal/mol); CREGEN prints energies to 8 decimals
HARTREE_TO_KCAL = 627.509474


def read_xyz(path):
    """[(energy, rest_of_comment, atom_lines)] from a multi-structure xyz, energy = 1st token."""
    lines = open(path).read().splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        nat = int(lines[i].split()[0])
        comment = lines[i + 1].split()
        out.append((float(comment[0]), comment[1:], lines[i + 2:i + 2 + nat]))
        i += nat + 2
    return out


def existing_optfreq(d):
    """{name: energy} from line 6 of each optfreq .com ('deoxy_conf_NNN  <energy> ...')."""
    res = {}
    for path in sorted(glob.glob(os.path.join(d, f"{PREFIX}_[0-9][0-9][0-9].com"))):
        title = open(path).read().splitlines()[5].split()
        res[title[0]] = float(title[1])
    return res


def match(e, pool):
    """Names in pool {name: energy} within TOL of e."""
    return [n for n, x in pool.items() if abs(x - e) < TOL]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ensemble", default="crest_ensemble.xyz", help="CREGEN output")
    ap.add_argument("--geoms", default="deoxy_opt_geometries.xyz", help="2_extract_opt.py output")
    ap.add_argument("--optfreq-dir", default="optfreq")
    ap.add_argument("--write", action="store_true", help="write inputs (default: dry run)")
    args = ap.parse_args()

    ens = read_xyz(args.ensemble)
    stage1 = {c[0]: e for e, c, _ in read_xyz(args.geoms)}          # name -> energy
    done = existing_optfreq(args.optfreq_dir)
    if not done:
        sys.exit(f"No {PREFIX}_NNN.com in {args.optfreq_dir}/ - use 3_optfreq.py for a first run.")
    next_n = max(int(n.rsplit("_", 1)[1]) for n in done) + 1

    emin = ens[0][0]
    rows, new, problems = [], [], []
    matched_done = set()
    for k, (e, _, atoms) in enumerate(ens):
        s1 = match(e, stage1)
        of = match(e, done)
        if not s1:
            problems.append(f"ensemble #{k + 1} (E={e:.8f}): no stage-1 log matches this energy")
        if len(of) > 1:
            problems.append(f"ensemble #{k + 1} (E={e:.8f}): several optfreq matches {of}")
        s1name = "/".join(sorted(s1)) if s1 else "?"     # >1 = several starts reached the same minimum
        if of:
            matched_done.update(of)
            status, target = "done", of[0]
        else:
            target = f"{PREFIX}_{next_n:03d}"
            next_n += 1
            status = "NEW"
            new.append((target, e, s1name, atoms))
        rows.append((k + 1, (e - emin) * HARTREE_TO_KCAL, s1name, status, target))

    dropped = sorted(set(done) - matched_done)

    print(f"CREGEN ensemble: {len(ens)} structures; existing optfreq inputs: {len(done)}\n")
    print(f"{'#':>3} {'dE kcal/mol':>11}  {'stage-1 log(s)':<16} {'status':<6} optfreq name")
    for k, de, s1name, status, target in rows:
        print(f"{k:>3} {de:11.3f}  {s1name:<16} {status:<6} {target}")
    print(f"\nNew conformers needing opt=tight freq: {len(new)}")
    if ens[0][0] < min(done.values()) - TOL:
        print("NOTE: the lowest structure is NEW - the global minimum changes; all dE in the summary will shift.")
    if dropped:
        print(f"\nWARNING: {len(dropped)} existing optfreq conformer(s) are NOT in the new ensemble "
              f"(replaced by a lower duplicate, or pushed out of the window): {', '.join(dropped)}")
        print("  Check before using them in the summary.")
    if problems:
        print("\nWARNING: energy-matching problems:")
        for p in problems:
            print("  " + p)

    if not args.write:
        print("\nDry run - nothing written. Re-run with --write.")
        return
    if not new:
        print("Nothing to write.")
        return

    d = args.optfreq_dir
    for target, e, s1name, atoms in new:
        path = os.path.join(d, f"{target}.com")
        if os.path.exists(path):
            sys.exit(f"{path} exists - refusing to overwrite.")
    for target, e, s1name, atoms in new:
        with open(os.path.join(d, f"{target}.com"), "w") as f:
            f.write(f"%nprocshared={NPROC}\n%mem={MEM}\n%chk={target}.chk\n#p {ROUTE}\n\n")
            f.write(f"{target}  {e:.8f}  stage1={s1name}\n\n{CHARGE} {MULT}\n")
            for a in atoms:
                s, x, y, z = a.split()[:4]
                f.write(f" {s:<2} {float(x):14.8f} {float(y):14.8f} {float(z):14.8f}\n")
            f.write("\n")
    lst = os.path.join(d, "deoxy_optfreq_new.list")
    with open(lst, "w") as f:
        f.writelines(f"{t}.com\n" for t, *_ in new)
    print(f"\nWrote {len(new)} inputs ({new[0][0]} ... {new[-1][0]}) and {lst}")

    tmpl = os.path.join(d, "bsub.tmp")
    if os.path.exists(tmpl):
        txt = open(tmpl).read()
        txt = re.sub(r'#BSUB -J "deoxy_optfreq\[1-\d+\]', f'#BSUB -J "deoxy_optfreq_new[1-{len(new)}]', txt)
        txt = txt.replace("deoxy_optfreq.list", "deoxy_optfreq_new.list")
        with open(os.path.join(d, "bsub_new.tmp"), "w") as f:
            f.write(txt)
        print(f"Wrote {d}/bsub_new.tmp (array 1-{len(new)}, reads deoxy_optfreq_new.list) - submit with: bsub < bsub_new.tmp")


if __name__ == "__main__":
    main()
