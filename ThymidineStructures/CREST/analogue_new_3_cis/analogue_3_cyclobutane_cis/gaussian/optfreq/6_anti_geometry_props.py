#!/usr/bin/env python3
"""Geometry table (paper's Table 8 layout) for the lowest ANTI conformers, read from Gaussian opt-freq logs.

Usage:
    python3 6_anti_geometry_props.py optfreq                    # reads optfreq/*.log, tabulates the 3 lowest-G anti conformers
    python3 6_anti_geometry_props.py optfreq --top 1            # only the lowest one
    python3 6_anti_geometry_props.py optfreq --by E             # lowest SCF energy instead  (E | G | EZPE)
    python3 6_anti_geometry_props.py optfreq --with-paper       # add the paper's Thy (isolated) B3LYP column, conformer I (II)
    python3 6_anti_geometry_props.py optfreq -o anti_min        # also write anti_min.csv

Selection
    anti = |chi| > 90 deg, chi = O4'-C1'-N1-C2 (change with --anti-cut). Conformers with imaginary frequencies
    are ignored. The --top lowest conformers (default 3; ranked by G unless --by says otherwise) among the rest
    get one column each, with a row giving their energy relative to the lowest. How many syn conformers were left
    out, and the lowest of them, is printed under the table.

Rows (same definitions as the paper's Table 8)
    beta   H5'-O5'-C5'-C4'
    gamma  O5'-C5'-C4'-C3'   and   O5'-C5'-C4'-O4'      (the paper lists the two values)
    chi    O4'-C1'-N1-C2     and   O4'-C1'-N1-C6        (the paper lists the two values)
    delta  C5'-C4'-C3'-O3'
    nu0-nu4, P, nu_max, furanose pucker
P is given in the paper's form, arctan of the Altona-Sundaralingam expression (range -90 to 90), with
nu_max = |nu2 / cos P|; the full-circle P (0-360, used in the CSV from 4_extract_optfreq.py) and its endo/exo name
are printed under the table. The pucker in the table is that endo/exo name, not the paper's twist symbol.

A row gives each conformer's Boltzmann population (%) within the anti ensemble, from the --by energy at the
logs' temperature, normalised over ALL anti conformers (so --top 100 lists the whole distribution).

This script reads logs, prints, and writes a CSV only with -o; the parsing and torsion code is imported from 4_extract_optfreq.py
(or extract_optfreq.py), which must be in the same folder, or given with --extractor.
"""
import argparse
import csv
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load_extractor(path=None):
    """Import the parsing/torsion code from the extraction script (its name starts with a digit, so load by path)."""
    import importlib.util
    cands = [path] if path else [os.path.join(HERE, n) for n in ("4_extract_optfreq.py", "extract_optfreq.py")]
    for p in cands:
        if p and os.path.isfile(p):
            spec = importlib.util.spec_from_file_location("extractor", p)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    sys.exit("Could not find 4_extract_optfreq.py (or extract_optfreq.py) next to this script. "
             "Give its path with --extractor.")


EX = load_extractor(next((sys.argv[i + 1] for i, a in enumerate(sys.argv[:-1]) if a == "--extractor"), None))
HARTREE_TO_KCAL, dihedral, find_sugar_atoms = EX.HARTREE_TO_KCAL, EX.dihedral, EX.find_sugar_atoms
parse_log, torsions_and_P, build_graph = EX.parse_log, EX.torsions_and_P, EX.build_graph

# paper, Table 8, "Thy (isolated)" B3LYP/6-31G**: conformer I (conformer II)
PAPER = {
    "beta": "69.5 (176.2)",
    "gamma1": "61.4 (51.3)", "gamma2": "-57.7 (-68.8)",
    "chi1": "-119.1 (-129.9)", "chi2": "56.4 (48.8)",
    "delta": "130.3 (142.7)",
    "nu0": "-34.0 (-19.7)", "nu1": "37.9 (33.1)", "nu2": "-27.6 (-33.2)", "nu3": "8.7 (22.7)", "nu4": "15.8 (-2.0)",
    "P": "-42.92 (-15.38)", "numax": "37.69 (34.43)",
    "pucker": "2_1T (2E)",
}


def base_c6(atoms, ix):
    """C6: the carbon bonded to N1 that is neither C1' nor C2."""
    adj = build_graph(atoms)
    c = [n for n in adj[ix["N1"]] if atoms[n][0] == "C" and n not in (ix["C1'"], ix["C2"])]
    return c[0] if len(c) == 1 else None


def measure(atoms):
    ix = find_sugar_atoms(atoms)
    need = ["O4'", "C1'", "C2'", "C3'", "C4'", "C5'", "X5'", "X3'", "N1", "C2", "H5'"]
    miss = [k for k in need if ix.get(k) is None]
    if miss:
        raise ValueError("could not find: " + ", ".join(miss))
    c6 = base_c6(atoms, ix)
    if c6 is None:
        raise ValueError("could not find base C6")
    xyz = [a[1:] for a in atoms]
    t = lambda a, b, c, d: dihedral(xyz[a], xyz[b], xyz[c], xyz[d])
    g = torsions_and_P(atoms, ix)                       # nu0-nu4, full-circle P, chi, beta, gamma, delta ...
    num = (g["nu4"] + g["nu1"]) - (g["nu3"] + g["nu0"])
    den = 2 * g["nu2"] * (math.sin(math.radians(36)) + math.sin(math.radians(72)))
    p_paper = math.degrees(math.atan(num / den)) if den != 0 else 90.0       # arctan, -90..90
    r = {
        "beta": t(ix["H5'"], ix["X5'"], ix["C5'"], ix["C4'"]),
        "gamma1": t(ix["X5'"], ix["C5'"], ix["C4'"], ix["C3'"]),
        "gamma2": t(ix["X5'"], ix["C5'"], ix["C4'"], ix["O4'"]),
        "chi1": t(ix["O4'"], ix["C1'"], ix["N1"], ix["C2"]),
        "chi2": t(ix["O4'"], ix["C1'"], ix["N1"], c6),
        "delta": t(ix["C5'"], ix["C4'"], ix["C3'"], ix["X3'"]),
        "nu0": g["nu0"], "nu1": g["nu1"], "nu2": g["nu2"], "nu3": g["nu3"], "nu4": g["nu4"],
        "P": p_paper, "P_full": g["P"],
        "numax": abs(g["nu2"] / math.cos(math.radians(p_paper))) if abs(math.cos(math.radians(p_paper))) > 1e-6 else float("nan"),
        "pucker": g["pucker"],
    }
    return r, ix, c6


ROWS = [
    ("Exocyclic torsion angles", None, None),
    ("beta (H5'-O5'-C5'-C4')", "beta", ".1f"),
    ("gamma (O5'-C5'-C4'-C3')", "gamma1", ".1f"),
    ("gamma (O5'-C5'-C4'-O4')", "gamma2", ".1f"),
    ("chi (O4'-C1'-N1-C2)", "chi1", ".1f"),
    ("chi (O4'-C1'-N1-C6)", "chi2", ".1f"),
    ("delta (C5'-C4'-C3'-O3')", "delta", ".1f"),
    ("Endocyclic torsion angles", None, None),
    ("nu0 (C4'-O4'-C1'-C2')", "nu0", ".1f"),
    ("nu1 (O4'-C1'-C2'-C3')", "nu1", ".1f"),
    ("nu2 (C1'-C2'-C3'-C4')", "nu2", ".1f"),
    ("nu3 (C2'-C3'-C4'-O4')", "nu3", ".1f"),
    ("nu4 (C3'-C4'-O4'-C1')", "nu4", ".1f"),
    ("P (arctan form, as in paper)", "P", ".2f"),
    ("nu_max = |nu2/cos P|", "numax", ".2f"),
    ("furanose pucker (endo/exo name)", "pucker", None),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logdir", nargs="?", default=".")
    ap.add_argument("--by", choices=["E", "G", "EZPE"], default="G", help="energy used for the ranking (default G)")
    ap.add_argument("--top", type=int, default=3, help="number of lowest anti conformers to tabulate (default 3)")
    ap.add_argument("--anti-cut", type=float, default=90.0, help="anti means |chi| greater than this, in degrees (default 90)")
    ap.add_argument("--with-paper", action="store_true", help="add the paper's Thy (isolated) B3LYP column, conformer I (II)")
    ap.add_argument("-o", "--out", default=None, help="also write <out>.csv")
    ap.add_argument("--extractor", default=None, help="path to 4_extract_optfreq.py (default: looked for next to this script)")
    args = ap.parse_args()

    logs = sorted(glob.glob(os.path.join(args.logdir, "*.log")))
    if not logs:
        sys.exit(f"No .log files in {args.logdir}")
    rows, skipped, imag, syn = [], [], [], []
    for p in logs:
        name = os.path.splitext(os.path.basename(p))[0]
        d, why = parse_log(p)
        if d is None:
            skipped.append((name, why))
            continue
        d["name"] = name
        try:
            d["geo"], _, _ = measure(d["atoms"])
        except (ValueError, StopIteration) as e:
            skipped.append((name, f"geometry analysis failed ({e})"))
            continue
        if d["nimag"] > 0:
            imag.append(name)
        elif abs(d["geo"]["chi1"]) > args.anti_cut:
            rows.append(d)
        else:
            syn.append(d)
    if not rows:
        sys.exit("No anti conformer without imaginary frequencies was found "
                 f"({len(syn)} syn, {len(imag)} with imaginary frequencies, {len(skipped)} skipped).")

    key = args.by
    rows = [r for r in rows if r[key] is not None]
    rows.sort(key=lambda d: d[key])
    picks = rows[:max(1, args.top)]
    best = picks[0]
    for d in picks:
        d["rel"] = (d[key] - best[key]) * HARTREE_TO_KCAL
    # Boltzmann populations over ALL anti conformers (not just the --top shown), from the --by energy
    kT = EX.KB * rows[0].get("T", 298.15)
    wts = [math.exp(-(d[key] - best[key]) * HARTREE_TO_KCAL / kT) for d in rows]
    Z = sum(wts)
    for d, wt in zip(rows, wts):
        d["pop"] = 100 * wt / Z

    w0 = max(max(len(r[0]) for r in ROWS), len(f"Boltzmann population among anti, from {args.by} (%)")) + 4
    wc = max(max(len(d["name"]) for d in picks), 12) + 2
    head = ["parameter"] + [d["name"] for d in picks] + (["paper Thy (isolated), I (II)"] if args.with_paper else [])
    print("parameter".ljust(w0) + "".join(d["name"].ljust(wc) for d in picks) + ("paper Thy (isolated), I (II)" if args.with_paper else ""))
    print("-" * (w0 + wc * len(picks) + (30 if args.with_paper else 0)))
    csv_rows = []
    rel_label = f"d{args.by} relative to lowest (kcal/mol)"
    line = f"{rel_label:<{w0}}" + "".join(f"{d['rel']:<{wc}.2f}" for d in picks)
    print(line.rstrip())
    csv_rows.append([rel_label] + [f"{d['rel']:.2f}" for d in picks] + (["-"] if args.with_paper else []))
    pop_label = f"Boltzmann population among anti, from {args.by} (%)"
    print((f"{pop_label:<{w0}}" + "".join(f"{d['pop']:<{wc}.1f}" for d in picks)).rstrip())
    csv_rows.append([pop_label] + [f"{d['pop']:.2f}" for d in picks] + (["-"] if args.with_paper else []))
    for label, k, f in ROWS:
        if k is None:
            print(label)
            continue
        vals = [d["geo"][k] if f is None else format(d["geo"][k], f) for d in picks]
        line = f"  {label:<{w0 - 2}}" + "".join(f"{v:<{wc}}" for v in vals)
        if args.with_paper:
            line += PAPER[k]
        print(line.rstrip())
        csv_rows.append([label] + vals + ([PAPER[k]] if args.with_paper else []))

    unit = {"E": "SCF energy", "G": "Gibbs free energy", "EZPE": "energy + ZPE"}[args.by]
    print(f"\n{len(picks)} lowest {unit} of {len(rows)} anti conformers with no imaginary frequencies "
          f"(anti = |chi| > {args.anti_cut:g} deg); relative energies in kcal/mol")
    for d in picks:
        print(f"  {d['name']}: full-circle P = {d['geo']['P_full']:.1f} deg  "
              f"(the paper's P is this value taken modulo 180 into -90..90)")
    shown = sum(d["pop"] for d in picks)
    print(f"  Boltzmann populations ({kT / EX.KB:.2f} K) are normalised over all {len(rows)} anti conformers; "
          f"the {len(picks)} shown hold {shown:.1f} %")
    if len(picks) < args.top:
        print(f"  only {len(picks)} anti conformers available")
    if syn:
        ls = min((d for d in syn if d[key] is not None), key=lambda d: d[key], default=None)
        extra = f"; lowest syn ({ls['name']}) is {(ls[key] - best[key]) * HARTREE_TO_KCAL:+.2f} kcal/mol relative to {best['name']}" if ls else ""
        print(f"  {len(syn)} syn conformers excluded{extra}")
    if imag:
        print(f"  excluded for imaginary frequencies: {', '.join(imag)}")
    for n, why in skipped:
        print(f"  skipped {n}: {why}")

    if args.out:
        with open(args.out + ".csv", "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(csv_rows)
        print(f"Wrote {args.out}.csv")


if __name__ == "__main__":
    main()
