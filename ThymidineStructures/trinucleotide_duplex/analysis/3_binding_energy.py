#!/usr/bin/env python3
"""Binding energetics of the TRINUCLEOTIDE duplexes, Zubatiuk et al. 2013 eqs 1-4 / Table 7.

Needs the duplex logs and the strand logs written by 2_setup_binding.py
(<system>/modelN/binding/*.log). Missing pieces are shown as '-'.

  dE_int  = E(duplex) - E_sp(I; duplex basis) - E_sp(II; duplex basis)      eq 1
            (counterpoise corrected, strands at the duplex geometry)
  BSSE    = [E_sp(I; own) - E_sp(I; duplex basis)] + [same for II]
  dE_r(X) = E_sp(X; own basis, duplex geometry) - E_min(X)                   eq 2
  dE_bind = dE_int + dE_r(I) + dE_r(II)                                      eq 3
  dH_0K   = [E+ZPE](duplex) - [E+ZPE](I, relaxed) - [E+ZPE](II, relaxed)     eq 4
All in kcal/mol, reported per base pair (/3, as the paper) and in total.
E(duplex), ZPE(duplex) come from the separate <name>_freq.log if present, else from the last
link (Freq) of the duplex log.

Note on eq 2: the paper writes dE_r = E_sp - E_min without naming the basis of
E_sp. The own-basis E_sp is used here (standard counterpoise-with-deformation
scheme); with the duplex-basis E_sp the BSSE correction would cancel out of
dE_bind. Both E_sp values are in the CSV, so either can be recomputed.

Usage: python3 3_binding_energy.py [--systems ...] [--models ...]
Writes results/binding_energies.md and results/binding_energies.csv
"""
import argparse
import csv
import glob
import os

import duplex_tools as dt

ap = argparse.ArgumentParser()
ap.add_argument('--systems', nargs='+', default=['control', 'analogue'])
ap.add_argument('--models', nargs='+', type=int, default=[1, 2, 3, 4])
args = ap.parse_args()
K = dt.HARTREE2KCAL
OUT = os.path.join(dt.HERE, 'results')
os.makedirs(OUT, exist_ok=True)


def job(path):
    """(final SCF energy, ZPE, n_imag, ok-flag, note) or None"""
    if not path or not os.path.exists(path):
        return None
    i = dt.read_gaussian_log(path)
    ok = i['n_normal'] == i['n_links'] and not i['error'] and i['scf']
    note = []
    if not ok:
        note.append(f"{os.path.basename(path)}: {i['n_normal']}/{i['n_links']} links normal")
    if i['n_imag']:
        note.append(f"{os.path.basename(path)}: {i['n_imag']} imaginary freq")
    return dict(E=i['scf'][-1] if i['scf'] else None, zpe=i['zpe'], n_imag=i['n_imag'], ok=ok, note=note)


def binding_log(system, model, tag):
    s = dt.SYSTEMS[system]
    p = os.path.join(s['dir'], f'model{model}', 'binding', f"{s['prefix']}{model}_{tag}.log")
    hits = sorted(glob.glob(p))
    return hits[-1] if hits else None


rows, notes = [], []
for system in args.systems:
    for model in args.models:
        # E and ZPE of the duplex at the optimised geometry: separate Freq log if it
        # exists, otherwise the (combined opt+freq) duplex log
        D = job(dt.find_log(system, model, 'freq') or dt.find_log(system, model))
        parts = {tag: job(binding_log(system, model, tag))
                 for tag in ['I_dupbasis', 'II_dupbasis', 'I_own', 'II_own', 'I_opt', 'II_opt']}
        for j in [D] + list(parts.values()):
            if j:
                notes += [f'{system} M{model}: {n}' for n in j['note']]
        g = lambda j, k='E': (j[k] if j and j['ok'] else None)
        E_D, Z_D = g(D), g(D, 'zpe')
        EIdb, EIIdb = g(parts['I_dupbasis']), g(parts['II_dupbasis'])
        EIo, EIIo = g(parts['I_own']), g(parts['II_own'])
        EIm, EIIm = g(parts['I_opt']), g(parts['II_opt'])
        ZI, ZII = g(parts['I_opt'], 'zpe'), g(parts['II_opt'], 'zpe')

        def calc(fn, *xs):
            return None if any(x is None for x in xs) else fn(*xs)
        dEint = calc(lambda a, b, c: (a - b - c) * K, E_D, EIdb, EIIdb)
        bsse = calc(lambda a, b, c, e: ((a - b) + (c - e)) * K, EIo, EIdb, EIIo, EIIdb)
        dErI = calc(lambda a, b: (a - b) * K, EIo, EIm)
        dErII = calc(lambda a, b: (a - b) * K, EIIo, EIIm)
        dEbind = calc(lambda a, b, c: a + b + c, dEint, dErI, dErII)
        dH = calc(lambda e, z, a, za, b, zb: ((e + z) - (a + za) - (b + zb)) * K, E_D, Z_D, EIm, ZI, EIIm, ZII)
        rows.append(dict(system=system, model=model, E_duplex=E_D, ZPE_duplex=Z_D,
                         E_I_dupbasis=EIdb, E_II_dupbasis=EIIdb, E_I_own=EIo, E_II_own=EIIo,
                         E_I_min=EIm, E_II_min=EIIm, ZPE_I=ZI, ZPE_II=ZII,
                         dE_int=dEint, BSSE=bsse, dE_r_I=dErI, dE_r_II=dErII, dE_bind=dEbind, dH_0K=dH))

with open(os.path.join(OUT, 'binding_energies.csv'), 'w', newline='') as fh:
    cw = csv.DictWriter(fh, fieldnames=list(rows[0]))
    cw.writeheader()
    cw.writerows(rows)

f = lambda x, n=dt.NBP: '-' if x is None else f'{x / n:.1f}'
L = ['# Binding energetics (Zubatiuk et al. 2013, eqs 1-4, Table 7 layout)\n',
     'kcal/mol **per base pair** (total / 3). dE_int is counterpoise corrected; dE_bind and dH_0K '
     'exclude / include ZPE as in the paper. Strand I = 5\'-A1 T2(X2) C3, strand II = 5\'-G1 A2 T3. '
     'Missing calculations: \'-\'.\n',
     '| System | Model | dE_int (BSSE) | BSSE | dE_r (I) | dE_r (II) | dE_bind | dH_0K |',
     '|---|---|---|---|---|---|---|---|']
for r in rows:
    L.append(f"| {dt.SYSTEMS[r['system']]['label']} | {r['model']} ({dt.MODELS[r['model']]['desc']}) | "
             f"{f(r['dE_int'])} | {f(r['BSSE'])} | {f(r['dE_r_I'])} | {f(r['dE_r_II'])} | "
             f"{f(r['dE_bind'])} | {f(r['dH_0K'])} |")
L.append('')
by = {(r['system'], r['model']): r for r in rows}
common = [m for m in args.models if ('control', m) in by and ('analogue', m) in by]
if common:
    L += ['## Analogue minus control (kcal/mol per base pair)\n',
          '| Model | ddE_int | ddE_bind | ddH_0K |', '|---|---|---|---|']
    for m in common:
        a, c = by[('analogue', m)], by[('control', m)]
        dd = lambda k: '-' if a[k] is None or c[k] is None else f'{(a[k] - c[k]) / dt.NBP:+.2f}'
        L.append(f'| {m} | {dd("dE_int")} | {dd("dE_bind")} | {dd("dH_0K")} |')
    L.append('\nPer-base-pair values spread the difference over all 4 pairs; '
             'multiply by 3 for the whole-duplex difference caused by the single modification.\n')
L.append('Paper reference (M06-2X/6-31G(d,p), d(ApApA) trimer, per bp): dE_int 16.6 / -16.7 / -9.5 / -10.2, '
         'dE_bind 22.9 / -12.8 / -7.3 / -6.5, dH_0K 18.3 / -16.7 / -9.0 / -9.2 (Models 1-4).\n')
if notes:
    L += ['## Warnings\n'] + [f'- {n}' for n in notes]
open(os.path.join(OUT, 'binding_energies.md'), 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
