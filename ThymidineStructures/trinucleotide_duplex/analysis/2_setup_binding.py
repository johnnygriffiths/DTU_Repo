#!/usr/bin/env python3
"""TRINUCLEOTIDE version. Write the strand calculations needed for the binding energetics of
Zubatiuk et al. 2013 (eqs 1-4, Tables 7-8), from the OPTIMISED duplex.

For every system/model with a finished duplex log, writes into
<system>/modelN/binding/:
  <name>_I_dupbasis.com    SP, strand I at duplex geometry, strand II as ghost
                           atoms (Bq): E_sp(I) in the duplex basis   -> eq 1
  <name>_II_dupbasis.com   same for strand II
  <name>_I_own.com         SP, strand I alone at duplex geometry (own basis)
  <name>_II_own.com                                                 -> eq 2
  <name>_I_opt.com         strand I relaxed in isolation + Freq (ZPE)
  <name>_II_opt.com        (start = duplex geometry)            -> eqs 2, 4

Strands: strand I = chain A (5'-A1 T2/X2 C3), strand II = chain B (5'-G1 A2 T3), each
with its methyl caps; in Na+ models each Na+ goes with the strand whose
phosphate it bridges, so every strand is neutral (charge -2 without Na+).
Method, dispersion, solvent and PCM settings are copied from the duplex
input, so all energies are at exactly the same level.

Usage
  python3 2_setup_binding.py                 # all systems/models with logs
  python3 2_setup_binding.py --source start  # TEST ONLY: from start geometries
"""
import argparse
import os
import re

import duplex_tools as dt

ap = argparse.ArgumentParser()
ap.add_argument('--systems', nargs='+', default=['control', 'analogue'])
ap.add_argument('--models', nargs='+', type=int, default=[1, 2, 3, 4])
ap.add_argument('--source', choices=['log', 'start'], default='log')
ap.add_argument('--outdir', default=None, help='override output folder (default <system>/modelN/binding)')
args = ap.parse_args()


def duplex_input(system, model):
    s = dt.SYSTEMS[system]
    return os.path.join(s['dir'], f'model{model}', f"{s['prefix']}{model}.com")


def parse_template(path):
    """link-0 lines, method part of the route, PCM read section"""
    txt = open(path).read()
    first = txt.split('--Link1--')[0]
    link0 = [l for l in first.splitlines() if l.startswith('%') and not l.lower().startswith('%chk')]
    route = next(l for l in first.splitlines() if l.startswith('#'))
    method = re.sub(r'\s(Opt|Freq|Int|Geom|Guess)(=\([^)]*\)|=\S+)?', '', ' ' + route[route.index(' '):])
    method = ' '.join(method.split())
    blocks = re.split(r'\n\s*\n', first.strip('\n'))
    pcm = blocks[3].strip() if len(blocks) > 3 and 'Read' in route else ''
    return link0, method, pcm


def geom_lines(d, real, ghost):
    out = []
    for i in range(len(d.el)):
        if i in real:
            sym = d.el[i]
        elif i in ghost:
            sym = f'{d.el[i]}-Bq'
        else:
            continue
        x = d.X[i]
        out.append(f' {sym:<6s} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}')
    return '\n'.join(out)


def strand_charge(d, idx):
    return -sum(d.el[i] == 'P' for i in idx) + sum(d.el[i] == 'Na' for i in idx)


def write_job(path, name, link0, routes, title, charge, geom, pcm):
    """routes: list of route lines; second+ are run as --Link1-- from the chk"""
    parts = []
    for k, rt in enumerate(routes):
        head = '\n'.join(link0 + [f'%chk={name}.chk', rt])
        if k == 0:
            body = f'{head}\n\n{title}\n\n{charge} 1\n{geom}\n\n'
        else:
            body = f'{head}\n\n'
        if pcm:
            body += pcm + '\n\n'
        parts.append(body)
    open(path, 'w').write('--Link1--\n'.join(parts))


for system in args.systems:
    for model in args.models:
        try:
            d, status = dt.load_structure(system, model, args.source)
        except (FileNotFoundError, ValueError) as e:
            print(f'skip {system} model {model}: {e}')
            continue
        tmpl = duplex_input(system, model)
        link0, method, pcm = parse_template(tmpl)
        s = dt.SYSTEMS[system]
        out = args.outdir or os.path.join(s['dir'], f'model{model}', 'binding')
        if args.source == 'start':
            out = args.outdir or os.path.join(dt.HERE, 'binding_TEST_start', system, f'model{model}')
        os.makedirs(out, exist_ok=True)
        base = f"{s['prefix']}{model}"
        A, B = set(d.strand('A')), set(d.strand('B'))
        qA, qB = strand_charge(d, A), strand_charge(d, B)
        sp = f'#p {method} SCF=Tight'
        written = []
        for tag, real, ghost, q in (('I', A, B, qA), ('II', B, A, qB)):
            name = f'{base}_{tag}_dupbasis'
            write_job(os.path.join(out, name + '.com'), name, link0, [sp],
                      f'{name}: strand {tag} at duplex geometry, other strand as ghost atoms (duplex basis)',
                      q, geom_lines(d, real, ghost), pcm)
            name = f'{base}_{tag}_own'
            write_job(os.path.join(out, name + '.com'), name, link0, [sp],
                      f'{name}: strand {tag} at duplex geometry, own basis',
                      q, geom_lines(d, real, set()), pcm)
            name = f'{base}_{tag}_opt'
            write_job(os.path.join(out, name + '.com'), name, link0,
                      [f'#p {method} Opt=(NoTrustUpdate,MaxStep=10)',
                       f'#p {method} Freq Geom=AllCheck Guess=Read'],
                      f'{name}: strand {tag} relaxed in isolation (start: duplex geometry)',
                      q, geom_lines(d, real, set()), pcm)
            written.append(f'{tag}: charge {q}, {len(real)} atoms')
        print(f'{system} model {model}: {status}')
        print(f'   method: {method}' + ('  (+ PCM read section)' if pcm else ''))
        print(f'   wrote 6 inputs to {os.path.relpath(out, dt.ROOT)}  [{"; ".join(written)}]')
