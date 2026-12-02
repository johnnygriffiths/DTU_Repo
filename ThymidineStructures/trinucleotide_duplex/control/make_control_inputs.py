#!/usr/bin/env python3
"""Control d(ATC).d(GAT) trinucleotide duplex: methyl caps, Na+ counter-ions and
Gaussian inputs for Zubatiuk-style Models 1-4. Same protocol as the tetramer
(../../tetranucleotide_duplex/control, MODELS_README.txt).

Input : duplex_H.pdb   (psfgen/CHARMM36 output of build_duplex_H.tcl; 5'/3'-OH ends)
Output: duplex_H_OMe.xyz       methyl-capped, anion (Models 1, 3)
        duplex_H_OMe_Na.xyz    + one Na+ per phosphate (Models 2, 4)
        atom_labels.txt        chain resid resname atom for every atom (analysis)
        modelN/atc_duplex_modelN.com       loose opt -> default opt
        modelN/atc_duplex_modelN_freq.com  Freq on the optimised geometry (%OldChk)
"""
import os
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREFIX = 'atc_duplex_model'
METHOD = 'B3LYP/6-31G(d,p) EmpiricalDispersion=GD3BJ'
PCM_ROUTE = 'SCRF=(IEFPCM,Solvent=Water,Read)'
PCM_READ = 'Radii=Pauling\nOFac=0.8\nRMin=0.5\n'
LINK0 = '%nprocshared=16\n%mem=64GB\n'       # %mem = job total; keep the LSF reservation above it
Z = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'Na': 11, 'P': 15}


def u(v):
    return v / np.linalg.norm(v)


def rot(v, k, a):
    k = u(k)
    return v * np.cos(a) + np.cross(k, v) * np.sin(a) + k * np.dot(k, v) * (1 - np.cos(a))


def angle(a, b, c):
    return np.degrees(np.arccos(np.clip(np.dot(u(a - b), u(c - b)), -1, 1)))


def write_xyz(path, el, X, comment):
    with open(path, 'w') as f:
        f.write(f'{len(el)}\n{comment}\n')
        for e, x in zip(el, X):
            f.write(f'{e:2s} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}\n')


# ------------------------------------------------------------------ read
A = [l for l in open(os.path.join(HERE, 'duplex_H.pdb')) if l.startswith('ATOM')]
el = [l[76:78].strip() for l in A]
X = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in A])
lab = [(l[21], int(l[22:26]), l[17:21].strip(), l[12:16].strip()) for l in A]
idx = {(c, r, n): i for i, (c, r, rn, n) in enumerate(lab)}
report = [f'read duplex_H.pdb: {len(el)} atoms {dict(Counter(el))}']

# ------------------------------------------------------------------ caps
# replace each terminal hydroxyl H (H5T on O5', H3T on O3') by CH3: C-O 1.42 A,
# C-O-C 112 deg, methyl staggered; C-O torsion scanned to maximise the closest contact
caps = []
for (c, r, rn, n) in lab:
    if n in ('H5T', 'H3T'):
        caps.append((c, r, rn, n, "O5'" if n == 'H5T' else "O3'", "C5'" if n == 'H5T' else "C3'"))
drop = {idx[(c, r, n)] for c, r, rn, n, _, _ in caps}
keep = [i for i in range(len(el)) if i not in drop]
new_el, new_X, new_lab = [], [], []
for c, r, rn, hn, on, cn in caps:
    O, C, H = X[idx[(c, r, on)]], X[idx[(c, r, cn)]], X[idx[(c, r, hn)]]
    others = X[[i for i in keep if i not in (idx[(c, r, on)], idx[(c, r, cn)])]]
    axis = O - C
    perp = u((H - O) - np.dot(H - O, u(axis)) * u(axis))
    best = None
    for tor in np.radians(np.arange(0, 360, 5)):
        d = u(np.cos(np.radians(68)) * u(axis) + np.sin(np.radians(68)) * rot(perp, axis, tor))
        Cm = O + 1.42 * d
        ax = d
        p2 = u(u(C - O) - np.dot(u(C - O), ax) * ax)
        w = np.cross(ax, p2)
        t = np.radians(70.53)
        Hs = [Cm + 1.09 * (np.cos(t) * ax + np.sin(t) * (np.cos(p) * p2 + np.sin(p) * w))
              for p in np.radians([180, 60, -60])]
        mH = min(np.linalg.norm(others - h, axis=1).min() for h in Hs)
        mC = np.linalg.norm(others - Cm, axis=1).min()
        score = min(mH, mC - 0.6)
        if best is None or score > best[0]:
            best = (score, Cm, Hs, mH, mC)
    _, Cm, Hs, mH, mC = best
    end = '5' if hn == 'H5T' else '3'
    new_el += ['C', 'H', 'H', 'H']
    new_X += [Cm] + Hs
    new_lab += [(c, r, rn, f'C{end}T')] + [(c, r, rn, f'H{end}T{k}') for k in (1, 2, 3)]
    report.append(f'cap {c}{r} {on}-CH3: C-O-C {angle(C, O, Cm):.1f} deg, '
                  f'closest H..X {mH:.2f} A, C..X {mC:.2f} A')
el2 = [el[i] for i in keep] + new_el
X2 = np.vstack([X[keep], np.array(new_X)])
lab2 = [lab[i] for i in keep] + new_lab

# checks: valence and closest non-bonded H..H
D = np.linalg.norm(X2[:, None] - X2[None], axis=2)
np.fill_diagonal(D, 99)
cut = lambda a, b: 1.2 if 'H' in (a, b) else (1.8 if 'P' in (a, b) else 1.65)
val = {'C': 4, 'N': 3, 'O': 2, 'P': 4, 'H': 1}
n2 = len(el2)
bonds = [[k for k in range(n2) if D[i, k] < cut(el2[i], el2[k])] for i in range(n2)]
bad = [i for i in range(n2) if len(bonds[i]) > val[el2[i]] or (el2[i] == 'H' and len(bonds[i]) != 1)]
assert not bad, [lab2[i] for i in bad]
report.append(f'capped: {n2} atoms {dict(Counter(el2))}, valence problems 0')

# ------------------------------------------------------------------ Na+
Na, Na_lab = [], []
for p in [i for i in range(n2) if el2[i] == 'P']:
    nonb = [k for k in bonds[p] if el2[k] == 'O' and len(bonds[k]) == 1]
    assert len(nonb) == 2
    a, b = X2[nonb[0]], X2[nonb[1]]
    M = (a + b) / 2
    h = np.sqrt(2.4 ** 2 - (np.linalg.norm(a - b) / 2) ** 2)
    Na.append(M + h * u(M - X2[p]))
    Na_lab.append(lab2[p][:3] + ('NA',))
Na = np.array(Na)
el3 = el2 + ['Na'] * len(Na)
X3 = np.vstack([X2, Na])
lab3 = lab2 + Na_lab
dNa = min(np.linalg.norm(X2 - n, axis=1)[[k for k in range(n2) if el2[k] != 'O']].min() for n in Na)
report.append(f'Na+: {len(Na)} ions, 2.40 A from both non-bridging O; closest Na..non-O {dNa:.2f} A')

for tag, e_, q in (('anion', el2, -len(Na)), ('Na', el3, 0)):
    ne = sum(Z[a] for a in e_) - q
    report.append(f'[{tag}] {len(e_)} atoms, charge {q}: {ne} electrons '
                  f"({'even -> singlet' if ne % 2 == 0 else 'ODD'})")

write_xyz(os.path.join(HERE, 'duplex_H_OMe.xyz'), el2, X2,
          f"d(ATC).d(GAT) B-DNA, OCH3 caps, charge {-len(Na)} mult 1")
write_xyz(os.path.join(HERE, 'duplex_H_OMe_Na.xyz'), el3, X3,
          f"d(ATC).d(GAT) B-DNA, OCH3 caps, {len(Na)} Na+, charge 0 mult 1")
with open(os.path.join(HERE, 'atom_labels.txt'), 'w') as f:
    f.write('# index element chain resid resname atom  (Na-model order; anion = first '
            f'{n2} atoms)\n')
    for i, (e_, l_) in enumerate(zip(el3, lab3)):
        f.write(f'{i+1} {e_} {l_[0]} {l_[1]} {l_[2]} {l_[3]}\n')

# ------------------------------------------------------------------ inputs
MODELS = {1: (False, False, 'anion, vacuum'), 2: (True, False, f'{len(Na)} Na+, vacuum'),
          3: (False, True, 'anion, IEFPCM water'), 4: (True, True, f'{len(Na)} Na+, IEFPCM water')}
for m, (na, pcm, desc) in MODELS.items():
    e_, x_ = (el3, X3) if na else (el2, X2)
    q = 0 if na else -len(Na)
    name = f'{PREFIX}{m}'
    scrf = f' {PCM_ROUTE}' if pcm else ''
    rd = (PCM_READ + '\n') if pcm else ''
    geom = ''.join(f'{a:2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}\n' for a, p in zip(e_, x_))
    opt = (f'{LINK0}%chk={name}.chk\n#p {METHOD} Opt=(Loose,NoTrustUpdate,MaxStep=10){scrf}\n\n'
           f'{name} step 1 loose opt - Zubatiuk 2013 Model {m}: {desc} [d(ATC).d(GAT) control]\n\n'
           f'{q} 1\n{geom}\n{rd}'
           f'--Link1--\n{LINK0}%chk={name}.chk\n'
           f'#p {METHOD} Opt=(NoTrustUpdate,MaxStep=10){scrf} Geom=AllCheck Guess=Read\n\n{rd}')
    if not pcm:
        opt = opt.rstrip('\n') + '\n\n'
    freq = (f'{LINK0}%OldChk={name}.chk\n%chk={name}_freq.chk\n'
            f'#p {METHOD} Freq{scrf} Geom=AllCheck Guess=Read\n\n{rd}')
    if not pcm:
        freq = freq.rstrip('\n') + '\n\n'
    os.makedirs(os.path.join(HERE, f'model{m}'), exist_ok=True)
    open(os.path.join(HERE, f'model{m}', f'{name}.com'), 'w').write(opt)
    open(os.path.join(HERE, f'model{m}', f'{name}_freq.com'), 'w').write(freq)
    report.append(f'wrote model{m}/{name}.com + {name}_freq.com (charge {q}, mult 1, {len(e_)} atoms)')

open(os.path.join(HERE, 'build_report.txt'), 'w').write('\n'.join(report) + '\n')
print('\n'.join(report))
