#!/usr/bin/env python3
"""Replace thymine T2 (strand A) of the methyl-capped ACGT/CGAT duplex with the
cyclobutene-deoxy analogue base, relax the steric clash it creates, and write
Models 1-4 (Zubatiuk 2013) Gaussian inputs. See DECISIONS.txt for the reasoning.

Steps
 1. Kabsch-superpose the analogue nucleoside (lowest C2'-endo anti conformer,
    deoxy_conf_015, B3LYP-D3BJ/6-31G(d,p)) onto T2 on C1', N1, C2, O2, N3, C4, O4
    (glycosidic bond + Watson-Crick face). Delete the thymine base atoms, insert
    the analogue base atoms; the duplex keeps its own sugar and backbone.
 2. The cyclobutene ring + CH2OH (on the 5' face of the base) overlap the
    5'-neighbour A1. Remove the overlap with a restrained distance-geometry
    minimisation (numpy, FIRE): all 1-2 and 1-3 distances held at their starting
    values (= bond lengths and angles of the source structures), 1-4 distances
    held stiff inside each base (+C1') to keep rings rigid/planar, soft elsewhere
    so backbone torsions can adjust, Watson-Crick H-bond distances of the
    analogue:A3(B) pair held, base pairs 3-4 tethered to their start positions,
    and a repulsive wall between all other atom pairs closer than contact.
 3. Place 6 Na+ on the relaxed phosphates exactly as for the control
    (2.40 A from both non-bridging O, opposite P).
 4. Write xyz files and modelN/*.com from the control inputs (same route lines).
"""
import os
import re
import numpy as np
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
CTRL = os.path.join(HERE, '..', 'control')
ANALOGUE = os.path.join(HERE, '..', '..', 'CREST', 'deoxy', 'thymidine_deoxy',
                        'gaussian', 'optfreq', 'xyz', 'deoxy_conf_015.xyz')
Z = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'Na': 11, 'P': 15}
report = []


def log(s=''):
    report.append(s)
    print(s)


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    el, X = [], []
    for l in lines[2:2 + n]:
        p = l.split()
        el.append(p[0])
        X.append([float(v) for v in p[1:4]])
    return el, np.array(X)


def write_xyz(path, el, X, comment):
    with open(path, 'w') as f:
        f.write(f"{len(el)}\n{comment}\n")
        for e, x in zip(el, X):
            f.write(f"{e:2s} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}\n")


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def u(v):
    return v / np.linalg.norm(v)


def dihedral(a, b, c, d):
    b1n = u(c - b)
    v = (a - b) - ((a - b) @ b1n) * b1n
    w = (d - c) - ((d - c) @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


def bond_cut(a, b):
    if 'Na' in (a, b):
        return 0.0
    if 'H' in (a, b):
        return 1.2
    return 1.8 if 'P' in (a, b) else 1.65


def bonds_of(el, X):
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    np.fill_diagonal(D, 99)
    n = len(el)
    return [set(k for k in range(n) if D[i, k] < bond_cut(el[i], el[k])) for i in range(n)]


# ---------------------------------------------------------------- 1. build
pdb = [l for l in open(os.path.join(CTRL, 'duplex_H.pdb')) if l.startswith('ATOM')]
pdb_lab = {}
t2 = {}
for l in pdb:
    xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    lab = (l[21], int(l[22:26]), l[12:16].strip())
    pdb_lab[tuple(np.round(xyz, 3))] = lab
    if lab[0] == 'A' and lab[1] == 2:
        t2[lab[2]] = xyz

ael, aX = read_xyz(ANALOGUE)
# deoxy_conf_015 atom roles (0-based), from its connectivity
A = dict(C5M=0, C5=1, C4=2, O4=3, N3=4, C2=5, O2=6, N1=7, C1p=8, C6=16, C7=17, C8=18,
         C9=19, O9=20, H3=24)
base_idx = [0, 1, 2, 3, 4, 5, 6, 7, 16, 17, 18, 19, 20, 21, 22, 23, 24, 34, 35, 36, 37, 38]
base_names = ['C5M', 'C5', 'C4', 'O4', 'N3', 'C2', 'O2', 'N1', 'C6', 'C7', 'C8', 'C9', 'O9',
              'H5M1', 'H5M2', 'H5M3', 'H3', 'H6', 'H7', 'H91', 'H92', 'HO9']
fit_names = ["C1'", 'N1', 'C2', 'O2', 'N3', 'C4', 'O4']
fit_a = [A['C1p'], A['N1'], A['C2'], A['O2'], A['N3'], A['C4'], A['O4']]
R, t = kabsch(aX[fit_a], np.array([t2[n] for n in fit_names]))
aXf = aX @ R.T + t
rmsd = np.sqrt(((aXf[fit_a] - np.array([t2[n] for n in fit_names])) ** 2).sum(1).mean())
log("STEP 1  superposition")
log(f"  analogue source: {os.path.relpath(ANALOGUE, HERE)}")
log(f"  fit atoms {', '.join(fit_names)}: RMSD {rmsd:.3f} A")

thy_base = ['N1', 'C2', 'O2', 'N3', 'H3', 'C4', 'O4', 'C5', 'C5M', 'H51', 'H52', 'H53', 'C6', 'H6']
cel, cX = read_xyz(os.path.join(CTRL, 'duplex_H_OMe.xyz'))
ctrl_bonds = bonds_of(cel, cX)
drop = []
for n in thy_base:
    d = np.linalg.norm(cX - t2[n], axis=1)
    drop.append(int(d.argmin()))
    assert d.min() < 1e-4
keep = [i for i in range(len(cel)) if i not in drop]
old2new = {o: k for k, o in enumerate(keep)}
nh = len(keep)
el = [cel[i] for i in keep] + [ael[i] for i in base_idx]
X0 = np.vstack([cX[keep], aXf[base_idx]])
N = len(el)
labels = [pdb_lab.get(tuple(np.round(cX[i], 3))) for i in keep] + \
         [('A', 2, nm) for nm in base_names]
idx_of = {lab: i for i, lab in enumerate(labels) if lab}

# connectivity: host bonds from the clean control, analogue bonds from the isolated
# nucleoside, plus the new glycosidic bond C1'-N1
bonds = [set() for _ in range(N)]
for i_old in keep:
    for j_old in ctrl_bonds[i_old]:
        if j_old in old2new:
            bonds[old2new[i_old]].add(old2new[j_old])
abonds = bonds_of(ael, aX)
aloc = {a: nh + k for k, a in enumerate(base_idx)}
for a in base_idx:
    for b in abonds[a]:
        if b in aloc:
            bonds[aloc[a]].add(aloc[b])
c1p, n1 = idx_of[('A', 2, "C1'")], aloc[A['N1']]
bonds[c1p].add(n1)
bonds[n1].add(c1p)

# ---------------------------------------------------------------- 2. relax
D0 = np.linalg.norm(X0[:, None] - X0[None], axis=2)
pairs12 = {(i, j) for i in range(N) for j in bonds[i] if i < j}
pairs13 = set()
for b in range(N):
    nb = sorted(bonds[b])
    for x in range(len(nb)):
        for y in range(x + 1, len(nb)):
            pairs13.add(tuple(sorted((nb[x], nb[y]))))
pairs13 -= pairs12
pairs14 = set()
for (i, j) in pairs12:
    for a in bonds[i]:
        for b in bonds[j]:
            if a != b and a != j and b != i:
                pairs14.add(tuple(sorted((a, b))))
pairs14 -= pairs12 | pairs13

backbone = {'P', 'O1P', 'O2P', "O5'", "C5'", "H5'", "H5''", "C4'", "H4'", "O4'", "C3'", "H3'",
            "O3'", "C2'", "H2'", "H2''", "H1'"}


def rigid_group(i):
    """base (+C1') of residue i, or None for backbone/caps/ions"""
    lab = labels[i]
    if lab is None or lab[2] in backbone:
        return None
    return (lab[0], lab[1])


restr = []  # (i, j, d0, k)
for (i, j) in pairs12:
    restr.append((i, j, D0[i, j], 200.0))
for (i, j) in pairs13:
    restr.append((i, j, D0[i, j], 100.0))
for (i, j) in pairs14:
    gi, gj = rigid_group(i), rigid_group(j)
    restr.append((i, j, D0[i, j], 50.0 if gi is not None and gi == gj else 0.3))
# Watson-Crick H-bonds of all four pairs (keeps each pair intact, so the stack
# opens by un-stacking rather than by un-pairing)
hb_names = [(('A', 2, 'H3'), ('B', 3, 'N1')), (('A', 2, 'O4'), ('B', 3, 'H61')),    # analogue:A
            (('A', 1, 'N1'), ('B', 4, 'H3')), (('A', 1, 'H61'), ('B', 4, 'O4')),    # A1:T4
            (('A', 3, 'N3'), ('B', 2, 'H1')), (('A', 3, 'O2'), ('B', 2, 'H21')),
            (('A', 3, 'H41'), ('B', 2, 'O6')),                                      # C3:G2
            (('A', 4, 'H1'), ('B', 1, 'N3')), (('A', 4, 'H21'), ('B', 1, 'O2')),
            (('A', 4, 'O6'), ('B', 1, 'H41'))]                                      # G4:C1
hb = [(idx_of[a], idx_of[b]) for a, b in hb_names]
for i, j in hb:
    restr.append((i, j, D0[i, j], 50.0))
excluded = pairs12 | pairs13 | pairs14 | {tuple(sorted(p)) for p in hb}
RI = np.array([r[0] for r in restr]); RJ = np.array([r[1] for r in restr])
RD = np.array([r[2] for r in restr]); RK = np.array([r[3] for r in restr])

# tethers: base pairs 3 and 4 (A:C3,G4 / B:C1,G2) firmly, everything else weakly
tk = np.full(N, 0.02)
for i, lab in enumerate(labels):
    if lab and ((lab[0] == 'A' and lab[1] in (3, 4)) or (lab[0] == 'B' and lab[1] in (1, 2))):
        tk[i] = 5.0
for i in range(nh):              # caps belonging to firmly tethered residues
    if labels[i] is None and any(tk[j] == 5.0 for j in bonds[i]):
        tk[i] = 5.0
for i in range(nh):
    if labels[i] is None and el[i] == 'H' and any(tk[j] == 5.0 for j in bonds[i]):
        tk[i] = 5.0

polar = {'N', 'O'}


def contact(a, b):
    if a == 'H' and b == 'H':
        return 2.0
    if 'H' in (a, b):
        return 1.8 if (a in polar or b in polar) else 2.4
    if a in polar and b in polar:
        return 2.7
    return 3.0


E = np.array(el)
R0 = np.array([[contact(E[i], E[j]) for j in range(N)] for i in range(N)])
mask = np.triu(np.ones((N, N), bool), 1)
for (i, j) in excluded:
    mask[min(i, j), max(i, j)] = False
KREP = 50.0


def energy_grad(X):
    g = np.zeros_like(X)
    v = X[RI] - X[RJ]
    d = np.linalg.norm(v, axis=1)
    f = 2 * RK * (d - RD) / d
    e = (RK * (d - RD) ** 2).sum()
    np.add.at(g, RI, f[:, None] * v)
    np.add.at(g, RJ, -f[:, None] * v)
    diff = X[:, None] - X[None]
    DD = np.linalg.norm(diff, axis=2)
    over = mask & (DD < R0)
    ii, jj = np.nonzero(over)
    if len(ii):
        dd = DD[ii, jj]
        pen = R0[ii, jj] - dd
        e += (KREP * pen ** 2).sum()
        ff = -2 * KREP * pen / dd
        vv = diff[ii, jj]
        np.add.at(g, ii, ff[:, None] * vv)
        np.add.at(g, jj, -ff[:, None] * vv)
    dt = X - X0
    e += (tk[:, None] * dt ** 2).sum()
    g += 2 * tk[:, None] * dt
    return e, g


def fire(X, nmax=20000, ftol=1e-3):
    dt, dtmax, alpha, npos = 0.02, 0.2, 0.1, 0
    V = np.zeros_like(X)
    e, g = energy_grad(X)
    for it in range(nmax):
        F = -g
        P = (F * V).sum()
        if P > 0:
            V = (1 - alpha) * V + alpha * np.linalg.norm(V) * F / (np.linalg.norm(F) + 1e-12)
            npos += 1
            if npos > 5:
                dt, alpha = min(dt * 1.1, dtmax), alpha * 0.99
        else:
            V[:] = 0
            dt, alpha, npos = dt * 0.5, 0.1, 0
        V += F * dt
        step = V * dt
        smax = np.abs(step).max()
        if smax > 0.05:
            step *= 0.05 / smax
        X = X + step
        e, g = energy_grad(X)
        if np.abs(g).max() < ftol:
            break
    return X, e, it


def signed_volumes(X):
    out = {}
    for i in range(N):
        if el[i] == 'C' and len(bonds[i]) == 4:
            nb = sorted(bonds[i])
            a, b, c = (X[nb[k]] - X[i] for k in range(3))
            out[i] = np.sign(np.dot(a, np.cross(b, c)))
    return out


sv0 = signed_volumes(X0)
X, e, nit = fire(X0.copy())
sv1 = signed_volumes(X)

log("")
log("STEP 2  restrained relaxation of the clash")
log(f"  FIRE minimisation: {nit+1} steps, final penalty {e:.4f}")
DX = np.linalg.norm(X[:, None] - X[None], axis=2)
dev12 = max(abs(DX[i, j] - D0[i, j]) for i, j in pairs12)
dev13 = max(abs(DX[i, j] - D0[i, j]) for i, j in pairs13)
log(f"  max bond-length change {dev12:.3f} A, max 1-3 (angle) distance change {dev13:.3f} A")
flips = [i for i in sv0 if sv0[i] != sv1[i]]
log(f"  sp3 carbons with inverted chirality: {len(flips)}")
for i, j in hb:
    li, lj = labels[i], labels[j]
    log(f"  WC H-bond {li[2]}({li[0]}{li[1]})..{lj[2]}({lj[0]}{lj[1]}): {DX[i, j]:.2f} A (start {D0[i, j]:.2f})")
moved = np.linalg.norm(X - X0, axis=1)
for grp, sel in (("bp1 A1:T4(B)", lambda l: l and ((l[0] == 'A' and l[1] == 1) or (l[0] == 'B' and l[1] == 4))),
                 ("bp2 analogue:A3(B)", lambda l: l and ((l[0] == 'A' and l[1] == 2) or (l[0] == 'B' and l[1] == 3))),
                 ("bp3+bp4", lambda l: l and ((l[0] == 'A' and l[1] in (3, 4)) or (l[0] == 'B' and l[1] in (1, 2))))):
    ids = [i for i in range(N) if sel(labels[i])]
    log(f"  atom displacement {grp:20s}: mean {moved[ids].mean():.2f} A, max {moved[ids].max():.2f} A")


def nonbonded_report(el_, X_, bonds_, labels_, k=8):
    """closest pairs beyond 1-4 (and excluding the restrained WC H-bonds)"""
    D = np.linalg.norm(X_[:, None] - X_[None], axis=2)
    n = len(el_)
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            if (i, j) in excluded:
                continue
            r0 = contact(el_[i], el_[j]) if 'Na' not in (el_[i], el_[j]) else 2.2
            out.append((D[i, j] - r0, D[i, j], i, j))
    out.sort()
    return out[:k]


def name(i, labels_, el_):
    lab = labels_[i] if i < len(labels_) else None
    return f"{lab[2]}({lab[0]}{lab[1]})" if lab else f"{el_[i]}{i+1}(cap/ion)"


log("  tightest non-bonded contacts after relaxation (distance / contact threshold):")
for slack, d, i, j in nonbonded_report(el, X, bonds, labels):
    log(f"    {name(i, labels, el):14s} .. {name(j, labels, el):14s} {d:.2f} A ({d-slack:.1f})")

i_o4p = idx_of[('A', 2, "O4'")]
chi = dihedral(X[i_o4p], X[c1p], X[n1], X[aloc[A['C2']]])
log(f"  analogue glycosidic: C1'-N1 {DX[c1p, n1]:.3f} A, chi(O4'-C1'-N1-C2) {chi:.1f} deg (start "
    f"{dihedral(X0[i_o4p], X0[c1p], X0[n1], X0[aloc[A['C2']]]):.1f})")

# final valence check on the relaxed geometry (distance-based)
val = {'C': 4, 'N': 3, 'O': 2, 'P': 4, 'H': 1}
gb = bonds_of(el, X)
bad = [i for i in range(N) if len(gb[i]) != len(bonds[i])]
log(f"  atoms whose distance-based bonding differs from the intended topology: {len(bad)}")

# ---------------------------------------------------------------- 3. Na+
Na = []
for p in [i for i in range(N) if el[i] == 'P']:
    nonb = [k for k in bonds[p] if el[k] == 'O' and len(bonds[k]) == 1]
    assert len(nonb) == 2
    a, b = X[nonb[0]], X[nonb[1]]
    M = (a + b) / 2
    h = np.sqrt(2.4 ** 2 - (np.linalg.norm(a - b) / 2) ** 2)
    Na.append(M + h * u(M - X[p]))
elNa = el + ['Na'] * 6
XNa = np.vstack([X, np.array(Na)])
log("")
log("STEP 3  Na+ placement (Models 2, 4): 2.40 A from both non-bridging O of each phosphate")
dmin = min(np.linalg.norm(X - n_, axis=1)[[k for k in range(N) if el[k] != 'O']].min() for n_ in Na)
log(f"  closest Na..non-O atom {dmin:.2f} A")

# ---------------------------------------------------------------- 4. output
for tag, e_, x_, q in (('anion', el, X, -6), ('Na', elNa, XNa, 0)):
    nel = sum(Z[a] for a in e_) - q
    log(f"  [{tag}] {dict(Counter(e_))}, {len(e_)} atoms, charge {q}: {nel} electrons "
        f"({'even -> singlet' if nel % 2 == 0 else 'ODD'})")

write_xyz(os.path.join(HERE, 'duplex_analogue_OMe.xyz'), el, X,
          "ACGT/CGAT duplex, strand A T2 -> cyclobutene-deoxy analogue (relaxed start), OCH3 caps, charge -6 mult 1")
write_xyz(os.path.join(HERE, 'duplex_analogue_OMe_Na.xyz'), elNa, XNa,
          "ACGT/CGAT duplex, strand A T2 -> cyclobutene-deoxy analogue (relaxed start), OCH3 caps, 6 Na+, charge 0 mult 1")
write_xyz(os.path.join(HERE, 'duplex_analogue_unrelaxed.xyz'), el, X0,
          "UNRELAXED superposition (clashes with A1) - for reference only, do not run")
# partial atom labels for the analysis scripts (caps and Na are named there)
resname = {('A', 1): 'ADE', ('A', 2): 'ANA', ('A', 3): 'CYT', ('A', 4): 'GUA',
           ('B', 1): 'CYT', ('B', 2): 'GUA', ('B', 3): 'ADE', ('B', 4): 'THY'}
with open(os.path.join(HERE, 'atom_labels_partial.txt'), 'w') as f:
    f.write("# index element chain resid resname atom   ('-' = cap/ion, named by analysis/duplex_tools.py)\n")
    for i, (e_, lab) in enumerate(zip(elNa, labels + [None] * 6)):
        if lab:
            f.write(f"{i+1} {e_} {lab[0]} {lab[1]} {resname[(lab[0], lab[1])]} {lab[2]}\n")
        else:
            f.write(f"{i+1} {e_} - - - -\n")

log("")
log("STEP 4  Gaussian inputs")
MEM = '64GB'      # job total (not per core); keep the LSF reservation (cores x mem per core) above this
for m, (e_, x_, q) in ((1, (el, X, -6)), (2, (elNa, XNa, 0)), (3, (el, X, -6)), (4, (elNa, XNa, 0))):
    tmpl = open(os.path.join(CTRL, f'model{m}', f'acgt_duplex_model{m}.com')).read()
    name_ = f'analogue_duplex_model{m}'
    head, rest = tmpl.split('\n\n', 1)
    title, rest = rest.split('\n\n', 1)
    _, tail = rest.split('\n\n', 1)
    geom = f"{q} 1\n" + ''.join(f"{a:2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}\n" for a, p in zip(e_, x_))
    new_title = re.sub(r'acgt_duplex_model\d', name_, title) + ' [strand A T2 -> cyclobutene-deoxy analogue]'
    s = head + '\n\n' + new_title + '\n\n' + geom.rstrip('\n') + '\n\n' + tail
    s = s.replace(f'acgt_duplex_model{m}.chk', f'{name_}.chk')
    s = s.replace('%mem=16GB', f'%mem={MEM}')
    s = s.replace('Radii=Pauling\n', 'Radii=Pauling\nAddSph\n')   # PCM: switch on added spheres (G16 default: none)
    # split: optimisation (loose -> default) in one job, Freq as a separate job that
    # reads the optimised geometry from the opt .chk (walltime-safe, see DECISIONS.txt)
    links = s.split('--Link1--\n')
    assert ' Freq ' in links[-1] and all(' Freq ' not in l for l in links[:-1])
    opt = '--Link1--\n'.join(links[:-1]).rstrip('\n') + '\n\n'
    freq = links[-1].replace(f'%chk={name_}.chk', f'%OldChk={name_}.chk\n%chk={name_}_freq.chk')
    os.makedirs(os.path.join(HERE, f'model{m}'), exist_ok=True)
    open(os.path.join(HERE, f'model{m}', f'{name_}.com'), 'w').write(opt)
    open(os.path.join(HERE, f'model{m}', f'{name_}_freq.com'), 'w').write(freq)
    log(f"  wrote model{m}/{name_}.com (opt, 2 links) + {name_}_freq.com (charge {q}, mult 1)")

open(os.path.join(HERE, 'build_report.txt'), 'w').write('\n'.join(report) + '\n')
