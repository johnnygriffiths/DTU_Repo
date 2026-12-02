#!/usr/bin/env python3
"""Replace thymine T2 (strand I) of the methyl-capped d(ATC).d(GAT) trinucleotide
duplex with the cyclobutene-deoxy analogue, relax the steric clash, and write
Models 1-4 (Zubatiuk 2013) Gaussian inputs. Trimer version of
../../tetranucleotide_duplex/cyclobutene_deoxy/build_analogue_duplex.py (same
method; see DECISIONS.txt).

Inputs: ../control/duplex_H_OMe.xyz, ../control/atom_labels.txt,
        ../control/modelN/atc_duplex_modelN.com and _freq.com (templates)
        analogue: CREST/deoxy/thymidine_deoxy/gaussian/optfreq/xyz/deoxy_conf_015.xyz
"""
import os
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
cel, cX = read_xyz(os.path.join(CTRL, 'duplex_H_OMe.xyz'))
ctrl_lab, resname = [], {}
for line in open(os.path.join(CTRL, 'atom_labels.txt')):
    if line.startswith('#'):
        continue
    p = line.split()
    ctrl_lab.append((p[2], int(p[3]), p[5]))
    resname[(p[2], int(p[3]))] = p[4]
ctrl_lab = ctrl_lab[:len(cel)]                       # anion geometry = first atoms
t2 = {lab[2]: cX[i] for i, lab in enumerate(ctrl_lab) if lab[0] == 'A' and lab[1] == 2}
resname[('A', 2)] = 'ANA'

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
labels = [ctrl_lab[i] for i in keep] + \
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
            "O3'", "C2'", "H2'", "H2''", "H1'",
            'C5T', 'C3T', 'H5T1', 'H5T2', 'H5T3', 'H3T1', 'H3T2', 'H3T3'}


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
# Watson-Crick H-bonds of all three pairs (keeps each pair intact, so the stack
# opens by un-stacking rather than by un-pairing)
hb_names = [(('A', 2, 'H3'), ('B', 2, 'N1')), (('A', 2, 'O4'), ('B', 2, 'H61')),    # analogue:A2
            (('A', 1, 'N1'), ('B', 3, 'H3')), (('A', 1, 'H61'), ('B', 3, 'O4')),    # A1:T3
            (('A', 3, 'N3'), ('B', 1, 'H1')), (('A', 3, 'O2'), ('B', 1, 'H21')),
            (('A', 3, 'H41'), ('B', 1, 'O6'))]                                      # C3:G1
hb = [(idx_of[a], idx_of[b]) for a, b in hb_names]
for i, j in hb:
    restr.append((i, j, D0[i, j], 50.0))
excluded = pairs12 | pairs13 | pairs14 | {tuple(sorted(p)) for p in hb}
RI = np.array([r[0] for r in restr]); RJ = np.array([r[1] for r in restr])
RD = np.array([r[2] for r in restr]); RK = np.array([r[3] for r in restr])

# tethers: base pair 3 (A:C3 / B:G1, incl. their caps) firmly, everything else weakly
tk = np.full(N, 0.02)
for i, lab in enumerate(labels):
    if lab and ((lab[0] == 'A' and lab[1] == 3) or (lab[0] == 'B' and lab[1] == 1)):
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
for grp, sel in (("bp1 A1:T3(B)", lambda l: l and ((l[0] == 'A' and l[1] == 1) or (l[0] == 'B' and l[1] == 3))),
                 ("bp2 analogue:A2(B)", lambda l: l and ((l[0] == 'A' and l[1] == 2) or (l[0] == 'B' and l[1] == 2))),
                 ("bp3 C3:G1(B)", lambda l: l and ((l[0] == 'A' and l[1] == 3) or (l[0] == 'B' and l[1] == 1)))):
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
Na, Na_lab = [], []
for p in [i for i in range(N) if el[i] == 'P']:
    nonb = [k for k in bonds[p] if el[k] == 'O' and len(bonds[k]) == 1]
    assert len(nonb) == 2
    a, b = X[nonb[0]], X[nonb[1]]
    M = (a + b) / 2
    h = np.sqrt(2.4 ** 2 - (np.linalg.norm(a - b) / 2) ** 2)
    Na.append(M + h * u(M - X[p]))
    Na_lab.append(labels[p][:2] + ('NA',))
elNa = el + ['Na'] * len(Na)
Q = -len(Na)
XNa = np.vstack([X, np.array(Na)])
log("")
log("STEP 3  Na+ placement (Models 2, 4): 2.40 A from both non-bridging O of each phosphate")
dmin = min(np.linalg.norm(X - n_, axis=1)[[k for k in range(N) if el[k] != 'O']].min() for n_ in Na)
log(f"  closest Na..non-O atom {dmin:.2f} A")

# ---------------------------------------------------------------- 4. output
for tag, e_, x_, q in (('anion', el, X, Q), ('Na', elNa, XNa, 0)):
    nel = sum(Z[a] for a in e_) - q
    log(f"  [{tag}] {dict(Counter(e_))}, {len(e_)} atoms, charge {q}: {nel} electrons "
        f"({'even -> singlet' if nel % 2 == 0 else 'ODD'})")

write_xyz(os.path.join(HERE, 'duplex_analogue_OMe.xyz'), el, X,
          f"d(AXC).d(GAT) trimer, X = cyclobutene-deoxy analogue (relaxed start), OCH3 caps, charge {Q} mult 1")
write_xyz(os.path.join(HERE, 'duplex_analogue_OMe_Na.xyz'), elNa, XNa,
          f"d(AXC).d(GAT) trimer, X = cyclobutene-deoxy analogue (relaxed start), OCH3 caps, {len(Na)} Na+, charge 0 mult 1")
write_xyz(os.path.join(HERE, 'duplex_analogue_unrelaxed.xyz'), el, X0,
          "UNRELAXED superposition (clashes with A1) - for reference only, do not run")
with open(os.path.join(HERE, 'atom_labels.txt'), 'w') as f:
    f.write(f'# index element chain resid resname atom  (Na-model order; anion = first {N} atoms)\n')
    for i, (e_, lab) in enumerate(zip(elNa, labels + Na_lab)):
        f.write(f"{i+1} {e_} {lab[0]} {lab[1]} {resname[(lab[0], lab[1])]} {lab[2]}\n")

log("")
log("STEP 4  Gaussian inputs")
for m, (e_, x_, q) in ((1, (el, X, Q)), (2, (elNa, XNa, 0)), (3, (el, X, Q)), (4, (elNa, XNa, 0))):
    cname, name_ = f'atc_duplex_model{m}', f'analogue_trimer_model{m}'
    opt_t = open(os.path.join(CTRL, f'model{m}', f'{cname}.com')).read()
    freq_t = open(os.path.join(CTRL, f'model{m}', f'{cname}_freq.com')).read()
    head, rest = opt_t.split('\n\n', 1)
    title, rest = rest.split('\n\n', 1)
    _, tail = rest.split('\n\n', 1)
    geom = f"{q} 1\n" + ''.join(f"{a:2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}\n" for a, p in zip(e_, x_))
    new_title = title.replace(cname, name_).replace('[d(ATC).d(GAT) control]',
                                                     '[d(AXC).d(GAT), X = cyclobutene-deoxy analogue]')
    opt = (head + '\n\n' + new_title + '\n\n' + geom.rstrip('\n') + '\n\n' + tail).replace(cname, name_)
    freq = freq_t.replace(cname, name_)
    # PCM: switch on added spheres (G16 default: none), so OFac/RMin take effect
    opt = opt.replace('Radii=Pauling\n', 'Radii=Pauling\nAddSph\n')
    freq = freq.replace('Radii=Pauling\n', 'Radii=Pauling\nAddSph\n')
    assert opt.count(f'{q} 1\n') >= 1 and ' Freq ' not in opt and ' Freq' in freq
    os.makedirs(os.path.join(HERE, f'model{m}'), exist_ok=True)
    open(os.path.join(HERE, f'model{m}', f'{name_}.com'), 'w').write(opt)
    open(os.path.join(HERE, f'model{m}', f'{name_}_freq.com'), 'w').write(freq)
    log(f"  wrote model{m}/{name_}.com (opt, 2 links) + {name_}_freq.com (charge {q}, mult 1, {len(e_)} atoms)")

open(os.path.join(HERE, 'build_report.txt'), 'w').write('\n'.join(report) + '\n')
