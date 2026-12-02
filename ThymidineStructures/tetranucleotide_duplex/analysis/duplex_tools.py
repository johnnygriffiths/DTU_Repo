"""Shared tools for analysing the ACGT/CGAT tetranucleotide duplexes
(control and cyclobutene-deoxy analogue) following Zubatiuk et al.,
PCCP 2013, 15, 18155 (doi:10.1039/c3cp51584j).

Only numpy is required. Contents
  - systems / file locations, atom labels (incl. caps and Na+)
  - Gaussian .log / .com / .xyz readers
  - internal-coordinate helpers
  - 3DNA standard base reference frames (Olson et al. 2001) and the 3DNA
    algorithms for base-pair, base-pair-step and local helical parameters
    (Lu & Olson 2003, CEHS scheme) re-implemented
  - backbone torsions, sugar pseudorotation, Klyne-Prelog classes
"""
import glob
import os
import re

import numpy as np

HARTREE2KCAL = 627.509474
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))

# ----------------------------------------------------------------- systems
# strand A (strand I, 5'->3'): A1 T2 C3 G4 ; strand B (strand II): C1 G2 A3 T4
# base pair k (k = 1..4, counted along strand I) = A k : B (5-k)
SYSTEMS = {
    'control': dict(dir=os.path.join(ROOT, 'control'),
                    prefix='acgt_duplex_model',
                    start_anion='duplex_H_OMe.xyz', start_na='duplex_H_OMe_Na.xyz',
                    label='Control (T)'),
    'analogue': dict(dir=os.path.join(ROOT, 'cyclobutene_deoxy'),
                     prefix='analogue_duplex_model',
                     start_anion='duplex_analogue_OMe.xyz', start_na='duplex_analogue_OMe_Na.xyz',
                     label='Analogue (cyclobutene-deoxy)'),
}
MODELS = {1: dict(na=False, pcm=False, charge=-6, desc='anion, vacuum'),
          2: dict(na=True, pcm=False, charge=0, desc='6 Na+, vacuum'),
          3: dict(na=False, pcm=True, charge=-6, desc='anion, IEFPCM water'),
          4: dict(na=True, pcm=True, charge=0, desc='6 Na+, IEFPCM water')}
NBP = 4
CENTRAL_BPS = (2, 3)      # interior pairs; bp2 carries the modification
CENTRAL_STEP = 2          # step bp2 -> bp3, the only step with both pairs interior


def bp_residues(k):
    return ('A', k), ('B', NBP + 1 - k)


# ------------------------------------------------------------------ readers
def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    el, X = [], []
    for line in lines[2:2 + n]:
        p = line.split()
        el.append(p[0])
        X.append([float(v) for v in p[1:4]])
    return el, np.array(X)


def read_com_geometry(path):
    """first molecule specification in a Gaussian input"""
    txt = open(path).read().split('--Link1--')[0]
    blocks = re.split(r'\n\s*\n', txt)
    geom = blocks[2].strip().splitlines()          # link0+route | title | charge+geom
    el, X = [], []
    for line in geom[1:]:
        p = line.split()
        el.append(p[0].split('-')[0].split('(')[0])
        X.append([float(v) for v in p[1:4]])
    return el, np.array(X)


ELEMENTS = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 11: 'Na', 15: 'P'}


def read_gaussian_log(path):
    """geometries, energies and job status from a (multi-link) Gaussian log"""
    txt = open(path, errors='replace').read()
    out = dict(path=path)
    geoms = []
    for m in re.finditer(r'(?:Standard|Input) orientation:.*?-{5,}\n.*?-{5,}\n(.*?)\n\s*-{5,}', txt, re.S):
        el, X = [], []
        for line in m.group(1).splitlines():
            p = line.split()
            el.append(ELEMENTS.get(int(p[1]), p[1]))
            X.append([float(v) for v in p[3:6]])
        geoms.append((el, np.array(X)))
    out['geoms'] = geoms
    out['scf'] = [float(x) for x in re.findall(r'SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)', txt)]
    zpe = re.findall(r'Zero-point correction=\s+(-?\d+\.\d+)', txt)
    out['zpe'] = float(zpe[-1]) if zpe else None
    freqs = []
    for line in re.findall(r'Frequencies --\s+(.*)', txt):
        freqs += [float(v) for v in line.split()]
    out['freqs'] = freqs
    out['n_imag'] = sum(f < 0 for f in freqs)
    out['n_links'] = len(re.findall(r'^ #', txt, re.M)) or 1
    out['n_normal'] = txt.count('Normal termination')
    out['stationary'] = txt.count('Stationary point found')
    out['error'] = 'Error termination' in txt
    return out


def find_log(system, model, kind='duplex'):
    """kind 'duplex': optimisation log (geometry); 'freq': separate Freq log
    (<prefix>N*_freq.log) if present; otherwise a binding-job tag"""
    d = os.path.join(SYSTEMS[system]['dir'], f'model{model}')
    if kind == 'duplex':
        cands = sorted(p for p in glob.glob(os.path.join(d, SYSTEMS[system]['prefix'] + f'{model}*.log'))
                       if not p.endswith('_freq.log'))
    elif kind == 'freq':
        cands = sorted(glob.glob(os.path.join(d, SYSTEMS[system]['prefix'] + f'{model}*_freq.log')))
    else:
        cands = sorted(glob.glob(os.path.join(d, 'binding', f'*{kind}*.log')))
    return cands[-1] if cands else None


# ------------------------------------------------------------------- labels
def _bonds(el, X):
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    np.fill_diagonal(D, 99)
    cut = np.array([[1.2 if 'H' in (a, b) else (1.8 if 'P' in (a, b) else 1.65)
                     for b in el] for a in el])
    na = np.array([e == 'Na' for e in el])
    cut[na, :] = 0
    cut[:, na] = 0
    return [set(np.nonzero(D[i] < cut[i])[0]) for i in range(len(el))]


def complete_labels(el, X, labels):
    """name cap atoms (C5T/H5T1-3 on O5', C3T/H3T1-3 on O3') and Na+ (NA on the
    residue whose phosphate it bridges) from connectivity"""
    labels = list(labels)
    bonds = _bonds(el, X)
    for i, lab in enumerate(labels):
        if lab is None and el[i] == 'C':
            o = [j for j in bonds[i] if el[j] == 'O' and labels[j]]
            if o:
                ch, r, rn, nm = labels[o[0]]
                end = '5' if nm == "O5'" else '3'
                labels[i] = (ch, r, rn, f'C{end}T')
                for k, h in enumerate(sorted(j for j in bonds[i] if el[j] == 'H'), 1):
                    labels[h] = (ch, r, rn, f'H{end}T{k}')
    for i, lab in enumerate(labels):
        if lab is None and el[i] == 'Na':
            P = [j for j in range(len(el)) if el[j] == 'P']
            j = min(P, key=lambda p: np.linalg.norm(X[p] - X[i]))
            ch, r, rn, _ = labels[j]
            labels[i] = (ch, r, rn, 'NA')
    missing = [i + 1 for i, lab in enumerate(labels) if lab is None]
    if missing:
        raise ValueError(f'unlabelled atoms: {missing}')
    return labels


def labels_for(system):
    """labels for the Na+ geometry (first atoms = anion geometry, Na last)"""
    s = SYSTEMS[system]
    el, X = read_xyz(os.path.join(s['dir'], s['start_na']))
    if system == 'control':
        pdb = [l for l in open(os.path.join(s['dir'], 'duplex_H.pdb')) if l.startswith('ATOM')]
        lab = {}
        for l in pdb:
            xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            lab[tuple(np.round(xyz, 3))] = (l[21], int(l[22:26]), l[17:20], l[12:16].strip())
        labels = [lab.get(tuple(np.round(x, 3))) for x in X]
    else:
        labels = []
        for line in open(os.path.join(s['dir'], 'atom_labels_partial.txt')):
            if line.startswith('#'):
                continue
            p = line.split()
            labels.append(None if p[2] == '-' else (p[2], int(p[3]), p[4], p[5]))
    return complete_labels(el, X, labels)


class Duplex:
    """a duplex geometry with atom labels: d.x('A', 2, "C1'") -> xyz"""

    def __init__(self, el, X, labels):
        n = len(el)
        self.el, self.X, self.labels = el, X, labels[:n]
        self.index = {(l[0], l[1], l[3]): i for i, l in enumerate(self.labels)}
        self.resname = {(l[0], l[1]): l[2] for l in self.labels}

    def has(self, ch, r, nm):
        return (ch, r, nm) in self.index

    def x(self, ch, r, nm):
        return self.X[self.index[(ch, r, nm)]]

    def strand(self, ch):
        return [i for i, l in enumerate(self.labels) if l[0] == ch]


def load_structure(system, model, source='auto'):
    """returns (Duplex, description). source: 'auto' (optimised log if present,
    else start geometry), 'log', or 'start'"""
    labels = labels_for(system)
    s = SYSTEMS[system]
    log = find_log(system, model) if source in ('auto', 'log') else None
    if log:
        info = read_gaussian_log(log)
        el, X = info['geoms'][-1]
        status = (f"{os.path.relpath(log, ROOT)}: {info['n_normal']}/{info['n_links']} links "
                  f"terminated normally, {info['stationary']} stationary point(s), "
                  f"{info['n_imag']} imaginary freq." + (' ERROR TERMINATION' if info['error'] else ''))
        flog = find_log(system, model, 'freq')
        if flog:
            fi = read_gaussian_log(flog)
            status += (f" | {os.path.relpath(flog, ROOT)}: "
                       f"{'normal' if fi['n_normal'] == fi['n_links'] and not fi['error'] else 'NOT finished'}, "
                       f"{fi['n_imag']} imaginary freq." + (f" (lowest {min(fi['freqs']):.1f} cm-1)" if fi['freqs'] else ''))
    elif source == 'log':
        raise FileNotFoundError(f'no log for {system} model {model}')
    else:
        fn = s['start_na'] if MODELS[model]['na'] else s['start_anion']
        el, X = read_xyz(os.path.join(s['dir'], fn))
        status = f"START geometry {fn} (no optimised log found)"
    expect = 278 if system == 'analogue' else 270
    expect -= 0 if MODELS[model]['na'] else 6
    if len(el) != expect:
        raise ValueError(f'{system} model {model}: {len(el)} atoms, expected {expect}')
    return Duplex(el, X, labels), status


# ---------------------------------------------------------- basic geometry
def u(v):
    return v / np.linalg.norm(v)


def dist(a, b):
    return float(np.linalg.norm(a - b))


def angle(a, b, c):
    return float(np.degrees(np.arccos(np.clip(np.dot(u(a - b), u(c - b)), -1, 1))))


def dihedral(a, b, c, d):
    b1 = u(c - b)
    v = (a - b) - np.dot(a - b, b1) * b1
    w = (d - c) - np.dot(d - c, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def kabsch(P, Q):
    """R, t with R @ P_i + t ~ Q_i"""
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


# ------------------------------------------------- 3DNA standard base frames
# Standard reference coordinates (Olson et al. 2001, J. Mol. Biol. 313, 229;
# as distributed with 3DNA, Atomic_A/G/C/T.pdb). Ring atoms are used for the fit.
STD = {
    'A': {"C1'": (-2.479, 5.346, 0.000), 'N9': (-1.291, 4.498, 0.000), 'C8': (0.024, 4.897, 0.000),
          'N7': (0.877, 3.902, 0.000), 'C5': (0.071, 2.771, 0.000), 'C6': (0.369, 1.398, 0.000),
          'N6': (1.611, 0.909, 0.000), 'N1': (-0.668, 0.532, 0.000), 'C2': (-1.912, 1.023, 0.000),
          'N3': (-2.320, 2.290, 0.000), 'C4': (-1.267, 3.124, 0.000)},
    'G': {"C1'": (-2.477, 5.399, 0.000), 'N9': (-1.289, 4.551, 0.000), 'C8': (0.023, 4.962, 0.000),
          'N7': (0.870, 3.969, 0.000), 'C5': (0.071, 2.833, 0.000), 'C6': (0.424, 1.460, 0.000),
          'O6': (1.554, 0.955, 0.000), 'N1': (-0.700, 0.641, 0.000), 'C2': (-1.999, 1.087, 0.000),
          'N2': (-2.949, 0.139, -0.001), 'N3': (-2.342, 2.364, 0.001), 'C4': (-1.265, 3.177, 0.000)},
    'C': {"C1'": (-2.477, 5.402, 0.000), 'N1': (-1.285, 4.542, 0.000), 'C2': (-1.472, 3.158, 0.000),
          'O2': (-2.628, 2.709, 0.001), 'N3': (-0.391, 2.344, 0.000), 'C4': (0.837, 2.868, 0.000),
          'N4': (1.875, 2.027, 0.001), 'C5': (1.056, 4.275, 0.000), 'C6': (-0.023, 5.068, 0.000)},
    'T': {"C1'": (-2.481, 5.354, 0.000), 'N1': (-1.284, 4.500, 0.000), 'C2': (-1.462, 3.135, 0.000),
          'O2': (-2.562, 2.608, 0.000), 'N3': (-0.298, 2.407, 0.000), 'C4': (0.994, 2.897, 0.000),
          'O4': (1.944, 2.119, 0.000), 'C5': (1.106, 4.338, 0.000), 'C5M': (2.466, 4.961, 0.001),
          'C6': (-0.024, 5.057, 0.000)},
}
RING = {'pur': ['C4', 'N3', 'C2', 'N1', 'C6', 'C5', 'N7', 'C8', 'N9'],
        'pyr': ['C4', 'N3', 'C2', 'N1', 'C6', 'C5']}
# residue name -> (standard base used for the frame, purine/pyrimidine)
RESTYPE = {'ADE': ('A', 'pur'), 'GUA': ('G', 'pur'), 'CYT': ('C', 'pyr'), 'THY': ('T', 'pyr'),
           'ANA': ('T', 'pyr')}   # analogue: thymine-like ring numbering, T template


def base_frame(d, ch, r):
    """3DNA base reference frame: (R with columns x,y,z ; origin)"""
    std, kind = RESTYPE[d.resname[(ch, r)]]
    names = RING[kind]
    P = np.array([STD[std][n] for n in names])
    Q = np.array([d.x(ch, r, n) for n in names])
    R, t = kabsch(P, Q)
    rms = np.sqrt(((P @ R.T + t - Q) ** 2).sum(1).mean())
    return R, t, rms


def _rotmat(axis, deg):
    a = u(axis)
    th = np.radians(deg)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def _vec_ang(va, vb, vref):
    """angle (deg) from va to vb after projection perpendicular to vref, signed about vref"""
    vref = u(vref)
    a = u(va - np.dot(va, vref) * vref)
    b = u(vb - np.dot(vb, vref) * vref)
    ang = np.degrees(np.arccos(np.clip(np.dot(a, b), -1, 1)))
    return ang if np.dot(np.cross(a, b), vref) >= 0 else -ang


def bpstep_par(R1, o1, R2, o2):
    """3DNA rigid-body parameters of frame 2 relative to frame 1.
    returns (Shift, Slide, Rise, Tilt, Roll, Twist), mid-frame R, mid-frame origin
    (for a base pair: Shear, Stretch, Stagger, Buckle, Propeller, Opening)"""
    z1, z2 = R1[:, 2], R2[:, 2]
    hinge = np.cross(z1, z2)
    gamma = np.degrees(np.arccos(np.clip(np.dot(z1, z2), -1, 1)))
    if np.linalg.norm(hinge) < 1e-10:
        hinge = R1[:, 1] + R2[:, 1]          # z axes parallel: any hinge, gamma = 0
    hinge = u(hinge)
    P2 = _rotmat(hinge, -gamma / 2) @ R2
    P1 = _rotmat(hinge, gamma / 2) @ R1
    mz = P2[:, 2]
    twist = _vec_ang(P1[:, 1], P2[:, 1], mz)
    mx, my = u(P1[:, 0] + P2[:, 0]), u(P1[:, 1] + P2[:, 1])
    Rm = np.column_stack([mx, my, mz])
    om = (o1 + o2) / 2
    dv = o2 - o1
    phi = np.radians(_vec_ang(hinge, my, mz))
    roll = gamma * np.cos(phi)
    tilt = gamma * np.sin(phi)
    return np.array([dv @ mx, dv @ my, dv @ mz, tilt, roll, twist]), Rm, om


def helical_par(R1, o1, R2, o2):
    """3DNA local helical parameters of a step:
    (X-disp, Y-disp, h-Rise, Inclination, Tip, h-Twist)"""
    x1, y1, z1 = R1.T
    x2, y2, z2 = R2.T
    ax = u(np.cross(x2 - x1, y2 - y1))
    ti1 = np.degrees(np.arccos(np.clip(np.dot(ax, z1), -1, 1)))
    h1 = np.cross(ax, z1)
    h1 = u(h1) if np.linalg.norm(h1) > 1e-10 else x1
    R1h = _rotmat(h1, -ti1) @ R1
    ti2 = np.degrees(np.arccos(np.clip(np.dot(ax, z2), -1, 1)))
    h2 = np.cross(ax, z2)
    h2 = u(h2) if np.linalg.norm(h2) > 1e-10 else x2
    R2h = _rotmat(h2, -ti2) @ R2
    htwist = _vec_ang(R1h[:, 1], R2h[:, 1], ax)
    dv = o2 - o1
    hrise = dv @ ax
    # Inclination = rotation about x (pairs with Roll), Tip = rotation about y
    # (pairs with Tilt). Checked against the 3DNA ideal B-DNA values quoted by
    # Zubatiuk (Table 1: Inclination 2.8, Table 4: Tip 0.0).
    phi = np.radians(_vec_ang(h1, R1h[:, 1], ax))
    incl = ti1 * np.sin(phi)
    tip = ti1 * np.cos(phi)
    perp = dv - hrise * ax
    if np.linalg.norm(perp) < 1e-8:          # origins on the helix axis
        hpt = o1.copy()
    elif abs(htwist) < 1e-3:
        hpt = o1 + 0.5 * perp
    else:
        ad = _rotmat(ax, 90 - htwist / 2) @ u(perp)
        hpt = o1 + 0.5 * np.linalg.norm(perp) / np.sin(np.radians(htwist / 2)) * ad
    t = o1 - hpt
    return np.array([t @ R1h[:, 0], t @ R1h[:, 1], hrise, incl, tip, htwist])


def bp_frames(d):
    """base-pair frames per 3DNA: strand II base frame flipped (y, z reversed);
    bp parameters = bpstep_par(strand II base, strand I base)"""
    out = {}
    for k in range(1, NBP + 1):
        (c1, r1), (c2, r2) = bp_residues(k)
        R1, o1, rms1 = base_frame(d, c1, r1)
        R2, o2, rms2 = base_frame(d, c2, r2)
        R2 = R2 @ np.diag([1, -1, -1])
        pars, Rm, om = bpstep_par(R2, o2, R1, o1)
        out[k] = dict(pars=pars, R=Rm, o=om, fit_rms=(rms1, rms2))
    return out


def step_parameters(bpf):
    out = {}
    for k in range(1, NBP):
        a, b = bpf[k], bpf[k + 1]
        sp, _, _ = bpstep_par(a['R'], a['o'], b['R'], b['o'])
        hp = helical_par(a['R'], a['o'], b['R'], b['o'])
        out[k] = dict(step=sp, helical=hp)
    return out


BP_NAMES = ['Shear', 'Stretch', 'Stagger', 'Buckle', 'Propeller', 'Opening']
STEP_NAMES = ['Shift', 'Slide', 'Rise', 'Tilt', 'Roll', 'Twist']
HEL_NAMES = ['X-disp', 'Y-disp', 'h-Rise', 'Inclination', 'Tip', 'h-Twist']


# ------------------------------------------------------ backbone and sugars
def neighbour(ch, r, delta):
    """residue r+delta on the same strand, or None outside 1..NBP"""
    r2 = r + delta
    return (ch, r2) if 1 <= r2 <= NBP else None


def backbone_torsions(d, ch, r):
    """alpha..zeta, chi. At capped ends the methyl carbon replaces the missing P:
    alpha(5'-end) undefined, beta = C5T-O5'-C5'-C4' ; epsilon(3'-end) =
    C4'-C3'-O3'-C3T, zeta(3'-end) undefined."""
    x = lambda nm, c=ch, rr=r: d.x(c, rr, nm)
    prev, nxt = neighbour(ch, r, -1), neighbour(ch, r, +1)
    t = {}
    t['alpha'] = dihedral(x("O3'", *prev), x('P'), x("O5'"), x("C5'")) if prev else None
    p5 = x('P') if d.has(ch, r, 'P') else x('C5T')
    t['beta'] = dihedral(p5, x("O5'"), x("C5'"), x("C4'"))
    t['gamma'] = dihedral(x("O5'"), x("C5'"), x("C4'"), x("C3'"))
    t['delta'] = dihedral(x("C5'"), x("C4'"), x("C3'"), x("O3'"))
    p3 = x('P', *nxt) if nxt else x('C3T')
    t['epsilon'] = dihedral(x("C4'"), x("C3'"), x("O3'"), p3)
    t['zeta'] = dihedral(x("C3'"), x("O3'"), x('P', *nxt), x("O5'", *nxt)) if nxt else None
    std, kind = RESTYPE[d.resname[(ch, r)]]
    if kind == 'pur':
        t['chi'] = dihedral(x("O4'"), x("C1'"), x('N9'), x('C4'))
    else:
        t['chi'] = dihedral(x("O4'"), x("C1'"), x('N1'), x('C2'))
    return t


PUCKERS = ["C3'-endo", "C4'-exo", "O4'-endo", "C1'-exo", "C2'-endo",
           "C3'-exo", "C4'-endo", "O4'-exo", "C1'-endo", "C2'-exo"]


def pseudorotation(d, ch, r):
    """Altona-Sundaralingam phase angle P, amplitude nu_max, pucker name"""
    x = lambda nm: d.x(ch, r, nm)
    v0 = dihedral(x("C4'"), x("O4'"), x("C1'"), x("C2'"))
    v1 = dihedral(x("O4'"), x("C1'"), x("C2'"), x("C3'"))
    v2 = dihedral(x("C1'"), x("C2'"), x("C3'"), x("C4'"))
    v3 = dihedral(x("C2'"), x("C3'"), x("C4'"), x("O4'"))
    v4 = dihedral(x("C3'"), x("C4'"), x("O4'"), x("C1'"))
    P = np.degrees(np.arctan2(v4 + v1 - v3 - v0,
                              2 * v2 * (np.sin(np.radians(36)) + np.sin(np.radians(72)))))
    P %= 360
    numax = v2 / np.cos(np.radians(P))
    return P, numax, PUCKERS[int(P // 36) % 10]


def klyne_prelog(a):
    """sp, +sc, +ac, ap, -ac, -sc (Klyne & Prelog 1960)"""
    if a is None:
        return '-'
    a = (a + 180) % 360 - 180
    if -30 <= a < 30:
        return 'sp'
    if 30 <= a < 90:
        return '+sc'
    if 90 <= a < 150:
        return '+ac'
    if a >= 150 or a < -150:
        return 'ap'
    if -150 <= a < -90:
        return '-ac'
    return '-sc'


def bi_bii(t):
    """Zubatiuk Table 3 footnote (Schneider): BI if zeta in -ac..-sc, BII if +ap..-ap.
    Also epsilon - zeta (BI ~ -90, BII ~ +90)."""
    if t['zeta'] is None:
        return '-', None
    ez = (t['epsilon'] - t['zeta'] + 180) % 360 - 180
    z = (t['zeta'] + 180) % 360 - 180
    cls = 'BI' if -150 <= z < -30 else ('BII' if (z >= 150 or z < -150) else 'other')
    return cls, ez


# ------------------------------------------------- H-bonds, rings, bonds
# Watson-Crick H-bonds, heavy atoms (Zubatiuk Table 5); purine atom first
HBONDS = {('ADE', 'THY'): [('N6', 'O4'), ('N1', 'N3')],
          ('ADE', 'ANA'): [('N6', 'O4'), ('N1', 'N3')],
          ('GUA', 'CYT'): [('O6', 'N4'), ('N1', 'N3'), ('N2', 'O2')]}
RINGS = {'pyr': [['N1', 'C2', 'N3', 'C4', 'C5', 'C6']],
         'pur': [['N1', 'C2', 'N3', 'C4', 'C5', 'C6'], ['C4', 'C5', 'N7', 'C8', 'N9']]}
# exocyclic bonds of Zubatiuk Table 6
EXO_BONDS = {'GUA': [('C6', 'O6'), ('C2', 'N2')], 'CYT': [('C2', 'O2'), ('C4', 'N4')],
             'ADE': [('C6', 'N6')], 'THY': [('C2', 'O2'), ('C4', 'O4')],
             'ANA': [('C2', 'O2'), ('C4', 'O4')]}


def pair_order(d, k):
    """(purine residue, pyrimidine residue) of base pair k"""
    a, b = bp_residues(k)
    if RESTYPE[d.resname[a]][1] == 'pur':
        return a, b
    return b, a


ONE = {'ADE': 'A', 'GUA': 'G', 'CYT': 'C', 'THY': 'T', 'ANA': 'X'}   # X = analogue


def res_tag(d, ch, r):
    return f"{ONE[d.resname[(ch, r)]]}{r}({ch})"


def bp_tag(d, k):
    (c1, r1), (c2, r2) = bp_residues(k)
    return f"{ONE[d.resname[(c1, r1)]]}{r1}:{ONE[d.resname[(c2, r2)]]}{r2}"


def hbond_distances(d, k):
    R, Y = pair_order(d, k)
    key = (d.resname[R], d.resname[Y])
    return [(f"{p}({ONE[d.resname[R]]})..{q}({ONE[d.resname[Y]]})", dist(d.x(*R, p), d.x(*Y, q)))
            for p, q in HBONDS[key]]


def c1_virtual(d, k):
    """C1'-C1' distance and lambda angles (Zubatiuk Table 2)"""
    R, Y = pair_order(d, k)
    c1R, c1Y = d.x(*R, "C1'"), d.x(*Y, "C1'")
    lamY = angle(d.x(*Y, 'N1'), c1Y, c1R)
    lamR = angle(d.x(*R, 'N9'), c1R, c1Y)
    return dist(c1R, c1Y), lamY, lamR


def max_endocyclic(d, ch, r):
    """endocyclic torsion of largest magnitude over the base ring(s), signed
    (planarity; Zubatiuk discuss e.g. -10.5 deg for cytosine)"""
    kind = RESTYPE[d.resname[(ch, r)]][1]
    best = 0.0
    for ring in RINGS[kind]:
        n = len(ring)
        for i in range(n):
            a, b, c, e = (d.x(ch, r, ring[(i + j) % n]) for j in range(4))
            tau = dihedral(a, b, c, e)
            if abs(tau) > abs(best):
                best = tau
    return best


# ------------------------------------------------------------- PDB export
PDB_RES = {'ADE': 'DA', 'GUA': 'DG', 'CYT': 'DC', 'THY': 'DT', 'ANA': 'DT'}


def write_pdb(d, path):
    """PDB with 3DNA-friendly names (for cross-checking with find_pair/analyze).
    The analogue is written as DT (its ring atoms use thymine names)."""
    rename = {'O1P': 'OP1', 'O2P': 'OP2', 'C5M': 'C7'}
    with open(path, 'w') as f:
        n = 0
        for ch in ('A', 'B'):
            for i in sorted(d.strand(ch), key=lambda i: (d.labels[i][1], i)):
                c, r, rn, nm = d.labels[i]
                if nm == 'NA':
                    continue
                n += 1
                nm = rename.get(nm, nm)
                x = d.X[i]
                rec = 'ATOM  '
                f.write(f"{rec}{n:5d} {nm:<4s} {PDB_RES[rn]:>3s} {c}{r:4d}    "
                        f"{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00          {d.el[i]:>2s}\n")
            f.write('TER\n')
        f.write('END\n')
