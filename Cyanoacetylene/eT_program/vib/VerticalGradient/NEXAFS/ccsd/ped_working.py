"""PED and VG vibronic analysis of cyanoacetylene, with every step of the working written out.

Usage (from this folder, vib/VerticalGradient/NEXAFS/ccsd)
-----
    python ped_working.py                        # writes ../../NEXAFS_PED.md
    python ped_working.py STATE.fcc REPORT.md    # other ground-state file / report name

The report is Markdown: open it in VS Code and press Ctrl+Shift+V (or use any Markdown viewer)
to see the tables rendered.

The calculation is done by ped.py (its functions are imported, so the numbers cannot differ);
this script writes out the input data, every intermediate matrix, and - every time data from
eT or FCclasses is used - the file and line it was read from. Contents of the report:

  Summary      mode assignments (PED + phases) and Huang-Rhys factors of every final state
  0            data sources, and checks that every .fcc file holds the same geometry/Hessian
  1-7          the PED: geometry, Hessian, normal modes, B matrix, L = B d, F = A^T H A, PED
  8            why each mode is excited in each final state (VG model): forces on the bonds,
               force constants, bond changes per mode, force projected on each mode, Huang-Rhys
               factors (checked against FCclasses' HuangRhys.dat and reorganisation energy)

Atom labels: N≡C3–C2≡C1–H, carbons numbered in order of ionisation (C1 = C-H carbon, XPS
band 1; C2 = central carbon, band 2; C3 = nitrile carbon, band 3). Modes are numbered as in
FCclasses (increasing wavenumber). Method and formulas of the PED: see the docstring of ped.py.
"""
import contextlib
import io
import math
import re
import sys
from pathlib import Path

import numpy as np

import ped as P

HERE = Path(__file__).resolve().parent
VG_ROOT = HERE.parents[1]                                # vib/VerticalGradient: NEXAFS + XPS
FCC = HERE / "Carbon/state1_2/C_ground_state.fcc"      # geometry + Hessian read by ped.py
FCC_OUT = HERE / "Carbon/state1_2/fcc_C_pair1.out"     # FCclasses normal modes (same Hessian)
ET_GEOMETRY = HERE / "1_geom_opt_gs.optimized_geometry.xyz"
ET_HESSIAN = HERE / "3_hess_harm_freq_cholesky.out"
REPORT = VG_ROOT / "NEXAFS_PED.md"
SHOW_MIN = 0.5            # % : smallest PED term written out as an explicit product
HARTREE_TO_EV = 27.211386245988
BOHR_TO_ANGSTROM = 1 / P.BOHR_PER_ANGSTROM

# Final states analysed in section 8: (short name, description, folder under VG_ROOT holding
# the FCclasses final-state file, HuangRhys.dat, Assignments.dat and FCclasses output, separate
# report file under VG_ROOT or None). The CC3 folders use the same CCSD gradients (checked in
# the report), so only the CCSD folders are listed.
FINAL_STATES = [
    ("XPS C1", "XPS C 1s, band 1: C1 = C-H (terminal) carbon, core-ionised state 1",
     "XPS/ccsd/Carbon/state1", "XPS/XPS_band1_C1_CH_carbon.md"),
    ("XPS C2", "XPS C 1s, band 2: C2 = central carbon, core-ionised state 2",
     "XPS/ccsd/Carbon/state2", "XPS/XPS_band2_C2_central_carbon.md"),
    ("XPS C3", "XPS C 1s, band 3: C3 = nitrile carbon, core-ionised state 3",
     "XPS/ccsd/Carbon/state3", "XPS/XPS_band3_C3_nitrile_carbon.md"),
    ("XPS N", "XPS N 1s, core-ionised state", "XPS/ccsd/Nitrogen", "XPS/XPS_N1s_nitrogen.md"),
    ("NEXAFS C 1+2", "NEXAFS C 1s, states 1+2 (gradient of eT state 1)", "NEXAFS/ccsd/Carbon/state1_2", None),
    ("NEXAFS C 3+4", "NEXAFS C 1s, states 3+4 (gradient of eT state 3)", "NEXAFS/ccsd/Carbon/state3_4", None),
    ("NEXAFS C 5+6", "NEXAFS C 1s, states 5+6 (gradient of eT state 5)", "NEXAFS/ccsd/Carbon/state5_6", None),
    ("NEXAFS N", "NEXAFS N 1s (gradient of eT state 1)", "NEXAFS/ccsd/Nitrogen", None),
]


# ======================================================================================
# Markdown output
# ======================================================================================
class Doc:
    """Collects Markdown lines."""

    def __init__(self):
        self.lines = []

    def w(self, text=""):
        self.lines.append(text)

    def heading(self, level, text):
        self.w()
        self.w("#" * level + " " + text)
        self.w()

    def table(self, header, rows, align=None):
        """Markdown table; align = string of 'l'/'r' per column (default: first l, rest r)."""
        align = align or "l" + "r" * (len(header) - 1)
        self.w("| " + " | ".join(header) + " |")
        self.w("|" + "|".join(":---" if a == "l" else "---:" for a in align) + "|")
        for r in rows:
            self.w("| " + " | ".join(str(c) for c in r) + " |")
        self.w()

    def matrix(self, M, rows, cols, fmt="{:.6f}", corner=""):
        self.table([corner] + list(cols),
                   [[f"**{r}**"] + [fmt.format(M[i, j]) for j in range(len(cols))]
                    for i, r in enumerate(rows)])

    def sources(self, items, earlier=None):
        """'Data used' box: items = list of strings (file, line, what)."""
        self.w("> **Data used**")
        self.w(">")
        for it in items:
            self.w(f"> - {it}")
        if earlier:
            self.w(">")
            self.w(f"> **From earlier sections:** {earlier}")
        self.w()

    def code(self, text):
        self.w("```")
        for line in text.strip("\n").splitlines():
            self.w(line)
        self.w("```")
        self.w()


def rel(path):
    """Path relative to the eT_program/vib folder, for the report."""
    path = Path(path).resolve()
    try:
        return str(path.relative_to(VG_ROOT.parent))
    except ValueError:
        return str(path)


def loc(path, line=None):
    """`path`, line N  (for the Data used boxes)."""
    return f"`{rel(path)}`" + (f", line {line}" if line else "")


def line_of(path, test):
    """1-based number of the first line of path for which test(line) is True."""
    for k, l in enumerate(open(path, errors="ignore"), start=1):
        if test(l):
            return k
    return None


# ======================================================================================
# Reading eT and FCclasses data (for the checks and the source references)
# ======================================================================================
def read_et_hessian(path):
    """Lower-triangle Hessian printed by eT, eT's harmonic frequencies (cm-1), line numbers."""
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if "Lower triangular elements of the Hessian" in l)
    values, k = [], i + 2
    while lines[k].strip():
        values += [float(v) for v in lines[k].split()]
        k += 1
    j = next(k for k, l in enumerate(lines) if "- Harmonic frequencies (cm-1)" in l)
    freqs, k = [], j + 2
    while lines[k].strip():
        freqs.append(float(lines[k].split()[1]))
        k += 1
    return np.array(values), np.array(freqs), i + 1, j + 1


def read_fcc_modes(path):
    """FCclasses' ground-state normal modes: wavenumbers (cm-1), mass-weighted Cartesian
    vectors (3N x nmodes) and the line of the 'STATE1 NORMAL MODE MATRIX IN MWC' header."""
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if "STATE1 NORMAL MODE MATRIX IN MWC" in l)
    freqs, vecs, cur, k = {}, {}, None, i + 1
    while k < len(lines) and "STATE2 NORMAL MODE MATRIX" not in lines[k]:
        s = lines[k].split()
        if lines[k].strip().startswith("ROOT NO."):
            cur = [int(v) for v in s[2:]]
            k += 1
            while not lines[k].strip():
                k += 1
            for m, f in zip(cur, lines[k].split()):
                freqs[m], vecs[m] = float(f), []
        elif cur and len(s) == len(cur) + 1 and s[0].isdigit():
            for m, v in zip(cur, s[1:]):
                vecs[m].append(float(v))
        k += 1
    modes = sorted(freqs)
    return np.array([freqs[m] for m in modes]), np.array([vecs[m] for m in modes]).T, i + 1


def read_grad(path):
    """GRAD block of an FCclasses state file (Eh/bohr), its comment and line number."""
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("GRAD"))
    values = []
    for line in lines[i + 1:]:
        if not line.strip() or line[0].isalpha():
            break
        values += [float(v) for v in line.split()]
    comment = lines[i].split(";", 1)[-1].strip() if ";" in lines[i] else ""
    return np.array(values), comment, i + 1


def read_huang_rhys(path):
    """Huang-Rhys factors written by FCclasses (HuangRhys.dat), in FCclasses mode order."""
    values = []
    for line in open(path):
        p = line.split()
        if len(p) == 2 and not line.lstrip().startswith("#"):
            values.append(float(p[1]))
    return np.array(values)


_ATOM_LINE = re.compile(r"^\s*(?:\d+\s+)?[A-Z][a-z]?\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)\s*$")
_ET_GRADIENTS = None


def et_gradient_blocks():
    """Every molecular-gradient block printed by eT under VG_ROOT: (file, line, gradient)."""
    global _ET_GRADIENTS
    if _ET_GRADIENTS is None:
        _ET_GRADIENTS = []
        for f in sorted(VG_ROOT.rglob("*grad*.out")):
            lines = open(f, errors="ignore").read().splitlines()
            i = 0
            while i < len(lines) - 4:
                if all(_ATOM_LINE.match(l) for l in lines[i:i + 5]):
                    header = next((lines[j] for j in range(i - 1, max(i - 6, -1), -1)
                                   if "radient" in lines[j]), "")
                    if "Molecular gradient" in header or "Total molecular gradient" in header:
                        g = np.array([[float(v) for v in _ATOM_LINE.match(l).groups()]
                                      for l in lines[i:i + 5]]).ravel()
                        _ET_GRADIENTS.append((f, i + 1, g))
                    i += 5
                else:
                    i += 1
    return _ET_GRADIENTS


def find_et_gradient(g, prefer):
    """eT file and line holding gradient g; prefer files under the folder `prefer` and
    .molecular_gradient.out files (the dedicated gradient output)."""
    hits = [(f, l) for f, l, v in et_gradient_blocks() if np.abs(v - g).max() < 1e-9]
    if not hits:
        return None, None
    hits.sort(key=lambda h: (prefer not in str(h[0]), "molecular_gradient" not in h[0].name))
    return hits[0]


def check_all_state_files(xyz, H):
    """Compare every FCclasses state file under VerticalGradient with the geometry and
    Hessian used here. One row per folder: (folder, files, geometry diff, Hessian diff, MODEL)."""
    rows = []
    for folder in sorted({p.parent for p in VG_ROOT.rglob("*.fcc")}):
        data = [P.read_fcc(f) for f in sorted(folder.glob("*.fcc"))]
        d_geom = max(np.abs(x - xyz).max() for _, x, _ in data)
        d_hess = max(np.abs(h - H).max() for _, _, h in data)
        models = set()
        for inp in folder.glob("*.inp"):
            m = re.search(r"^\s*MODEL\s*=\s*(\w+)", inp.read_text(), re.M)
            if m:
                models.add(m.group(1))
        rows.append((str(folder.relative_to(VG_ROOT)), len(data), d_geom, d_hess,
                     "/".join(sorted(models)) or "?"))
    return rows


def atom_labels(atoms):
    """Report labels in .fcc order (N, C, C, C, H): carbons numbered in order of ionisation
    (increasing C 1s binding energy) from the H end, C1 = C-H carbon; N and H unnumbered."""
    n_carbon = atoms.count("C")
    labels, seen = [], 0
    for a in atoms:
        if a == "C":
            labels.append(f"C{n_carbon - seen}")
            seen += 1
        else:
            labels.append(a)
    return labels


def phase_pattern(L_col, names, f_diag, lam_k, nstr):
    """Signs of the stretches in one mode, relative to the coordinate with the largest PED term
    (that one is +). Only coordinates with a PED term >= 1 % are shown."""
    terms = f_diag[:nstr] * L_col[:nstr] ** 2 / lam_k * 100
    ref = np.sign(L_col[int(np.argmax(terms))])
    return ", ".join(f"{names[i]} {'+' if np.sign(L_col[i]) * ref > 0 else '−'}"
                     for i in range(nstr) if terms[i] >= 1.0)


# ======================================================================================
# Report
# ======================================================================================
def main():
    fcc = Path(sys.argv[1]) if len(sys.argv) > 1 else FCC
    report = Path(sys.argv[2]) if len(sys.argv) > 2 else REPORT

    # ---------- the calculation itself, done by ped.py --------------------------------
    atoms, xyz, H = P.read_fcc(fcc)
    with contextlib.redirect_stdout(io.StringIO()):
        lam, freq, d, masses = P.normal_modes(atoms, xyz, H)
    names, B = P.b_matrix(xyz)
    groups, ped_norm, raw_sum, f_diag = P.ped(H, masses, lam, d, names, B)
    n, natoms, nmodes, nstr = 3 * len(atoms), len(atoms), len(freq), len(P.STRETCHES)
    lab = atom_labels(atoms)
    cart = [f"{l}{c}" for l in lab for c in "xyz"]
    modes = [f"mode {k + 1}" for k in range(nmodes)]
    L = B @ d
    m_inv = np.diag(1 / masses)
    A = m_inv @ B.T @ np.linalg.inv(B @ m_inv @ B.T)
    F = A.T @ H @ A
    assert np.allclose(np.diag(F), f_diag)

    # ---------- source locations --------------------------------------------------------
    geom_line = line_of(fcc, lambda l: l.startswith("GEOM"))
    hess_line = line_of(fcc, lambda l: l.startswith("HESS"))
    et_tril, et_freq, et_hess_line, et_freq_line = (read_et_hessian(ET_HESSIAN)
                                                    if ET_HESSIAN.exists() else (None,) * 4)
    fcc_freq, fcc_vec, fcc_mode_line = read_fcc_modes(FCC_OUT) if FCC_OUT.exists() else (None,) * 3
    SRC_GEOM = (f"Geometry: {loc(fcc, geom_line)} (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ "
                f"optimised geometry {loc(ET_GEOMETRY)}")
    SRC_HESS = (f"Hessian: {loc(fcc, hess_line)} (block `HESS`, lower triangle, Eh/bohr²) = eT "
                f"CCSD/aug-cc-pVTZ Hessian {loc(ET_HESSIAN, et_hess_line)}")
    SRC_MASS = "Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me"
    SRC_FCC_MODES = (f"FCclasses normal modes (same Hessian): {loc(FCC_OUT, fcc_mode_line)} "
                     "('STATE1 NORMAL MODE MATRIX IN MWC')")

    # ---------- section 8 numbers (needed for the summary) ------------------------------
    omega = np.sqrt(lam)
    states = []
    for short, label, folder, band_file in FINAL_STATES:
        folder = VG_ROOT / folder
        fcc_x = sorted(folder.glob("*excited*.fcc"))[0]
        g, comment, g_line = read_grad(fcc_x)
        et_file, et_line = find_et_gradient(g, str(folder.parents[1] if "Carbon" in str(folder)
                                                   else folder.parent))
        g_int = A.T @ g
        proj = d.T @ g
        dQ = -proj / lam
        S = omega * dQ ** 2 / 2
        hr = folder / "HuangRhys.dat"
        S_fcc = read_huang_rhys(hr) if hr.exists() else None
        fout = sorted(folder.glob("fcc_*.out"))
        reorg_fcc, reorg_line = None, None
        if fout:
            reorg_line = line_of(fout[0], lambda l: "Reorganization Energy on State2" in l)
            if reorg_line:
                reorg_fcc = float(open(fout[0]).read().splitlines()[reorg_line - 1].split()[-1])
        twin = Path(str(folder).replace("/ccsd/", "/cc3/"))
        twin_files = sorted(twin.glob("*excited*.fcc")) if twin.exists() else []
        same_cc3 = bool(twin_files) and np.allclose(read_grad(twin_files[0])[0], g, atol=1e-12)
        states.append(dict(short=short, label=label, folder=folder, fcc=fcc_x, g=g, comment=comment,
                           g_line=g_line, et_file=et_file, et_line=et_line, g_int=g_int, proj=proj,
                           dQ=dQ, S=S, S_fcc=S_fcc, hr=hr, fout=fout[0] if fout else None,
                           reorg=np.sum(proj ** 2 / (2 * lam)) * HARTREE_TO_EV,
                           reorg_fcc=reorg_fcc, reorg_line=reorg_line,
                           twin=twin_files[0] if twin_files else None, same_cc3=same_cc3,
                           band_file=band_file, dr=(L @ dQ) * BOHR_TO_ANGSTROM))

    doc = Doc()
    # ====================================================================================
    doc.w("# Vibrational analysis of cyanoacetylene (HC3N): normal modes, PED and VG intensities")
    doc.w()
    doc.w(f"Written by `{rel(__file__)}` (calculation: `{rel(P.__file__)}`). "
          "Atomic units (Eh, bohr, electron mass me) unless stated otherwise. "
          "Open in VS Code with **Ctrl+Shift+V** to see the tables rendered.")
    doc.w()
    doc.w("**Atoms:** N≡C3–C2≡C1–H. Carbons are numbered in order of ionisation (increasing C 1s "
          "binding energy): **C1** = C–H carbon (XPS band 1), **C2** = central carbon (band 2), "
          "**C3** = nitrile carbon (band 3).  ")
    doc.w("**Modes:** numbered by increasing wavenumber, as in FCclasses (labels Xᵛ on the spectra). "
          "eT numbers them the other way round: eT mode = 11 − FCclasses mode.")
    doc.w()
    doc.w("**Contents:** [Summary](#summary) · [0. Data sources](#0-data-sources-and-checks) · "
          "[1. Input data](#1-input-data) · [2. Normal modes](#2-normal-modes) · "
          "[3. B matrix](#3-internal-coordinates-and-the-wilson-b-matrix) · "
          "[4. L = B d](#4-the-modes-in-internal-coordinates-l--b-d) · "
          "[5. F = AᵀHA](#5-force-constants-in-internal-coordinates-f--aᵀ-h-a) · "
          "[6. PED](#6-ped-share-of-each-internal-coordinate-in-each-mode) · "
          "[7. Result](#7-result-mode-assignments) · "
          "[8. VG intensities](#8-why-the-modes-are-excited-vg-model)")

    # ---------- summary ------------------------------------------------------------------
    doc.heading(2, "Summary")
    doc.w("**Mode assignments** (PED, % normalised per mode, section 7; phases from the signs of L, "
          "section 4 — `+`/`−` = in/out of phase with the main coordinate):")
    doc.w()
    rows = []
    for k in range(nmodes):
        parts = sorted(((ped_norm[g, k], groups[g]) for g in range(len(groups))
                        if ped_norm[g, k] >= P.REPORT_MIN), reverse=True)
        rows.append([k + 1, nmodes - k, f"{freq[k]:.0f}", ", ".join(f"{x:.0f}% {g}" for x, g in parts),
                     phase_pattern(L[:, k], names, f_diag, lam[k], nstr) if k >= 6 else "(bend pair)"])
    doc.table(["FCC mode", "eT mode", "cm⁻¹", "PED (≥ 10 %)", "phases of the stretches"], rows, "lrrll")
    doc.w("**Huang–Rhys factors** of the stretching modes in every final state (VG model, section 8; "
          "the bends have S = 0). The 0-0 line carries exp(−ΣS) of each band.")
    doc.w()
    doc.table(["final state"] + [f"S{k + 1} ({freq[k]:.0f})" for k in range(6, nmodes)]
              + ["ΣS", "0-0 line", "λ_reorg (eV)"],
              [[s["label"]] + [f"**{s['S'][k]:.3f}**" if k == int(np.argmax(s["S"])) else f"{s['S'][k]:.3f}"
                               for k in range(6, nmodes)]
               + [f"{s['S'].sum():.3f}", f"{np.exp(-s['S'].sum()) * 100:.1f} %", f"{s['reorg']:.3f}"]
               for s in states])

    # ====================================================================================
    doc.heading(2, "0. Data sources and checks")
    doc.w("Every number in this report is calculated from the data below. Each later section "
          "repeats, in a **Data used** box, which of these it uses and where they are.")
    doc.w()
    src_rows = [
        ["Ground-state geometry", "eT", loc(ET_GEOMETRY), "CCSD/aug-cc-pVTZ optimisation (job 1_geom_opt_gs)"],
        ["", "FCclasses input", loc(fcc, geom_line), "block `GEOM` (Angstrom), copy of the eT geometry"],
        ["Ground-state Hessian", "eT", loc(ET_HESSIAN, et_hess_line),
         "CCSD/aug-cc-pVTZ, central differences of analytical gradients (1.0E-04 au)"],
        ["", "FCclasses input", loc(fcc, hess_line), "block `HESS` (lower triangle, Eh/bohr²), copy of the eT Hessian"],
        ["Harmonic wavenumbers", "eT", loc(ET_HESSIAN, et_freq_line), "used only as a check"],
        ["Normal modes", "FCclasses", loc(FCC_OUT, fcc_mode_line), "used only as a check (section 2c, 4)"],
        ["Final-state gradients", "eT → FCclasses", "see section 8", "one `GRAD` block per final state"],
        ["Huang–Rhys factors", "FCclasses", "`HuangRhys.dat` per final state", "used only as a check (section 8)"],
        ["Masses", "ped.py", "`MASSES`", "N 14.003074, C 12.000000, H 1.007825 amu"],
    ]
    doc.table(["data", "program", "file, line", "note"], src_rows, "llll")
    doc.w("**Check that the FCclasses state file holds the eT data:**")
    doc.w()
    checks = []
    if ET_GEOMETRY.exists():
        et_xyz = np.array([[float(v) for v in l.split()[1:4]]
                           for l in open(ET_GEOMETRY).read().splitlines()[2:2 + natoms]])
        checks.append(["geometry", loc(ET_GEOMETRY),
                       f"{np.abs(et_xyz * P.BOHR_PER_ANGSTROM - xyz).max():.1e} bohr"])
    if et_tril is not None:
        checks.append(["Hessian", loc(ET_HESSIAN, et_hess_line),
                       f"{np.abs(et_tril - H[np.tril_indices(n)]).max():.1e} Eh/bohr² ({len(et_tril)} elements)"])
    doc.table(["quantity", "compared with", "largest difference"], checks, "llr")
    doc.w("**Does this PED apply to every spectrum (XPS and NEXAFS, C and N, CCSD and CC3)?** Every "
          f"FCclasses state file under `{rel(VG_ROOT)}/` (ground and final state) is compared with the "
          "geometry and Hessian used here; MODEL is read from the FCclasses input in each folder.")
    doc.w()
    rows = check_all_state_files(xyz, H)
    doc.table(["folder", "files", "geometry diff (bohr)", "Hessian diff (Eh/bohr²)", "MODEL"],
              [[f"`{r[0]}`", r[1], f"{r[2]:.1e}", f"{r[3]:.1e}", r[4]] for r in rows], "lrrrl")
    if all(r[2] < 1e-8 and r[3] < 1e-8 for r in rows) and all(r[4] == "VG" for r in rows):
        doc.w("**Result:** all state files hold the same geometry and the same CCSD Hessian, and all "
              "spectra use the vertical gradient (VG) model. In VG the final (core-excited or "
              "core-ionised) state is given the ground-state Hessian, so its normal modes and "
              "wavenumbers are those of the ground state. The PED depends only on geometry, Hessian "
              "and masses, so the PED and the mode assignments are the same for all NEXAFS and XPS "
              "spectra, at both edges, in the CCSD and the CC3 folders. What differs between spectra "
              "is the final-state energy and gradient, i.e. *how strongly* each mode is excited "
              "(section 8), not *what motion* each mode is.")
    else:
        doc.w("**Result:** NOT all state files hold the same geometry and Hessian with MODEL = VG "
              "(see the table). The PED applies only to the folders with zero differences and VG.")
    doc.w()

    # ====================================================================================
    doc.heading(2, "1. Input data")
    doc.heading(3, "1a. Geometry")
    doc.sources([SRC_GEOM, SRC_MASS])
    doc.table(["atom", "x (Å)", "y (Å)", "z (Å)", "x (bohr)", "y (bohr)", "z (bohr)", "mass (amu)", "mass (me)"],
              [[f"**{lab[i]}**"] + [f"{v:.9f}" for v in xyz[i] / P.BOHR_PER_ANGSTROM]
               + [f"{v:.9f}" for v in xyz[i]] + [f"{P.MASSES[a]:.6f}", f"{masses[3 * i]:.4f}"]
               for i, a in enumerate(atoms)])
    doc.w(f"bohr = Å × {P.BOHR_PER_ANGSTROM:.9f}. The molecule lies along x; the atoms are listed in "
          "the order of the .fcc file (from the N end).")
    doc.heading(3, "1b. Cartesian Hessian H (Eh/bohr²)")
    doc.sources([SRC_HESS])
    doc.w("The file gives the lower triangle row by row (120 numbers); H is completed by symmetry, "
          "H_ij = H_ji.")
    doc.w()
    doc.matrix(H, cart, cart, "{:.7f}")

    # ====================================================================================
    doc.heading(2, "2. Normal modes")
    doc.heading(3, "2a. Eigenvalues of the mass-weighted Hessian")
    doc.sources([SRC_HESS, SRC_MASS,
                 f"Check: eT harmonic wavenumbers {loc(ET_HESSIAN, et_freq_line)}; "
                 f"FCclasses wavenumbers {loc(FCC_OUT, fcc_mode_line)}"],
                earlier="H (1b), masses (1a)")
    doc.code("Hmw_ij = H_ij / sqrt(m_i m_j)      (m in me; each atom's mass for its x, y and z)\n"
             f"wavenumber (cm-1) = sqrt(lambda) x {P.HARTREE_TO_CM}")
    Hmw = H / np.sqrt(np.outer(masses, masses))
    all_lam = np.linalg.eigvalsh(Hmw)
    n_zero = n - nmodes
    rows = []
    for i, l in enumerate(all_lam):
        root = np.sign(l) * np.sqrt(abs(l))
        rows.append([i + 1, f"{l:.9e}", f"{root:.9e}", f"{root * P.HARTREE_TO_CM:.2f}",
                     "translation/rotation, dropped" if i < n_zero else f"**mode {i - n_zero + 1}**"])
    doc.table(["no.", "λ (au)", "√λ (au)", "cm⁻¹", ""], rows, "rrrrl")
    doc.w(f"Linear molecule: 3 translations + 2 rotations = {n_zero} eigenvalues should be zero; they "
          "are not exactly zero because the Hessian is numerical (a negative eigenvalue is shown as a "
          "negative wavenumber). Modes 1+2, 3+4 and 5+6 are degenerate pairs of bends (the same bend "
          "in two perpendicular planes); within a pair the y/z components are arbitrary, but the PED "
          "of the pair is not.")
    doc.w()
    doc.w("**Comparison with eT and FCclasses:**")
    doc.w()
    rows = []
    for k in range(nmodes):
        e = et_freq[nmodes - 1 - k] if et_freq is not None else np.nan
        f = fcc_freq[k] if fcc_freq is not None else np.nan
        rows.append([k + 1, nmodes - k, f"{freq[k]:.2f}", f"{e:.2f}", f"{freq[k] - e:+.2f}",
                     f"{f:.2f}", f"{freq[k] - f:+.3f}"])
    doc.table(["FCC mode", "eT mode", "this work", "eT", "diff", "FCclasses", "diff"], rows)
    doc.w("FCclasses gives the same wavenumbers (it diagonalises the same Hessian). eT differs by up "
          "to about 1 cm⁻¹; eT uses its own masses and constants, the cause has not been traced.")
    doc.heading(3, "2b. Cartesian displacements d_k = eigenvector / √m")
    doc.w("bohr per unit mass-weighted normal coordinate (me^-1/2). Columns = modes, rows = Cartesians.")
    doc.w()
    doc.matrix(d, cart, modes, "{:.3e}")
    if fcc_vec is not None:
        doc.heading(3, "2c. Check against FCclasses' normal modes")
        doc.sources([SRC_FCC_MODES], earlier="eigenvectors of 2a")
        l_ours = d * np.sqrt(masses)[:, None]
        l_ours /= np.linalg.norm(l_ours, axis=0)
        l_fcc = fcc_vec / np.linalg.norm(fcc_vec, axis=0)
        overlap = []
        for k in range(nmodes):
            same = [j for j in range(nmodes) if abs(freq[j] - freq[k]) < 0.01]
            overlap.append(np.linalg.norm(l_ours[:, same].T @ l_fcc[:, k]))
        doc.w("Overlap of each FCclasses mode vector with this work's mode (for a degenerate pair: with "
              "the pair). 1 = the same vibration; the overall sign of a mode is arbitrary.")
        doc.w()
        doc.table(["FCC mode"] + [str(k + 1) for k in range(nmodes)],
                  [["overlap"] + [f"{o:.6f}" for o in overlap]])

    # ====================================================================================
    doc.heading(2, "3. Internal coordinates and the Wilson B matrix")
    doc.sources([SRC_GEOM], earlier="geometry (1a)")
    doc.w("3N − 5 = 10 internal coordinates: 4 bond stretches and 3 linear bends, each bend with two "
          "components (a, b) in perpendicular planes.")
    doc.w()
    doc.table(["bond", "atoms", "length (bohr)", "length (Å)"],
              [[nm, f"{lab[a]}–{lab[b]}", f"{np.linalg.norm(xyz[a] - xyz[b]):.9f}",
                f"{np.linalg.norm(xyz[a] - xyz[b]) / P.BOHR_PER_ANGSTROM:.6f}"]
               for nm, a, b in P.STRETCHES], "llrr")
    axis = (xyz[0] - xyz[-1]) / np.linalg.norm(xyz[0] - xyz[-1])
    helper = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    perp1 = np.cross(axis, helper)
    perp1 /= np.linalg.norm(perp1)
    perp2 = np.cross(axis, perp1)
    doc.code("B_iq = d(internal coordinate i) / d(Cartesian q)\n"
             "  stretch r(A-B):  +e on atom A, -e on atom B, e = unit vector from B to A\n"
             "  bend A-B-C (B in the middle), component along p:\n"
             "                   +p/r_AB on A,  +p/r_BC on C,  -p (1/r_AB + 1/r_BC) on B\n"
             "  (change of the angle away from 180 degrees, in radians, for small displacements)\n"
             f"Molecular axis (H -> N): ({axis[0]:.6f}, {axis[1]:.6f}, {axis[2]:.6f})\n"
             f"Bend directions: a = ({perp1[0]:.1f}, {perp1[1]:.1f}, {perp1[2]:.1f}), "
             f"b = ({perp2[0]:.1f}, {perp2[1]:.1f}, {perp2[2]:.1f})")
    rows = []
    for nm, a, b, c in P.BENDS:
        r_ab, r_bc = np.linalg.norm(xyz[a] - xyz[b]), np.linalg.norm(xyz[b] - xyz[c])
        rows.append([nm, f"{lab[a]}–{lab[b]}–{lab[c]}", f"{1 / r_ab:.6f}", f"{1 / r_bc:.6f}",
                     f"{1 / r_ab + 1 / r_bc:.6f}"])
    doc.table(["bend", "atoms A–B–C", "1/r_AB", "1/r_BC", "sum (bohr⁻¹)"], rows, "llrrr")
    doc.w("**B matrix** (rows = internal coordinates, columns = Cartesians; stretches dimensionless, "
          "bends in rad/bohr):")
    doc.w()
    doc.matrix(B, names, cart, "{:.5f}")

    # ====================================================================================
    doc.heading(2, "4. The modes in internal coordinates: L = B d")
    doc.sources([SRC_HESS + " (through d)", SRC_GEOM + " (through B)"], earlier="B (3), d (2b)")
    doc.w("L_ik = how much internal coordinate i (a bond length or angle) changes when the molecule is "
          "displaced along normal mode k by one unit of the mass-weighted normal coordinate. The "
          "**signs within a column** give the phases: equal signs = the bonds stretch together (in "
          "phase), opposite signs = one stretches while the other shrinks (out of phase). The overall "
          "sign of a column is arbitrary.")
    doc.w()
    doc.matrix(L, names, modes, "{:.3e}")
    doc.w("**Phases of the stretching modes** (relative to the coordinate with the largest PED term; "
          "coordinates with a PED term ≥ 1 %):")
    doc.w()
    rows = [[k + 1, f"{freq[k]:.0f}", phase_pattern(L[:, k], names, f_diag, lam[k], nstr)]
            for k in range(6, nmodes)]
    doc.table(["mode", "cm⁻¹", "phases"], rows, "rrl")
    if fcc_vec is not None:
        doc.w("**Same from FCclasses' normal modes** (L_FCC = B · vector/√m, scaled to this work's L; "
              "the sign column shows whether FCclasses chose the opposite overall sign):")
        doc.w()
        doc.sources([SRC_FCC_MODES], earlier="B (3)")
        d_fcc = fcc_vec / np.sqrt(masses / P.AMU_TO_ME)[:, None]
        L_fcc = B @ d_fcc
        rows = []
        for k in range(6, nmodes):
            c = (L[:nstr, k] @ L_fcc[:nstr, k]) / (L_fcc[:nstr, k] @ L_fcc[:nstr, k])
            dev = np.abs(c * L_fcc[:nstr, k] - L[:nstr, k]).max() / np.abs(L[:nstr, k]).max()
            rows.append([k + 1] + [f"{c * L_fcc[i, k]:.3e}" for i in range(nstr)]
                        + ["opposite" if c < 0 else "same", f"{dev:.1e}"])
        doc.table(["mode"] + names[:nstr] + ["overall sign", "largest relative diff"], rows, "rrrrrlr")

    # ====================================================================================
    doc.heading(2, "5. Force constants in internal coordinates: F = Aᵀ H A")
    doc.sources([SRC_HESS, SRC_MASS], earlier="H (1b), B (3), masses (1a)")
    doc.code("A = M^-1 B^T (B M^-1 B^T)^-1      (M = diagonal matrix of the masses)\n"
             "A turns a change of the internal coordinates into Cartesian displacements that do not\n"
             "translate or rotate the molecule; B A = 1.")
    doc.w(f"Check: largest deviation of B A from the unit matrix = "
          f"{np.abs(B @ A - np.eye(len(names))).max():.1e}")
    doc.w()
    doc.w("**A matrix** (rows = Cartesians, bohr; columns = internal coordinates):")
    doc.w()
    doc.matrix(A, cart, names, "{:.5f}")
    doc.w("**F matrix** (stretch–stretch Eh/bohr², bend–bend Eh/rad², stretch–bend Eh/(bohr rad)):")
    doc.w()
    doc.matrix(F, names, names, "{:.5f}")
    doc.w("**Diagonal force constants F_ii** (used in the PED and in section 8):")
    doc.w()
    doc.table(names, [[f"{f:.6f}" for f in np.diag(F)]], "r" * len(names))

    # ====================================================================================
    doc.heading(2, "6. PED: share of each internal coordinate in each mode")
    doc.sources([SRC_HESS + " (through λ, L and F)"], earlier="λ (2a), L (4), F (5)")
    doc.code("Potential energy of mode k:  lambda_k = sum_ij F_ij L_ik L_jk          (exact)\n"
             "PED keeps the diagonal terms: PED_ik  = F_ii L_ik^2 / lambda_k x 100 %")
    full = np.einsum("ij,ik,jk->k", F, L, L) / lam * 100
    doc.w("Check of the exact sum (diagonal + off-diagonal terms, % of λ_k): "
          + ", ".join(f"{x:.4f}" for x in full))
    doc.w()
    contributions = np.diag(F)[:, None] * L ** 2 / lam[None, :] * 100
    doc.heading(3, f"6a. Every term of at least {SHOW_MIN} %, written out")
    rows = []
    for k in range(nmodes):
        first = True
        for i, nm in enumerate(names):
            if contributions[i, k] >= SHOW_MIN:
                rows.append([f"**{k + 1}** ({freq[k]:.1f} cm⁻¹)" if first else "", nm, f"{F[i, i]:.6f}",
                             f"{L[i, k]:+.4e}", f"{lam[k]:.6e}", f"{contributions[i, k]:.2f}"])
                first = False
        rows.append(["", "*raw sum of all 10 terms*", "", "", "", f"*{contributions[:, k].sum():.2f}*"])
    doc.table(["mode", "coordinate", "F_ii", "L_ik", "λ_k", "F_ii L_ik² / λ_k × 100 (%)"], rows, "llrrrr")
    doc.heading(3, "6b. All diagonal terms (%)")
    doc.matrix(contributions, names, modes, "{:.2f}")
    doc.heading(3, "6c. Bend components (a, b) added")
    doc.w("The raw sum differs from 100 % by the off-diagonal (coupling) terms that the PED leaves out.")
    doc.w()
    base = [nm.rstrip("ab") if nm.startswith("β") else nm for nm in names]
    grouped = np.array([contributions[[i for i, nm in enumerate(base) if nm == g]].sum(0) for g in groups])
    assert np.allclose(grouped.sum(0), raw_sum)
    doc.matrix(np.vstack([grouped, grouped.sum(0)]), groups + ["raw sum"], modes, "{:.2f}")
    doc.heading(3, "6d. Normalised PED = term / raw sum × 100 (largest term of each mode)")
    rows = []
    for k in range(nmodes):
        g = int(np.argmax(grouped[:, k]))
        rows.append([k + 1, groups[g], f"{grouped[g, k]:.2f}", f"{raw_sum[k]:.2f}", f"{ped_norm[g, k]:.2f}"])
    doc.table(["mode", "coordinate", "term (%)", "raw sum (%)", "normalised (%)"], rows, "rlrrr")
    assert np.allclose(grouped / raw_sum * 100, ped_norm)

    # ====================================================================================
    doc.heading(2, "7. Result: mode assignments")
    doc.sources([SRC_HESS + " (through the PED)"], earlier="PED (6d), phases (4)")
    doc.w("PED (%), normalised per mode. Raw sum close to 100 % = little coupling between the "
          "coordinates, so the PED is a reliable description.")
    doc.w()
    doc.table(["FCC", "eT", "cm⁻¹"] + groups + ["raw sum"],
              [[k + 1, nmodes - k, f"{freq[k]:.1f}"] + [f"{x:.0f}" for x in ped_norm[:, k]]
               + [f"{raw_sum[k]:.0f}"] for k in range(nmodes)])
    rows = []
    for k in range(nmodes):
        parts = sorted(((ped_norm[g, k], groups[g]) for g in range(len(groups))
                        if ped_norm[g, k] >= P.REPORT_MIN), reverse=True)
        rows.append([k + 1, f"{freq[k]:.0f}", ", ".join(f"{x:.0f}% {g}" for x, g in parts),
                     phase_pattern(L[:, k], names, f_diag, lam[k], nstr) if k >= 6 else "(bend pair)"])
    doc.w(f"**Contributions ≥ {P.REPORT_MIN:.0f} % and phases:**")
    doc.w()
    doc.table(["mode", "cm⁻¹", "PED", "phases of the stretches"], rows, "rrll")

    # ====================================================================================
    doc.heading(2, "8. Why the modes are excited (VG model)")
    doc.w("In the vertical gradient (VG) model used by FCclasses, the final (core-ionised or "
          "core-excited) state has the ground-state Hessian and the final-state gradient **g** at the "
          "ground-state geometry. Everything below follows from g and sections 1–5:")
    doc.w()
    doc.code("g_int = A^T g            force on each internal coordinate (Eh/bohr for stretches)\n"
             "                         g_int > 0: energy rises as the bond lengthens -> bond SHORTENS\n"
             "                         For this linear chain: g_int of a bond = sum of g_x of all atoms\n"
             "                         on the N side of that bond. Check: B^T g_int = g\n"
             "F_ii                     diagonal force constant (section 5)\n"
             "-g_int / F_ii            rough bond change if the bonds were independent\n"
             "g.d_k                    force projected on mode k (d_k: section 2b); splits exactly into\n"
             "                         one term per bond:  g.d_k = sum_i g_int,i L_ik  (L: section 4)\n"
             "dQ_k = -g.d_k / lambda_k shift of the final-state minimum along mode k (lambda: 2a)\n"
             "Dr_i = sum_k L_ik dQ_k   full VG bond change; L_ik dQ_k = part carried by mode k\n"
             "S_k  = omega_k dQ_k^2 / 2 = (g.d_k)^2 / (2 omega_k^3)     Huang-Rhys factor\n"
             "                         (atomic units, omega_k = sqrt(lambda_k))\n"
             "Intensities (0 K):       line with n quanta in mode k ~ exp(-S_k) S_k^n / n!\n"
             "                         0-0 line = exp(-sum_k S_k)\n"
             "lambda_reorg = sum_k (g.d_k)^2 / (2 lambda_k)   reorganisation energy")
    doc.w("The 1/ω³ in S_k makes low-frequency modes much easier to excite for the same projected "
          "force. Signs: Δr < 0 = bond shorter in the final state. The bends "
          "(modes 1–6) get no force (every gradient lies along the molecular axis), so S = 0 for them.")
    doc.w()
    doc.w("**Overview** (stretching modes; largest S of each state in bold):")
    doc.w()
    doc.table(["final state"] + [f"S{k + 1}" for k in range(6, nmodes)]
              + ["ΣS", "0-0 line", "λ_reorg (eV)", "λ_reorg FCclasses (eV)"],
              [[f"[{s['short']}](#{s['short'].lower().replace(' ', '-').replace('+', '')})"]
               + [f"**{s['S'][k]:.3f}**" if k == int(np.argmax(s["S"])) else f"{s['S'][k]:.3f}"
                  for k in range(6, nmodes)]
               + [f"{s['S'].sum():.3f}", f"{np.exp(-s['S'].sum()) * 100:.1f} %", f"{s['reorg']:.4f}",
                  f"{s['reorg_fcc']:.4f}" if s["reorg_fcc"] is not None else "–"] for s in states])

    ctx = dict(names=names, F=F, L=L, B=B, freq=freq, omega=omega, lam=lam, nstr=nstr,
               nmodes=nmodes, f_diag=f_diag, ped_norm=ped_norm, groups=groups, raw_sum=raw_sum,
               SRC_HESS=SRC_HESS, SRC_GEOM=SRC_GEOM, SRC_MASS=SRC_MASS, report=report)
    for s in states:
        doc.heading(3, s["short"])
        doc.w(f"*{s['label']}*")
        doc.w()
        doc.sources(state_sources(s, ctx), earlier="A and F (5), L (4), d (2b), λ and ω (2a)")
        state_tables(doc, s, ctx, "**(a) Forces, force constants and bond changes**",
                     "**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**",
                     "**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr")

    report.write_text("\n".join(doc.lines) + "\n", encoding="utf-8")
    print(f"Wrote {report} ({len(doc.lines)} lines)")

    # ---------- one file per XPS band ----------------------------------------------------
    for s in states:
        if s["band_file"]:
            write_band_file(s, ctx)


# ======================================================================================
# Per-state tables (used in section 8 of the main report and in the band files)
# ======================================================================================
def state_sources(s, ctx):
    items = [f"Final-state gradient (Eh/bohr): {loc(s['fcc'], s['g_line'])} "
             f"(block `GRAD`, comment: '{s['comment']}')"]
    items.append(f"= eT gradient {loc(s['et_file'], s['et_line'])}" if s["et_file"]
                 else "eT source of the gradient: not found")
    items.append("CC3 folder: same gradient (" + loc(s["twin"]) + ")" if s["same_cc3"]
                 else "CC3 folder: " + ("DIFFERENT gradient" if s["twin"] else "none"))
    if s["S_fcc"] is not None:
        items.append(f"Check: FCclasses Huang–Rhys factors {loc(s['hr'])}")
    if s["reorg_line"]:
        items.append(f"Check: FCclasses reorganisation energy {loc(s['fout'], s['reorg_line'])}")
    items.append(ctx["SRC_HESS"] + " (through A, F, L, d, λ)")
    return items


def state_tables(doc, s, ctx, title_a, title_b, title_c):
    names, F, L, B = ctx["names"], ctx["F"], ctx["L"], ctx["B"]
    freq, omega, nstr, nmodes = ctx["freq"], ctx["omega"], ctx["nstr"], ctx["nmodes"]
    g_int, proj, dQ, S = s["g_int"], s["proj"], s["dQ"], s["S"]
    parts = g_int[:, None] * L
    dr_parts = L * dQ[None, :] * BOHR_TO_ANGSTROM

    if title_a:
        doc.w(title_a)
        doc.w()
    rows = [[names[i], f"{g_int[i]:.5f}", f"{F[i, i]:.4f}",
             f"{-g_int[i] / F[i, i] * BOHR_TO_ANGSTROM:.4f}", f"**{dr_parts[i].sum():.4f}**"]
            for i in range(nstr)]
    doc.table(["bond", "g_int (Eh/bohr)", "F_ii (Eh/bohr²)", "−g/F_ii (Å)", "full VG Δr (Å)"], rows)
    doc.w(f"g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = "
          f"{np.abs(g_int[nstr:]).max():.1e}. Check |Bᵀ g_int − g| = {np.abs(B.T @ g_int - s['g']).max():.1e} Eh/bohr.")
    doc.w()
    doc.w(title_b)
    doc.w()
    rows = [[k + 1, f"{freq[k]:.0f}"] + [f"{parts[i, k] * 1e4:.2f}" for i in range(nstr)]
            + [f"**{proj[k] * 1e4:.2f}**", f"{dQ[k]:.2f}", f"**{S[k]:.4f}**",
               f"{s['S_fcc'][k]:.4f}" if s["S_fcc"] is not None else "–"] for k in range(6, nmodes)]
    doc.table(["mode", "cm⁻¹"] + names[:nstr] + ["= g·d_k", "ΔQ_k", "S_k", "S FCclasses"], rows)
    k1 = int(np.argmax(S))
    k2 = 6 + int(np.argmax(S[6:] * (np.arange(6, nmodes) != k1)))
    notes = [f"Modes 1–6 (bends): largest S = {S[:6].max():.1e}."]
    if s["S_fcc"] is not None:
        notes.append(f"Largest |S − S FCclasses| = {np.abs(S - s['S_fcc'][:nmodes]).max():.1e}.")
    notes.append(f"ΣS = {S.sum():.3f}; 0-0 line = exp(−ΣS) = {np.exp(-S.sum()) * 100:.1f} % of the band; "
                 f"λ_reorg = {s['reorg']:.4f} eV"
                 + (f" (FCclasses {s['reorg_fcc']:.4f} eV)." if s["reorg_fcc"] is not None else "."))
    notes.append(f"S{k1 + 1}/S{k2 + 1} = (g·d{k1 + 1} / g·d{k2 + 1})² × (ω{k2 + 1}/ω{k1 + 1})³ = "
                 f"{(proj[k1] / proj[k2]) ** 2:.3g} × {(omega[k2] / omega[k1]) ** 3:.3g} = {S[k1] / S[k2]:.3g}.")
    for t in notes:
        doc.w("- " + t)
    doc.w()
    doc.w(title_c)
    doc.w()
    rows = [[names[i]] + [f"{dr_parts[i, k]:.4f}" for k in range(6, nmodes)]
            + [f"{dr_parts[i, :6].sum():.4f}", f"**{dr_parts[i].sum():.4f}**"] for i in range(nstr)]
    doc.table(["bond"] + [f"mode {k + 1}" for k in range(6, nmodes)] + ["modes 1–6", "total"], rows)


def read_assignments(path):
    """FCclasses Assignments.dat: list of (cm-1 above 0-0, energy eV, FC^2, {mode: quanta})."""
    lines = open(path).read().splitlines()
    out = []
    for i, l in enumerate(lines):
        p = l.split()
        if len(p) == 7 and re.match(r"^\d+\.0+$", p[0]):
            quanta = {}
            if i + 4 < len(lines) and "Osc2" in lines[i + 3]:
                osc = [int(v) for v in re.findall(r"Osc2=\s*(\d+)", lines[i + 3])]
                nqu = [int(v) for v in re.findall(r"Nqu2=\s*(\d+)", lines[i + 4])]
                quanta = {o: q for o, q in zip(osc, nqu) if o}
            out.append((float(p[4]), float(p[1]), float(p[5]) ** 2, quanta, i + 1))
    return out


def write_band_file(s, ctx):
    """Self-contained Markdown file for one XPS band."""
    names, L, freq, nstr, nmodes = ctx["names"], ctx["L"], ctx["freq"], ctx["nstr"], ctx["nmodes"]
    S, path = s["S"], VG_ROOT / s["band_file"]
    main_link = Path("../" * (len(Path(s["band_file"]).parts) - 1)) / ctx["report"].name
    doc = Doc()
    doc.w(f"# {s['label']}")
    doc.w()
    doc.w(f"Vibronic structure of this XPS band in the vertical gradient (VG) model. Written by "
          f"`{rel(__file__)}`; the derivations (geometry, Hessian, normal modes, B, L, F, PED) are in "
          f"the main report [`{ctx['report'].name}`]({main_link.as_posix()}). Atoms: N≡C3–C2≡C1–H "
          "(carbons numbered in order of ionisation). Modes numbered as in FCclasses. Open with "
          "**Ctrl+Shift+V** in VS Code.")
    doc.w()
    sources = state_sources(s, ctx)
    asg = s["folder"] / "Assignments.dat"
    if asg.exists():
        sources.insert(3, f"Vibronic lines: FCclasses {loc(asg)}")
    sources.insert(-1, ctx["SRC_GEOM"])
    sources.insert(-1, ctx["SRC_MASS"])
    doc.sources(sources)

    # ---- result first
    k1 = int(np.argmax(S))
    order = sorted(range(6, nmodes), key=lambda k: -S[k])
    doc.heading(2, "Result")
    doc.w(f"- Dominant progression: **mode {k1 + 1}** ({freq[k1]:.0f} cm⁻¹, "
          f"{', '.join(f'{ctx['ped_norm'][g, k1]:.0f}% {ctx['groups'][g]}' for g in np.argsort(-ctx['ped_norm'][:, k1]) if ctx['ped_norm'][g, k1] >= P.REPORT_MIN)}), "
          f"S = {S[k1]:.3f}.")
    doc.w("- Huang–Rhys factors: " + ", ".join(f"S{k + 1} = {S[k]:.3f}" for k in order) + ".")
    doc.w(f"- ΣS = {S.sum():.3f}: the 0-0 line carries {np.exp(-S.sum()) * 100:.1f} % of the band; "
          f"reorganisation energy {s['reorg']:.3f} eV.")
    big = sorted(range(nstr), key=lambda i: -abs(s['dr'][i]))[:2]
    doc.w("- Largest bond changes: " + ", ".join(f"{names[i]} {s['dr'][i]:+.4f} Å" for i in big) + ".")
    doc.w()

    # ---- modes involved
    doc.heading(2, "1. The stretching modes (same in every band)")
    doc.sources([ctx["SRC_HESS"], ctx["SRC_GEOM"], ctx["SRC_MASS"]],
                earlier=f"PED and L from the main report, sections 4 and 7")
    rows = []
    for k in range(6, nmodes):
        parts = sorted(((ctx["ped_norm"][g, k], ctx["groups"][g]) for g in range(len(ctx["groups"]))
                        if ctx["ped_norm"][g, k] >= P.REPORT_MIN), reverse=True)
        rows.append([k + 1, f"{freq[k]:.0f}", ", ".join(f"{x:.0f}% {g}" for x, g in parts),
                     phase_pattern(L[:, k], names, ctx["f_diag"], ctx["lam"][k], nstr)])
    doc.table(["mode", "cm⁻¹", "PED (≥ 10 %)", "phases of the stretches"], rows, "rrll")
    doc.w("The bending modes 1–6 are not excited (S = 0): the gradient lies along the molecular axis.")
    doc.w()

    doc.heading(2, "2. Forces, force constants and bond changes")
    doc.code("g_int = A^T g        force on each bond; g_int > 0 -> the bond shortens\n"
             "-g_int / F_ii        rough bond change if the bonds were independent\n"
             "Dr_i = sum_k L_ik dQ_k   full VG bond change (all couplings included)")
    state_tables(doc, s, ctx, "", "## 3. Force projected on each mode and Huang–Rhys factors\n\n"
                 "```\ng.d_k = sum_i g_int,i L_ik      (one term per bond: which bonds drive mode k)\n"
                 "dQ_k  = -g.d_k / lambda_k\nS_k   = (g.d_k)^2 / (2 omega_k^3)\n```\n\n"
                 "Projected force split by bond (10⁻⁴ au):",
                 "## 4. Bond changes carried by each mode\n\nL_ik ΔQ_k (Å); rows add up to the full VG Δr:")

    # ---- vibronic lines
    if asg.exists():
        lines = read_assignments(asg)
        fc2 = np.array([l[2] for l in lines])
        tot = fc2.sum()
        pois = np.array([np.exp(-S.sum()) * np.prod([S[m - 1] ** q / math.factorial(q)
                                                      for m, q in l[3].items()]) for l in lines])
        order = np.argsort(-fc2)
        cum = np.cumsum(fc2[order]) / tot
        doc.heading(2, "5. Vibronic lines (FCclasses)")
        doc.sources([f"FCclasses {loc(asg)} (0 K, VG; absolute energies are the CCSD ones, before "
                     "any shift. The CC3 folder has the same intensities and spacings, since it uses the "
                     "same gradient and Hessian, but CC3 absolute energies)"],
                    earlier="S_k (section 3)")
        doc.w(f"{len(lines)} lines computed; ΣFC² = {tot:.4f} (1 = complete). Lines needed for 90 / 95 / 99 % "
              f"of the intensity: {', '.join(str(int(np.searchsorted(cum, q) + 1)) for q in (0.9, 0.95, 0.99))}. "
              "Poisson column: exp(−ΣS) Π S_k^n / n!, the VG intensity from the Huang–Rhys factors alone.")
        doc.w()
        rows = []
        for j in order[:15]:
            cm, ev, f2, q, ln = lines[j]
            label = " ".join(f"{m}^{n}" for m, n in sorted(q.items(), reverse=True)) or "0-0"
            rows.append([f"`{label}`", f"{cm:.0f}", f"{cm / 8065.544:.3f}", f"{ev:.4f}",
                         f"**{f2 / tot * 100:.2f}**", f"{pois[j] * 100:.2f}", ln])
        doc.table(["line", "cm⁻¹ above 0-0", "eV above 0-0", "energy (eV, CCSD, unshifted)", "% of band",
                   "Poisson (%)", "line in Assignments.dat"], rows)
        doc.w("`X^v` = v quanta in mode X of the core-ionised state; the 15 strongest lines are shown.")
        doc.w()

    path.write_text("\n".join(doc.lines) + "\n", encoding="utf-8")
    print(f"Wrote {path} ({len(doc.lines)} lines)")


if __name__ == "__main__":
    main()
