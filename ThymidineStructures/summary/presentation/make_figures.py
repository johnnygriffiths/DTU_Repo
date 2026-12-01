"""Figures for the conformer presentation, read from ../conformers_summary.csv.

fig_landscape.pdf      : dE+ZPE vs chi for both systems, coloured by chi class
fig_pseudorotation.pdf : pseudorotation wheel (P, nu_max) for both systems
"""
import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CSV = HERE.parent / "conformers_summary.csv"
OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)

SYSTEMS = [("Control (thymidine)", "Thymidine"),
           ("Analogue (cyclobutene-deoxy)", "Analogue")]
CLASS_STYLE = {
    "syn": dict(color="#1f77b4", marker="o"),
    "anti": dict(color="#d62728", marker="s"),
    "high-anti": dict(color="#ff7f0e", marker="D"),
    "other": dict(color="#7f7f7f", marker="^"),
}

rows = list(csv.DictReader(open(CSV, encoding="utf-8-sig")))
plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                     "axes.spines.right": False})


def chi_plot(chi):
    """Put chi near +180 next to the high-anti region at about -160."""
    return chi - 360 if chi > 150 else chi


# --- energy landscape -------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
for ax, (sysname, label) in zip(axes, SYSTEMS):
    sub = [r for r in rows if r["system"] == sysname]
    for cls, st in CLASS_STYLE.items():
        pts = [(chi_plot(float(r["chi"])), float(r["dEZPE_kcal"]))
               for r in sub if r["class"] == cls]
        if pts:
            x, y = zip(*pts)
            ax.scatter(x, y, s=34, edgecolor="k", linewidth=0.4,
                       label=f"{cls} ({len(pts)})", **st)
    for lo, hi in [(-150, -90), (0, 90)]:
        ax.axvspan(lo, hi, color="0.93", zorder=0)
    ax.axhline(2.0, color="0.5", lw=0.8, ls="--")
    ax.set_xlim(-200, 130)
    ax.set_ylim(-0.2, 4.2)
    ax.set_xlabel(r"$\chi$(O4$'$–C1$'$–N1–C2) / °")
    ax.set_title(f"{label} ({len(sub)} conformers)")
    ax.legend(loc="center", bbox_to_anchor=(0.5, 0.45), fontsize=8, frameon=False)
    ax.text(-120, 4.05, "anti", ha="center", fontsize=8, color="0.4")
    ax.text(45, 4.05, "syn", ha="center", fontsize=8, color="0.4")
axes[0].set_ylabel(r"$\Delta(E+\mathrm{ZPE})$ / kcal mol$^{-1}$")
fig.tight_layout()
fig.savefig(OUT / "fig_landscape.pdf")
fig.savefig(OUT / "fig_landscape.png", dpi=200)

# --- pseudorotation wheel ---------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(5.6, 3.3),
                         subplot_kw=dict(projection="polar"))
for ax, (sysname, label) in zip(axes, SYSTEMS):
    sub = [r for r in rows if r["system"] == sysname]
    for cls, st in CLASS_STYLE.items():
        pts = [(math.radians(float(r["P"])), float(r["nu_max"]))
               for r in sub if r["class"] == cls]
        if pts:
            t, rr = zip(*pts)
            ax.scatter(t, rr, s=30, edgecolor="k", linewidth=0.4,
                       label=cls, **st)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_rlim(0, 42)
    ax.set_rticks([20, 30, 40])
    ax.set_rlabel_position(120)
    ax.tick_params(axis="y", labelsize=7, colors="0.4")
    ax.set_xticks([math.radians(a) for a in (0, 90, 180, 270)])
    ax.set_xticklabels(["0°\nN-type", "90°", "S-type\n180°", "270°"],
                       fontsize=8)
    ax.set_title(label, pad=4, fontsize=11)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.legend(*axes[1].get_legend_handles_labels(), loc="lower center", ncol=4,
           fontsize=9, frameon=False, handletextpad=0.2, columnspacing=1.0)
fig.savefig(OUT / "fig_pseudorotation.pdf")
fig.savefig(OUT / "fig_pseudorotation.png", dpi=200)
print("written to", OUT)

# --- crop the Jmol renders of the two nucleosides (white margins removed) --------
# Crop box in units of the 2000x1000 preview (x 180-1820, y 90-950); the TikZ overlays
# in figures/structures.tex use the same box, so keep the two in sync.
import matplotlib.image as mpimg

ROOT = HERE.parent.parent                     # ThymidineStructures/
for name in ("thymidine_control", "thymidine_analogue"):
    img = mpimg.imread(ROOT / f"{name}.png")
    h, w = img.shape[:2]
    sx, sy = w / 2000, h / 1000
    crop = img[int(90 * sy):int(950 * sy), int(180 * sx):int(1820 * sx)]
    mpimg.imsave(OUT / f"{name}_crop.png", crop)
print("cropped nucleoside images written")

# --- energy-level diagram with conformer thumbnails ---------------------------
# Levels: every conformer (dE+ZPE), coloured by chi class. Key conformers (syn global
# minimum, lowest anti, lowest C2'-endo anti) are joined across the two systems by
# dashed lines and drawn as ball-and-stick thumbnails, all aligned on the sugar ring.
import numpy as np

XYZ = {"Control (thymidine)": ROOT / "CREST/control/thymidine_control/gaussian/optfreq/xyz",
       "Analogue (cyclobutene-deoxy)": ROOT / "CREST/deoxy/thymidine_deoxy/gaussian/optfreq/xyz"}
KEY = {"Control (thymidine)": ["control_conf_000", "control_conf_005", "control_conf_007"],
       "Analogue (cyclobutene-deoxy)": ["deoxy_conf_000", "deoxy_conf_010", "deoxy_conf_015"]}
KEY_NAMES = ["syn, C2′-endo", "anti, C3′-endo", "anti, C2′-endo"]
RCOV = {"H": 0.32, "C": 0.76, "N": 0.71, "O": 0.66}
ACOL = {"H": "#f2f2f2", "C": "#7f7f7f", "N": "#2f5fd0", "O": "#e0201b"}
ARAD = {"H": 0.22, "C": 0.34, "N": 0.34, "O": 0.34}


def read_xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0])
    el = [l.split()[0] for l in L[2:2 + n]]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    return el, X


def bonds_of(el, X):
    d = np.linalg.norm(X[:, None] - X[None], axis=-1)
    r = np.array([RCOV[e] for e in el])
    B = (d < r[:, None] + r[None] + 0.4) & (d > 0.1)
    return [(i, j) for i in range(len(el)) for j in range(i + 1, len(el)) if B[i, j]]


def sugar_atoms(el, bonds):
    """Indices of C4', O4', C1', C2', C3', N1 (ether O = O4'; C1' = its C bonded to N)."""
    nb = {i: set() for i in range(len(el))}
    for i, j in bonds:
        nb[i].add(j); nb[j].add(i)
    o4 = next(i for i in nb if el[i] == "O" and sum(el[j] == "C" for j in nb[i]) == 2)
    c1 = next(j for j in nb[o4] if any(el[k] == "N" for k in nb[j]))
    c4 = next(j for j in nb[o4] if j != c1)
    n1 = next(k for k in nb[c1] if el[k] == "N")
    c2 = next(k for k in nb[c1] if el[k] == "C")
    c3 = next(k for k in nb[c4] if k in nb[c2])
    return [c4, o4, c1, c2, c3, n1]


def kabsch(P, Q):
    """Rotation R and translation so that (P - Pc) @ R + Qc ~ Q."""
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    D = np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))])
    return U @ D @ Vt, Pc, Qc


# reference frame from the thymidine global minimum: y along C1'->N1, z normal to O4'-C1'-N1
el0, X0 = read_xyz(XYZ["Control (thymidine)"] / "control_conf_000.xyz")
s0 = sugar_atoms(el0, bonds_of(el0, X0))
c1, o4, n1 = X0[s0[2]], X0[s0[1]], X0[s0[5]]
y = (n1 - c1) / np.linalg.norm(n1 - c1)
z = np.cross(o4 - c1, n1 - c1); z /= np.linalg.norm(z)
x = np.cross(y, z)
REF = (X0[s0] - c1) @ np.array([x, y, z]).T          # sugar atoms in the view frame


def draw_molecule(ax, name, system):
    el, X = read_xyz(XYZ[system] / f"{name}.xyz")
    B = bonds_of(el, X)
    s = sugar_atoms(el, B)
    R, Pc, Qc = kabsch(X[s], REF)
    Y = (X - Pc) @ R + Qc
    nb = {i: set() for i in range(len(el))}
    for i, j in B:
        nb[i].add(j); nb[j].add(i)
    # hide C-H hydrogens; keep O-H and N-H
    show = [i for i in range(len(el)) if not (el[i] == "H" and all(el[j] == "C" for j in nb[i]))]
    zmin, zmax = Y[:, 2].min(), Y[:, 2].max()
    shade = lambda zz: 0.55 + 0.45 * (zz - zmin) / (zmax - zmin + 1e-9)   # depth cue
    items = []
    for i, j in B:
        if i in show and j in show:
            items.append(((Y[i, 2] + Y[j, 2]) / 2 - 0.01, "b", i, j))
    for i in show:
        items.append((Y[i, 2], "a", i, None))
    for zz, kind, i, j in sorted(items):
        if kind == "b":
            m = (Y[i] + Y[j]) / 2
            for a, p in ((i, Y[i]), (j, m)), ((j, Y[j]), (i, m)):
                pass
            for a, p0, p1 in ((i, Y[i], m), (j, m, Y[j])):
                col = np.array(matplotlib.colors.to_rgb(ACOL[el[a]])) * shade(zz)
                ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=col, lw=2.2, solid_capstyle="round", zorder=zz)
        else:
            col = np.array(matplotlib.colors.to_rgb(ACOL[el[i]])) * shade(zz)
            ax.add_patch(plt.Circle(Y[i, :2], ARAD[el[i]], facecolor=col, edgecolor="k", lw=0.3, zorder=zz + 0.005))
    ax.set_aspect("equal")
    ax.set_xlim(-3.9, 3.9)
    ax.set_ylim(-3.7, 6.9)
    ax.axis("off")


import matplotlib
CLASS_COL = {k: v["color"] for k, v in CLASS_STYLE.items()}
energies = {r["conformer"]: float(r["dEZPE_kcal"]) for r in rows}
classes = {r["conformer"]: r["class"] for r in rows}

fig = plt.figure(figsize=(5.8, 4.3))
ax = fig.add_axes([0.355, 0.08, 0.335, 0.84])
xc = {"Control (thymidine)": 0.0, "Analogue (cyclobutene-deoxy)": 1.0}
hw = 0.22
for sysname, x0 in xc.items():
    for r in rows:
        if r["system"] != sysname:
            continue
        e, name = float(r["dEZPE_kcal"]), r["conformer"]
        key = name in KEY[sysname]
        ax.plot([x0 - hw, x0 + hw], [e, e], color=CLASS_COL[r["class"]],
                lw=2.6 if key else 1.0, alpha=1.0 if key else 0.55, solid_capstyle="butt",
                zorder=3 if key else 2)
for k in range(3):
    ec = energies[KEY["Control (thymidine)"][k]]
    ea = energies[KEY["Analogue (cyclobutene-deoxy)"][k]]
    ax.plot([hw, 1 - hw], [ec, ea], ls="--", lw=1.0, color="0.35", zorder=1)
    ax.text(-hw - 0.03, ec, f"{ec:.2f}", ha="right", va="center", fontsize=8.5)
    ax.text(1 + hw + 0.03, ea, f"{ea:.2f}", ha="left", va="center", fontsize=8.5)
ax.set_xlim(-0.62, 1.45)
ax.set_ylim(-0.25, 4.15)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Thymidine", "Analogue"], fontsize=10)
ax.tick_params(axis="y", labelsize=9)
ax.set_ylabel(r"$\Delta(E+\mathrm{ZPE})$ / kcal mol$^{-1}$", fontsize=9.5, labelpad=2)
ax.spines["bottom"].set_visible(False)
ax.tick_params(axis="x", length=0)
handles = [plt.Line2D([], [], color=c, lw=2.5, label=k) for k, c in CLASS_COL.items()]
ax.legend(handles=handles, loc="upper center", ncol=4, fontsize=8, frameon=False,
          bbox_to_anchor=(0.5, 1.07), handlelength=1.2, columnspacing=0.8)

# thumbnails: thymidine on the left, analogue on the right, top-to-bottom = high-to-low energy
slots = [0.06, 0.38, 0.70]                       # figure y of the bottom of each thumbnail
for side, sysname, xfig in (("L", "Control (thymidine)", 0.0), ("R", "Analogue (cyclobutene-deoxy)", 0.71)):
    for k, name in enumerate(KEY[sysname]):
        tax = fig.add_axes([xfig, slots[k], 0.27, 0.28])
        draw_molecule(tax, name, sysname)
        e = energies[name]
        tax.text(0.5, 0.0, f"{name.split('_')[-1]}: {KEY_NAMES[k]}", transform=tax.transAxes,
                 ha="center", va="top", fontsize=7.5,
                 color=CLASS_COL[classes[name]] if classes[name] != "syn" else "#1f4e8c")
fig.savefig(OUT / "fig_energy_diagram.pdf")
fig.savefig(OUT / "fig_energy_diagram.png", dpi=200)

# compact, stacked version of the chi landscape for the same slide
fig, axes = plt.subplots(2, 1, figsize=(2.9, 4.3), sharex=True)
for ax, (sysname, label) in zip(axes, SYSTEMS):
    sub = [r for r in rows if r["system"] == sysname]
    for cls, st in CLASS_STYLE.items():
        pts = [(chi_plot(float(r["chi"])), float(r["dEZPE_kcal"])) for r in sub if r["class"] == cls]
        if pts:
            xx, yy = zip(*pts)
            ax.scatter(xx, yy, s=22, edgecolor="k", linewidth=0.3, **st)
    for lo, hi in [(-150, -90), (0, 90)]:
        ax.axvspan(lo, hi, color="0.93", zorder=0)
    ax.axhline(2.0, color="0.5", lw=0.7, ls="--")
    ax.set_xlim(-200, 130); ax.set_ylim(-0.25, 4.15)
    ax.set_title(label, fontsize=10, pad=2)
    ax.set_ylabel(r"$\Delta(E+\mathrm{ZPE})$", fontsize=9)
    ax.tick_params(labelsize=8)
    ax.text(-120, 3.85, "anti", ha="center", fontsize=7, color="0.4")
    ax.text(45, 3.85, "syn", ha="center", fontsize=7, color="0.4")
axes[1].set_xlabel(r"$\chi$(O4$'$–C1$'$–N1–C2) / °", fontsize=9)
fig.tight_layout(h_pad=0.6)
fig.savefig(OUT / "fig_landscape_stacked.pdf")
fig.savefig(OUT / "fig_landscape_stacked.png", dpi=200)
print("energy diagram written")
