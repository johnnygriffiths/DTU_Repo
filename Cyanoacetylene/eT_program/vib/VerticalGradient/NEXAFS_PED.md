# Vibrational analysis of cyanoacetylene (HC3N): normal modes, PED and VG intensities

Written by `VerticalGradient/NEXAFS/ccsd/ped_working.py` (calculation: `VerticalGradient/NEXAFS/ccsd/ped.py`). Atomic units (Eh, bohr, electron mass me) unless stated otherwise. Open in VS Code with **Ctrl+Shift+V** to see the tables rendered.

**Atoms:** N≡C3–C2≡C1–H. Carbons are numbered in order of ionisation (increasing C 1s binding energy): **C1** = C–H carbon (XPS band 1), **C2** = central carbon (band 2), **C3** = nitrile carbon (band 3).  
**Modes:** numbered by increasing wavenumber, as in FCclasses (labels Xᵛ on the spectra). eT numbers them the other way round: eT mode = 11 − FCclasses mode.

**Contents:** [Summary](#summary) · [0. Data sources](#0-data-sources-and-checks) · [1. Input data](#1-input-data) · [2. Normal modes](#2-normal-modes) · [3. B matrix](#3-internal-coordinates-and-the-wilson-b-matrix) · [4. L = B d](#4-the-modes-in-internal-coordinates-l--b-d) · [5. F = AᵀHA](#5-force-constants-in-internal-coordinates-f--aᵀ-h-a) · [6. PED](#6-ped-share-of-each-internal-coordinate-in-each-mode) · [7. Result](#7-result-mode-assignments) · [8. VG intensities](#8-why-the-modes-are-excited-vg-model)

## Summary

**Mode assignments** (PED, % normalised per mode, section 7; phases from the signs of L, section 4 — `+`/`−` = in/out of phase with the main coordinate):

| FCC mode | eT mode | cm⁻¹ | PED (≥ 10 %) | phases of the stretches |
|:---|---:|---:|:---|:---|
| 1 | 10 | 244 | 62% β(C–C≡C), 37% β(N≡C–C) | (bend pair) |
| 2 | 9 | 244 | 62% β(C–C≡C), 37% β(N≡C–C) | (bend pair) |
| 3 | 8 | 567 | 59% β(N≡C–C), 39% β(C–C≡C) | (bend pair) |
| 4 | 7 | 567 | 59% β(N≡C–C), 39% β(C–C≡C) | (bend pair) |
| 5 | 6 | 713 | 97% β(C≡C–H) | (bend pair) |
| 6 | 5 | 713 | 97% β(C≡C–H) | (bend pair) |
| 7 | 4 | 897 | 77% r(C–C), 12% r(C≡C), 11% r(N≡C) | r(N≡C) +, r(C–C) +, r(C≡C) + |
| 8 | 3 | 2185 | 68% r(C≡C), 26% r(N≡C) | r(N≡C) −, r(C–C) −, r(C≡C) +, r(C–H) + |
| 9 | 2 | 2424 | 61% r(N≡C), 22% r(C–C), 15% r(C≡C) | r(N≡C) +, r(C–C) −, r(C≡C) +, r(C–H) + |
| 10 | 1 | 3472 | 95% r(C–H) | r(C≡C) −, r(C–H) + |

**Huang–Rhys factors** of the stretching modes in every final state (VG model, section 8; the bends have S = 0). The 0-0 line carries exp(−ΣS) of each band.

| final state | S7 (897) | S8 (2185) | S9 (2424) | S10 (3472) | ΣS | 0-0 line | λ_reorg (eV) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| XPS C 1s, band 1: C1 = C-H (terminal) carbon, core-ionised state 1 | 0.237 | **0.373** | 0.102 | 0.004 | 0.716 | 48.9 % | 0.160 |
| XPS C 1s, band 2: C2 = central carbon, core-ionised state 2 | **0.884** | 0.176 | 0.007 | 0.033 | 1.100 | 33.3 % | 0.162 |
| XPS C 1s, band 3: C3 = nitrile carbon, core-ionised state 3 | **1.088** | 0.114 | 0.049 | 0.002 | 1.253 | 28.6 % | 0.167 |
| XPS N 1s, core-ionised state | **0.498** | 0.116 | 0.088 | 0.002 | 0.705 | 49.4 % | 0.114 |
| NEXAFS C 1s, states 1+2 (gradient of eT state 1) | 0.096 | 0.001 | 0.052 | **0.159** | 0.307 | 73.5 % | 0.095 |
| NEXAFS C 1s, states 3+4 (gradient of eT state 3) | **0.814** | 0.046 | 0.232 | 0.006 | 1.097 | 33.4 % | 0.175 |
| NEXAFS C 1s, states 5+6 (gradient of eT state 5) | **0.636** | 0.000 | 0.353 | 0.002 | 0.992 | 37.1 % | 0.178 |
| NEXAFS N 1s (gradient of eT state 1) | 0.103 | 0.001 | **0.215** | 0.002 | 0.321 | 72.5 % | 0.077 |


## 0. Data sources and checks

Every number in this report is calculated from the data below. Each later section repeats, in a **Data used** box, which of these it uses and where they are.

| data | program | file, line | note |
|:---|:---|:---|:---|
| Ground-state geometry | eT | `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz` | CCSD/aug-cc-pVTZ optimisation (job 1_geom_opt_gs) |
|  | FCclasses input | `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 | block `GEOM` (Angstrom), copy of the eT geometry |
| Ground-state Hessian | eT | `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 | CCSD/aug-cc-pVTZ, central differences of analytical gradients (1.0E-04 au) |
|  | FCclasses input | `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 | block `HESS` (lower triangle, Eh/bohr²), copy of the eT Hessian |
| Harmonic wavenumbers | eT | `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14178 | used only as a check |
| Normal modes | FCclasses | `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/fcc_C_pair1.out`, line 390 | used only as a check (section 2c, 4) |
| Final-state gradients | eT → FCclasses | see section 8 | one `GRAD` block per final state |
| Huang–Rhys factors | FCclasses | `HuangRhys.dat` per final state | used only as a check (section 8) |
| Masses | ped.py | `MASSES` | N 14.003074, C 12.000000, H 1.007825 amu |

**Check that the FCclasses state file holds the eT data:**

| quantity | compared with | largest difference |
|:---|:---|---:|
| geometry | `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz` | 0.0e+00 bohr |
| Hessian | `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 | 0.0e+00 Eh/bohr² (120 elements) |

**Does this PED apply to every spectrum (XPS and NEXAFS, C and N, CCSD and CC3)?** Every FCclasses state file under `VerticalGradient/` (ground and final state) is compared with the geometry and Hessian used here; MODEL is read from the FCclasses input in each folder.

| folder | files | geometry diff (bohr) | Hessian diff (Eh/bohr²) | MODEL |
|:---|---:|---:|---:|:---|
| `NEXAFS/cc3/Carbon/state1_2` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/cc3/Carbon/state3_4` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/cc3/Carbon/state5_6` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/cc3/Nitrogen` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/ccsd/Carbon/state1_2` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/ccsd/Carbon/state3_4` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/ccsd/Carbon/state5_6` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `NEXAFS/ccsd/Nitrogen` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/cc3/Carbon/state1` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/cc3/Carbon/state2` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/cc3/Carbon/state3` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/cc3/Nitrogen` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/ccsd/Carbon/state1` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/ccsd/Carbon/state2` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/ccsd/Carbon/state3` | 2 | 0.0e+00 | 0.0e+00 | VG |
| `XPS/ccsd/Nitrogen` | 2 | 0.0e+00 | 0.0e+00 | VG |

**Result:** all state files hold the same geometry and the same CCSD Hessian, and all spectra use the vertical gradient (VG) model. In VG the final (core-excited or core-ionised) state is given the ground-state Hessian, so its normal modes and wavenumbers are those of the ground state. The PED depends only on geometry, Hessian and masses, so the PED and the mode assignments are the same for all NEXAFS and XPS spectra, at both edges, in the CCSD and the CC3 folders. What differs between spectra is the final-state energy and gradient, i.e. *how strongly* each mode is excited (section 8), not *what motion* each mode is.


## 1. Input data


### 1a. Geometry

> **Data used**
>
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me

| atom | x (Å) | y (Å) | z (Å) | x (bohr) | y (bohr) | z (bohr) | mass (amu) | mass (me) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| **N** | 4.800808195 | -0.000000000 | 0.000000000 | 9.072212666 | -0.000000000 | 0.000000000 | 14.003074 | 25526.0424 |
| **C3** | 3.648211454 | 0.000000000 | 0.000000000 | 6.894120493 | 0.000000000 | 0.000000000 | 12.000000 | 21874.6618 |
| **C2** | 2.270885622 | 0.000000000 | -0.000000000 | 4.291351885 | 0.000000000 | -0.000000000 | 12.000000 | 21874.6618 |
| **C1** | 1.071470636 | 0.000000000 | -0.000000000 | 2.024786052 | 0.000000000 | -0.000000000 | 12.000000 | 21874.6618 |
| **H** | 0.012624093 | -0.000000000 | -0.000000000 | 0.023856079 | -0.000000000 | -0.000000000 | 1.007825 | 1837.1526 |

bohr = Å × 1.889726125. The molecule lies along x; the atoms are listed in the order of the .fcc file (from the N end).

### 1b. Cartesian Hessian H (Eh/bohr²)

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138

The file gives the lower triangle row by row (120 numbers); H is completed by symmetry, H_ij = H_ji.

|  | Nx | Ny | Nz | C3x | C3y | C3z | C2x | C2y | C2z | C1x | C1y | C1z | Hx | Hy | Hz |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Nx** | 1.2414200 | -0.0000000 | 0.0000000 | -1.2154479 | -0.0000000 | -0.0000000 | -0.0421105 | 0.0000000 | -0.0000000 | 0.0164318 | -0.0000000 | -0.0000000 | -0.0003283 | -0.0000000 | -0.0000000 |
| **Ny** | -0.0000000 | 0.0198018 | 0.0000000 | 0.0000000 | -0.0373538 | 0.0000000 | 0.0000000 | 0.0178410 | 0.0000000 | 0.0000000 | 0.0007075 | 0.0000000 | 0.0000000 | -0.0009965 | 0.0000000 |
| **Nz** | 0.0000000 | 0.0000000 | 0.0198018 | 0.0000000 | 0.0000000 | -0.0373538 | 0.0000000 | 0.0000000 | 0.0178410 | 0.0000000 | 0.0000000 | 0.0007075 | 0.0000000 | 0.0000000 | -0.0009965 |
| **C3x** | -1.2154479 | 0.0000000 | 0.0000000 | 1.6663884 | 0.0000001 | -0.0000000 | -0.4107158 | -0.0000001 | 0.0000000 | -0.0369954 | -0.0000000 | 0.0000000 | -0.0032873 | -0.0000000 | 0.0000001 |
| **C3y** | -0.0000000 | -0.0373538 | 0.0000000 | 0.0000001 | 0.0823839 | 0.0000000 | 0.0000000 | -0.0554936 | 0.0000000 | 0.0000000 | 0.0043848 | 0.0000000 | 0.0000000 | 0.0060776 | 0.0000000 |
| **C3z** | -0.0000000 | 0.0000000 | -0.0373538 | -0.0000000 | 0.0000000 | 0.0823840 | 0.0000000 | 0.0000000 | -0.0554935 | 0.0000000 | 0.0000000 | 0.0043848 | 0.0000000 | 0.0000000 | 0.0060776 |
| **C2x** | -0.0421105 | 0.0000000 | 0.0000000 | -0.4107158 | 0.0000000 | 0.0000000 | 1.5287609 | 0.0000000 | -0.0000001 | -1.0892098 | 0.0000000 | 0.0000000 | 0.0132110 | 0.0000000 | -0.0000001 |
| **C2y** | 0.0000000 | 0.0178410 | 0.0000000 | -0.0000001 | -0.0554936 | 0.0000000 | 0.0000000 | 0.0670849 | 0.0000000 | 0.0000000 | -0.0331997 | 0.0000000 | 0.0000000 | 0.0037666 | 0.0000000 |
| **C2z** | -0.0000000 | 0.0000000 | 0.0178410 | 0.0000000 | 0.0000000 | -0.0554935 | -0.0000001 | 0.0000000 | 0.0670849 | 0.0000000 | 0.0000000 | -0.0331997 | 0.0000000 | 0.0000000 | 0.0037666 |
| **C1x** | 0.0164318 | 0.0000000 | 0.0000000 | -0.0369954 | 0.0000000 | 0.0000000 | -1.0892098 | 0.0000000 | 0.0000000 | 1.5297110 | 0.0000000 | 0.0000000 | -0.4199459 | 0.0000000 | -0.0000000 |
| **C1y** | -0.0000000 | 0.0007075 | 0.0000000 | -0.0000000 | 0.0043848 | 0.0000000 | 0.0000000 | -0.0331997 | 0.0000000 | 0.0000000 | 0.0525109 | 0.0000000 | 0.0000000 | -0.0244034 | 0.0000000 |
| **C1z** | -0.0000000 | 0.0000000 | 0.0007075 | 0.0000000 | 0.0000000 | 0.0043848 | 0.0000000 | 0.0000000 | -0.0331997 | 0.0000000 | 0.0000000 | 0.0525109 | 0.0000000 | 0.0000000 | -0.0244034 |
| **Hx** | -0.0003283 | 0.0000000 | 0.0000000 | -0.0032873 | 0.0000000 | 0.0000000 | 0.0132110 | 0.0000000 | 0.0000000 | -0.4199459 | 0.0000000 | 0.0000000 | 0.4103506 | -0.0000000 | 0.0000000 |
| **Hy** | -0.0000000 | -0.0009965 | 0.0000000 | -0.0000000 | 0.0060776 | 0.0000000 | 0.0000000 | 0.0037666 | 0.0000000 | 0.0000000 | -0.0244034 | 0.0000000 | -0.0000000 | 0.0155556 | 0.0000000 |
| **Hz** | -0.0000000 | 0.0000000 | -0.0009965 | 0.0000001 | 0.0000000 | 0.0060776 | -0.0000001 | 0.0000000 | 0.0037666 | -0.0000000 | 0.0000000 | -0.0244034 | 0.0000000 | 0.0000000 | 0.0155556 |


## 2. Normal modes


### 2a. Eigenvalues of the mass-weighted Hessian

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
> - Check: eT harmonic wavenumbers `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14178; FCclasses wavenumbers `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/fcc_C_pair1.out`, line 390
>
> **From earlier sections:** H (1b), masses (1a)

```
Hmw_ij = H_ij / sqrt(m_i m_j)      (m in me; each atom's mass for its x, y and z)
wavenumber (cm-1) = sqrt(lambda) x 219474.6313
```

| no. | λ (au) | √λ (au) | cm⁻¹ |  |
|---:|---:|---:|---:|:---|
| 1 | -1.778307512e-09 | -4.216998354e-05 | -9.26 | translation/rotation, dropped |
| 2 | -1.898277132e-11 | -4.356922230e-06 | -0.96 | translation/rotation, dropped |
| 3 | -1.883402957e-11 | -4.339819071e-06 | -0.95 | translation/rotation, dropped |
| 4 | 8.882022187e-10 | 2.980272167e-05 | 6.54 | translation/rotation, dropped |
| 5 | 8.889105954e-10 | 2.981460373e-05 | 6.54 | translation/rotation, dropped |
| 6 | 1.238865267e-06 | 1.113043246e-03 | 244.28 | **mode 1** |
| 7 | 1.238867258e-06 | 1.113044140e-03 | 244.28 | **mode 2** |
| 8 | 6.684084406e-06 | 2.585359628e-03 | 567.42 | **mode 3** |
| 9 | 6.684084944e-06 | 2.585359732e-03 | 567.42 | **mode 4** |
| 10 | 1.055268456e-05 | 3.248489582e-03 | 712.96 | **mode 5** |
| 11 | 1.055268829e-05 | 3.248490155e-03 | 712.96 | **mode 6** |
| 12 | 1.669526061e-05 | 4.085983432e-03 | 896.77 | **mode 7** |
| 13 | 9.912600054e-05 | 9.956204123e-03 | 2185.13 | **mode 8** |
| 14 | 1.219509227e-04 | 1.104313917e-02 | 2423.69 | **mode 9** |
| 15 | 2.502223047e-04 | 1.581841663e-02 | 3471.74 | **mode 10** |

Linear molecule: 3 translations + 2 rotations = 5 eigenvalues should be zero; they are not exactly zero because the Hessian is numerical (a negative eigenvalue is shown as a negative wavenumber). Modes 1+2, 3+4 and 5+6 are degenerate pairs of bends (the same bend in two perpendicular planes); within a pair the y/z components are arbitrary, but the PED of the pair is not.

**Comparison with eT and FCclasses:**

| FCC mode | eT mode | this work | eT | diff | FCclasses | diff |
|:---|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 244.28 | 244.21 | +0.07 | 244.28 | -0.000 |
| 2 | 9 | 244.28 | 244.21 | +0.07 | 244.28 | -0.000 |
| 3 | 8 | 567.42 | 567.17 | +0.25 | 567.42 | -0.000 |
| 4 | 7 | 567.42 | 567.17 | +0.25 | 567.42 | -0.000 |
| 5 | 6 | 712.96 | 712.85 | +0.11 | 712.96 | -0.000 |
| 6 | 5 | 712.96 | 712.85 | +0.11 | 712.96 | -0.000 |
| 7 | 4 | 896.77 | 896.47 | +0.30 | 896.77 | -0.000 |
| 8 | 3 | 2185.13 | 2184.28 | +0.85 | 2185.13 | -0.000 |
| 9 | 2 | 2423.69 | 2422.76 | +0.93 | 2423.69 | -0.000 |
| 10 | 1 | 3471.74 | 3471.30 | +0.44 | 3471.74 | -0.000 |

FCclasses gives the same wavenumbers (it diagonalises the same Hessian). eT differs by up to about 1 cm⁻¹; eT uses its own masses and constants, the cause has not been traced.

### 2b. Cartesian displacements d_k = eigenvector / √m

bohr per unit mass-weighted normal coordinate (me^-1/2). Columns = modes, rows = Cartesians.

|  | mode 1 | mode 2 | mode 3 | mode 4 | mode 5 | mode 6 | mode 7 | mode 8 | mode 9 | mode 10 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Nx** | 1.318e-09 | 2.232e-09 | 3.444e-10 | 1.350e-10 | -4.714e-09 | 1.236e-09 | -3.701e-03 | 2.287e-03 | 3.082e-03 | -2.832e-06 |
| **Ny** | -2.950e-03 | -5.028e-10 | -1.709e-03 | 8.363e-11 | 6.657e-11 | -8.985e-05 | 1.694e-10 | -1.207e-11 | -1.240e-11 | -1.725e-14 |
| **Nz** | -5.028e-10 | 2.950e-03 | -8.363e-11 | -1.709e-03 | -8.985e-05 | -6.657e-11 | -2.455e-10 | 2.510e-11 | 2.708e-11 | 7.105e-14 |
| **C3x** | 1.437e-09 | 2.023e-09 | 5.956e-12 | -1.003e-11 | -4.199e-09 | 8.456e-10 | -2.520e-03 | -2.228e-03 | -4.862e-03 | 7.835e-05 |
| **C3y** | 2.926e-03 | 4.988e-10 | 4.886e-03 | -2.392e-10 | -3.217e-10 | 4.342e-04 | -2.106e-10 | -1.294e-10 | -1.994e-10 | 1.264e-12 |
| **C3z** | 4.988e-10 | -2.926e-03 | 2.392e-10 | 4.886e-03 | 4.342e-04 | 3.217e-10 | 8.471e-11 | 2.150e-11 | 4.095e-11 | -8.860e-13 |
| **C2x** | 1.779e-09 | 3.087e-09 | 5.060e-10 | -4.043e-10 | 3.821e-09 | -8.718e-10 | 2.582e-03 | -4.405e-03 | 2.880e-03 | -7.711e-04 |
| **C2y** | 3.854e-03 | 6.569e-10 | -4.108e-03 | 2.011e-10 | -6.838e-10 | 9.229e-04 | 5.264e-10 | 4.602e-11 | 2.088e-10 | -5.609e-12 |
| **C2z** | 6.569e-10 | -3.854e-03 | -2.011e-10 | -4.108e-03 | 9.229e-04 | 6.838e-10 | -1.542e-09 | 8.733e-11 | -1.439e-10 | 8.954e-12 |
| **C1x** | 1.837e-09 | 3.171e-09 | 5.666e-10 | -4.565e-10 | 4.969e-09 | -1.042e-09 | 3.903e-03 | 3.417e-03 | -1.337e-03 | 2.502e-03 |
| **C1y** | -2.698e-03 | -4.600e-10 | 9.990e-04 | -4.890e-11 | 2.212e-09 | -2.985e-03 | -3.042e-10 | 1.414e-12 | 8.697e-12 | 2.173e-12 |
| **C1z** | -4.600e-10 | 2.698e-03 | 4.890e-11 | 9.990e-04 | -2.985e-03 | -2.212e-09 | 2.840e-09 | -4.685e-11 | -4.496e-11 | 7.130e-12 |
| **Hx** | 1.829e-09 | 3.034e-09 | 5.872e-10 | -5.193e-10 | 4.752e-09 | -1.035e-09 | 4.202e-03 | 6.514e-03 | -3.298e-03 | -2.151e-02 |
| **Hy** | -7.612e-03 | -1.298e-09 | 2.581e-03 | -1.264e-10 | -1.529e-08 | 2.063e-02 | 7.426e-09 | -6.403e-10 | 2.403e-10 | 9.461e-12 |
| **Hz** | -1.298e-09 | 7.612e-03 | 1.264e-10 | 2.581e-03 | 2.063e-02 | 1.529e-08 | -3.003e-08 | 1.445e-10 | -3.766e-09 | -3.330e-10 |


### 2c. Check against FCclasses' normal modes

> **Data used**
>
> - FCclasses normal modes (same Hessian): `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/fcc_C_pair1.out`, line 390 ('STATE1 NORMAL MODE MATRIX IN MWC')
>
> **From earlier sections:** eigenvectors of 2a

Overlap of each FCclasses mode vector with this work's mode (for a degenerate pair: with the pair). 1 = the same vibration; the overall sign of a mode is arbitrary.

| FCC mode | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| overlap | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |


## 3. Internal coordinates and the Wilson B matrix

> **Data used**
>
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
>
> **From earlier sections:** geometry (1a)

3N − 5 = 10 internal coordinates: 4 bond stretches and 3 linear bends, each bend with two components (a, b) in perpendicular planes.

| bond | atoms | length (bohr) | length (Å) |
|:---|:---|---:|---:|
| r(N≡C) | N–C3 | 2.178092173 | 1.152597 |
| r(C–C) | C3–C2 | 2.602768608 | 1.377326 |
| r(C≡C) | C2–C1 | 2.266565833 | 1.199415 |
| r(C–H) | C1–H | 2.000929973 | 1.058847 |

```
B_iq = d(internal coordinate i) / d(Cartesian q)
  stretch r(A-B):  +e on atom A, -e on atom B, e = unit vector from B to A
  bend A-B-C (B in the middle), component along p:
                   +p/r_AB on A,  +p/r_BC on C,  -p (1/r_AB + 1/r_BC) on B
  (change of the angle away from 180 degrees, in radians, for small displacements)
Molecular axis (H -> N): (1.000000, 0.000000, 0.000000)
Bend directions: a = (0.0, -1.0, 0.0), b = (0.0, 0.0, -1.0)
```

| bend | atoms A–B–C | 1/r_AB | 1/r_BC | sum (bohr⁻¹) |
|:---|:---|---:|---:|---:|
| β(N≡C–C) | N–C3–C2 | 0.459117 | 0.384206 | 0.843324 |
| β(C–C≡C) | C3–C2–C1 | 0.384206 | 0.441196 | 0.825402 |
| β(C≡C–H) | C2–C1–H | 0.441196 | 0.499768 | 0.940964 |

**B matrix** (rows = internal coordinates, columns = Cartesians; stretches dimensionless, bends in rad/bohr):

|  | Nx | Ny | Nz | C3x | C3y | C3z | C2x | C2y | C2z | C1x | C1y | C1z | Hx | Hy | Hz |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **r(N≡C)** | 1.00000 | -0.00000 | 0.00000 | -1.00000 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **r(C–C)** | 0.00000 | 0.00000 | 0.00000 | 1.00000 | 0.00000 | 0.00000 | -1.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **r(C≡C)** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 1.00000 | 0.00000 | 0.00000 | -1.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **r(C–H)** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 1.00000 | 0.00000 | 0.00000 | -1.00000 | -0.00000 | -0.00000 |
| **β(N≡C–C)a** | 0.00000 | -0.45912 | 0.00000 | -0.00000 | 0.84332 | -0.00000 | 0.00000 | -0.38421 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **β(N≡C–C)b** | 0.00000 | 0.00000 | -0.45912 | -0.00000 | -0.00000 | 0.84332 | 0.00000 | 0.00000 | -0.38421 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **β(C–C≡C)a** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.38421 | 0.00000 | -0.00000 | 0.82540 | -0.00000 | 0.00000 | -0.44120 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **β(C–C≡C)b** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.38421 | -0.00000 | -0.00000 | 0.82540 | 0.00000 | 0.00000 | -0.44120 | 0.00000 | 0.00000 | 0.00000 |
| **β(C≡C–H)a** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.44120 | 0.00000 | -0.00000 | 0.94096 | -0.00000 | 0.00000 | -0.49977 | 0.00000 |
| **β(C≡C–H)b** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.44120 | -0.00000 | -0.00000 | 0.94096 | 0.00000 | 0.00000 | -0.49977 |


## 4. The modes in internal coordinates: L = B d

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through d)
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz` (through B)
>
> **From earlier sections:** B (3), d (2b)

L_ik = how much internal coordinate i (a bond length or angle) changes when the molecule is displaced along normal mode k by one unit of the mass-weighted normal coordinate. The **signs within a column** give the phases: equal signs = the bonds stretch together (in phase), opposite signs = one stretches while the other shrinks (out of phase). The overall sign of a column is arbitrary.

|  | mode 1 | mode 2 | mode 3 | mode 4 | mode 5 | mode 6 | mode 7 | mode 8 | mode 9 | mode 10 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **r(N≡C)** | -1.194e-10 | 2.089e-10 | 3.385e-10 | 1.450e-10 | -5.148e-10 | 3.902e-10 | -1.181e-03 | 4.515e-03 | 7.944e-03 | -8.118e-05 |
| **r(C–C)** | -3.422e-10 | -1.064e-09 | -5.000e-10 | 3.942e-10 | -8.020e-09 | 1.717e-09 | -5.102e-03 | 2.177e-03 | -7.742e-03 | 8.495e-04 |
| **r(C≡C)** | -5.749e-11 | -8.399e-11 | -6.066e-11 | 5.220e-11 | -1.147e-09 | 1.706e-10 | -1.321e-03 | -7.822e-03 | 4.217e-03 | -3.274e-03 |
| **r(C–H)** | 8.320e-12 | 1.370e-10 | -2.052e-11 | 6.287e-11 | 2.170e-10 | -7.834e-12 | -2.991e-04 | -3.097e-03 | 1.961e-03 | 2.401e-02 |
| **β(N≡C–C)a** | 2.341e-03 | 3.991e-10 | 6.483e-03 | -3.174e-10 | -3.912e-11 | 5.280e-05 | -4.576e-10 | -1.213e-10 | -2.427e-10 | 3.229e-12 |
| **β(N≡C–C)b** | 3.991e-10 | -2.341e-03 | 3.174e-10 | 6.483e-03 | 5.280e-05 | 3.912e-11 | 7.768e-10 | -2.695e-11 | 7.741e-11 | -4.220e-12 |
| **β(C–C≡C)a** | 3.247e-03 | 5.535e-10 | -5.709e-03 | 2.795e-10 | -1.417e-09 | 1.912e-03 | 6.496e-10 | 8.709e-11 | 2.451e-10 | -6.074e-12 |
| **β(C–C≡C)b** | 5.535e-10 | -3.247e-03 | -2.795e-10 | -5.709e-03 | 1.912e-03 | 1.417e-09 | -2.558e-09 | 8.450e-11 | -1.147e-10 | 4.585e-12 |
| **β(C≡C–H)a** | -4.350e-04 | -7.414e-11 | 1.462e-03 | -7.159e-11 | 1.002e-08 | -1.353e-02 | -4.230e-09 | 3.010e-10 | -2.040e-10 | -2.089e-13 |
| **β(C≡C–H)b** | -7.414e-11 | 4.350e-04 | 7.159e-11 | 1.462e-03 | -1.353e-02 | -1.002e-08 | 1.836e-08 | -1.548e-10 | 1.903e-09 | 1.692e-10 |

**Phases of the stretching modes** (relative to the coordinate with the largest PED term; coordinates with a PED term ≥ 1 %):

| mode | cm⁻¹ | phases |
|---:|---:|:---|
| 7 | 897 | r(N≡C) +, r(C–C) +, r(C≡C) + |
| 8 | 2185 | r(N≡C) −, r(C–C) −, r(C≡C) +, r(C–H) + |
| 9 | 2424 | r(N≡C) +, r(C–C) −, r(C≡C) +, r(C–H) + |
| 10 | 3472 | r(C≡C) −, r(C–H) + |

**Same from FCclasses' normal modes** (L_FCC = B · vector/√m, scaled to this work's L; the sign column shows whether FCclasses chose the opposite overall sign):

> **Data used**
>
> - FCclasses normal modes (same Hessian): `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/fcc_C_pair1.out`, line 390 ('STATE1 NORMAL MODE MATRIX IN MWC')
>
> **From earlier sections:** B (3)

| mode | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | overall sign | largest relative diff |
|---:|---:|---:|---:|---:|:---|---:|
| 7 | -1.181e-03 | -5.102e-03 | -1.321e-03 | -2.991e-04 | same | 1.5e-05 |
| 8 | 4.515e-03 | 2.177e-03 | -7.822e-03 | -3.097e-03 | opposite | 5.2e-06 |
| 9 | 7.944e-03 | -7.742e-03 | 4.217e-03 | 1.961e-03 | same | 8.2e-06 |
| 10 | -8.118e-05 | 8.495e-04 | -3.274e-03 | 2.401e-02 | opposite | 4.0e-07 |


## 5. Force constants in internal coordinates: F = Aᵀ H A

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
>
> **From earlier sections:** H (1b), B (3), masses (1a)

```
A = M^-1 B^T (B M^-1 B^T)^-1      (M = diagonal matrix of the masses)
A turns a change of the internal coordinates into Cartesian displacements that do not
translate or rotate the molecule; B A = 1.
```

Check: largest deviation of B A from the unit matrix = 2.4e-16

**A matrix** (rows = Cartesians, bohr; columns = internal coordinates):

|  | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | β(N≡C–C)a | β(N≡C–C)b | β(C–C≡C)a | β(C–C≡C)b | β(C≡C–H)a | β(C≡C–H)b |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Nx** | 0.72549 | 0.49024 | 0.25500 | 0.01976 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **Ny** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.64656 | 0.00000 | -0.45032 | 0.00000 | -0.05953 | 0.00000 |
| **Nz** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.64656 | 0.00000 | -0.45032 | 0.00000 | -0.05953 |
| **C3x** | -0.27451 | 0.49024 | 0.25500 | 0.01976 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **C3y** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.94613 | 0.00000 | 0.21924 | 0.00000 | 0.00258 | 0.00000 |
| **C3z** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.94613 | 0.00000 | 0.21924 | 0.00000 | 0.00258 |
| **C2x** | -0.27451 | -0.50976 | 0.25500 | 0.01976 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **C2y** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.24658 | 0.00000 | 1.01934 | 0.00000 | 0.07681 | 0.00000 |
| **C2z** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.24658 | 0.00000 | 1.01934 | 0.00000 | 0.07681 |
| **C1x** | -0.27451 | -0.50976 | -0.74500 | 0.01976 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **C1y** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.36260 | 0.00000 | -0.55047 | 0.00000 | 0.14145 | 0.00000 |
| **C1z** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.36260 | 0.00000 | -0.55047 | 0.00000 | 0.14145 |
| **Hx** | -0.27451 | -0.50976 | -0.74500 | -0.98024 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **Hy** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.90039 | 0.00000 | -1.93630 | 0.00000 | -1.80242 | 0.00000 |
| **Hz** | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | -0.90039 | 0.00000 | -1.93630 | 0.00000 | -1.80242 |

**F matrix** (stretch–stretch Eh/bohr², bend–bend Eh/rad², stretch–bend Eh/(bohr rad)):

|  | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | β(N≡C–C)a | β(N≡C–C)b | β(C–C≡C)a | β(C–C≡C)b | β(C≡C–H)a | β(C≡C–H)b |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **r(N≡C)** | 1.24143 | 0.02599 | -0.01610 | 0.00033 | -0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| **r(C–C)** | 0.02599 | 0.47696 | 0.02417 | 0.00362 | 0.00000 | -0.00000 | 0.00000 | -0.00000 | 0.00000 | -0.00000 |
| **r(C≡C)** | -0.01610 | 0.02417 | 1.10016 | -0.00960 | 0.00000 | -0.00000 | 0.00000 | -0.00000 | -0.00000 | -0.00000 |
| **r(C–H)** | 0.00033 | 0.00362 | -0.00960 | 0.41035 | 0.00000 | 0.00000 | -0.00000 | 0.00000 | -0.00000 | 0.00000 |
| **β(N≡C–C)a** | -0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.09388 | 0.00000 | -0.00569 | 0.00000 | -0.00433 | 0.00000 |
| **β(N≡C–C)b** | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.09388 | 0.00000 | -0.00569 | 0.00000 | -0.00433 |
| **β(C–C≡C)a** | 0.00000 | 0.00000 | 0.00000 | -0.00000 | -0.00569 | 0.00000 | 0.08087 | 0.00000 | 0.02214 | 0.00000 |
| **β(C–C≡C)b** | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | -0.00569 | 0.00000 | 0.08087 | 0.00000 | 0.02214 |
| **β(C≡C–H)a** | 0.00000 | 0.00000 | -0.00000 | -0.00000 | -0.00433 | 0.00000 | 0.02214 | 0.00000 | 0.06228 | 0.00000 |
| **β(C≡C–H)b** | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | -0.00433 | 0.00000 | 0.02214 | 0.00000 | 0.06228 |

**Diagonal force constants F_ii** (used in the PED and in section 8):

| r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | β(N≡C–C)a | β(N≡C–C)b | β(C–C≡C)a | β(C–C≡C)b | β(C≡C–H)a | β(C≡C–H)b |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.241427 | 0.476964 | 1.100163 | 0.410351 | 0.093875 | 0.093875 | 0.080870 | 0.080870 | 0.062279 | 0.062279 |


## 6. PED: share of each internal coordinate in each mode

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through λ, L and F)
>
> **From earlier sections:** λ (2a), L (4), F (5)

```
Potential energy of mode k:  lambda_k = sum_ij F_ij L_ik L_jk          (exact)
PED keeps the diagonal terms: PED_ik  = F_ii L_ik^2 / lambda_k x 100 %
```

Check of the exact sum (diagonal + off-diagonal terms, % of λ_k): 100.0000, 100.0000, 100.0000, 100.0000, 100.0000, 100.0000, 100.0000, 100.0000, 100.0000, 100.0000


### 6a. Every term of at least 0.5 %, written out

| mode | coordinate | F_ii | L_ik | λ_k | F_ii L_ik² / λ_k × 100 (%) |
|:---|:---|---:|---:|---:|---:|
| **1** (244.3 cm⁻¹) | β(N≡C–C)a | 0.093875 | +2.3413e-03 | 1.238865e-06 | 41.54 |
|  | β(C–C≡C)a | 0.080870 | +3.2472e-03 | 1.238865e-06 | 68.83 |
|  | β(C≡C–H)a | 0.062279 | -4.3496e-04 | 1.238865e-06 | 0.95 |
|  | *raw sum of all 10 terms* |  |  |  | *111.32* |
| **2** (244.3 cm⁻¹) | β(N≡C–C)b | 0.093875 | -2.3413e-03 | 1.238867e-06 | 41.54 |
|  | β(C–C≡C)b | 0.080870 | -3.2472e-03 | 1.238867e-06 | 68.83 |
|  | β(C≡C–H)b | 0.062279 | +4.3496e-04 | 1.238867e-06 | 0.95 |
|  | *raw sum of all 10 terms* |  |  |  | *111.32* |
| **3** (567.4 cm⁻¹) | β(N≡C–C)a | 0.093875 | +6.4833e-03 | 6.684084e-06 | 59.03 |
|  | β(C–C≡C)a | 0.080870 | -5.7090e-03 | 6.684084e-06 | 39.43 |
|  | β(C≡C–H)a | 0.062279 | +1.4625e-03 | 6.684084e-06 | 1.99 |
|  | *raw sum of all 10 terms* |  |  |  | *100.46* |
| **4** (567.4 cm⁻¹) | β(N≡C–C)b | 0.093875 | +6.4833e-03 | 6.684085e-06 | 59.03 |
|  | β(C–C≡C)b | 0.080870 | -5.7090e-03 | 6.684085e-06 | 39.43 |
|  | β(C≡C–H)b | 0.062279 | +1.4625e-03 | 6.684085e-06 | 1.99 |
|  | *raw sum of all 10 terms* |  |  |  | *100.46* |
| **5** (713.0 cm⁻¹) | β(C–C≡C)b | 0.080870 | +1.9120e-03 | 1.055268e-05 | 2.80 |
|  | β(C≡C–H)b | 0.062279 | -1.3528e-02 | 1.055268e-05 | 108.00 |
|  | *raw sum of all 10 terms* |  |  |  | *110.81* |
| **6** (713.0 cm⁻¹) | β(C–C≡C)a | 0.080870 | +1.9120e-03 | 1.055269e-05 | 2.80 |
|  | β(C≡C–H)a | 0.062279 | -1.3528e-02 | 1.055269e-05 | 108.00 |
|  | *raw sum of all 10 terms* |  |  |  | *110.81* |
| **7** (896.8 cm⁻¹) | r(N≡C) | 1.241427 | -1.1806e-03 | 1.669526e-05 | 10.36 |
|  | r(C–C) | 0.476964 | -5.1024e-03 | 1.669526e-05 | 74.38 |
|  | r(C≡C) | 1.100163 | -1.3205e-03 | 1.669526e-05 | 11.49 |
|  | *raw sum of all 10 terms* |  |  |  | *96.45* |
| **8** (2185.1 cm⁻¹) | r(N≡C) | 1.241427 | +4.5153e-03 | 9.912600e-05 | 25.53 |
|  | r(C–C) | 0.476964 | +2.1768e-03 | 9.912600e-05 | 2.28 |
|  | r(C≡C) | 1.100163 | -7.8224e-03 | 9.912600e-05 | 67.91 |
|  | r(C–H) | 0.410351 | -3.0965e-03 | 9.912600e-05 | 3.97 |
|  | *raw sum of all 10 terms* |  |  |  | *99.69* |
| **9** (2423.7 cm⁻¹) | r(N≡C) | 1.241427 | +7.9437e-03 | 1.219509e-04 | 64.24 |
|  | r(C–C) | 0.476964 | -7.7418e-03 | 1.219509e-04 | 23.44 |
|  | r(C≡C) | 1.100163 | +4.2166e-03 | 1.219509e-04 | 16.04 |
|  | r(C–H) | 0.410351 | +1.9610e-03 | 1.219509e-04 | 1.29 |
|  | *raw sum of all 10 terms* |  |  |  | *105.01* |
| **10** (3471.7 cm⁻¹) | r(C≡C) | 1.100163 | -3.2736e-03 | 2.502223e-04 | 4.71 |
|  | r(C–H) | 0.410351 | +2.4011e-02 | 2.502223e-04 | 94.54 |
|  | *raw sum of all 10 terms* |  |  |  | *99.40* |


### 6b. All diagonal terms (%)

|  | mode 1 | mode 2 | mode 3 | mode 4 | mode 5 | mode 6 | mode 7 | mode 8 | mode 9 | mode 10 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **r(N≡C)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 10.36 | 25.53 | 64.24 | 0.00 |
| **r(C–C)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 74.38 | 2.28 | 23.44 | 0.14 |
| **r(C≡C)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 11.49 | 67.91 | 16.04 | 4.71 |
| **r(C–H)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.22 | 3.97 | 1.29 | 94.54 |
| **β(N≡C–C)a** | 41.54 | 0.00 | 59.03 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(N≡C–C)b** | 0.00 | 41.54 | 0.00 | 59.03 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(C–C≡C)a** | 68.83 | 0.00 | 39.43 | 0.00 | 0.00 | 2.80 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(C–C≡C)b** | 0.00 | 68.83 | 0.00 | 39.43 | 2.80 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(C≡C–H)a** | 0.95 | 0.00 | 1.99 | 0.00 | 0.00 | 108.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(C≡C–H)b** | 0.00 | 0.95 | 0.00 | 1.99 | 108.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |


### 6c. Bend components (a, b) added

The raw sum differs from 100 % by the off-diagonal (coupling) terms that the PED leaves out.

|  | mode 1 | mode 2 | mode 3 | mode 4 | mode 5 | mode 6 | mode 7 | mode 8 | mode 9 | mode 10 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **r(N≡C)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 10.36 | 25.53 | 64.24 | 0.00 |
| **r(C–C)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 74.38 | 2.28 | 23.44 | 0.14 |
| **r(C≡C)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 11.49 | 67.91 | 16.04 | 4.71 |
| **r(C–H)** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.22 | 3.97 | 1.29 | 94.54 |
| **β(N≡C–C)** | 41.54 | 41.54 | 59.03 | 59.03 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(C–C≡C)** | 68.83 | 68.83 | 39.43 | 39.43 | 2.80 | 2.80 | 0.00 | 0.00 | 0.00 | 0.00 |
| **β(C≡C–H)** | 0.95 | 0.95 | 1.99 | 1.99 | 108.00 | 108.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| **raw sum** | 111.32 | 111.32 | 100.46 | 100.46 | 110.81 | 110.81 | 96.45 | 99.69 | 105.01 | 99.40 |


### 6d. Normalised PED = term / raw sum × 100 (largest term of each mode)

| mode | coordinate | term (%) | raw sum (%) | normalised (%) |
|---:|:---|---:|---:|---:|
| 1 | β(C–C≡C) | 68.83 | 111.32 | 61.83 |
| 2 | β(C–C≡C) | 68.83 | 111.32 | 61.83 |
| 3 | β(N≡C–C) | 59.03 | 100.46 | 58.76 |
| 4 | β(N≡C–C) | 59.03 | 100.46 | 58.76 |
| 5 | β(C≡C–H) | 108.00 | 110.81 | 97.47 |
| 6 | β(C≡C–H) | 108.00 | 110.81 | 97.47 |
| 7 | r(C–C) | 74.38 | 96.45 | 77.11 |
| 8 | r(C≡C) | 67.91 | 99.69 | 68.12 |
| 9 | r(N≡C) | 64.24 | 105.01 | 61.17 |
| 10 | r(C–H) | 94.54 | 99.40 | 95.12 |


## 7. Result: mode assignments

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through the PED)
>
> **From earlier sections:** PED (6d), phases (4)

PED (%), normalised per mode. Raw sum close to 100 % = little coupling between the coordinates, so the PED is a reliable description.

| FCC | eT | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | β(N≡C–C) | β(C–C≡C) | β(C≡C–H) | raw sum |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 244.3 | 0 | 0 | 0 | 0 | 37 | 62 | 1 | 111 |
| 2 | 9 | 244.3 | 0 | 0 | 0 | 0 | 37 | 62 | 1 | 111 |
| 3 | 8 | 567.4 | 0 | 0 | 0 | 0 | 59 | 39 | 2 | 100 |
| 4 | 7 | 567.4 | 0 | 0 | 0 | 0 | 59 | 39 | 2 | 100 |
| 5 | 6 | 713.0 | 0 | 0 | 0 | 0 | 0 | 3 | 97 | 111 |
| 6 | 5 | 713.0 | 0 | 0 | 0 | 0 | 0 | 3 | 97 | 111 |
| 7 | 4 | 896.8 | 11 | 77 | 12 | 0 | 0 | 0 | 0 | 96 |
| 8 | 3 | 2185.1 | 26 | 2 | 68 | 4 | 0 | 0 | 0 | 100 |
| 9 | 2 | 2423.7 | 61 | 22 | 15 | 1 | 0 | 0 | 0 | 105 |
| 10 | 1 | 3471.7 | 0 | 0 | 5 | 95 | 0 | 0 | 0 | 99 |

**Contributions ≥ 10 % and phases:**

| mode | cm⁻¹ | PED | phases of the stretches |
|---:|---:|:---|:---|
| 1 | 244 | 62% β(C–C≡C), 37% β(N≡C–C) | (bend pair) |
| 2 | 244 | 62% β(C–C≡C), 37% β(N≡C–C) | (bend pair) |
| 3 | 567 | 59% β(N≡C–C), 39% β(C–C≡C) | (bend pair) |
| 4 | 567 | 59% β(N≡C–C), 39% β(C–C≡C) | (bend pair) |
| 5 | 713 | 97% β(C≡C–H) | (bend pair) |
| 6 | 713 | 97% β(C≡C–H) | (bend pair) |
| 7 | 897 | 77% r(C–C), 12% r(C≡C), 11% r(N≡C) | r(N≡C) +, r(C–C) +, r(C≡C) + |
| 8 | 2185 | 68% r(C≡C), 26% r(N≡C) | r(N≡C) −, r(C–C) −, r(C≡C) +, r(C–H) + |
| 9 | 2424 | 61% r(N≡C), 22% r(C–C), 15% r(C≡C) | r(N≡C) +, r(C–C) −, r(C≡C) +, r(C–H) + |
| 10 | 3472 | 95% r(C–H) | r(C≡C) −, r(C–H) + |


## 8. Why the modes are excited (VG model)

In the vertical gradient (VG) model used by FCclasses, the final (core-ionised or core-excited) state has the ground-state Hessian and the final-state gradient **g** at the ground-state geometry. Everything below follows from g and sections 1–5:

```
g_int = A^T g            force on each internal coordinate (Eh/bohr for stretches)
                         g_int > 0: energy rises as the bond lengthens -> bond SHORTENS
                         For this linear chain: g_int of a bond = sum of g_x of all atoms
                         on the N side of that bond. Check: B^T g_int = g
F_ii                     diagonal force constant (section 5)
-g_int / F_ii            rough bond change if the bonds were independent
g.d_k                    force projected on mode k (d_k: section 2b); splits exactly into
                         one term per bond:  g.d_k = sum_i g_int,i L_ik  (L: section 4)
dQ_k = -g.d_k / lambda_k shift of the final-state minimum along mode k (lambda: 2a)
Dr_i = sum_k L_ik dQ_k   full VG bond change; L_ik dQ_k = part carried by mode k
S_k  = omega_k dQ_k^2 / 2 = (g.d_k)^2 / (2 omega_k^3)     Huang-Rhys factor
                         (atomic units, omega_k = sqrt(lambda_k))
Intensities (0 K):       line with n quanta in mode k ~ exp(-S_k) S_k^n / n!
                         0-0 line = exp(-sum_k S_k)
lambda_reorg = sum_k (g.d_k)^2 / (2 lambda_k)   reorganisation energy
```

The 1/ω³ in S_k makes low-frequency modes much easier to excite for the same projected force. Signs: Δr < 0 = bond shorter in the final state. The bends (modes 1–6) get no force (every gradient lies along the molecular axis), so S = 0 for them.

**Overview** (stretching modes; largest S of each state in bold):

| final state | S7 | S8 | S9 | S10 | ΣS | 0-0 line | λ_reorg (eV) | λ_reorg FCclasses (eV) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| [XPS C1](#xps-c1) | 0.237 | **0.373** | 0.102 | 0.004 | 0.716 | 48.9 % | 0.1597 | 0.1597 |
| [XPS C2](#xps-c2) | **0.884** | 0.176 | 0.007 | 0.033 | 1.100 | 33.3 % | 0.1623 | 0.1623 |
| [XPS C3](#xps-c3) | **1.088** | 0.114 | 0.049 | 0.002 | 1.253 | 28.6 % | 0.1674 | 0.1674 |
| [XPS N](#xps-n) | **0.498** | 0.116 | 0.088 | 0.002 | 0.705 | 49.4 % | 0.1143 | 0.1143 |
| [NEXAFS C 1+2](#nexafs-c-12) | 0.096 | 0.001 | 0.052 | **0.159** | 0.307 | 73.5 % | 0.0949 | 0.0949 |
| [NEXAFS C 3+4](#nexafs-c-34) | **0.814** | 0.046 | 0.232 | 0.006 | 1.097 | 33.4 % | 0.1750 | 0.1750 |
| [NEXAFS C 5+6](#nexafs-c-56) | **0.636** | 0.000 | 0.353 | 0.002 | 0.992 | 37.1 % | 0.1778 | 0.1778 |
| [NEXAFS N](#nexafs-n) | 0.103 | 0.001 | **0.215** | 0.002 | 0.321 | 72.5 % | 0.0773 | 0.0773 |


### XPS C1

*XPS C 1s, band 1: C1 = C-H (terminal) carbon, core-ionised state 1*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Carbon/state1/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state1 core-ionized gradient (raw, strict VG)')
> - = eT gradient `VerticalGradient/XPS/ccsd/Carbon/C6_grad_core_ie_state1.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Carbon/state1/C_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Carbon/state1/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Carbon/state1/fcc_C_state1.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | 0.00805 | 1.2414 | -0.0034 | **-0.0041** |
| r(C–C) | 0.00445 | 0.4770 | -0.0049 | **-0.0019** |
| r(C≡C) | 0.10688 | 1.1002 | -0.0514 | **-0.0517** |
| r(C–H) | 0.02193 | 0.4104 | -0.0283 | **-0.0295** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 1.4e-17 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | -0.10 | -0.23 | -1.41 | -0.07 | **-1.80** | 10.78 | **0.2372** | 0.2372 |
| 8 | 2185 | 0.36 | 0.10 | -8.36 | -0.68 | **-8.58** | 8.65 | **0.3729** | 0.3729 |
| 9 | 2424 | 0.64 | -0.34 | 4.51 | 0.43 | **5.23** | -4.29 | **0.1016** | 0.1016 |
| 10 | 3472 | -0.01 | 0.04 | -3.50 | 5.27 | **1.80** | -0.72 | **0.0041** | 0.0041 |

- Modes 1–6 (bends): largest S = 3.6e-13.
- Largest |S − S FCclasses| = 1.0e-08.
- ΣS = 0.716; 0-0 line = exp(−ΣS) = 48.9 % of the band; λ_reorg = 0.1597 eV (FCclasses 0.1597 eV).
- S8/S7 = (g·d8 / g·d7)² × (ω7/ω8)³ = 22.7 × 0.0691 = 1.57.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0067 | 0.0207 | -0.0180 | 0.0000 | -0.0000 | **-0.0041** |
| r(C–C) | -0.0291 | 0.0100 | 0.0176 | -0.0003 | -0.0000 | **-0.0019** |
| r(C≡C) | -0.0075 | -0.0358 | -0.0096 | 0.0012 | -0.0000 | **-0.0517** |
| r(C–H) | -0.0017 | -0.0142 | -0.0045 | -0.0091 | 0.0000 | **-0.0295** |


### XPS C2

*XPS C 1s, band 2: C2 = central carbon, core-ionised state 2*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Carbon/state2/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-ionized gradient')
> - = eT gradient `VerticalGradient/XPS/ccsd/Carbon/C6_grad_core_ie_state2.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Carbon/state2/C_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Carbon/state2/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Carbon/state2/fcc_C_state2.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | 0.00935 | 1.2414 | -0.0040 | **-0.0037** |
| r(C–C) | 0.04157 | 0.4770 | -0.0461 | **-0.0437** |
| r(C≡C) | 0.09613 | 1.1002 | -0.0462 | **-0.0452** |
| r(C–H) | -0.00969 | 0.4104 | 0.0125 | **0.0118** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 1.4e-17 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | -0.11 | -2.12 | -1.27 | 0.03 | **-3.47** | 20.80 | **0.8836** | 0.8836 |
| 8 | 2185 | 0.42 | 0.90 | -7.52 | 0.30 | **-5.89** | 5.94 | **0.1759** | 0.1759 |
| 9 | 2424 | 0.74 | -3.22 | 4.05 | -0.19 | **1.39** | -1.14 | **0.0072** | 0.0072 |
| 10 | 3472 | -0.01 | 0.35 | -3.15 | -2.33 | **-5.13** | 2.05 | **0.0332** | 0.0332 |

- Modes 1–6 (bends): largest S = 3.0e-12.
- Largest |S − S FCclasses| = 2.1e-08.
- ΣS = 1.100; 0-0 line = exp(−ΣS) = 33.3 % of the band; λ_reorg = 0.1623 eV (FCclasses 0.1623 eV).
- S7/S8 = (g·d7 / g·d8)² × (ω8/ω7)³ = 0.347 × 14.5 = 5.02.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0130 | 0.0142 | -0.0048 | -0.0001 | -0.0000 | **-0.0037** |
| r(C–C) | -0.0562 | 0.0068 | 0.0047 | 0.0009 | -0.0000 | **-0.0437** |
| r(C≡C) | -0.0145 | -0.0246 | -0.0025 | -0.0036 | -0.0000 | **-0.0452** |
| r(C–H) | -0.0033 | -0.0097 | -0.0012 | 0.0260 | 0.0000 | **0.0118** |


### XPS C3

*XPS C 1s, band 3: C3 = nitrile carbon, core-ionised state 3*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Carbon/state3/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-ionized gradient')
> - = eT gradient `VerticalGradient/XPS/ccsd/Carbon/C6_grad_core_ie_state3.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Carbon/state3/C_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Carbon/state3/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Carbon/state3/fcc_C_state3.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | 0.09275 | 1.2414 | -0.0395 | **-0.0384** |
| r(C–C) | 0.05193 | 0.4770 | -0.0576 | **-0.0554** |
| r(C≡C) | 0.00937 | 1.1002 | -0.0045 | **-0.0038** |
| r(C–H) | -0.00509 | 0.4104 | 0.0066 | **0.0070** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 1.4e-17 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | -1.09 | -2.65 | -0.12 | 0.02 | **-3.85** | 23.08 | **1.0882** | 1.0882 |
| 8 | 2185 | 4.19 | 1.13 | -0.73 | 0.16 | **4.74** | -4.78 | **0.1140** | 0.1140 |
| 9 | 2424 | 7.37 | -4.02 | 0.40 | -0.10 | **3.64** | -2.99 | **0.0493** | 0.0493 |
| 10 | 3472 | -0.08 | 0.44 | -0.31 | -1.22 | **-1.16** | 0.46 | **0.0017** | 0.0017 |

- Modes 1–6 (bends): largest S = 3.3e-12.
- Largest |S − S FCclasses| = 3.5e-08.
- ΣS = 1.253; 0-0 line = exp(−ΣS) = 28.6 % of the band; λ_reorg = 0.1674 eV (FCclasses 0.1674 eV).
- S7/S8 = (g·d7 / g·d8)² × (ω8/ω7)³ = 0.66 × 14.5 = 9.55.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0144 | -0.0114 | -0.0126 | -0.0000 | -0.0000 | **-0.0384** |
| r(C–C) | -0.0623 | -0.0055 | 0.0122 | 0.0002 | -0.0000 | **-0.0554** |
| r(C≡C) | -0.0161 | 0.0198 | -0.0067 | -0.0008 | -0.0000 | **-0.0038** |
| r(C–H) | -0.0037 | 0.0078 | -0.0031 | 0.0059 | 0.0000 | **0.0070** |


### XPS N

*XPS N 1s, core-ionised state*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Nitrogen/N_excited_state.fcc`, line 15 (block `GRAD`, comment: 'N1s core-excited gradient (CCSD)')
> - = eT gradient `VerticalGradient/XPS/ccsd/Nitrogen/N6_grad_core_ie.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Nitrogen/N_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Nitrogen/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Nitrogen/fcc_N.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | 0.09096 | 1.2414 | -0.0388 | **-0.0381** |
| r(C–C) | 0.02988 | 0.4770 | -0.0331 | **-0.0311** |
| r(C≡C) | 0.00205 | 1.1002 | -0.0010 | **-0.0008** |
| r(C–H) | -0.00595 | 0.4104 | 0.0077 | **0.0080** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 4.7e-06. Check |Bᵀ g_int − g| = 7.5e-11 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | -1.07 | -1.52 | -0.03 | 0.02 | **-2.61** | 15.62 | **0.4983** | 0.4983 |
| 8 | 2185 | 4.11 | 0.65 | -0.16 | 0.18 | **4.78** | -4.82 | **0.1158** | 0.1158 |
| 9 | 2424 | 7.23 | -2.31 | 0.09 | -0.12 | **4.88** | -4.00 | **0.0885** | 0.0885 |
| 10 | 3472 | -0.07 | 0.25 | -0.07 | -1.43 | **-1.32** | 0.53 | **0.0022** | 0.0022 |

- Modes 1–6 (bends): largest S = 3.6e-08.
- Largest |S − S FCclasses| = 1.8e-08.
- ΣS = 0.705; 0-0 line = exp(−ΣS) = 49.4 % of the band; λ_reorg = 0.1143 eV (FCclasses 0.1143 eV).
- S7/S8 = (g·d7 / g·d8)² × (ω8/ω7)³ = 0.297 × 14.5 = 4.3.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0098 | -0.0115 | -0.0168 | -0.0000 | 0.0000 | **-0.0381** |
| r(C–C) | -0.0422 | -0.0056 | 0.0164 | 0.0002 | -0.0000 | **-0.0311** |
| r(C≡C) | -0.0109 | 0.0200 | -0.0089 | -0.0009 | -0.0000 | **-0.0008** |
| r(C–H) | -0.0025 | 0.0079 | -0.0042 | 0.0067 | 0.0000 | **0.0080** |


### NEXAFS C 1+2

*NEXAFS C 1s, states 1+2 (gradient of eT state 1)*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-excited gradient (raw, strict VG)')
> - = eT gradient `VerticalGradient/NEXAFS/ccsd/C6_grad_core_state1.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/NEXAFS/cc3/Carbon/state1_2/C_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/fcc_C_pair1.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | -0.02073 | 1.2414 | 0.0088 | **0.0096** |
| r(C–C) | 0.02899 | 0.4770 | -0.0322 | **-0.0327** |
| r(C≡C) | -0.01679 | 1.1002 | 0.0081 | **0.0085** |
| r(C–H) | 0.04333 | 0.4104 | -0.0559 | **-0.0554** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 2.7e-13 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | 0.24 | -1.48 | 0.22 | -0.13 | **-1.14** | 6.84 | **0.0957** | 0.0957 |
| 8 | 2185 | -0.94 | 0.63 | 1.31 | -1.34 | **-0.33** | 0.34 | **0.0006** | 0.0006 |
| 9 | 2424 | -1.65 | -2.24 | -0.71 | 0.85 | **-3.75** | 3.07 | **0.0522** | 0.0522 |
| 10 | 3472 | 0.02 | 0.25 | 0.55 | 10.40 | **11.22** | -4.48 | **0.1590** | 0.1590 |

- Modes 1–6 (bends): largest S = 5.4e-13.
- Largest |S − S FCclasses| = 2.3e-09.
- ΣS = 0.307; 0-0 line = exp(−ΣS) = 73.5 % of the band; λ_reorg = 0.0949 eV (FCclasses 0.0949 eV).
- S10/S7 = (g·d10 / g·d7)² × (ω7/ω10)³ = 96.4 × 0.0172 = 1.66.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0043 | 0.0008 | 0.0129 | 0.0002 | -0.0000 | **0.0096** |
| r(C–C) | -0.0185 | 0.0004 | -0.0126 | -0.0020 | -0.0000 | **-0.0327** |
| r(C≡C) | -0.0048 | -0.0014 | 0.0069 | 0.0078 | -0.0000 | **0.0085** |
| r(C–H) | -0.0011 | -0.0006 | 0.0032 | -0.0570 | 0.0000 | **-0.0554** |


### NEXAFS C 3+4

*NEXAFS C 1s, states 3+4 (gradient of eT state 3)*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/NEXAFS/ccsd/Carbon/state3_4/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-excited gradient (raw, strict VG)')
> - = eT gradient `VerticalGradient/NEXAFS/ccsd/C6_grad_core_state3.out`, line 2525
> - CC3 folder: same gradient (`VerticalGradient/NEXAFS/cc3/Carbon/state3_4/C_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/NEXAFS/ccsd/Carbon/state3_4/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/NEXAFS/ccsd/Carbon/state3_4/fcc_C_pair3.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | -0.01305 | 1.2414 | 0.0056 | **0.0075** |
| r(C–C) | 0.07497 | 0.4770 | -0.0832 | **-0.0843** |
| r(C≡C) | -0.02621 | 1.1002 | 0.0126 | **0.0146** |
| r(C–H) | 0.00250 | 0.4104 | -0.0032 | **-0.0021** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 2.7e-13 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | 0.15 | -3.83 | 0.35 | -0.01 | **-3.33** | 19.96 | **0.8141** | 0.8141 |
| 8 | 2185 | -0.59 | 1.63 | 2.05 | -0.08 | **3.02** | -3.04 | **0.0461** | 0.0461 |
| 9 | 2424 | -1.04 | -5.80 | -1.11 | 0.05 | **-7.90** | 6.48 | **0.2316** | 0.2316 |
| 10 | 3472 | 0.01 | 0.64 | 0.86 | 0.60 | **2.11** | -0.84 | **0.0056** | 0.0056 |

- Modes 1–6 (bends): largest S = 4.6e-12.
- Largest |S − S FCclasses| = 2.0e-08.
- ΣS = 1.097; 0-0 line = exp(−ΣS) = 33.4 % of the band; λ_reorg = 0.1750 eV (FCclasses 0.1750 eV).
- S7/S9 = (g·d7 / g·d9)² × (ω9/ω7)³ = 0.178 × 19.7 = 3.52.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0125 | -0.0073 | 0.0272 | 0.0000 | -0.0000 | **0.0075** |
| r(C–C) | -0.0539 | -0.0035 | -0.0265 | -0.0004 | -0.0000 | **-0.0843** |
| r(C≡C) | -0.0139 | 0.0126 | 0.0144 | 0.0015 | -0.0000 | **0.0146** |
| r(C–H) | -0.0032 | 0.0050 | 0.0067 | -0.0107 | 0.0000 | **-0.0021** |


### NEXAFS C 5+6

*NEXAFS C 1s, states 5+6 (gradient of eT state 5)*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/NEXAFS/ccsd/Carbon/state5_6/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-excited gradient (raw, strict VG)')
> - = eT gradient `VerticalGradient/NEXAFS/ccsd/C6_grad_core_state5.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/NEXAFS/cc3/Carbon/state5_6/C_excited_state.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/NEXAFS/ccsd/Carbon/state5_6/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/NEXAFS/ccsd/Carbon/state5_6/fcc_C_pair5.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | -0.04791 | 1.2414 | 0.0204 | **0.0222** |
| r(C–C) | 0.07145 | 0.4770 | -0.0793 | **-0.0808** |
| r(C≡C) | -0.01050 | 1.1002 | 0.0050 | **0.0071** |
| r(C–H) | 0.00171 | 0.4104 | -0.0022 | **-0.0013** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 2.7e-13 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | 0.57 | -3.65 | 0.14 | -0.01 | **-2.95** | 17.65 | **0.6364** | 0.6364 |
| 8 | 2185 | -2.16 | 1.56 | 0.82 | -0.05 | **0.16** | -0.16 | **0.0001** | 0.0001 |
| 9 | 2424 | -3.81 | -5.53 | -0.44 | 0.03 | **-9.75** | 7.99 | **0.3527** | 0.3527 |
| 10 | 3472 | 0.04 | 0.61 | 0.34 | 0.41 | **1.40** | -0.56 | **0.0025** | 0.0025 |

- Modes 1–6 (bends): largest S = 4.2e-12.
- Largest |S − S FCclasses| = 1.3e-08.
- ΣS = 0.992; 0-0 line = exp(−ΣS) = 37.1 % of the band; λ_reorg = 0.1778 eV (FCclasses 0.1778 eV).
- S7/S9 = (g·d7 / g·d9)² × (ω9/ω7)³ = 0.0914 × 19.7 = 1.8.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0110 | -0.0004 | 0.0336 | 0.0000 | -0.0000 | **0.0222** |
| r(C–C) | -0.0477 | -0.0002 | -0.0327 | -0.0003 | -0.0000 | **-0.0808** |
| r(C≡C) | -0.0123 | 0.0007 | 0.0178 | 0.0010 | -0.0000 | **0.0071** |
| r(C–H) | -0.0028 | 0.0003 | 0.0083 | -0.0071 | 0.0000 | **-0.0013** |


### NEXAFS N

*NEXAFS N 1s (gradient of eT state 1)*

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/NEXAFS/ccsd/Nitrogen/N_excited_state.fcc`, line 15 (block `GRAD`, comment: 'N1s core-excited gradient (CCSD)')
> - = eT gradient `VerticalGradient/NEXAFS/ccsd/N6_grad_core.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/NEXAFS/cc3/Nitrogen/N_excited.fcc`)
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/NEXAFS/ccsd/Nitrogen/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/NEXAFS/ccsd/Nitrogen/fcc_N.out`, line 716
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)
>
> **From earlier sections:** A and F (5), L (4), d (2b), λ and ω (2a)

**(a) Forces, force constants and bond changes**

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | -0.04556 | 1.2414 | 0.0194 | **0.0205** |
| r(C–C) | 0.03951 | 0.4770 | -0.0438 | **-0.0456** |
| r(C≡C) | -0.02236 | 1.1002 | 0.0108 | **0.0121** |
| r(C–H) | 0.00098 | 0.4104 | -0.0013 | **-0.0006** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 2.7e-13 Eh/bohr.

**(b) Force projected on each mode, split by bond (10⁻⁴ au), and Huang–Rhys factors**

| mode | cm⁻¹ | r(N≡C) | r(C–C) | r(C≡C) | r(C–H) | = g·d_k | ΔQ_k | S_k | S FCclasses |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 897 | 0.54 | -2.02 | 0.30 | -0.00 | **-1.19** | 7.10 | **0.1030** | 0.1030 |
| 8 | 2185 | -2.06 | 0.86 | 1.75 | -0.03 | **0.52** | -0.53 | **0.0014** | 0.0014 |
| 9 | 2424 | -3.62 | -3.06 | -0.94 | 0.02 | **-7.60** | 6.23 | **0.2145** | 0.2145 |
| 10 | 3472 | 0.04 | 0.34 | 0.73 | 0.24 | **1.34** | -0.54 | **0.0023** | 0.0023 |

- Modes 1–6 (bends): largest S = 1.0e-12.
- Largest |S − S FCclasses| = 7.0e-09.
- ΣS = 0.321; 0-0 line = exp(−ΣS) = 72.5 % of the band; λ_reorg = 0.0773 eV (FCclasses 0.0773 eV).
- S9/S7 = (g·d9 / g·d7)² × (ω7/ω9)³ = 41.1 × 0.0507 = 2.08.

**(c) Bond changes carried by each mode, L_ik ΔQ_k (Å)** — rows add up to the full VG Δr

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0044 | -0.0013 | 0.0262 | 0.0000 | -0.0000 | **0.0205** |
| r(C–C) | -0.0192 | -0.0006 | -0.0255 | -0.0002 | -0.0000 | **-0.0456** |
| r(C≡C) | -0.0050 | 0.0022 | 0.0139 | 0.0009 | -0.0000 | **0.0121** |
| r(C–H) | -0.0011 | 0.0009 | 0.0065 | -0.0068 | 0.0000 | **-0.0006** |

