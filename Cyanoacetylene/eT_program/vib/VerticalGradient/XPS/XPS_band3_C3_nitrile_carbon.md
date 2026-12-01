# XPS C 1s, band 3: C3 = nitrile carbon, core-ionised state 3

Vibronic structure of this XPS band in the vertical gradient (VG) model. Written by `VerticalGradient/NEXAFS/ccsd/ped_working.py`; the derivations (geometry, Hessian, normal modes, B, L, F, PED) are in the main report [`NEXAFS_PED.md`](../NEXAFS_PED.md). Atoms: N≡C3–C2≡C1–H (carbons numbered in order of ionisation). Modes numbered as in FCclasses. Open with **Ctrl+Shift+V** in VS Code.

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Carbon/state3/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-ionized gradient')
> - = eT gradient `VerticalGradient/XPS/ccsd/Carbon/C6_grad_core_ie_state3.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Carbon/state3/C_excited_state.fcc`)
> - Vibronic lines: FCclasses `VerticalGradient/XPS/ccsd/Carbon/state3/Assignments.dat`
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Carbon/state3/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Carbon/state3/fcc_C_state3.out`, line 716
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)


## Result

- Dominant progression: **mode 7** (897 cm⁻¹, 77% r(C–C), 12% r(C≡C), 11% r(N≡C)), S = 1.088.
- Huang–Rhys factors: S7 = 1.088, S8 = 0.114, S9 = 0.049, S10 = 0.002.
- ΣS = 1.253: the 0-0 line carries 28.6 % of the band; reorganisation energy 0.167 eV.
- Largest bond changes: r(C–C) -0.0554 Å, r(N≡C) -0.0384 Å.


## 1. The stretching modes (same in every band)

> **Data used**
>
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
>
> **From earlier sections:** PED and L from the main report, sections 4 and 7

| mode | cm⁻¹ | PED (≥ 10 %) | phases of the stretches |
|---:|---:|:---|:---|
| 7 | 897 | 77% r(C–C), 12% r(C≡C), 11% r(N≡C) | r(N≡C) +, r(C–C) +, r(C≡C) + |
| 8 | 2185 | 68% r(C≡C), 26% r(N≡C) | r(N≡C) −, r(C–C) −, r(C≡C) +, r(C–H) + |
| 9 | 2424 | 61% r(N≡C), 22% r(C–C), 15% r(C≡C) | r(N≡C) +, r(C–C) −, r(C≡C) +, r(C–H) + |
| 10 | 3472 | 95% r(C–H) | r(C≡C) −, r(C–H) + |

The bending modes 1–6 are not excited (S = 0): the gradient lies along the molecular axis.


## 2. Forces, force constants and bond changes

```
g_int = A^T g        force on each bond; g_int > 0 -> the bond shortens
-g_int / F_ii        rough bond change if the bonds were independent
Dr_i = sum_k L_ik dQ_k   full VG bond change (all couplings included)
```

| bond | g_int (Eh/bohr) | F_ii (Eh/bohr²) | −g/F_ii (Å) | full VG Δr (Å) |
|:---|---:|---:|---:|---:|
| r(N≡C) | 0.09275 | 1.2414 | -0.0395 | **-0.0384** |
| r(C–C) | 0.05193 | 0.4770 | -0.0576 | **-0.0554** |
| r(C≡C) | 0.00937 | 1.1002 | -0.0045 | **-0.0038** |
| r(C–H) | -0.00509 | 0.4104 | 0.0066 | **0.0070** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 0.0e+00. Check |Bᵀ g_int − g| = 1.4e-17 Eh/bohr.

## 3. Force projected on each mode and Huang–Rhys factors

```
g.d_k = sum_i g_int,i L_ik      (one term per bond: which bonds drive mode k)
dQ_k  = -g.d_k / lambda_k
S_k   = (g.d_k)^2 / (2 omega_k^3)
```

Projected force split by bond (10⁻⁴ au):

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

## 4. Bond changes carried by each mode

L_ik ΔQ_k (Å); rows add up to the full VG Δr:

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0144 | -0.0114 | -0.0126 | -0.0000 | -0.0000 | **-0.0384** |
| r(C–C) | -0.0623 | -0.0055 | 0.0122 | 0.0002 | -0.0000 | **-0.0554** |
| r(C≡C) | -0.0161 | 0.0198 | -0.0067 | -0.0008 | -0.0000 | **-0.0038** |
| r(C–H) | -0.0037 | 0.0078 | -0.0031 | 0.0059 | 0.0000 | **0.0070** |


## 5. Vibronic lines (FCclasses)

> **Data used**
>
> - FCclasses `VerticalGradient/XPS/ccsd/Carbon/state3/Assignments.dat` (0 K, VG; absolute energies are the CCSD ones, before any shift. The CC3 folder has the same intensities and spacings, since it uses the same gradient and Hessian, but CC3 absolute energies)
>
> **From earlier sections:** S_k (section 3)

51 lines computed; ΣFC² = 0.9996 (1 = complete). Lines needed for 90 / 95 / 99 % of the intensity: 7, 10, 18. Poisson column: exp(−ΣS) Π S_k^n / n!, the VG intensity from the Huang–Rhys factors alone.

| line | cm⁻¹ above 0-0 | eV above 0-0 | energy (eV, CCSD, unshifted) | % of band | Poisson (%) | line in Assignments.dat |
|:---|---:|---:|---:|---:|---:|---:|
| `7^1` | 897 | 0.111 | 294.3757 | **31.09** | 31.08 | 21 |
| `0-0` | 0 | 0.000 | 294.2645 | **28.57** | 28.56 | 6 |
| `7^2` | 1794 | 0.222 | 294.4869 | **16.92** | 16.91 | 29 |
| `7^3` | 2690 | 0.334 | 294.5981 | **6.14** | 6.13 | 37 |
| `8^1 7^1` | 3082 | 0.382 | 294.6466 | **3.54** | 3.54 | 131 |
| `8^1` | 2185 | 0.271 | 294.5354 | **3.26** | 3.25 | 77 |
| `8^1 7^2` | 3979 | 0.493 | 294.7578 | **1.93** | 1.93 | 155 |
| `7^4` | 3587 | 0.445 | 294.7092 | **1.67** | 1.67 | 45 |
| `9^1 7^1` | 3320 | 0.412 | 294.6762 | **1.53** | 1.53 | 227 |
| `9^1` | 2424 | 0.300 | 294.5650 | **1.41** | 1.41 | 101 |
| `9^1 7^2` | 4217 | 0.523 | 294.7874 | **0.83** | 0.83 | 243 |
| `8^1 7^3` | 4875 | 0.604 | 294.8690 | **0.70** | 0.70 | 179 |
| `7^5` | 4484 | 0.556 | 294.8204 | **0.36** | 0.36 | 53 |
| `9^1 7^3` | 5114 | 0.634 | 294.8986 | **0.30** | 0.30 | 259 |
| `8^2 7^1` | 5267 | 0.653 | 294.9175 | **0.20** | 0.20 | 139 |

`X^v` = v quanta in mode X of the core-ionised state; the 15 strongest lines are shown.

