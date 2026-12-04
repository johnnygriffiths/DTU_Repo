# XPS C 1s, band 2: C2 = central carbon, core-ionised state 2

Vibronic structure of this XPS band in the vertical gradient (VG) model. Written by `VerticalGradient/NEXAFS/ccsd/ped_working.py`; the derivations (geometry, Hessian, normal modes, B, L, F, PED) are in the main report [`NEXAFS_PED.md`](../NEXAFS_PED.md). Atoms: N≡C3–C2≡C1–H (carbons numbered in order of ionisation). Modes numbered as in FCclasses. Open with **Ctrl+Shift+V** in VS Code.

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Carbon/state2/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state-3 core-ionized gradient')
> - = eT gradient `VerticalGradient/XPS/ccsd/Carbon/C6_grad_core_ie_state2.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Carbon/state2/C_excited_state.fcc`)
> - Vibronic lines: FCclasses `VerticalGradient/XPS/ccsd/Carbon/state2/Assignments.dat`
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Carbon/state2/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Carbon/state2/fcc_C_state2.out`, line 716
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)


## Result

- Dominant progression: **mode 7** (897 cm⁻¹, 77% r(C–C), 12% r(C≡C), 11% r(N≡C)), S = 0.884.
- Huang–Rhys factors: S7 = 0.884, S8 = 0.176, S10 = 0.033, S9 = 0.007.
- ΣS = 1.100: the 0-0 line carries 33.3 % of the band; reorganisation energy 0.162 eV.
- Largest bond changes: r(C≡C) -0.0452 Å, r(C–C) -0.0437 Å.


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
| r(N≡C) | 0.00935 | 1.2414 | -0.0040 | **-0.0037** |
| r(C–C) | 0.04157 | 0.4770 | -0.0461 | **-0.0437** |
| r(C≡C) | 0.09613 | 1.1002 | -0.0462 | **-0.0452** |
| r(C–H) | -0.00969 | 0.4104 | 0.0125 | **0.0118** |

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
| 7 | 897 | -0.11 | -2.12 | -1.27 | 0.03 | **-3.47** | 20.80 | **0.8836** | 0.8836 |
| 8 | 2185 | 0.42 | 0.90 | -7.52 | 0.30 | **-5.89** | 5.94 | **0.1759** | 0.1759 |
| 9 | 2424 | 0.74 | -3.22 | 4.05 | -0.19 | **1.39** | -1.14 | **0.0072** | 0.0072 |
| 10 | 3472 | -0.01 | 0.35 | -3.15 | -2.33 | **-5.13** | 2.05 | **0.0332** | 0.0332 |

- Modes 1–6 (bends): largest S = 3.0e-12.
- Largest |S − S FCclasses| = 2.1e-08.
- ΣS = 1.100; 0-0 line = exp(−ΣS) = 33.3 % of the band; λ_reorg = 0.1623 eV (FCclasses 0.1623 eV).
- S7/S8 = (g·d7 / g·d8)² × (ω8/ω7)³ = 0.347 × 14.5 = 5.02.

## 4. Bond changes carried by each mode

L_ik ΔQ_k (Å); rows add up to the full VG Δr:

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0130 | 0.0142 | -0.0048 | -0.0001 | -0.0000 | **-0.0037** |
| r(C–C) | -0.0562 | 0.0068 | 0.0047 | 0.0009 | -0.0000 | **-0.0437** |
| r(C≡C) | -0.0145 | -0.0246 | -0.0025 | -0.0036 | -0.0000 | **-0.0452** |
| r(C–H) | -0.0033 | -0.0097 | -0.0012 | 0.0260 | 0.0000 | **0.0118** |


## 5. Vibronic lines (FCclasses)

> **Data used**
>
> - FCclasses `VerticalGradient/XPS/ccsd/Carbon/state2/Assignments.dat` (0 K, VG; absolute energies are the CCSD ones, before any shift. The CC3 folder has the same intensities and spacings, since it uses the same gradient and Hessian, but CC3 absolute energies)
>
> **From earlier sections:** S_k (section 3)

52 lines computed; ΣFC² = 0.9995 (1 = complete). Lines needed for 90 / 95 / 99 % of the intensity: 6, 10, 20. Poisson column: exp(−ΣS) Π S_k^n / n!, the VG intensity from the Huang–Rhys factors alone.

| line | cm⁻¹ above 0-0 | eV above 0-0 | energy (eV, CCSD, unshifted) | % of band | Poisson (%) | line in Assignments.dat |
|:---|---:|---:|---:|---:|---:|---:|
| `0-0` | 0 | 0.000 | 293.4460 | **33.31** | 33.29 | 6 |
| `7^1` | 897 | 0.111 | 293.5572 | **29.43** | 29.42 | 21 |
| `7^2` | 1794 | 0.222 | 293.6684 | **13.00** | 13.00 | 29 |
| `8^1` | 2185 | 0.271 | 293.7170 | **5.86** | 5.86 | 69 |
| `8^1 7^1` | 3082 | 0.382 | 293.8282 | **5.18** | 5.17 | 123 |
| `7^3` | 2690 | 0.334 | 293.7796 | **3.83** | 3.83 | 37 |
| `8^1 7^2` | 3979 | 0.493 | 293.9393 | **2.29** | 2.29 | 147 |
| `10^1` | 3472 | 0.430 | 293.8765 | **1.11** | 1.11 | 101 |
| `10^1 7^1` | 4369 | 0.542 | 293.9877 | **0.98** | 0.98 | 259 |
| `7^4` | 3587 | 0.445 | 293.8908 | **0.85** | 0.85 | 45 |
| `8^1 7^3` | 4875 | 0.604 | 294.0505 | **0.67** | 0.67 | 171 |
| `8^2` | 4370 | 0.542 | 293.9879 | **0.52** | 0.52 | 77 |
| `8^2 7^1` | 5267 | 0.653 | 294.0991 | **0.46** | 0.46 | 131 |
| `10^1 7^2` | 5265 | 0.653 | 294.0989 | **0.43** | 0.43 | 275 |
| `9^1` | 2424 | 0.300 | 293.7465 | **0.24** | 0.24 | 93 |

`X^v` = v quanta in mode X of the core-ionised state; the 15 strongest lines are shown.

