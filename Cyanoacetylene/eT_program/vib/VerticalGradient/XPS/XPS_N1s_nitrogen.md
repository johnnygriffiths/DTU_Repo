# XPS N 1s, core-ionised state

Vibronic structure of this XPS band in the vertical gradient (VG) model. Written by `VerticalGradient/NEXAFS/ccsd/ped_working.py`; the derivations (geometry, Hessian, normal modes, B, L, F, PED) are in the main report [`NEXAFS_PED.md`](../NEXAFS_PED.md). Atoms: N≡C3–C2≡C1–H (carbons numbered in order of ionisation). Modes numbered as in FCclasses. Open with **Ctrl+Shift+V** in VS Code.

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Nitrogen/N_excited_state.fcc`, line 15 (block `GRAD`, comment: 'N1s core-excited gradient (CCSD)')
> - = eT gradient `VerticalGradient/XPS/ccsd/Nitrogen/N6_grad_core_ie.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Nitrogen/N_excited_state.fcc`)
> - Vibronic lines: FCclasses `VerticalGradient/XPS/ccsd/Nitrogen/Assignments.dat`
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Nitrogen/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Nitrogen/fcc_N.out`, line 716
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)


## Result

- Dominant progression: **mode 7** (897 cm⁻¹, 77% r(C–C), 12% r(C≡C), 11% r(N≡C)), S = 0.498.
- Huang–Rhys factors: S7 = 0.498, S8 = 0.116, S9 = 0.088, S10 = 0.002.
- ΣS = 0.705: the 0-0 line carries 49.4 % of the band; reorganisation energy 0.114 eV.
- Largest bond changes: r(N≡C) -0.0381 Å, r(C–C) -0.0311 Å.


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
| r(N≡C) | 0.09096 | 1.2414 | -0.0388 | **-0.0381** |
| r(C–C) | 0.02988 | 0.4770 | -0.0331 | **-0.0311** |
| r(C≡C) | 0.00205 | 1.1002 | -0.0010 | **-0.0008** |
| r(C–H) | -0.00595 | 0.4104 | 0.0077 | **0.0080** |

g_int > 0: the bond shortens in the final state. Bends: largest |g_int| = 4.7e-06. Check |Bᵀ g_int − g| = 7.5e-11 Eh/bohr.

## 3. Force projected on each mode and Huang–Rhys factors

```
g.d_k = sum_i g_int,i L_ik      (one term per bond: which bonds drive mode k)
dQ_k  = -g.d_k / lambda_k
S_k   = (g.d_k)^2 / (2 omega_k^3)
```

Projected force split by bond (10⁻⁴ au):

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

## 4. Bond changes carried by each mode

L_ik ΔQ_k (Å); rows add up to the full VG Δr:

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0098 | -0.0115 | -0.0168 | -0.0000 | 0.0000 | **-0.0381** |
| r(C–C) | -0.0422 | -0.0056 | 0.0164 | 0.0002 | -0.0000 | **-0.0311** |
| r(C≡C) | -0.0109 | 0.0200 | -0.0089 | -0.0009 | -0.0000 | **-0.0008** |
| r(C–H) | -0.0025 | 0.0079 | -0.0042 | 0.0067 | 0.0000 | **0.0080** |


## 5. Vibronic lines (FCclasses)

> **Data used**
>
> - FCclasses `VerticalGradient/XPS/ccsd/Nitrogen/Assignments.dat` (0 K, VG; absolute energies are the CCSD ones, before any shift. The CC3 folder has the same intensities and spacings, since it uses the same gradient and Hessian, but CC3 absolute energies)
>
> **From earlier sections:** S_k (section 3)

40 lines computed; ΣFC² = 0.9996 (1 = complete). Lines needed for 90 / 95 / 99 % of the intensity: 5, 7, 15. Poisson column: exp(−ΣS) Π S_k^n / n!, the VG intensity from the Huang–Rhys factors alone.

| line | cm⁻¹ above 0-0 | eV above 0-0 | energy (eV, CCSD, unshifted) | % of band | Poisson (%) | line in Assignments.dat |
|:---|---:|---:|---:|---:|---:|---:|
| `0-0` | 0 | 0.000 | 407.5081 | **49.44** | 49.42 | 6 |
| `7^1` | 897 | 0.111 | 407.6193 | **24.64** | 24.63 | 21 |
| `7^2` | 1794 | 0.222 | 407.7305 | **6.14** | 6.14 | 29 |
| `8^1` | 2185 | 0.271 | 407.7790 | **5.73** | 5.72 | 61 |
| `9^1` | 2424 | 0.300 | 407.8086 | **4.38** | 4.37 | 85 |
| `8^1 7^1` | 3082 | 0.382 | 407.8902 | **2.85** | 2.85 | 123 |
| `9^1 7^1` | 3320 | 0.412 | 407.9198 | **2.18** | 2.18 | 187 |
| `7^3` | 2690 | 0.334 | 407.8417 | **1.02** | 1.02 | 37 |
| `8^1 7^2` | 3979 | 0.493 | 408.0014 | **0.71** | 0.71 | 147 |
| `9^1 7^2` | 4217 | 0.523 | 408.0310 | **0.54** | 0.54 | 203 |
| `9^1 8^1` | 4609 | 0.571 | 408.0795 | **0.51** | 0.51 | 251 |
| `8^2` | 4370 | 0.542 | 408.0500 | **0.33** | 0.33 | 69 |
| `9^1 8^1 7^1` | 5506 | 0.683 | 408.1907 | **0.25** | 0.25 | 297 |
| `9^2` | 4847 | 0.601 | 408.1091 | **0.19** | 0.19 | 93 |
| `8^2 7^1` | 5267 | 0.653 | 408.1611 | **0.17** | 0.17 | 131 |

`X^v` = v quanta in mode X of the core-ionised state; the 15 strongest lines are shown.

