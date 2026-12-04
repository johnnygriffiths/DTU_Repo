# XPS C 1s, band 1: C1 = C-H (terminal) carbon, core-ionised state 1

Vibronic structure of this XPS band in the vertical gradient (VG) model. Written by `VerticalGradient/NEXAFS/ccsd/ped_working.py`; the derivations (geometry, Hessian, normal modes, B, L, F, PED) are in the main report [`NEXAFS_PED.md`](../NEXAFS_PED.md). Atoms: N≡C3–C2≡C1–H (carbons numbered in order of ionisation). Modes numbered as in FCclasses. Open with **Ctrl+Shift+V** in VS Code.

> **Data used**
>
> - Final-state gradient (Eh/bohr): `VerticalGradient/XPS/ccsd/Carbon/state1/C_excited_state.fcc`, line 15 (block `GRAD`, comment: 'C1s state1 core-ionized gradient (raw, strict VG)')
> - = eT gradient `VerticalGradient/XPS/ccsd/Carbon/C6_grad_core_ie_state1.molecular_gradient.out`, line 6
> - CC3 folder: same gradient (`VerticalGradient/XPS/cc3/Carbon/state1/C_excited_state.fcc`)
> - Vibronic lines: FCclasses `VerticalGradient/XPS/ccsd/Carbon/state1/Assignments.dat`
> - Check: FCclasses Huang–Rhys factors `VerticalGradient/XPS/ccsd/Carbon/state1/HuangRhys.dat`
> - Check: FCclasses reorganisation energy `VerticalGradient/XPS/ccsd/Carbon/state1/fcc_C_state1.out`, line 716
> - Geometry: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 4 (block `GEOM`, Angstrom) = eT CCSD/aug-cc-pVTZ optimised geometry `VerticalGradient/NEXAFS/ccsd/1_geom_opt_gs.optimized_geometry.xyz`
> - Masses: constants in `ped.py` (`MASSES`, most abundant isotopes), 1 amu = 1822.888486 me
> - Hessian: `VerticalGradient/NEXAFS/ccsd/Carbon/state1_2/C_ground_state.fcc`, line 22 (block `HESS`, lower triangle, Eh/bohr²) = eT CCSD/aug-cc-pVTZ Hessian `VerticalGradient/NEXAFS/ccsd/3_hess_harm_freq_cholesky.out`, line 14138 (through A, F, L, d, λ)


## Result

- Dominant progression: **mode 8** (2185 cm⁻¹, 68% r(C≡C), 26% r(N≡C)), S = 0.373.
- Huang–Rhys factors: S8 = 0.373, S7 = 0.237, S9 = 0.102, S10 = 0.004.
- ΣS = 0.716: the 0-0 line carries 48.9 % of the band; reorganisation energy 0.160 eV.
- Largest bond changes: r(C≡C) -0.0517 Å, r(C–H) -0.0295 Å.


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
| r(N≡C) | 0.00805 | 1.2414 | -0.0034 | **-0.0041** |
| r(C–C) | 0.00445 | 0.4770 | -0.0049 | **-0.0019** |
| r(C≡C) | 0.10688 | 1.1002 | -0.0514 | **-0.0517** |
| r(C–H) | 0.02193 | 0.4104 | -0.0283 | **-0.0295** |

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
| 7 | 897 | -0.10 | -0.23 | -1.41 | -0.07 | **-1.80** | 10.78 | **0.2372** | 0.2372 |
| 8 | 2185 | 0.36 | 0.10 | -8.36 | -0.68 | **-8.58** | 8.65 | **0.3729** | 0.3729 |
| 9 | 2424 | 0.64 | -0.34 | 4.51 | 0.43 | **5.23** | -4.29 | **0.1016** | 0.1016 |
| 10 | 3472 | -0.01 | 0.04 | -3.50 | 5.27 | **1.80** | -0.72 | **0.0041** | 0.0041 |

- Modes 1–6 (bends): largest S = 3.6e-13.
- Largest |S − S FCclasses| = 1.0e-08.
- ΣS = 0.716; 0-0 line = exp(−ΣS) = 48.9 % of the band; λ_reorg = 0.1597 eV (FCclasses 0.1597 eV).
- S8/S7 = (g·d8 / g·d7)² × (ω7/ω8)³ = 22.7 × 0.0691 = 1.57.

## 4. Bond changes carried by each mode

L_ik ΔQ_k (Å); rows add up to the full VG Δr:

| bond | mode 7 | mode 8 | mode 9 | mode 10 | modes 1–6 | total |
|:---|---:|---:|---:|---:|---:|---:|
| r(N≡C) | -0.0067 | 0.0207 | -0.0180 | 0.0000 | -0.0000 | **-0.0041** |
| r(C–C) | -0.0291 | 0.0100 | 0.0176 | -0.0003 | -0.0000 | **-0.0019** |
| r(C≡C) | -0.0075 | -0.0358 | -0.0096 | 0.0012 | -0.0000 | **-0.0517** |
| r(C–H) | -0.0017 | -0.0142 | -0.0045 | -0.0091 | 0.0000 | **-0.0295** |


## 5. Vibronic lines (FCclasses)

> **Data used**
>
> - FCclasses `VerticalGradient/XPS/ccsd/Carbon/state1/Assignments.dat` (0 K, VG; absolute energies are the CCSD ones, before any shift. The CC3 folder has the same intensities and spacings, since it uses the same gradient and Hessian, but CC3 absolute energies)
>
> **From earlier sections:** S_k (section 3)

45 lines computed; ΣFC² = 0.9994 (1 = complete). Lines needed for 90 / 95 / 99 % of the intensity: 6, 9, 18. Poisson column: exp(−ΣS) Π S_k^n / n!, the VG intensity from the Huang–Rhys factors alone.

| line | cm⁻¹ above 0-0 | eV above 0-0 | energy (eV, CCSD, unshifted) | % of band | Poisson (%) | line in Assignments.dat |
|:---|---:|---:|---:|---:|---:|---:|
| `0-0` | 0 | 0.000 | 293.1501 | **48.91** | 48.88 | 6 |
| `8^1` | 2185 | 0.271 | 293.4210 | **18.24** | 18.23 | 53 |
| `7^1` | 897 | 0.111 | 293.2613 | **11.60** | 11.59 | 21 |
| `9^1` | 2424 | 0.300 | 293.4506 | **4.97** | 4.97 | 85 |
| `8^1 7^1` | 3082 | 0.382 | 293.5322 | **4.33** | 4.32 | 123 |
| `8^2` | 4370 | 0.542 | 293.6920 | **3.40** | 3.40 | 61 |
| `9^1 8^1` | 4609 | 0.571 | 293.7215 | **1.85** | 1.85 | 251 |
| `7^2` | 1794 | 0.222 | 293.3725 | **1.38** | 1.38 | 29 |
| `9^1 7^1` | 3320 | 0.412 | 293.5618 | **1.18** | 1.18 | 195 |
| `8^2 7^1` | 5267 | 0.653 | 293.8032 | **0.81** | 0.81 | 131 |
| `8^1 7^2` | 3979 | 0.493 | 293.6434 | **0.51** | 0.51 | 155 |
| `9^1 8^1 7^1` | 5506 | 0.683 | 293.8327 | **0.44** | 0.44 | 321 |
| `8^3` | 6555 | 0.813 | 293.9629 | **0.42** | 0.42 | 69 |
| `9^1 8^2` | 6794 | 0.842 | 293.9925 | **0.35** | 0.35 | 267 |
| `9^2` | 4847 | 0.601 | 293.7511 | **0.25** | 0.25 | 93 |

`X^v` = v quanta in mode X of the core-ionised state; the 15 strongest lines are shown.

