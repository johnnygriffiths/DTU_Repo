## Analysis: uncapped analogue·dA vs thymidine·dA

*Same analyses as `summary/summary.md` (Brovarets′, Yurenko & Hovorun 2015, doi:10.1080/07391102.2014.968623, and the
2013 companion paper on natural pairs), applied to the full nucleoside pairs. The numbers were copied by hand from
the data tables below. If the data change, check them again. The analysis is DFT-only: MP2 optimisations and MP2
counterpoise single points are not feasible for systems of this size, so the MP2-level results exist only for the
capped model.*

### Computational protocol

**Paper:** H-capped bases, B3LYP and MP2/6-31G(d,p) geometries, MP2/6-311++G(2df,pd) counterpoise interaction
energies.
**Here:** a departure from the paper. The bases keep their 2′-deoxyribose sugars (thymidine, or the cyclobutene-deoxy
nucleoside, paired with 2′-deoxyadenosine). They are optimised at opt=tight freq B3LYP-D3(BJ)/6-31G(d,p) with
pop=nbo (no imaginary frequencies; data §1). The interaction energy is a B3LYP-D3(BJ)/6-311++G(2df,pd)
counterpoise single point (data §2), not MP2. The glycosidic parameters use the C1′ atoms in place of the capping H
atoms (data §4). The sugars add intramolecular contacts and conformational freedom, so the lowest frequencies are
lower (9.4 and 7.8 cm⁻¹, against 22 and 15 cm⁻¹ capped). Only one sugar conformer per pair was optimised.

### Interaction energies (data §2, §7)

The CP-corrected B3LYP-D3BJ interaction energy is −ΔE_int = 17.79 kcal/mol for T·A and 16.75 kcal/mol for the
analogue pair. The analogue pair is 1.04 kcal/mol less bound (≈ 6 %). This matches the capped MP2 result almost
exactly (1.03 kcal/mol at the DFT geometry, 0.95 at the MP2 geometry). The absolute values are about 2.3 kcal/mol
larger than the capped MP2 ones. That difference mixes the method (B3LYP-D3BJ against MP2) with the sugars (extra
dispersion and electrostatics between the two nucleosides), so it cannot be attributed to the sugars from these data.
The analogue − control difference is the same at both levels and in both models, so the ≈ 1 kcal/mol weakening is a
property of the modified base, not of the capping. The BSSE is small at DFT (0.62–0.65 kcal/mol, against 2.2–2.4 at
MP2). Both values lie within the paper's ranges for pairs with CH···O H-bonds (7.85–25.33 kcal/mol, DFT geometries),
though these ranges are MP2 energies.

### Glycosidic parameters: structural isomorphism with A·T WC (data §4)

**Paper:** deviations from canonical A·T WC within −0.7÷1.6° (α₁), −2.9÷2.5° (α₂) and −0.122÷0.111 Å (H) at the DFT
level indicate that a pair would "excellently accommodate within the DNA double helix".
**Here** (analogue − control, C1′ in place of H):

| | Uncapped | Capped (for comparison) | Paper's DFT window |
|---|---|---|---|
| Δα₁ (°) | +0.95 | +0.88 | −0.7÷1.6: inside |
| Δα₂ (°) | **+2.86** | **+4.69** | −2.9÷2.5: **outside** |
| ΔC1′···C1′ / ΔH (Å) | −0.101 | −0.092 | −0.122÷0.111: inside |

With the conventional λ angles (∠N–C1′···C1′) the result is the same: Δλ₁ = +1.07° (inside), Δλ₂ = +2.76°
(outside). The control's C1′···C1′ distance, 10.51 Å, and its λ angles, 55.5° and 54.2°, are typical of a WC pair.

The verdict is the same as in the capped model: α₁ and the C1′···C1′ span stay in the window, and α₂ at the
modified base is outside it. The deviation is smaller, though. α₂ exceeds the window by 0.36° here, against 2.2°
capped. The uncapped pair is therefore only marginally non-isomorphic, close enough that the conclusion depends on
the window edge. One cause is visible directly: N1 of the analogue is pyramidal, with its N1–C1′ bond 13.5° out of the
plane of N1 and its ring neighbours (control 2.0°; adenine N9 2.4° in both). This agrees with the 8°–13° found for the
isolated nucleosides (`conformers_summary.md`, §7). In the capped model the light N1–H bond can tilt freely. The
heavier C1′, held by the sugar, tilts the glycosidic direction less in the base plane, which reduces α₂. The windows
were calibrated on H-capped pairs, so applying them to C1′-based angles is an analogy.

**Planarity:** both pairs are C1 (sugars). The angle between the base-ring planes is 0.7° (control) and 3.3°
(analogue), close to the capped DFT values (0.0° and 3.8°). The modification again makes the pair slightly
non-planar.

### Geometric criteria of the H-bonds (data §5)

- **The two canonical H-bonds are longer in the analogue pair:** N3–H···N1 by 0.015 Å and N6–H···O4 by 0.028 Å
  (H···A), close to the capped values (+0.014 / +0.026 Å). The angles are nearly linear in both pairs.
- **A C2–H···O2 T is shorter in the analogue pair:** H···O2 2.572 against 2.666 Å (−0.094 Å) and C···O2 3.411 against
  3.500 Å, with an unchanged angle (≈ 133°). All values lie within the CH···O ranges of both papers.
- **The vdW criterion:** C2–H···O2 is within the Bondi sum (2.720 Å) in both pairs, by 0.054 Å in the control and
  0.148 Å in the analogue. In the capped model the control was only just inside it (0.025 Å). With the sugars, the
  control's contact is about 0.03 Å shorter, so it now meets the criterion more clearly. The analogue's contact is
  still clearly the shorter of the two.

### NBO analysis (data §6)

- **C2–H···O2:** E(2) = 1.28 against 0.96 kcal/mol (+0.32), within both papers' ranges, with the main contribution
  from LP(2) of O2. The σ*(C2–H) occupancy (0.0265 against 0.0262 e) is again at the top of the 2015 range for
  modified-base pairs (0.015–0.026 e) and mid-range for natural pairs (0.017–0.030 e). The charges, q(C) ≈ +0.27,
  q(H) ≈ +0.24 and q(O2) ≈ −0.65 e, are nearly identical in the two pairs and within the CH···O ranges. The positive
  q(C) places the contact in the 2013 paper's electrostatically dominated, blue-shifted group.
- **Conventional H-bonds:** E(2) falls by 1.57 kcal/mol (N3–H···N1) and 1.94 kcal/mol (N6–H···O4) in the analogue,
  with lower σ*(N–H) occupancies (0.0908 against 0.0930 e and 0.0430 against 0.0468 e). These are slightly larger
  losses than capped (−1.55 / −1.72 kcal/mol).
- With E(2) ≈ 1 kcal/mol, the paper's fit E_CH···O = 0.594·E(2) − 0.608 again gives a value within the fit's
  1.41 kcal/mol uncertainty of zero, so no C2–H···O2 energy is estimated.

### Effect of uncapping (data §7)

Adding the sugars changes almost nothing in the H-bonding of either pair. H···A distances shift by ≤ 0.04 Å, E(2) by
≤ 0.4 kcal/mol, and every analogue − control difference keeps its sign and nearly its size. The largest changes are:

- C2–H···O2 shortens by 0.03–0.04 Å in both pairs (E(2) +0.1 kcal/mol). So the sugars slightly strengthen the
  minor-groove contact.
- α₂ decreases, especially in the analogue (61.16° → 57.03°, control 56.46° → 54.17°). The isomorphism deviation Δα₂
  falls from +4.69° to +2.86°. Part of the capped model's α₂ distortion therefore comes from the free tilt of the
  N1–H bond.
- The dipole moment increases by about 0.9 D in both pairs (sugar hydroxyls). The analogue − control difference
  (+0.86 D) is unchanged.

### Biological interpretation

The capped conclusions hold for the full nucleosides. The analogue pair keeps the WC H-bonding pattern and binds
about 1 kcal/mol (≈ 6 %) more weakly, almost all of it in the two canonical H-bonds. The minor-groove C2–H···O2 contact,
the paper's "third support point", is shorter and stronger in the analogue pair. The pair's overall dimensions
(C1′···C1′, α₁) match A·T WC. The one structural mismatch, α₂ at the modified base, is smaller with the real sugar
attached and lies just outside the paper's tolerance. The modified nucleoside is therefore a closer geometric mimic of
thymidine in a polymerase-relevant (C1′-defined) frame than the capped model suggested. Its distinguishing feature is
the pyramidal N1, with its glycosidic bond tilted ≈ 13° out of the base plane, rather than a disruption of pairing.
*(Our interpretation; the paper's windows were defined for capped bases.)*

### Limitations

In addition to those in `summary.md`: DFT only. MP2 is not feasible for the full nucleosides, so the paper's MP2
geometry and MP2 interaction energy are available only for the capped model. The agreement of the analogue − control
ΔE_int between capped MP2 (1.03 kcal/mol) and uncapped B3LYP-D3BJ (1.04 kcal/mol) suggests the DFT difference is
reliable, but the absolute uncapped energies are B3LYP-D3BJ values, not the paper's MP2 values. A single sugar conformer per pair was optimised, and gas-phase sugar–sugar and sugar–base contacts may
not represent a duplex, where the backbone constrains the sugars. If the data are regenerated, the numbers quoted in this
discussion must be checked by hand.
