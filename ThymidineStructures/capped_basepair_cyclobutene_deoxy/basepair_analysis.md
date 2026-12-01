## Analysis: analogue·A vs canonical A·T Watson–Crick pair

*Analyses as in Brovarets′, Yurenko & Hovorun (2015), J. Biomol. Struct. Dyn. 33, 1624, doi:10.1080/07391102.2014.968623,
with context from their companion study of natural nucleobase pairs, Brovarets′, Yurenko & Hovorun (2014),
J. Biomol. Struct. Dyn. 32, 993, doi:10.1080/07391102.2013.799439 (cited below as "2013", its online year).
The numbers were copied by hand from the data tables below. If the data change, check them again. Statements marked
**Paper:** are the paper's own; each is followed by what our results show.*

### Computational protocol

**Paper:** the sugar–phosphate residues at N1 (pyrimidine) and N9 (purine) are replaced by H atoms. The pairs are
optimised with B3LYP and MP2/6-31G(d,p), and minima are checked by the absence of imaginary frequencies. "To completely
include electronic correlation effects", MP2/6-311++G(2df,pd) single points follow. The interaction energy is computed
at that level for both geometries and corrected for BSSE with the counterpoise procedure.
**Here:** the same protocol: H-capped bases, opt=tight freq at B3LYP and MP2/6-31G(d,p) (no imaginary frequencies;
data §1), and MP2/6-311++G(2df,pd) counterpoise single points at both geometries (data §2). There are two differences:
the B3LYP optimisations here include the D3(BJ) dispersion correction, and no frequency scaling was applied (that only
matters for the vibrational analysis, which is not done here). The 2013 paper cites B3LYP/6-31G(d,p) as the best of 42
basis sets for reproducing the experimental intermolecular distances of A–T WC (Zhou & Qiu, 2009); the D3(BJ)
correction used here shortens the contacts slightly.

### Interaction energies (paper Table 8; data §2)

At the DFT geometry the CP-corrected interaction energy is −ΔE_int = 15.45 kcal/mol for A·T and 14.42 kcal/mol for the
analogue pair, so the analogue pair is 1.03 kcal/mol less bound. At the MP2 geometry the values are 14.97 and
14.02 kcal/mol, so the analogue pair is 0.95 kcal/mol less bound. Both geometries therefore give the same result: the
analogue pair is weaker by about 1 kcal/mol (≈ 7 %). All four values lie within the ranges Brovarets′ et al. report for
pairs containing CH···O H-bonds, both for pairs involving modified bases (2015: 7.85–25.33 kcal/mol at DFT geometries,
8.38–23.05 kcal/mol at MP2 geometries) and for natural nucleobase pairs (2013: 4.56–44.04 / 5.56–44.42 kcal/mol).
The MP2 geometries bind 0.40–0.48 kcal/mol less than the DFT geometries, consistent with their slightly longer
H-bonds. The BSSE is 2.07–2.40 kcal/mol throughout.

The loss is almost entirely in the Hartree–Fock component of the interaction energy (1.00 / 0.94 kcal/mol less
negative, DFT / MP2 geometry). The electron-correlation contribution is unchanged (−5.57 vs −5.54 and −5.01 vs
−4.99 kcal/mol). The weakening therefore lies in the electrostatic/charge-transfer part of the pairing, i.e. the
hydrogen bonding, not in dispersion. (The split into HF and correlation contributions is our addition; the paper
does not make it.)

### Glycosidic parameters: structural isomorphism with A·T WC (data §4)

**Paper:** pairs whose glycosidic parameters deviate from the canonical A·T WC pair by no more than
−0.7÷1.6 / −0.9÷1.5° (α₁), −2.9÷2.5 / −2.4÷3.2° (α₂) and −0.122÷0.111 / −0.119÷0.116 Å (H) (DFT/MP2) are said to
show "the resemblance of the geometrical dimensions", evidence that "they would excellently accommodate within the DNA
double helix".
**Here** (analogue − A·T):

| | DFT | MP2 | Paper's window (DFT / MP2) |
|---|---|---|---|
| Δα₁ (°) | +0.88 | +0.62 | −0.7÷1.6 / −0.9÷1.5: inside |
| Δα₂ (°) | **+4.69** | **+5.02** | −2.9÷2.5 / −2.4÷3.2: **outside** |
| ΔH (Å) | −0.092 | −0.076 | −0.122÷0.111 / −0.119÷0.116: inside |

The adenine side (α₁) and the distance between the glycosidic protons (H) stay within the paper's isomorphism window.
α₂, at the modified pyrimidine's glycosidic nitrogen, is about 5° larger than in A·T at both levels, which is well
outside the window. By the paper's criterion the analogue·A pair is therefore **not** fully isomorphic with A·T WC:
the glycosidic bond of the modified nucleobase points in a different direction, even though the overall C1′–C1′-like
span (H) is preserved. This matches the isolated-nucleoside result that N1 of the analogue is pyramidal, with the
N1–C1′ bond 8°–13° out of the base plane (`conformers_summary.md`, §7).

**Paper:** 30 of its 39 pairs are planar (Cs symmetry) and 11 are non-planar (C1).
**Here:** both pairs are formally C1. At the DFT geometry the A·T pair is in fact planar (0.0° between the base-ring
planes), and its C1 symmetry comes only from the methyl hydrogens. The analogue pair is twisted by 3.8°. At the MP2
geometry the angles are 5.1° (A·T) and 10.8° (analogue). So the modification makes the pair more non-planar at both
levels.

### Geometric criteria of the H-bonds (paper Table 2; data §5)

**Paper:** CH···O/N contacts were checked against the geometric criteria: H···A shorter than the sum of Bondi's
van der Waals radii (2.720 Å for H···O), and an obtuse ∠CH···A. The vdW criterion "is not fulfilled for all
considered CH···O/N interactions". For CH···O the paper reports d(C···O) 3.117–3.888 / 3.140–3.818 Å, d(H···O)
2.281–3.198 / 2.332–3.081 Å and angles 122.2–139.9 / 123.9–142.0° (DFT/MP2). For natural nucleobase pairs the 2013
paper reports, with the same methods, d(C···O) 3.068–3.830 / 3.072–3.761 Å, d(H···O) 2.186–3.030 / 2.193–2.943 Å and
angles 116.2–177.6 / 117.3–177.6°.
**Here:**

- **The two canonical H-bonds are slightly longer in the analogue pair.** N3–H···N1 is longer by 0.014 / 0.015 Å
  (H···A, DFT/MP2) and N6–H···O4 by 0.026 / 0.027 Å, with essentially linear angles in both pairs.
- **The third contact, A C2–H···O2 T, is shorter in the analogue pair:** H···O2 2.609 / 2.670 Å against
  2.695 / 2.732 Å (−0.086 / −0.062 Å), and C···O2 3.451 / 3.510 Å against 3.533 / 3.571 Å. The angle is unchanged
  (≈ 134°). All values lie within the CH···O ranges of both papers.
- **The vdW criterion:** in A·T the C2–H···O2 contact is only just within the vdW sum at the DFT geometry
  (ΔdH···O = +0.025 Å) and just outside it at the MP2 geometry (−0.012 Å). In the analogue pair it is clearly within
  the sum at both levels (+0.111 / +0.050 Å). The paper accepts CH···O H-bonds that fail this criterion, so for A·T
  this is not a disqualification. Brovarets′ et al. (2013) found the same for natural A–T WC, whose C2H···O2 contact
  does not meet the vdW criterion, and note that the criterion "should not be applied rigorously". The analogue's
  contact is short enough to meet a criterion that natural A·T does not. Its status as a true H-bond would need the
  QTAIM test the paper uses (data §7).

### NBO analysis (paper Table 7; data §6)

**Paper:** CH···O/N H-bonding shows "a substantial charge transfer" from the lone pair(s) of the acceptor to the
σ*(C–H) antibonding orbital. For CH···O H-bonds in pairs involving modified bases, E(2) = 0.09–3.34 kcal/mol, the σ* occupancy is 0.015–0.026 e,
and the carbon carries a positive charge and the acceptor a negative one. For natural nucleobase pairs the 2013 paper
reports, with the same method, E(2) = 0.25–6.84 kcal/mol and a σ* occupancy of 0.017–0.030 e. There q(C) is negative
for some strong CH···O/N H-bonds, which behave like conventional (red-shifted) H-bonds, and positive for the rest,
which are blue-shifted H-bonds dominated by electrostatic attraction. E(2) and the electron density ρ are the
papers' "most reliable descriptors" of CH···O/N H-bonding.
**Here (DFT):**

- **The C2–H···O2 donor–acceptor interaction is present in both pairs and stronger in the analogue pair:**
  E(2) = 1.17 against 0.87 kcal/mol (+0.30; +0.19 at the MP2 geometry with the SCF density), within both papers'
  ranges (0.09–3.34 and 0.25–6.84 kcal/mol). The main contribution is
  from LP(2) of O2 in both. The σ*(C2–H) occupancy (0.0264 against 0.0261 e) is at the top of the 2015 range for modified-base pairs
  (0.015–0.026 e) and mid-range for natural pairs (0.017–0.030 e; Brovarets′ et al. 2013).
  The LP occupancy and energy, the σ* energy and the charges q(C) ≈ +0.27, q(H) ≈ +0.24, q(O2) ≈ −0.64 e all fall
  within the CH···O ranges of both papers and are nearly identical in the two pairs. The positive q(C) places this
  contact in the 2013 paper's blue-shifted, electrostatically dominated group (confirming the blue shift would need
  monomer frequencies; data §7).
- **The conventional H-bonds lose orbital interaction:** E(2) drops by 1.55 kcal/mol for N3–H···N1 and by 1.72
  kcal/mol for N6–H···O4, with lower σ*(N–H) occupancies (0.0911 against 0.0934 e and 0.0427 against 0.0459 e). This
  matches their longer H···A distances and the smaller ΔE_int.

**Paper:** E_CH···O correlates with E(2) as E = 0.594·E(2) − 0.608 (rmsd 1.41 kcal/mol).
**Here:** for E(2) ≈ 1 kcal/mol this gives an energy within ±0.1 kcal/mol of zero, far below the 1.41 kcal/mol
uncertainty of the fit. The relation therefore cannot give a meaningful C2–H···O2 energy for these pairs, and the
paper's contribution E_CH···O/|ΔE_int| is not estimated (it needs the QTAIM EML energy; data §7).

### Biological interpretation (paper's Concluding remarks)

**Paper:** CH···O/N H-bonds "play the role of the third 'support point' from the minor or major groove side, i.e.
guarantee structural and dynamical similarity of the canonical and mismatched pairs with WC geometry, which
facilitates their enzymatic incorporation into the DNA double helix". They may also be "the last straw" in forming
the electronic signal that launches incorporation of the incoming nucleoside triphosphate.
**Here:** the analogue pair keeps the minor-groove C2–H···O2 contact, and it is even slightly shorter and stronger by
NBO (+0.30 kcal/mol in E(2)), while the two Watson–Crick H-bonds weaken (ΔE_int 1.03 kcal/mol less negative). Its
energetic weight is small, under 1 kcal/mol in natural A–T (Brovarets′ et al. 2013), so it cannot offset the
weakening of the two Watson–Crick H-bonds; its role is structural, as the "third fulcrum". On the paper's argument,
the analogue pair therefore keeps the third support point that favours a WC-like geometry. Against this, the α₂
glycosidic angle is outside the paper's isomorphism window by about 2° (1.8–2.2°), and the pair is more non-planar.

The H-bond changes are graded across the pair (N6–H···O4 +0.026 Å, N3–H···N1 +0.014 Å, C2–H···O2 −0.086 Å, DFT),
consistent with a small in-plane rotation of the modified base towards the minor groove, the same distortion that
appears as the larger α₂. This geometric deviation at the modified base, rather than any loss of the H-bonding
pattern, is what would separate analogue·A from a canonical pair in the polymerase active site. *(Our interpretation,
not tested by measuring the rotation directly.)* By analogy, the pattern resembles the anticooperative behaviour
Brovarets′ & Hovorun reported for C2H···O2 in the A*·T* Löwdin tautomer pair, where it weakens while the other two
strengthen, in contrast to natural A–T WC, where all three H-bonds are cooperative (summarised in Brovarets′ et al.
2013). Their finding concerns changes along a reaction path within one pair, so this comparison is only an analogy.

### Limitations

Gas phase, H-capped bases, a single (WC) pairing; Brovarets′ et al. (2013) find Hoogsteen pairing lower in energy
than WC for isolated A–T, and no alternative pairings were computed here. The QTAIM, Koch–Popelier, vibrational, compliance-constant and EDA
analyses of the paper were not carried out (data §7), so the C2–H···O2 contact cannot be classed as a true H-bond by
the paper's main criteria, and its energy cannot be estimated. Whether the A–T C2H···O2 contact is an H-bond at all
is also debated in the literature (a van der Waals contact for Zhou & Qiu; excluded by Shishkin et al.; a true H-bond
for Brovarets′ and co-workers). MP2-geometry NBO values use the SCF density. The
links to polymerase incorporation are the paper's interpretation, applied here by analogy.
