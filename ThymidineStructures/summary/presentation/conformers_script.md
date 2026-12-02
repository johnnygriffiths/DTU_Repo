# Speaker script: cyclobutene-deoxy thymidine analogue (nucleoside → base pair → duplex)

Goes with `conformers_presentation.pdf` (32 slides, including 4 section dividers). About 29–32 minutes. Times are
approximate; skip the bracketed *[optional]* sentences if you are short of time.
Sources: `../conformers_summary.md`, `../summary.md`, `../summary_uncapped.md`, and the READMEs in
`../../tetranucleotide_duplex/`.

---

## 1. Title (0:20)

This is the theoretical analysis of your cyclobutene-deoxy thymidine analogue, which I'll call X. I've looked at it at
three levels: the isolated nucleoside, its base pair with adenine, and a short DNA duplex.

## 2. What the calculations provide (1:00)

This table is the map for the talk. For each level it shows what I calculated, what that calculation produces, and
which published study I compare it with.

For the nucleoside, a full conformer search gives the energies and populations of every low-energy shape, with the
torsions, sugar puckers and internal hydrogen bonds. Those are the quantities Alcolea Palafox uses for thymidine and
IUdR. For the base pair, the calculations give the binding energy, the strength of each hydrogen bond and the
glycosidic geometry, which are what Brovarets′ and co-workers use. For the duplex, they give helical parameters and a
binding energy per pair, as in Zubatiuk and co-workers.

Each of those papers links a calculated quantity to a biological step: phosphorylation by thymidine kinase,
Watson–Crick fidelity, or fitting into the helix. My calculations give X's value for that quantity. The link to biology
is the paper's argument; I apply it to X by analogy and don't test it.

## 3. Thymidine and the analogue X (0:50)

You know these structures, so I'll only point out the two features that matter for the calculations.

What is unchanged: the sugar and the Watson–Crick face, O2, N3–H and O4. That means the pairing and the sugar
conformation can be compared directly with thymidine.

What is changed: C5 and C6 are sp³. Two effects follow, and both recur through the talk. N1 is no longer held planar
by a conjugated ring, so the glycosidic bond can tilt. And the cyclobutene and its CH₂OH add bulk above the base
plane, which matters once X has stacking neighbours.

## 4. Section: Part 1 — Isolated nucleoside (0:05)

## 5. Conformer search: what it produces (1:00)

First, the nucleoside on its own. The conformer search gives every low-energy minimum of thymidine and X at the same
level of theory, and from those the syn/anti balance, torsions, sugar pucker, internal hydrogen bonds and glycosidic
geometry.

The reference is the isolated-state analysis in Alcolea Palafox, 2014, which compares the antiviral IUdR with
thymidine and ties several of these quantities to kinase phosphorylation and the anti preference.

The workflow: a CREST conformer search with GFN2-xTB, DFT re-optimisation with B3LYP-D3BJ/6-31G(d,p), CREGEN
re-ranking within 4 kcal/mol, then tight optimisations with frequencies. That leaves 18 thymidine conformers and 38
analogue conformers, all true minima. I classify them by the glycosidic torsion χ as syn, anti or high-anti, as the
paper does.

## 6. Atom labels and torsion angles (1:00)

Before the results, a quick key to the labels and angles. The sugar atoms are primed, C1′ to C5′, and the ring
oxygen is O4′; the base atoms are unprimed, N1 to C6. Each shaded bond on the thymidine image is the bond a torsion rotates
about, and turning it moves the last atom of the torsion. For example, γ turns about C4′–C5′
and swings O5′ around; β turns about C5′–O5′, so O5′ stays put and only the hydroxyl hydrogen moves.

χ is the glycosidic torsion, O4′–C1′–N1–C2. It says how the base is turned relative to the sugar. Around +60° is syn,
with the base's O2 over the sugar; −90° to −150° is anti, which is what DNA uses.

γ, C3′–C4′–C5′–O5′, is the rotation of the CH₂OH group outside the ring, so it tells us where the 5′ oxygen points.
The usual value in nucleosides is gauche-plus, about 50°.

δ, C5′–C4′–C3′–O3′, rotates about a bond inside the ring, so it is tied to the sugar pucker: about 85° for C3′-endo
and about 145° for C2′-endo. That's why δ always comes out in two groups.

β and φ here are the orientations of the two hydroxyl hydrogens, because the isolated nucleoside has no phosphate. The
ν angles are the ring's own torsions, which give the pseudorotation phase and amplitude.

## 7. Conformational landscape and energy diagram (1:20)

On the left, each point is a conformer: χ along the bottom, relative energy up the side, thymidine on top and the
analogue below. Blue is syn, red is anti. In both molecules the bottom of the plot is entirely syn, and nothing anti
appears below the dashed 2 kcal/mol line. The analogue also has seven grey conformers that fall outside the paper's χ
ranges.

On the right, the same energies are drawn as levels, thymidine on the left and the analogue on the right. The dashed
lines join three matching conformers. The global minimum, at zero in both, is syn with a C2′-endo sugar; you can see in
the structures that the base sits over the sugar. The lowest anti conformer is C3′-endo, at 2.26 kcal/mol in thymidine
and 2.34 in the analogue. Just above it is the C2′-endo anti conformer, the B-DNA-like one, at 2.52 and 2.54. So the
key levels line up almost exactly. What differs is how crowded the diagram is: the analogue has twice as many
conformers in the same 4 kcal/mol window, with many more syn levels below the first anti one.

All structures are aligned on the sugar ring, so going from bottom to top you can see the base rotate from syn to anti.

## 8. Syn vs anti energetics (0:50)

The lowest anti conformer is 2.26 kcal/mol above the minimum in thymidine and 2.34 in the analogue. In free energy the
gap is about 0.3 kcal/mol larger in the analogue. In IUdR the paper found only 0.09 kcal/mol, so neither of ours
behaves like IUdR.

Within 4 kcal/mol the anti-to-syn ratio falls from 1.6 to 1.1, so the analogue shifts the balance towards syn.

## 9. Exocyclic torsions (0:50)

The paper argues that β trans, the orientation of the 5′-hydroxyl, is required for phosphorylation by thymidine
kinase. In thymidine 39 % of conformers have β trans; in the analogue only 13 %. On the paper's argument, that makes
the first phosphorylation step less favourable.

γ near 50° still dominates, so that feature is kept. The anti χ values are spread much more widely in the analogue.

## 10. Sugar pucker (0:50)

On the pseudorotation wheel, the angle is the phase P and the radius is the puckering amplitude. North is at the top,
south at the bottom.

Both molecules sit mainly in C3′-endo and C2′-endo. The analogue reaches further around the cycle, and its four lowest
conformers are all south-type. The paper links a south sugar and higher puckering to easier phosphorylation and more
flexibility, so on that argument the sugar is, if anything, more favourable.

## 11. Glycosidic nitrogen becomes pyramidal (1:00)

This is the most important structural result, and it comes back in Parts 2 and 3.

In thymidine N1 is planar, and the glycosidic bond lies within about one degree of the base plane. In the analogue
the N1–C1′ bond tilts 8 to 13 degrees out of the plane. That fits the chemistry: C6 is now sp³, so N1–C6 lengthens by
0.07 Å and N1–C2 shortens. The N1–C1′ bond length itself does not change.

## 12. Intramolecular H-bonds (0:50)

The syn global minimum is held by the same O2···H5′ hydrogen bond in both molecules.

The paper says the most stable anti form is stabilised by a weak H6···O5′ contact. In the analogue that contact
lengthens from 2.37 to 2.66 Å, and in the third anti conformer it is gone. Losing it fits the larger syn–anti gap.

## 13. Oxygen acceptor sites and anti criteria (1:00)

On the left: in the lowest anti conformer, the distances from O5′ to the other oxygens grow by 0.14 to 0.34 Å. The
IUdR–thymidine difference in the paper was only about 0.05 Å, so the analogue's acceptor sites move four to seven times
more.

On the right: the paper lists four ranges for a "high-stability" anti conformer. Both systems have exactly three
conformers meeting all four, all C2′-endo with β trans, and the lowest is at the same energy in both, about 2.5
kcal/mol. But that is three of six anti conformers in thymidine and three of fourteen in the analogue. The analogue
can reach the ideal form at no extra cost, but its anti ensemble is more spread out.

## 14. Lowest anti conformers (0:45)

The two lowest anti conformers match between the systems within a few degrees; the third differs.

As a check, our thymidine conformer 007 reproduces the paper's thymidine conformer II to about 2°.

The analogue conformer 015 is worth remembering. It is the lowest C2′-endo anti conformer, which is the B-DNA-like
shape, and it is the one I used to build the duplex in Part 3.

## 15. Part 1: what the nucleoside calculations show (0:45)

The global minimum is unchanged. The analogue has relatively more syn conformers, a weaker H6···O5′ contact, more
widely spaced acceptor oxygens and much less β trans. The sugar is, if anything, more favourable. The key structural
signature is the pyramidal N1. In numbers: X reaches thymidine's C2′-endo anti form at the same energy, but it is
three of fourteen anti conformers instead of three of six.

## 16. Section: Part 2 — X·A base pair (0:05)

## 17. Base-pair models and protocol (1:00)

Next I paired X with adenine in the Watson–Crick geometry, following Brovarets′, Yurenko and Hovorun.

I used two models. The capped model is the paper's: the sugars are replaced by hydrogens at N9 and N1, and the pair is
optimised at both B3LYP-D3BJ and MP2/6-31G(d,p). Interaction energies are counterpoise-corrected MP2 single points with
a large basis, at both geometries.

The uncapped model keeps the full nucleosides, thymidine or X paired with deoxyadenosine. MP2 is not feasible at that
size, so it is DFT only, with the interaction energy at B3LYP-D3BJ in the same large basis.

These give the interaction energy and its Hartree–Fock/correlation split, the NBO strength of each hydrogen bond, and
the glycosidic angles and distance, which I test against the paper's Watson–Crick and isomorphism criteria. Running
two models checks that the answer doesn't depend on the capping.

All structures are true minima. I haven't yet run the paper's QTAIM, vibrational or energy-decomposition analyses.

## 18. Interaction energies (1:15)

This is the main energetic result. The bars split each interaction energy into a Hartree–Fock part, solid, and an MP2
correlation part, hatched.

The analogue pair is about 1 kcal/mol less bound than A·T: 1.03 at the DFT geometry, 0.95 at the MP2 geometry, and
1.04 in the uncapped DFT model. That is about 6 to 7 percent, and it is the same whichever geometry, method or model
we use. So it is a property of the modified base, not of the capping.

Almost all of the loss is in the Hartree–Fock term. The correlation contribution is practically identical. So the
weakening is in the electrostatic and charge-transfer part of the binding, the hydrogen bonds, not in dispersion.

## 19. Hydrogen bonds (1:15)

Looking at the three hydrogen bonds individually:

The two canonical ones, N3–H···N1 and N6–H···O4, both get slightly longer in the analogue pair, by 0.01 to 0.03 Å.
They lose 1.5 to 2 kcal/mol of NBO donor–acceptor interaction. That matches the weaker binding.

The third contact is the weak C2–H···O2 in the minor groove. It goes the other way: it is shorter by about 0.09 Å and
stronger by NBO. The paper calls these CH···O contacts the "third support point" that keeps Watson–Crick geometry and
helps enzymatic incorporation. So the analogue keeps it and even reinforces it.

The changes are graded across the pair, longer at the major-groove side and shorter at the minor-groove side. That
fits a small in-plane rotation of X towards the minor groove. That is my interpretation; I haven't measured the
rotation directly.

## 20. Glycosidic geometry (1:15)

The paper uses three glycosidic parameters to decide whether a pair is isomorphic with A·T: the angles α₁ and α₂
between each glycosidic bond and the line joining the two nitrogens, and the distance between the glycosidic atoms.
Pairs inside its windows would "excellently accommodate within the DNA double helix".

The adenine side and the overall span are inside the window in every model. α₂, on the modified base, is outside: by
about 2° in the capped model, and by only 0.36° with the real sugar attached. So the full nucleoside pair is only
marginally non-isomorphic. The windows were calibrated for capped pairs, so applying them to the uncapped pair is an
analogy.

The reason is the pyramidal N1 again: in the uncapped pair the N1–C1′ bond is 13.5° out of plane, the same as in the
isolated nucleoside. The modification also makes the pair slightly non-planar at every level.

## 21. Part 2: what the base-pair calculations show (0:45)

The analogue keeps the full Watson–Crick pattern with adenine. It binds about 1 kcal/mol more weakly, and capped MP2
and uncapped DFT agree on that to 0.01 kcal/mol. It keeps the minor-groove third contact. Its only real structural
mismatch is the direction of the glycosidic bond, which comes from the pyramidal N1.

What we can't see in an isolated pair is the stacking with neighbours and the constraint of the backbone. That's
Part 3.

## 22. Section: Part 3 — Tetranucleotide duplex (0:05)

## 23. Why a duplex: the Zubatiuk et al. approach (1:15)

Zubatiuk and co-workers, in PCCP 2013, ran full DFT optimisations on short DNA duplexes, three base pairs long. They
compared vacuum with implicit water, with and without sodium counterions. Their conclusion, in their title, is that
B-DNA characteristics are preserved even in these mini-helices. That makes it a good reference for asking whether our
analogue disrupts the helix.

Our system is a four-base-pair duplex, ACGT paired with CGAT, with methyl caps on all four chain ends as in the paper.
X replaces the thymidine at position 2 of the first strand. That puts it in a central pair, stacked on both sides,
which the paper says is the only reliable part of such a short duplex. The other thymidine is at a terminal pair, so
we leave it alone.

As in the paper, there are four models: the bare anion and the sodium-neutralised duplex, each in vacuum and in PCM
water. I use B3LYP-D3BJ/6-31G(d,p) instead of the paper's M06-2X, to stay consistent with Parts 1 and 2. That's eight
jobs of about 270 atoms and 3000 basis functions each. They are running on the DTU cluster now, so I don't have
optimised structures yet.

## 24. Building the analogue duplex (1:15)

Building the analogue duplex was not trivial.

I took analogue conformer 015 from Part 1, the C2′-endo anti one, and superimposed it onto thymidine 2 using C1′, N1
and the Watson–Crick face, with an RMSD of 0.04 Å. Then I swapped the base and kept the duplex's own sugar and
backbone.

The problem: the cyclobutene ring and its CH₂OH sit on the 5′ face of the base and run straight into the neighbouring
adenine. One oxygen ends up 1.4 Å from a carbon, which is a bond length. Rotating the base through a full χ scan doesn't
fix it, and shifting the end pair breaks the backbone. Chemically this makes sense, because this is the region where
the cyclobutane of a thymine-dimer lesion sits, and those lesions are known to distort DNA.

So I ran a restrained relaxation. Bonds, angles, base rings and all Watson–Crick hydrogen bonds were held, and the
stack was allowed to open by unstacking, not by unpairing. Bond lengths moved by at most 0.005 Å. This only gives a
clash-free starting point; it is not an energy model.

## 25. Starting geometries: where to look (1:00)

These are the starting structures only, not DFT results, but they show where to look.

The control starts as ideal B-DNA. The analogue starts with its central step compressed, a rise of 2.6 Å instead of
3.4, and the analogue pair buckled by 19°. The Watson–Crick hydrogen bonds are intact.

The DFT optimisation will decide whether this relaxes back to a regular B-form step or stays as a local kink.

## 26. Analysis pipeline (0:50)

The analysis is ready for when the jobs finish. It reproduces each of the paper's tables: the A/B-form markers and the
roll–slide chart, the C1′–C1′ distance and λ angles, backbone torsions and sugar puckers, the base-pair and step
parameters, hydrogen-bond distances, and binding energies.

3DNA isn't installed, so I re-implemented its algorithms. As a check, on the ideal starting structure they reproduce
the paper's ideal B-DNA values, for example a rise of 3.35 against 3.36 Å and a twist of 35.6 against 35.9°. The inputs
for the binding-energy calculations are also scripted.

## 27. What the duplex calculations will provide (1:15)

Here is what each duplex output will let you infer.

The helical parameters, slide, roll, inclination and the sugar puckers, show whether X keeps the B-form that Zubatiuk
found in natural mini-helices.

Comparing the step next to X with the other steps shows whether any distortion is local.

The hydrogen-bond distances, the glycosidic angle and the pyramidal N1 in the helix show whether the base-pair picture
from Part 2 holds with neighbours and a backbone.

The binding energy per base pair gives the cost of X in the helix. Subtracting the 1 kcal/mol pair-level loss leaves
the cost of stacking and backbone strain.

And the four models separate the effects of counterions and solvent.

Next steps are to finish the eight optimisations, run the structure analysis, and then run the binding-energy jobs. If
the analogue duplex frays early, I'll pre-optimise with GFN2-xTB, and I should also try other orientations of the
CH₂OH group.

## 28. Section: The papers' criteria applied to X (0:05)

## 29. Nucleoside: Alcolea Palafox criteria (1:30)

Rather than draw my own conclusions, I've gathered the points the reference papers make, and put X's numbers next to
thymidine's. The right-hand column is what each paper's argument says when applied to X.

From Alcolea Palafox: β trans, the orientation of the 5′-hydroxyl, is required for phosphorylation by thymidine kinase.
39 % of thymidine's conformers have it, 13 % of X's. So fewer of X's conformers are ready for the first
phosphorylation.

A south-type sugar is thought to help phosphorylation, and higher puckering means a more flexible sugar. All four of
X's lowest conformers are south, and its puckering range is wider. On that point X is at least as favourable.

The paper's most stable anti form is held by a weak H6···O5′ contact. In X that contact lengthens from 2.37 to 2.66 Å
and is lost in the third anti conformer, which fits the larger syn–anti free-energy gap.

The paper's four ranges for a high-stability anti conformer: X meets them at the same energy as thymidine, but in
three of fourteen anti conformers rather than three of six.

IUdR has anti and syn almost isoenergetic. X moves the other way, towards syn.

And the paper finds IUdR and thymidine's acceptor oxygens within about 0.05 Å of each other. In X they move 0.14 to
0.34 Å, four to seven times more.

## 30. Base pair and duplex: Brovarets′ and Zubatiuk criteria (1:15)

From Brovarets′ and co-workers: the weak CH···O contact is the "third support point" that keeps Watson–Crick geometry
and helps enzymatic incorporation. X keeps it, and it is shorter and stronger.

Pairs inside their glycosidic windows "would excellently accommodate within the DNA double helix". X's α₂ is outside,
but with the sugar attached only by 0.36°.

The interaction energy is inside the paper's range for pairs with a CH···O contact, about 1 kcal/mol weaker, all in
the Hartree–Fock term. Both canonical hydrogen bonds are kept, slightly weaker.

From Zubatiuk: B-DNA characteristics are preserved in natural mini-helices. For X that is still open. The cyclobutene
clashes with the 5′ neighbour in ideal B-DNA, and the DFT duplex will decide whether B-form is kept.

## 31. Limitations (0:45)

Briefly: all geometries are at one DFT level with a modest basis, and the biological links are the papers' arguments.
The nucleoside and pair calculations are gas phase. For the pair I've only done Watson–Crick pairing and haven't yet
confirmed the C2–H···O2 contact as a true hydrogen bond with QTAIM. The duplex is short, the two systems start from
different structures, and I've used one CH₂OH orientation and a different functional from the paper.

## 32. Questions

Thank you. I'm happy to take questions.

---

### Likely questions

- **Why is syn the global minimum when DNA uses anti?** In the gas phase the syn form is held by a strong
  intramolecular O2···H5′ hydrogen bond. In solution, in the enzyme or in the duplex, that bond competes with solvent,
  protein or backbone.
- **Why not MP2 for everything?** MP2 optimisations and frequencies are too expensive for 38 nucleoside conformers
  and for the full nucleoside pairs. The capped pair gives an MP2 check, and its analogue − control ΔE_int (1.03) agrees
  with uncapped DFT (1.04).
- **Is a 1 kcal/mol difference meaningful?** It is small, but it is the same at two geometries, two methods and two
  models, so method errors largely cancel in the difference. The HF/correlation split and the NBO trends point the
  same way.
- **Why B3LYP-D3 for the duplex instead of M06-2X?** For consistency with every other calculation in the project.
  D3(BJ) covers the dispersion that plain B3LYP misses, which is needed for stacking.
- **Doesn't the restrained relaxation bias the duplex result?** It only removes the clash. Both duplexes are then
  fully optimised at the same DFT level. Because they start from different structures they could end in different
  local minima, so I'll compare the central step with that in mind.
- **Why only one modification?** The other thymidine is in a terminal pair at a frayed end, next to a methyl cap. The
  paper notes that only the central part of such a short duplex is reliable, and a single change keeps the comparison
  clean.
- **What are the "other" conformers in Part 1?** Seven analogue structures with χ around −89° or +96° to +112°,
  outside the paper's ranges. All lie above 3 kcal/mol.
