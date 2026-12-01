TETRANUCLEOTIDE DUPLEX ANALYSIS (Zubatiuk et al. 2013 protocol)
================================================================
Reference: Zubatiuk et al., PCCP 2013, 15, 18155-18166.
Systems:   ../control (thymidine) and ../cyclobutene_deoxy (analogue at strand I
           residue 2), Models 1-4 each. Requires python3 + numpy (matplotlib for
           the chart).

Duplex numbering: strand I 5'-A1 T2 C3 G4-3', strand II 5'-C1 G2 A3 T4-3'.
Base pair k = strand I residue k : strand II residue 5-k.
bp1, bp4 terminal; bp2 (T2:A3 / X2:A3) and bp3 (C3:G2) central; step 2
(bp2/bp3) is the only interior step. The paper's trimers had one central pair;
here bp2 is the one to compare (it carries the modification).

WORKFLOW
--------
1. When the duplex jobs finish, copy the logs into the model folders:
     ../control/modelN/acgt_duplex_modelN.log
     ../cyclobutene_deoxy/modelN/analogue_duplex_modelN.log
   (any name starting with that prefix and ending .log is picked up)

2. Structure:   python3 1_structure_analysis.py
   -> results/structure_report.md, *.csv, roll_slide.png, pdb/
   Uses the final geometry of the last link. Each report starts with the job
   status (normal terminations, stationary point, imaginary frequencies).
   Without logs it falls back to the start geometry and says so;
   results_start/ is that run (= starting structures, useful as baseline).

3. Binding (optional, extra Gaussian jobs):
     python3 2_setup_binding.py
   writes 6 inputs per system/model into <system>/modelN/binding/
   (strand I and II: SP in duplex basis with ghost atoms, SP own basis,
   relaxed opt+freq). Run them, copy the .log files back next to the inputs,
   then:
     python3 3_binding_energy.py
   -> results/binding_energies.md / .csv

WHAT IS COMPUTED (paper table -> output)
----------------------------------------
Table 1 + Chart 1  Slide, Roll, Twist, Inclination, X-displacement: average of
                   the 3 steps and central step 2; roll-slide chart with the
                   Calladine-Drew A/B line (-10 deg,-1 A)-(+20 deg,-0.2 A)
Table 2            C1'-C1' distance, lambda_Y = N1(Y)-C1'(Y)..C1'(R),
                   lambda_R = N9(R)-C1'(R)..C1'(Y), every base pair
Table 3 + ESI      alpha..zeta, chi of the central nucleotides with
                   Klyne-Prelog classes; sugar pseudorotation P, nu_max, pucker
                   (Altona-Sundaralingam) and BI/BII (from zeta, paper's
                   footnote) for all nucleotides
Table 4            Shear, Stretch, Stagger, Buckle, Propeller, Opening per bp;
                   Shift, Rise, Tilt, Y-disp, Tip (+ h-Rise, h-Twist) averaged
                   and central step
Table 5            Watson-Crick H-bond heavy-atom distances, every bp
Table 6 + text     C=O / C-NH2 bond lengths and the largest endocyclic torsion
                   (ring planarity) for the central bp2 and bp3 bases
Tables 7/8         dE_int (counterpoise), BSSE, dE_r(I), dE_r(II), dE_bind,
                   dH_0K, per base pair (formulas in 3_binding_energy.py)
Extra              analogue - control differences for bp2 / step 2 / residue 2

METHOD NOTES
------------
- 3DNA is not installed, so its standard base frames (Olson et al. 2001) and
  the base-pair / step / helical-parameter algorithms (Lu & Olson 2003) are
  re-implemented in duplex_tools.py. Checks:
    * synthetic frames with known twist/rise/roll/tilt/helical parameters are
      recovered exactly;
    * the control starting structure is a 3DNA fibre B-DNA model and gives the
      paper's "ideal B-DNA (3DNA)" values: Propeller -15.1, Opening -1.9,
      Stretch -0.10, Stagger 0.09, Rise 3.35, Twist 35.6, Roll 1.7,
      Slide 0.45, Inclination 2.8, Tip 0.0, X-disp 0.48, C1'-C1' 10.69,
      lambda 54.2/54.2 (paper: -15.1, -1.9, -0.10, 0.09, 3.36, 35.9, 1.7,
      0.45, 2.8, 0.0, 0.49-0.52, 10.7, 54.2/54.2).
  For a direct cross-check, results*/pdb/*.pdb are written with 3DNA names:
      find_pair control_model4.pdb stdout | analyze stdin
- The analogue's base frame uses the thymine template on its ring atoms
  (N1 C2 N3 C4 C5 C6), as 3DNA would for a modified T. Its C5 and C6 are sp3,
  so the fit RMS is larger (reported) and its "largest endocyclic torsion" is
  intrinsic to the molecule, not a planarity distortion.
- Capped ends: alpha (5' end) and zeta (3' end) do not exist; beta and epsilon
  use the methyl carbon in place of P.
- Strand split for the energies: each Na+ goes with the strand whose phosphate
  it bridges (strands neutral); without Na+ each strand is -3.
- dE_r uses the strand single point in its OWN basis (see 3_binding_energy.py
  docstring for why); both single points are in the CSV.
- PCM strands (Models 3, 4): the paper used the duplex-sized cavity for the
  strand single points. The inputs here put the other strand in as Bq ghost
  atoms; check in the strand _dupbasis logs whether Gaussian placed PCM
  spheres on the ghost atoms (compare the number of spheres/tesserae with the
  duplex log). If not, those single points use the strand's own cavity -
  state which was used when reporting.
- The paper's Fig. 4 conformation wheels are not reproduced; the torsion
  classes in the report carry the same information.

FILES
-----
duplex_tools.py          shared library (readers, labels, 3DNA, torsions, ...)
1_structure_analysis.py  structural tables, CSVs, roll-slide chart, PDBs
2_setup_binding.py       writes the strand Gaussian inputs
3_binding_energy.py      collects energies -> binding table
results_start/           analysis of the STARTING geometries (baseline/test)
