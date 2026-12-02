ACGT/CGAT TETRANUCLEOTIDE DUPLEX - DFT MODELS
=============================================
Reference: Zubatiuk et al., PCCP 2013, 15, 18155-18166
"B-DNA characteristics are preserved in double stranded d(A)3.d(T)3 and
d(G)3.d(C)3 mini-helixes: conclusions from DFT/M06-2X study"

SYSTEM
------
Strand 1: 5'-A T C G-3'    Strand 2: 5'-C G A T-3'   (4 bp B-DNA duplex)
Ends: all four chain termini capped with methyl groups (5'-O-CH3, 3'-O-CH3),
      as in the paper (prevents spurious intramolecular H-bonds at the ends).
Phosphates: 6 total (3 per strand), deprotonated (-1 each).

MODELS
------
Model  Folder   Structure            Charge Mult  Atoms  Environment
1      model1/  bare anion           -6     1     264    vacuum
2      model2/  anion + 6 Na+         0     1     270    vacuum
3      model3/  bare anion           -6     1     264    IEFPCM water
4      model4/  anion + 6 Na+         0     1     270    IEFPCM water

Na+ placement (Models 2, 4): one Na+ per phosphate, 2.40 A from both
non-bridging phosphate oxygens, on the side away from P (paper's recipe).
Model 3 = PCM averages the effect of counterions implicitly.
All systems are closed-shell (even electron count) -> singlet.

CALCULATIONS (each .com file, chained with --Link1--)
-----------------------------------------------------
Level of theory: B3LYP/6-31G(d,p) EmpiricalDispersion=GD3BJ
  (paper used M06-2X/6-31G(d,p); B3LYP-D3(BJ) chosen for consistency with
  all previous base-pair calculations in this project. D3(BJ) corrects
  plain B3LYP's missing dispersion, needed for base stacking.)
Step 1: Opt=(Loose,NoTrustUpdate,MaxStep=10)                    - loose pre-opt
Step 2: Opt=(NoTrustUpdate,MaxStep=10) Geom=AllCheck Guess=Read - default-criteria opt
Step 3: Freq Geom=AllCheck Guess=Read                           - confirm minimum (no imaginary freqs)
Method, EmpiricalDispersion=GD3BJ and SCRF are repeated on ALL three route
lines (Geom=AllCheck only carries geometry/wavefunction, not the method).
Int=SG1Grid (paper's step 1) removed - default grid used throughout.
PCM (Models 3, 4): SCRF=(IEFPCM,Solvent=Water,Read)
                   Radii=Pauling, OFac=0.8, RMin=0.5 (paper settings;
                   drop OFac/RMin if your Gaussian version rejects them)

RUN SETTINGS (DTU HPC, LSF, Gaussian 16 A03)
--------------------------------------------
%nprocshared=16, %mem=64GB (local inputs; the first submissions used %mem=16GB);
submitted with -lc 16, 10 GB per core
(160 GB reserved), walltime 50 h.
.chk is written in each model folder -> if the walltime is hit, restart with
Opt=Restart (during opt) or Freq Geom=Check Guess=Read (during freq),
keeping the same method/dispersion/solvent keywords.
Progress check: grep -c "Converged?" *.log

FILES
-----
model (1).pdb              original Open Babel model (thymine H's WRONG - do not use)
build_duplex.tcl           VMD/psfgen script: strips H, rebuilds with CHARMM36 (5'/3'-OH)
duplex_H.pdb/.psf/.xyz     psfgen output, uncapped (5'-OH, 3'-OH), charge -6
duplex_H_OMe.xyz           methyl-capped geometry -> Models 1, 3
duplex_H_OMe_Na.xyz        methyl-capped + 6 Na+  -> Models 2, 4
modelN/acgt_duplex_modelN.com   Gaussian inputs

NOTES
-----
- ~3000 basis functions. %mem=64GB in the inputs (job total, not per core); keep the
  LSF reservation above it. Freq step is the most expensive part.
- Model 1 (bare -6 anion in vacuum) most likely to distort / converge poorly.
