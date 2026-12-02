TRINUCLEOTIDE DUPLEX ANALYSIS (Zubatiuk et al. 2013 protocol)
==============================================================
Trimer version of ../../tetranucleotide_duplex/analysis/ (same methods; see that
README for the method notes, checks and caveats). Requires python3 + numpy
(matplotlib for the chart).

Systems: ../control           d(ATC).d(GAT)   prefix atc_duplex_model      201/205 atoms
         ../cyclobutene_deoxy d(AXC).d(GAT)   prefix analogue_trimer_model 209/213 atoms
         (X = cyclobutene-deoxy analogue; anion / 4 Na+)
Numbering: strand I 5'-A1 T2(X2) C3-3', strand II 5'-G1 A2 T3-3';
base pair k = strand I residue k : strand II residue 4-k.
bp1 (A1:T3) and bp3 (C3:G1) terminal; bp2 (T2:A2 / X2:A2) is the single central
pair. Step parameters: average of step 1 (bp1/bp2) and step 2 (bp2/bp3), as in
Zubatiuk et al. for their trimers, plus each step individually.

WHAT DIFFERS FROM THE TETRAMER SCRIPTS
--------------------------------------
duplex_tools.py   NBP = 3, CENTRAL_BPS = (2,), STEPS = (1, 2), 4 Na+, charges -4/0,
                  file prefixes/atom counts above; atom labels read from each
                  system's atom_labels.txt (written by the trimer build scripts)
1_structure_...   "averaged over steps 1-2" + step 1 + step 2 tables (instead of
                  3-step average + central step); roll-slide chart uses the
                  averaged steps (as Chart 1 of the paper)
2_setup_binding   strands -2 (anion) / neutral with 2 Na+ each
3_binding_energy  per base pair = total / 3

WORKFLOW
--------
1. Copy finished logs into the model folders:
     ../control/modelN/atc_duplex_modelN.log            (+ atc_duplex_modelN_freq.log)
     ../cyclobutene_deoxy/modelN/analogue_trimer_modelN.log (+ ..._freq.log)
   (restart logs with the same prefix are picked up; the _freq.log is read for
    the frequency status and for E/ZPE in the binding energies)
2. python3 1_structure_analysis.py
   -> results/structure_report.md, bp_parameters.csv, step_parameters.csv,
      torsions.csv, roll_slide.png, pdb/
   Without logs it falls back to the start geometries; results_start/ is that
   run (baseline: the control reproduces the paper's ideal 3DNA B-DNA values,
   e.g. Propeller -15.1, Opening -1.9, C1'-C1' 10.69 A, lambda 54.2/54.2).
3. Optional binding energies, after the optimisations are final:
     python3 2_setup_binding.py      -> 6 strand inputs per model in <system>/modelN/binding/
     (run them, copy the .log files back next to the inputs)
     python3 3_binding_energy.py     -> results/binding_energies.md / .csv

FILES
-----
duplex_tools.py          shared library (trimer settings)
1_structure_analysis.py  structural tables, CSVs, roll-slide chart, 3DNA-ready PDBs
2_setup_binding.py       strand Gaussian inputs for the binding energies
3_binding_energy.py      collects energies -> binding table
results_start/           analysis of the STARTING geometries (baseline/test)
