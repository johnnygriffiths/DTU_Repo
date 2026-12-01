# Rebuild hydrogens on the ACGT/CGAT duplex with psfgen (CHARMM36 nucleic acid topology).
# Run from the VMD Tk Console (Extensions > Tk Console):
#   cd <path to this control folder>
#   source build_duplex.tcl
#
# Output: duplex_H.psf / duplex_H.pdb / duplex_H.xyz

package require psfgen

# 1. Strip ALL existing hydrogens (the Open Babel ones on the thymines are wrong)
set m [mol new {model (1).pdb} waitfor all]
[atomselect $m "noh and chain A"] writepdb strandA_noh.pdb
[atomselect $m "noh and chain B"] writepdb strandB_noh.pdb
mol delete $m

# 2. Topology + PDB -> CHARMM name aliases
resetpsf
set rtf [file join $env(CHARMMTOPDIR) top_all36_na.rtf]
topology $rtf

# Find which deoxy patches this rtf defines (older: DEO1/DEO2; newer C36: DEOX + DEO5)
set fh [open $rtf]; set rtftxt [read $fh]; close $fh
set deopatches {}
foreach line [split $rtftxt \n] {
    if {[regexp -nocase {^\s*PRES\s+(DEO\S*)} $line -> p]} { lappend deopatches [string toupper $p] }
}
puts "Deoxy patches found in $rtf: $deopatches"

# kind = pyr (C,T) or pur (A,G); resid 1 is the 5' residue (5TER)
proc deoxy {seg resid kind} {
    global deopatches
    if {"DEO1" in $deopatches && "DEO2" in $deopatches} {
        set p [expr {$kind eq "pyr" ? "DEO1" : "DEO2"}]
    } elseif {$resid == 1 && "DEO5" in $deopatches} {
        set p DEO5
    } elseif {"DEOX" in $deopatches} {
        set p DEOX
    } else {
        error "No usable deoxy patch in topology (found: $deopatches)"
    }
    puts "patch $p $seg:$resid"
    patch $p $seg:$resid
}

pdbalias residue A ADE
pdbalias residue T THY
pdbalias residue C CYT
pdbalias residue G GUA
foreach res {ADE THY CYT GUA} {
    foreach {old new} {C1* C1' C2* C2' C3* C3' C4* C4' C5* C5' O3* O3' O4* O4' O5* O5' OP1 O1P OP2 O2P} {
        pdbalias atom $res $old $new
    }
}
pdbalias atom THY C7 C5M

# 3. Build strands (5TER = 5'-OH, drops the 5' terminal phosphate; 3TER = 3'-OH)
segment DNA1 { first 5TER; last 3TER; pdb strandA_noh.pdb }
segment DNA2 { first 5TER; last 3TER; pdb strandB_noh.pdb }

# 4. Convert ribose -> deoxyribose
# Strand A: A1 T2 C3 G4    Strand B: C1 G2 A3 T4
deoxy DNA1 1 pur
deoxy DNA1 2 pyr
deoxy DNA1 3 pyr
deoxy DNA1 4 pur
deoxy DNA2 1 pyr
deoxy DNA2 2 pur
deoxy DNA2 3 pur
deoxy DNA2 4 pyr
regenerate angles dihedrals

# 5. Heavy-atom coordinates from the PDB, hydrogens placed from internal coordinates
coordpdb strandA_noh.pdb DNA1
coordpdb strandB_noh.pdb DNA2
guesscoord

writepsf duplex_H.psf
writepdb duplex_H.pdb

# 6. Report total charge and write an xyz for Gaussian
set m [mol new duplex_H.psf]
mol addfile duplex_H.pdb waitfor all molid $m
set all [atomselect $m all]
set q 0.0
foreach c [$all get charge] { set q [expr {$q + $c}] }
puts "Atoms: [$all num]   Total charge: [format %.2f $q]"
$all writexyz duplex_H.xyz
