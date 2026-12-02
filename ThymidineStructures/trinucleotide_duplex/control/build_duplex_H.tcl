# Add hydrogens to a DNA duplex PDB (e.g. a 3DNA / web-DSSR B-DNA fibre model)
# with psfgen and the CHARMM36 nucleic-acid topology. General version of
# ../../tetranucleotide_duplex/control/build_duplex.tcl: chains, residues and the
# deoxy patches are read from the PDB, so it works for any length / sequence.
#
# Run from the VMD Tk Console (Extensions > Tk Console):
#   cd <path to the folder with the PDB>
#   set inpdb atc_bdna.pdb          ;# <- your input file name
#   source build_duplex_H.tcl
#
# Output: duplex_H.psf / duplex_H.pdb / duplex_H.xyz  (5'-OH and 3'-OH ends;
# methyl caps are added afterwards outside VMD)

package require psfgen
if {![info exists inpdb]} { error "set inpdb <file.pdb> before sourcing this script" }

# 1. Strip ALL hydrogens and split the strands (one PDB per chain)
set m [mol new $inpdb waitfor all]
set chains [lsort -unique [[atomselect $m "nucleic"] get chain]]
if {[llength $chains] != 2} { error "expected 2 nucleic-acid chains, found: $chains" }
set segs {}
set k 0
foreach ch $chains {
    incr k
    set seg DNA$k
    [atomselect $m "nucleic and noh and chain $ch"] writepdb strand${ch}_noh.pdb
    set sel [atomselect $m "nucleic and chain $ch and name \"C1'\" \"C1*\""]
    lappend segs [list $seg $ch [$sel get resid] [$sel get resname]]
}
mol delete $m

# 2. Topology + name aliases (old: A/T/C/G, C1*, O1P ; new: DA/DT/DC/DG, C1', OP1, C7)
resetpsf
set rtf [file join $env(CHARMMTOPDIR) top_all36_na.rtf]
topology $rtf
set fh [open $rtf]; set rtftxt [read $fh]; close $fh
set deopatches {}
foreach line [split $rtftxt \n] {
    if {[regexp -nocase {^\s*PRES\s+(DEO\S*)} $line -> p]} { lappend deopatches [string toupper $p] }
}
puts "Deoxy patches found in $rtf: $deopatches"

foreach {alias res} {A ADE T THY C CYT G GUA DA ADE DT THY DC CYT DG GUA} {
    pdbalias residue $alias $res
}
foreach res {ADE THY CYT GUA} {
    foreach {old new} {C1* C1' C2* C2' C3* C3' C4* C4' C5* C5' O3* O3' O4* O4' O5* O5' OP1 O1P OP2 O2P} {
        pdbalias atom $res $old $new
    }
}
pdbalias atom THY C7 C5M

# 3. Build strands: 5TER = 5'-OH (drops a 5'-terminal phosphate), 3TER = 3'-OH
foreach s $segs {
    lassign $s seg ch resids resnames
    segment $seg { first 5TER; last 3TER; pdb strand${ch}_noh.pdb }
}

# 4. Ribose -> deoxyribose. Older rtf: DEO1 (C,T) / DEO2 (A,G); newer C36:
#    DEO5 on the 5'-terminal residue, DEOX on the others.
proc deoxy {seg resid resname is5} {
    global deopatches
    set pyr [expr {[lsearch -exact {T C DT DC THY CYT} $resname] >= 0}]
    if {"DEO1" in $deopatches && "DEO2" in $deopatches} {
        set p [expr {$pyr ? "DEO1" : "DEO2"}]
    } elseif {$is5 && "DEO5" in $deopatches} {
        set p DEO5
    } elseif {"DEOX" in $deopatches} {
        set p DEOX
    } else {
        error "No usable deoxy patch in topology (found: $deopatches)"
    }
    puts "patch $p $seg:$resid ($resname)"
    patch $p $seg:$resid
}
foreach s $segs {
    lassign $s seg ch resids resnames
    set first [lindex [lsort -integer $resids] 0]
    foreach r $resids rn $resnames {
        deoxy $seg $r $rn [expr {$r == $first}]
    }
}
regenerate angles dihedrals

# 5. Heavy-atom coordinates from the PDB; hydrogens placed from internal coordinates
foreach s $segs {
    lassign $s seg ch resids resnames
    coordpdb strand${ch}_noh.pdb $seg
}
guesscoord
writepsf duplex_H.psf
writepdb duplex_H.pdb

# 6. Report and write an xyz
set m [mol new duplex_H.psf]
mol addfile duplex_H.pdb waitfor all molid $m
set all [atomselect $m all]
set q 0.0
foreach c [$all get charge] { set q [expr {$q + $c}] }
foreach s $segs { puts "Strand [lindex $s 0]: chain [lindex $s 1], residues [lindex $s 2] = [lindex $s 3]" }
puts "Atoms: [$all num]   Total charge: [format %.2f $q]"
puts "Missing-coordinate warnings above for P/O1P/O2P of the 5'-terminal residues are expected."
$all writexyz duplex_H.xyz
