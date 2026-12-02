%nprocshared=16
%mem=64GB
%OldChk=analogue_duplex_model1.chk
%chk=analogue_duplex_model1_freq.chk
#p B3LYP/6-31G(d,p) EmpiricalDispersion=GD3BJ Freq Geom=AllCheck Guess=Read


