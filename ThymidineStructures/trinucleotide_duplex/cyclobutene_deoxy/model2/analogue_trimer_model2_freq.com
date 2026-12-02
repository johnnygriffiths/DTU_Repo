%nprocshared=16
%mem=64GB
%OldChk=analogue_trimer_model2.chk
%chk=analogue_trimer_model2_freq.chk
#p B3LYP/6-31G(d,p) EmpiricalDispersion=GD3BJ Freq Geom=AllCheck Guess=Read

