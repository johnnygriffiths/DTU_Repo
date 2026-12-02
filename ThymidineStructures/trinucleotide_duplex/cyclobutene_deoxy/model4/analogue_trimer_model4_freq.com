%nprocshared=16
%mem=64GB
%OldChk=analogue_trimer_model4.chk
%chk=analogue_trimer_model4_freq.chk
#p B3LYP/6-31G(d,p) EmpiricalDispersion=GD3BJ Freq SCRF=(IEFPCM,Solvent=Water,Read) Geom=AllCheck Guess=Read

Radii=Pauling
AddSph
OFac=0.8
RMin=0.5

