%nprocshared=16
%mem=64GB
%OldChk=atc_duplex_model3.chk
%chk=atc_duplex_model3_freq.chk
#p B3LYP/6-31G(d,p) EmpiricalDispersion=GD3BJ Freq SCRF=(IEFPCM,Solvent=Water,Read) Geom=AllCheck Guess=Read

Radii=Pauling
OFac=0.8
RMin=0.5

