%oldchk=Pyrimidinedione_trans_sat_gs.chk
%chk=Pyrimidinedione_trans_sat_es.chk
%mem=32000MB
%nprocs=8
#p TD(root=1)/cc-pVDZ SCF(Conver=12) Freq geom=Check

Pyrimidinedione trans cyclobutane Freq ES (TD-DFT) no frozen-core approx. in Angstrom

0 1

