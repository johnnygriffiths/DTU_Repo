#! /usr/bin/python3

#import modules 
import sys
import os


#open files
def get_IP_states():
    ev_au = 0.0367498 
    infile=open(sys.argv[1], 'r')
    outfile=open(sys.argv[1]+'_IP.txt', 'w')

    outfile.write("Irrep \t& IE(eV) \t& -IE(au)\t& \n")

    for line in infile:  
        if "EOMIP transition" in line:
            state=line.split()[2]
            line=next(infile)
            IP=float(line.split()[8])
            IP_au="%.4f"%(float(line.split()[8])*ev_au*(-1.0))
            outfile.write(state+ " \t& " +str( IP)+" \t& "+str(IP_au)+"\t& \n")
    infile.close()
    outfile.close()


def unnorm():
    outfile = open(sys.argv[1]+'_dyson_norm','w')
    outfile.write("Left norm \t& Right norm \t& R$_F$ \\\\"+" \n")
    infile=open(sys.argv[1],'r')
    for line in infile:
        if "All molecular orbitals:" in line:
           line=next(infile)
           nmo=int(line.split()[-1])
           break
    for line in infile:
        if 'Reference -- CVS-EOM-IP-CCSD state' in line:
            sym = line.split()[4]
            filename=(str(sym[0]))
            coeff_L = None
            unnorm_L=list()
            coeff_R = None
            unnorm_R=list()
        if 'Left Dyson orbital norm' in line:
            norm=line.split()[5]
            outfile.write(str(norm)+"\t& ")
        if 'Left alpha Dyson orbital in the MO basis' in line:
            for i in range(0,nmo):
                coeff_L=next(infile)[3:]
                coeff_L=float(coeff_L)
                norm=float(norm)
                unnorm_L.append((coeff_L)*(norm**1.0))
        if 'Right Dyson orbital norm' in line:
            norm=line.split()[5]
            outfile.write(str(norm)+"\t& ")
        if 'Right alpha Dyson orbital in the MO basis' in line:
            for i in range(0,nmo):
                coeff_R=next(infile)[3:]
                coeff_R=float(coeff_R)
                norm=float(norm)
                unnorm_R.append((coeff_R)*(norm**1.0))
            dyson_norm = 0.0
            for i in range(0,nmo):
                dyson_norm += unnorm_L[i]*unnorm_R[i]
            dyson_norm1 = "%.4f" % dyson_norm
            outfile.write(str(dyson_norm1)+"  \\\\  "+"\n")
          
           
    infile.close()
    outfile.close()

def paste():
    energy = open(sys.argv[1]+'_IP.txt', 'r')
    dyson  = open(sys.argv[1]+'_dyson_norm','r')
    merged = open(sys.argv[1]+'_table','w')
    line_1 = energy.readline()
    line_2 = dyson.readline()
    while line_1 != '' or line_2 !='':
        merged.write(line_1[:-1])
        merged.write(line_2)
        line_1 = energy.readline()
        line_2 = dyson.readline()
    merged.close()
    os.remove(sys.argv[1]+'_IP.txt')
    os.remove(sys.argv[1]+'_dyson_norm')





if __name__ == '__main__':
    get_IP_states()
    unnorm()
    paste()
