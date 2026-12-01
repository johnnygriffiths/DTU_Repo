#!/usr/env python
import math
import sys
#import numpy as np
#from pylab import *
import os
#
# This extracts the AO Dyson for plotting. 
#

def read_file( fd ):
    nstate = 0
    state = {}
    energy = {}
    left_norm = {}
    right_norm = {}
    left_dyson = {}
    right_dyson = {}
    lineit = iter(fd)
    debug = (True)
    for line in lineit:
#Getting basis set
        if 'Basis set in general basis input format' in line:
            curline = next(lineit)
            curline = next(lineit)
            curline = next(lineit)
            curline = next(lineit)
            natoms = 1 
            file = open("basis", "w")
            file.write("%i    0" %natoms)
            file.write("\n")
            while (not "end" in curline):
                if '****' in curline:
                    curline = next(lineit)
                    if (not 'end' in curline):
                        natoms += 1
                        curline = next(lineit)
                        file.write("\n")
                        file.write("%i    0" %natoms)
                        file.write("\n")
                else:
                    file.write(curline)
                    curline = next(lineit)
            file.close()
#Find transition between GS and EOM-IP state
        #if 'EOM-EA-CCSD state' in line:
        #if 'Reference -- EOM-IP-CCSD state' in line:
        if 'Reference -- CVS-EOM-IP-CCSD state' in line:
            nstate +=1
            state[nstate-1] = (line.split()[4])
            print('1:',(line.split()[1]),' 2:', (line.split()[2]))
            if (debug): print('sonia state[nstate-1]', state[nstate-1])
            #print('sonia state[nstate-1]', state[nstate-1])
            #curline = next(lineit)
            #curline = next(lineit)
#Excitation energy
            while (not 'Energy difference' in curline):
                curline = next(lineit)
            energy[nstate-1] = float(curline.split()[3])
            if (debug): print('energy[nstate-1]', energy[nstate-1])
#Norm of left DO
            while (not 'Left Dyson orbital norm' in curline):
                curline = next(lineit)
            left_norm[nstate-1] = float(curline.split()[5])
            if (debug): print(left_norm[nstate-1])
#Left DO (decomposition over AO)
            #if (left_norm[nstate-1] != 0):
            if (True):
                while (not "Decomposition over AOs for the left" in curline):
                    curline = next(lineit)
                #sonia: removed line skip below
                #curline = next(lineit)
                if (debug): print("getting left Dyson")
                left_dyson[nstate-1] = {}
                i = 0
                curline = next(lineit)
                while (not "*****" in curline):
                    left_dyson[nstate-1][i] = float(curline.split()[0])
                    if (debug): print('i,nstate-1',i,' ', nstate-1,' ',left_dyson[nstate-1][i])
                    i += 1
                    curline = next(lineit)
                if (debug): print(curline)
#Norm of right DO
            while (not'Right Dyson orbital norm' in curline):
                curline = next(lineit)
            if (debug): print("getting right Dyson")
            right_norm[nstate-1] = float(curline.split()[5])
            if (debug): print(right_norm[nstate-1])
#Right DO (decomposition over AO)
            #if (right_norm[nstate-1] != 0):
            if (True):
                while (not 'Decomposition over AOs for the right' in curline):
                    curline = next(lineit)
                right_dyson[nstate-1] = {}
                i = 0
                curline = next(lineit)
                while (not "*****" in curline):
                    right_dyson[nstate-1][i] = float(curline.split()[0])
                    i += 1
                    curline = next(lineit)
                if (debug): print(curline)

#Getting geometry for MOLDEN file
        if 'MOLDEN-FORMATTED INPUT FILE FOLLOWS' in line:
            curline = next(lineit)
            file = open("geo", "w")
            while (curline != "\n"):
                file.write(curline)
                curline = next(lineit)
            file.close()

            fgeo = open("geo", "r")
            geo = fgeo.read()
            fbasis = open("basis", "r")
            basis = fbasis.read()
            file2 = open(sys.argv[1]+"_left_dyson.mo", "w") 
            file2.write(geo)
            file2.write("[GTO]")
            file2.write("\n")
            file2.write(basis)
            file2.write("\n")
            file2.write("[MO]\n")
        #Writing right DO as molden file
            file4 = open(sys.argv[1]+"_right_dyson.mo", "w") 
            file4.write(geo)
            file4.write("[GTO]")
            file4.write("\n")
            file4.write(basis)
            file4.write("\n")
            file4.write("[MO]\n")
            for j in range(len(state)):
                nstate = j+1
        #Writing left DO as molden file
                file2.write("Sym=X\n")
                file2.write("Ene=")
                file2.write(str(left_norm[j]))
                file2.write("\n")
                file2.write("Spin=Alpha\n")
                file2.write("Occup=1\n")
                file4.write("Sym=X\n")
                file4.write("Ene=")
                file4.write(str(right_norm[j]))
                file4.write("\n")
                file4.write("Spin=Alpha\n")
                file4.write("Occup=1\n")
                for k in range(len(left_dyson[j])):
                    file2.write(str(k+1))
                    file2.write("    ")
                    file2.write(str(left_dyson[j][k]))
                    file2.write("\n")
                #for k in range(len(right_dyson[j])):
                    file4.write(str(k+1))
                    file4.write("    ")
                    file4.write(str(right_dyson[j][k]))
                    file4.write("\n")
                    k = 0
            file2.write("[5D]")
            file2.close()
            file4.write("[5D]")
            file4.close()

    """
    file1 = open("xps.txt", "w")
    file3 = open("xps.lyp", "w")
    for j in range(len(state)):
        file1.write("{0:.4f}".format((energy[j])))
        file3.write("{0:.2f}".format((energy[j])))
        file1.write("    ")
        file3.write(" & ")
#        file1.write("{0:.8f}".format(math.sqrt(left_norm[j]*right_norm[j])))
#        file3.write("{0:.5f}".format(math.sqrt(left_norm[j]*right_norm[j])))
        file1.write("{0:.8f}".format((left_norm[j]*right_norm[j])))
        file3.write("{0:.3f}".format((left_norm[j]*right_norm[j])))
        file1.write("\n")
        file3.write(" \\\\ \n")
        nstate = j+1
    file1.close()
    file3.close()
    """
    os.remove('geo')
    os.remove('basis')

if __name__ == '__main__':
    with open(sys.argv[1],'r') as fd:
        read_file(fd)
