import numpy as np
import pandas as pd
pd.set_option('display.max_colwidth', None)
pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', None)
import re

# The dalton and pyscf numbers match to 4 d.p
def ReadDaltonOutput(Path: str) -> tuple[list[str],list[float]]:
    """
    opens dalton output file, parses energy data from output
    stores it as 4d.p in list
    """
    with open(Path, "r") as f:
        Data = f.readlines()
    DaltonEnergies = []
    DaltonData = []
    for line in Data[1:]:
        parts = line.split()
        _,energy,osc = parts
        DaltonEnergies.append(round(float(energy),4))
        DaltonData.append((float(energy), None if osc == "NaN" else float(osc)))
    
    return DaltonData, DaltonEnergies
    
def ReadPySCFOutput(Path: str) -> tuple[list[str],list[float]]:
    """
    opens pyscf casci output and stores energy as 4 d.p in list
    """
    with open(Path, "r") as f:
        PySCFData = f.readlines()
    energPattern = re.compile(
        r"\d\s+(?P<E>\d+\.\d+)"
    )
    PySCFEnergies = []
    for line in PySCFData:
        match = energPattern.search(line)
        if match:
            energy = float(match.group('E'))
            PySCFEnergies.append(round(energy,4))
    return PySCFData, PySCFEnergies

def ComparePySCFOutput(Dalton: list[str], DaltonEnerg: list[float], pyscf: list[str], PySCFEnerg: list[float]) -> list[str]:
    """
    Takes dalton energies list, compares the values to those in the pyscf energies list. 
    uses the state value to remove them
    """
    removeState = []
    for i,energy in enumerate(DaltonEnerg):
        if energy in PySCFEnerg:
            print("True")
        elif (energy+0.0001) in PySCFEnerg:
            print("True")
        elif (energy-0.0001) in PySCFEnerg:
            print("True")
        else:
            removeState.append(i)
    
    for state in sorted(removeState, reverse=True):
        Dalton.pop(state)
    DF = pd.DataFrame(Dalton)
    return



FilePathSym = "./FilteredOutput/beh2/CAS67_beh2_sym_sto3g_energies.out"
FilePathPySCF = "./FilteredOutput/beh2/beh2_67_sto3g_pyscf_energies.out"

Dalton, DaltonEnergies = ReadDaltonOutput(FilePathSym)
PySCF, PySCFEnergies = ReadPySCFOutput(FilePathPySCF)
print(len(ComparePySCFOutput(Dalton, DaltonEnergies, PySCF, PySCFEnergies)))