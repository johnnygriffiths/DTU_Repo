import numpy as np

import pandas as pd
pd.set_option('display.max_colwidth', None)
pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', None)

# RegEx, creates markers/patterns to get only specific data from the files 
import re
                     
def QChemSimData(FilePath: str) -> pd.DataFrame:
    """
    Parse values for excitation energies and total oscillator strength from each excited state 
    generated in output file by Dalton
    """
    #Stores each line in output file
    with open(FilePath,"r") as f:
        TableLines = f.readlines()

    # Obtain from each line the state number, the energy (Eh) and the excitation energy (eV)
    ExcELines = [Line for Line in TableLines if "Energy GAP " in Line]
    OscStrLines =  [Line for Line in TableLines if "Oscillator strength (a.u.):" in Line ]

    #Get only the actual numbers
    EnergPattern = re.compile(
        r"=\s+(?P<E>\d+\.\d+)\s[e][V]"
        )
    OscStrPattern = re.compile(
        r"(?P<OscStr>[-]?\d+\.\d+)"
    )
    # Store these in new list[dict]
    EnergData = []
    for EnergyLine in ExcELines:
        match = re.search(EnergPattern, EnergyLine)
        if match:
            EnergData.append(float(match.group('E'))
            )
    OscStrData = []
    for OscStrLine in OscStrLines:
        match = re.search(OscStrPattern, OscStrLine)
        if match:
            OscStrData.append(float(match.group('OscStr')))

    #Store in dataframe
    SimDataDF = pd.DataFrame({"Excitation energy (eV)": EnergData,"Oscillator strength (a.u)": OscStrData})

    return SimDataDF


Atom = "C"# or N
Basis = "6311" #or pVDZ or augPVTZ
FileName = f"XAS-{Atom}-{Basis}"
FilePath = f"./QChemOutputs/XAS/{FileName}.out"

QChemSimEnergiesDF = QChemSimData(FilePath)
# The index count is the same as the root set in the Dalton file, i.e the number of excited states
QChemSimEnergiesDF.index +=1
print(QChemSimEnergiesDF.to_string(index=False))
#QChemSimEnergiesDF.to_latex(f"./FilteredQChemOutput/Filtered{FileName}.tex", index=False, longtable=True)