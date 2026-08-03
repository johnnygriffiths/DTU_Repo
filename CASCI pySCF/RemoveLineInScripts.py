import os
def RemoveLine(FilePath: str):
    with open(FilePath, "r") as f:
        FileLines = f.readlines()
    with open(FilePath, 'w') as f:
        f.writelines(FileLines[1:])

System = "H2O"
folder = f"./FilteredOutput/{System}/"

Outputs = [file for file in os.listdir(folder) if file.endswith(".out")]

for File in Outputs:
    RemoveLine(f"{folder}{File}")