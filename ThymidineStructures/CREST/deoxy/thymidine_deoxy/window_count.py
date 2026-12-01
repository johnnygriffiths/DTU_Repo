import sys

fn = sys.argv[1] if len(sys.argv) > 1 else "crest_ensemble.xyz"
lines = open(fn).read().splitlines()
E, i = [], 0
while i < len(lines):
    if not lines[i].strip():
        i += 1
        continue
    nat = int(lines[i].split()[0])
    E.append(float(lines[i+1].split()[0]))   # xtb total energy in Eh
    i += nat + 2

E = [(e - min(E)) * 627.509 for e in E]      # Eh -> kcal/mol, relative to the lowest
print(f"{len(E)} conformers in {fn}")
for w in (0.5, 1, 2, 3, 4, 5, 6, 8):
    print(f"<= {w:>3} kcal/mol: {sum(e <= w for e in E)}")
