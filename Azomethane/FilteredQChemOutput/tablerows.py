import re

def extract_pairs(filename):
    """Extract (energy, strength) pairs from a tex data file."""
    text = open(filename).read()
    # wrap truly empty cells with {}
    text = re.sub(r'(?<=&)\s*(?=&|\\\\)', ' {} ', text)
    # adjust this regex to match your actual data format
    pairs = re.findall(r'([\d.]+)\s*&\s*([\d.]+)', text)
    return pairs

data1 = extract_pairs('Filteredtrans_azomethane_c_tddft.tex')
data2 = extract_pairs('Filteredtrans_azomethane_c_tddft_wb97x-d.tex')
data3 = extract_pairs('Filteredtrans_azomethane_c_tddft_b3lyp.tex')

n = max(len(data1), len(data2), len(data3))

def get(data, i):
    return data[i] if i < len(data) else ('{}', '{}')

rows = []
for i in range(n):
    e1, f1 = get(data1, i)
    e2, f2 = get(data2, i)
    e3, f3 = get(data3, i)
    rows.append(f"{e1} & {f1} & {e2} & {f2} & {e3} & {f3} \\\\")

with open('table_body.tex', 'w') as out:
    out.write('\n'.join(rows))  