"""Count qubits, two-qubit (RZZ) gates and two-qubit layers in each circuit file.
Usage: python3 -I count_gates.py DATA_DIR OUT.csv      (reads circuit files only, no results)"""
import sys, re, csv, pathlib, collections
root, out = pathlib.Path(sys.argv[1]), sys.argv[2]
rows = []
for f in sorted((root/'circuits').rglob('*.qasm')):
    if f.name.endswith('_XEB.qasm') or f.name.endswith('_MB.qasm') or 'Transport' in f.name:
        t = f.read_text()
        m = re.match(r'N(\d+)_d(\d+)_r(\d+)_(\w+)\.qasm', f.name)
        N, d, r, kind = int(m[1]), int(m[2]), int(m[3]), m[4]
        qreg = int(re.search(r'qreg q\[(\d+)\]', t)[1])
        lay = collections.Counter(); g = 0; halfpi = 0
        for a, i, j in re.findall(r'(?:RZZ|rzz)\(([^)]*)\) q\[(\d+)\],\s*q\[(\d+)\]', t):
            L = max(lay[i], lay[j]) + 1; lay[i] = lay[j] = L; g += 1
            halfpi += abs(float(a.replace('*pi', ''))) > .4
        # measurement map must be q[i] -> c[i]
        meas = re.findall(r'measure q\[(\d+)\] -> c\[(\d+)\]', t)
        ident = len(meas) == N and all(a == b for a, b in meas)
        oneq = len(re.findall(r'^U1q', t, re.M))
        rows.append([f.parent.parent.name, kind, N, d, r, qreg, g, halfpi, max(lay.values()), oneq, int(ident)])
with open(out, 'w', newline='') as h:
    w = csv.writer(h, lineterminator='\n')
    w.writerow('folder kind N d r qreg G G_entangling layers n_1q meas_identity'.split()); w.writerows(rows)
s = collections.defaultdict(set)
for x in rows: s[(x[0], x[1], x[2], x[3])].add(tuple(x[5:9]) + (x[10],))
for k in sorted(s): print(k, s[k], end='; ' if len(s[k]) == 1 else ' <-- VARIES\n')
