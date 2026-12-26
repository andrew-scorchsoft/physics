"""Make the fixed random split, stratified by observing run. Run once, before any test.
Usage: python -I 02_split.py DATA_DIR OUT_CSV"""
import sys, json, csv
import numpy as np
D, out = sys.argv[1:3]
EDGES = [('O1', 1126051217, 1137254417), ('O2', 1164556817, 1187733618), ('O3a', 1238166018, 1253977218),
         ('O3b', 1256655618, 1269363618), ('O4a', 1366000000, 1389456018),
         ('O4b', 1389456019, 1422118818), ('O4c', 1422118819, 1448000000)]
ev = json.load(open(D + '/gwtc.json'))['events']
rows = []
for v in ev.values():
    run = [r for r, a, b in EDGES if a <= v['GPS'] <= b][0]
    rows.append((v['commonName'], run, 'PE' if v['mass_1_source'] is not None else 'noPE'))
rows.sort()
rng = np.random.default_rng(20261226)
half = {}
for s in sorted({r[1:] for r in rows}):
    names = [r[0] for r in rows if r[1:] == s]
    p = rng.permutation(len(names))
    for i, j in enumerate(p):
        half[names[j]] = 'open' if i < (len(names) + 1) // 2 else 'hidden'
with open(out, 'w') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['event', 'run', 'has_parameters', 'half'])
    for r in rows:
        w.writerow([*r, half[r[0]]])
print(len(rows), {h: sum(x == h for x in half.values()) for h in ('open', 'hidden')})
