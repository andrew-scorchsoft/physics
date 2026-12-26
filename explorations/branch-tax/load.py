"""Turn the raw result files into small per-circuit tables. Usage: python3 -I load.py DATA_DIR SPEC_DIR SCRATCH_DIR
Bit strings are pytket order: position i is c[i], and every circuit measures q[i] -> c[i].
Writes counts_mirror.csv, counts_transport.csv, counts_xeb.csv, counts_components.csv next to this file,
and per-shot 2^N * p values (for the likelihood version of cross-entropy) to SCRATCH_DIR only."""
import sys, json, csv, re, pathlib, ast
import numpy as np
root, spec, scr = map(pathlib.Path, sys.argv[1:4]); here = pathlib.Path(__file__).resolve().parent
J = lambda f: json.loads(pathlib.Path(f).read_text())
bits = lambda s: ''.join(re.findall(r'[01]', s))
def files(tag):
    for folder in ('N_scan_depth12', 'N40_verification', 'N56_depths'):
        for D in sorted((root/'results'/folder).glob(f'*_{tag}')):
            N, d = map(int, re.match(r'N(\d+)_d(\d+)_', D.name).groups())
            if folder == 'N_scan_depth12' and N == 56: continue           # byte-identical copy of N56_depths
            for f in sorted(D.glob('*_counts.json'), key=lambda x: int(re.search(r'_r(\d+)_', x.name)[1])):
                yield folder, N, d, int(re.search(r'_r(\d+)_', f.name)[1]), f
def out(name, head, rows):
    with open(here/name, 'w', newline='') as h:
        w = csv.writer(h, lineterminator='\n'); w.writerow(head.split()); w.writerows(rows)
    print(name, len(rows))
rows = []
for folder, N, d, r, f in files('MB'):
    ideal = ''.join(map(str, J(str(f).replace('_counts', '_ideal_bitstring')))); assert len(ideal) == N
    c = {bits(k): v for k, v in J(f).items()}; assert all(len(k) == N for k in c)
    rows.append([folder, N, d, N * d // 2, r, sum(c.values()), c.get(ideal, 0), c.get(ideal[::-1], 0),
                 sum(v for k, v in c.items() if sum(a != b for a, b in zip(k, ideal)) == 1)])
out('counts_mirror.csv', 'folder N d G r shots correct correct_if_reversed one_bit_wrong', rows)
rows = []
for folder, N, d, r, f in files('Transport_1QRB'):
    ideal = ''.join(map(str, J(str(f).replace('_counts', '_ideal_bitstring'))))
    c = {bits(k): v for k, v in J(f).items()}
    rows.append([folder, N, d, r, sum(c.values()), c.get(ideal, 0), sum(v * sum(a == b for a, b in zip(k, ideal)) for k, v in c.items())])
out('counts_transport.csv', 'folder N d r shots all_correct qubits_correct', rows)
rows = []; shots = {}
for folder, N, d, r, f in files('XEB'):
    if N > 40: continue
    A = {bits(k): complex(v) for k, v in J(str(f).replace('/results/', '/amplitudes/').replace('_counts', '_amplitudes')).items()}
    c = {bits(k): v for k, v in J(f).items()}
    x = np.array([abs(A[k])**2 * 2.0**N for k, v in c.items() for _ in range(v)])
    rows.append([folder, N, d, N * d // 2, r, len(x), f'{x.mean() - 1:.6f}', f'{np.log(x).mean() + np.euler_gamma:.6f}'])
    shots[f'{folder}|{N}|{d}|{r}'] = x
out('counts_xeb.csv', 'folder N d G r shots linear_xeb log_xeb', rows)
np.savez(scr/'xeb_shots.npz', **shots)
rows = []
for f in sorted((root/'system_benchmarking/data').glob('*.json')):
    D = J(f); [rows.append(['2Q_interleaved', f.stem[-15:], q, L, i, D['shots'], v]) for q, a in D['survival'].items() for L, b in a.items() for i, v in b.items()]
S = spec/'data/H2-1/2024_05_20'
for nm in ('TQ_RB', 'Memory_RB', 'SPAM'):
    D = J(S/f'{nm}.json')
    for q, a in D['survival'].items():
        if nm == 'SPAM': rows += [[nm, '2024_05_20', q, s, 0, D['shots'], v] for s, v in a.items()]
        else: rows += [[nm, '2024_05_20', q, L, i, D['shots'], v] for L, b in a.items() for i, v in b.items()]
out('counts_components.csv', 'test date qubits length_or_state repeat shots survived', rows)
