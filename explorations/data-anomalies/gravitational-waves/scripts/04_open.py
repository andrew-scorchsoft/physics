"""Run every test on the open half. Usage: python -I 04_open.py DATA_DIR SPLIT.csv OUT.csv"""
import sys, os, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import *
from tests import run_all
D, split, out = sys.argv[1:4]
C, S, W, pop, cal = load(D, split, 'open')
ess = 1 / np.sum(W ** 2, 1)
print('events', len(C['gps']), 'pairs', C['bbh'].sum(), 'median useful samples', np.median(ess), 'min', ess.min(),
      'simulated useful', 1 / np.sum(pop.w ** 2))
R = run_all(C, S, W, pop, cal=cal)
fmt = lambda x: f'{x:.4g}' if isinstance(x, float) else x
with open(out, 'w') as f:
    w = csv.DictWriter(f, list(R[0]), lineterminator='\n')
    w.writeheader()
    for r in R:
        w.writerow({k: fmt(float(v)) if isinstance(v, (float, np.floating)) else v for k, v in r.items()})
        print(r['id'], f"{r['p']:.4f}", r['question'], '| exp', fmt(float(r['expected'])), 'seen', fmt(float(r['seen'])), 'n', r['n'])
