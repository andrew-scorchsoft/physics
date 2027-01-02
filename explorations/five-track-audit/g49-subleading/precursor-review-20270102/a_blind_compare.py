#!/usr/bin/env python3
"""Compare the sealed table (a-blind/tables.txt) with the manuscript's rectangle/Hermite
formula and, for U(N), with -2 times the spectral mode of 2603.20083.

The sealed values were computed without sight of either.  Both comparison routes come from
a_finite_rank.py, which shares no code with a-blind.  No extra packages are needed.
"""
import os, sys
from concurrent.futures import ProcessPoolExecutor
from a_finite_rank import rect, spectral
TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'a-blind', 'tables.txt')

def compare(row):
    k, N, y, u, su = row
    return row, rect(k, N, y)-u, rect(k, N, y, SU=True)-su, spectral(k, N, y)-u

if __name__ == '__main__':
    rows = []
    for line in open(TABLE):
        c = [x.strip() for x in line.strip().strip('|').split('|')]
        rows.append((int(c[0]), int(c[1]), *map(float, c[2:])))
    assert len(rows) == 60
    with ProcessPoolExecutor() as ex: out = list(ex.map(compare, rows))
    worst = [max(abs(o[i]) for o in out) for i in (1, 2, 3)]
    for o in sorted(out, key=lambda o: -max(map(abs, o[1:])))[:5]:
        print('largest differences:', o[0][:3], *(f'{complex(d).real:.1e}' for d in o[1:]))
    print('60 points. Largest difference: U manuscript %.1e, SU manuscript %.1e, U spectral %.1e' % tuple(worst))
    sys.exit(not all(w < t for w, t in zip(worst, (1e-6, 1e-6, 1e-6))))
