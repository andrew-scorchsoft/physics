"""The four plotted planes of 1907.07153v2 (Fig. 'MinPlots', numerical benchmark of its section 'Numerical Comparison').
Compares the published list with the reduced method at every pixel. Usage: python planes.py [pixel size, default 0.1]"""
import sys
import numpy as np
from lrmodel import published_list, reduced, lowest
h = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
B = dict(l1=1, l2=.5, l3=3, l4=-.5, r1=1, r2=.5, r3=3, r4=-.5, a1=.5, a3=.5)
grid = np.arange(-5, 5 + h/2, h)
for shift in (0, h/2):
    for X, Y in (('l3', 'l1'), ('r3', 'r1'), ('a1', 'r1'), ('a3', 'l1')):
        n = acc = 0; bad = []; alarm = []
        for x in grid + shift:
            for y in grid + shift:
                c = dict(B); c[X], c[Y] = float(x), float(y); n += 1
                if y <= 0: continue                      # unstable, and the list says so
                ok = published_list(c)
                m = reduced(c, 21); acc += ok
                if ok and m < 1e-3: bad.append((round(x, 4), round(y, 4), reduced(c, 121)))
                if not ok and m > 1e-9 and reduced(c, 121) > 1e-9: alarm.append((round(x, 4), round(y, 4), m))
        bad = [b for b in bad if b[2] < 0]
        print(f'plane ({X},{Y}) offset {shift:g}: {n} pixels, list accepts {acc}, accepted but unstable {len(bad)}, stable but rejected {len(alarm)}', bad[:4], alarm[:4])
